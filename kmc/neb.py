"""Figure 2 and 3 of Kortstee et al., manuscript supplied December 9, 2026.

Energies in eV. Each entry describes one hop in the indicated direction.
The FP columns follow the arrows in Figure 2 separately for each charge state.
"""

import math
from functools import lru_cache, partial
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from scipy.constants import physical_constants

from kmc.backend import native
from kmc.particles import Frenkelpair0, Frenkelpair2, Interstitial, Vacancy

KB = physical_constants["Boltzmann constant in eV/K"][0]
H = physical_constants["Planck constant in eV/Hz"][0]

# Bulk vacancy c1, c2, c3 E->A, c3 A->E, c4, followed by GB f and i.
VACANCY = {
    "Br": {
        "c1": 0.17,
        "c2": 0.59,
        "c3_EA": 0.28,
        "c3_AE": 0.14,
        "c4": 0.27,
        "f1": 0.48,
        "f2": 0.68,
        "f3": 0.1,
        "f4": 0.22,
        "i1": 0.26,
        "i2": 0.08,
        "i3": 0.22,
        "i4": 0.26,
    },
    "I": {
        "c1": 0.32,
        "c2": 0.66,
        "c3_EA": 0.34,
        "c3_AE": 0.22,
        "c4": 0.81,
        "f1": 0.5,
        "f2": 0.7,
        "f3": 0.1,
        "f4": 0.24,
        "i1": 0.27,
        "i2": 0.16,
        "i3": 0.22,
        "i4": 0.26,
    },
}
INTERSTITIAL = {
    "Br": {
        "EE": 0.08,
        "EA": 0.01,
        "AE": 0.09,
        "AA": (0.18 + 0.14) / 2,
        "x": 0.52,
        "y": 0.08,
    },
    "I": {
        "EE": 0.24,
        "EA": 0.05,
        "AE": 0.09,
        "AA": (0.16 + 0.25) / 2,
        "x": 0.54,
        "y": 0.04,
    },
}


@dataclass(frozen=True)
class PairBarriers:
    create2: float
    heal2: float
    escape2: float
    return2: float
    bind0: float
    escape0: float
    heal0: float
    create0: float


FP = {
    ("Br", "bulk"): PairBarriers(0.99, 0.66, 0.14, 0.10, 0.07, 0.75, 0.04, 0.67),
    ("Br", "gb"): PairBarriers(0.97, 0.87, 0.18, 0.25, 0.34, 0.56, 0.03, 0.54),
    ("I", "bulk"): PairBarriers(0.87, 0.59, 0.26, 0.22, 0.72, 1.63, 0.35, 1.09),
    ("I", "gb"): PairBarriers(0.28, 0.75, 0.11, 0.24, 0.45, 0.69, 0.11, 0.52),
}


def eyring(barrier, temperature):
    if not math.isfinite(temperature) or temperature <= 0:
        raise ValueError("Temperature must be finite and positive.")
    if not math.isfinite(barrier) or barrier < 0:
        raise ValueError("Invalid activation barrier in eV.")
    thermal = KB * temperature
    return thermal / H * math.exp(-barrier / thermal)


@dataclass(frozen=True)
class Edge:
    source: int
    target: int
    image: tuple
    species: str
    path: str
    # Optional measured target-source energy relative to the reported direction.
    # Supply -delta_e for a reverse edge sharing that saddle.
    barrier_offset: float = 0.0


@dataclass(frozen=True)
class PairRoute:
    anchor: int
    bound: int
    second: int


@dataclass(frozen=True)
class Hop:
    vector: tuple
    kind: str
    barrier: float
    image: tuple

    def action(self, particle, system, local):
        particle.move(local, system, displacement=self.vector)


@dataclass(frozen=True)
class PairAction:
    kind: str
    route: PairRoute

    def action(self, particle, system, local):
        anchor, bound, second = self.route.anchor, self.route.bound, self.route.second
        if self.kind == "bind0":
            (partner,) = system.particles_at_site(anchor, "interstitial")
            particle.kill(self.kind, system, system.s1, "converted")
            partner.kill(self.kind, system, system.s1, "converted")
            create_pair(system, anchor, bound, Frenkelpair0)
        else:
            system.set_material(bound, particle.origin_site)
            if self.kind == "heal":
                particle.kill(self.kind, system, system.s1, "dead")
            else:
                particle.kill(self.kind, system, system.s1, "converted")
                vacancy, interstitial = Vacancy(second), Interstitial(anchor)
                vacancy.charge, interstitial.charge = 1, -1
                system.set_particles([vacancy, interstitial])


def create_pair(system, anchor, bound, cls):
    pair = cls(anchor)
    pair.charge = 2 if cls is Frenkelpair2 else 0
    pair.ghost_site, pair.origin_site = bound, system.mats[bound]
    system.set_material(bound, 999)
    system.set_particles([pair])
    return pair


class FigureKinetics:
    """Input-file process, generator and morphology-dependent catalogue builder.

    geometry(system) returns (edges, pair_routes, gb_sites). Images are integer
    translations of the target relative to the source in the simulation cell.
    """

    requires_morphology = True

    def __init__(self, halide, temperature, geometry, potential=None):
        self.halide = halide
        self.temperature = temperature
        self.geometry = geometry
        self.potential = potential
        if halide not in VACANCY:
            raise ValueError("Choose Br or I.")
        eyring(0, temperature)

    def assign_to_system(self, system):
        if system.time_units != "s":
            raise ValueError("Figure kinetics require time_units='s'.")
        edges, routes, gb = self.geometry(system)
        gb = set(gb)
        hops, pairs = defaultdict(list), defaultdict(list)
        dependencies = defaultdict(set)
        units = np.asarray(system.neighbor_species)

        def check_sites(*sites):
            if any(not 0 <= s < len(units) or units[s] != self.halide for s in sites):
                raise ValueError("Every defect endpoint must be a halide host.")

        check_sites(*gb)
        seen = set()
        potential = self.potential(system) if self.potential is not None else None
        if potential is not None:
            potential = np.asarray(potential, dtype=float)
            if potential.shape != (len(units),) or not np.isfinite(potential).all():
                raise ValueError("The GB well must give one finite energy per site.")
        rate_for = lru_cache(maxsize=256)(partial(eyring, temperature=self.temperature))
        for edge in edges:
            i, j = edge.source, edge.target
            check_sites(i, j)
            image = np.asarray(edge.image)
            if image.shape != (3,) or not np.all(image == image.astype(int)):
                raise ValueError("Invalid periodic image.")
            if image.any() and not system.periodic:
                raise ValueError("Periodic edge in a nonperiodic simulation.")
            key = (edge.species, i, j, tuple(image))
            if key in seen or (i == j and not image.any()):
                raise ValueError(f"Duplicate or zero-length edge {key}.")
            seen.add(key)
            table = {"vacancy": VACANCY, "interstitial": INTERSTITIAL}[edge.species]
            bulk = (
                edge.path.startswith("c")
                if edge.species == "vacancy"
                else edge.path not in ("x", "y")
            )
            if bulk == (i in gb):
                raise ValueError(f"Path {edge.path} disagrees with source region.")
            barrier = table[self.halide][edge.path] + edge.barrier_offset
            if potential is not None and i not in gb and j in gb:
                barrier = max(0., barrier + potential[j] - potential[i])
            vector = system.R[j] - system.R[i]
            if image.any():
                vector = vector + image @ system.cell
            hops[edge.species, i].append(
                (
                    rate_for(barrier),
                    j,
                    Hop(tuple(vector), edge.path, barrier, tuple(image)),
                )
            )
            dependencies[j].add(i)

        for species, i, j, image in seen:
            reverse = (species, j, i, tuple(-n for n in image))
            if reverse not in seen:
                raise ValueError(
                    f"Missing reverse periodic edge for {species} {i}->{j} {image}."
                )
        bound_pairs = {}
        for route in routes:
            a, b, s = route.anchor, route.bound, route.second
            check_sites(a, b, s)
            if len({a, b, s}) != 3:
                raise ValueError("Replicate the cell to resolve the three FP sites.")
            if route in bound_pairs.setdefault((a, b), set()):
                raise ValueError(f"Duplicate FP route {route}.")
            bound_pairs[a, b].add(route)
            barriers = FP[self.halide, "gb" if a in gb else "bulk"]
            for species, ea in (
                ("frenkelpair2", barriers.escape2),
                ("frenkelpair0", barriers.escape0),
            ):
                pairs[species, a, b].append(
                    (rate_for(ea), s, PairAction("escape", route))
                )
            pairs["vacancy", s, None].append(
                (
                    rate_for(barriers.bind0),
                    a,
                    PairAction("bind0", route),
                )
            )
            dependencies[s].add(a)
            dependencies[a].add(s)
            dependencies[b].add(s)
        # A free hop into a bound-pair geometry would bypass the Figure 2
        # association barrier. Reserve these contacts for the reaction channel.
        contacts = defaultdict(set)
        for anchor, bound in bound_pairs:
            contacts["vacancy", bound].add(anchor)
            contacts["interstitial", anchor].add(bound)
        for (species, source), events in hops.items():
            for _, dest, _ in events:
                for neighbor in contacts.get((species, dest), ()):
                    dependencies[neighbor].add(source)
        system.figure_contacts = contacts
        generation = []
        for (a, b), variants in sorted(bound_pairs.items()):
            representative = min(variants, key=lambda route: route.second)
            region = "gb" if a in gb else "bulk"
            barriers = FP[self.halide, region]
            generation.append(
                (a, b, region, rate_for(barriers.create2))
            )
            for species, ea in (
                ("frenkelpair2", barriers.heal2),
                ("frenkelpair0", barriers.heal0),
            ):
                pairs[species, a, b].append(
                    (
                        rate_for(ea),
                        a,
                        PairAction("heal", representative),
                    )
                )
        system.figure_hops = hops
        system.figure_pairs = pairs
        system.figure_generation = generation
        if native is not None:
            # Endpoints and rates are fixed for the morphology, occupancy is live.
            system._generation_arrays = (
                np.asarray([(a, b) for a, b, _, _ in generation], dtype=np.int32).reshape(-1, 2),
                [rate for _, _, _, rate in generation],
            )
        system.figure_dependencies = dependencies

    def events(self, particle, system):
        source = particle.position
        key = (particle.species, source)
        for rate, dest, hop in system.figure_hops.get(key, ()):
            if system.mats[dest] == 999 or (
                dest != source and system.site_occupancy[dest]
            ):
                continue
            counterpart = "interstitial" if particle.species == "vacancy" else "vacancy"
            contacts = system.figure_contacts.get((particle.species, dest), ())
            if not any(
                system.particles_at_site(site, counterpart) for site in contacts
            ):
                yield rate, dest, hop
        for rate, dest, action in system.figure_pairs.get((*key, getattr(particle, "ghost_site", None)), ()):
            route = action.route
            if action.kind == "bind0":
                if (
                    system.site_occupancy[dest] == 1
                    and system.particles_at_site(dest, "interstitial")
                    and system.mats[route.bound] != 999
                    and not system.site_occupancy[route.bound]
                ):
                    yield rate, dest, action
            elif route.bound == particle.ghost_site and (
                action.kind == "heal"
                or (system.mats[dest] != 999 and not system.site_occupancy[dest])
            ):
                yield rate, dest, action

    @staticmethod
    def available(system):
        return [
            (a, b, region, rate)
            for a, b, region, rate in system.figure_generation
            if system.mats[a] != 999
            and system.mats[b] != 999
            and not system.site_occupancy[a]
            and not system.site_occupancy[b]
        ]

    def rate(self, system):
        if native is not None and type(self) is FigureKinetics and hasattr(system, "_generation_arrays"):
            return native.generation_rate(
                *system._generation_arrays, system.mats, system.site_occupancy
            )
        return sum(row[3] for row in self.available(system))

    def action(self, system, num=1, formation_energies=None, initial=False):
        candidates = self.available(system)
        chosen = []
        for _ in range(num):
            if not candidates:
                raise ValueError("Too few disjoint FP placements.")
            if formation_energies is not None:
                energy = np.array([formation_energies[row[2]] for row in candidates])
                if not np.all(np.isfinite(energy)):
                    raise ValueError("FP formation energies must be finite.")
                weights = np.exp(-(energy - energy.min()) / (KB * self.temperature))
            elif initial:
                weights = np.ones(len(candidates))
            else:
                weights = np.array([row[3] for row in candidates])
            a, b, _, _ = candidates[
                system.rng.choice(len(candidates), p=weights / weights.sum())
            ]
            chosen.append((a, b))
            used = {a, b}
            candidates = [row for row in candidates if used.isdisjoint(row[:2])]
        for a, b in chosen:
            particle = create_pair(system, a, b, Frenkelpair2)
            particle.make_text(system, system.s1, "created" if initial else "generated")
            particle.stamp_time(system)


def balance_residual(system, species):
    """Largest cycle inconsistency in eV for a periodic, undriven hop graph.

    A site's inferred energy must be independent of the path used to reach
    it. Parallel image edges are checked individually. A nonzero residual
    identifies a cycle (including periodic winding) with a biased rate ratio.
    """
    barriers = {
        (i, j, hop.image): hop.barrier
        for (kind, i), edges in system.figure_hops.items()
        if kind == species
        for _, j, hop in edges
    }
    adjacency = defaultdict(list)
    for (i, j, image), barrier in barriers.items():
        reverse = barriers[j, i, tuple(-v for v in image)]
        adjacency[i].append((j, barrier - reverse))
    energies = {}
    worst = 0.0
    for root in adjacency:
        if root in energies:
            continue
        energies[root] = 0.0
        stack = [root]
        while stack:
            i = stack.pop()
            for j, delta in adjacency[i]:
                predicted = energies[i] + delta
                if j in energies:
                    worst = max(worst, abs(energies[j] - predicted))
                else:
                    energies[j] = predicted
                    stack.append(j)
    return worst
