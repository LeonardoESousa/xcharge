"""Inferred hop catalogue for the 3840-atom orthorhombic Σ3 bicrystals."""

from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from pymatgen.core import Structure

from kmc.bulk_neb import BulkGeometry
from kmc.gb_neb import Sigma3Catalogue
from kmc.morphology import ReadCIF
from kmc.neb import Edge


class ReadSigma3(ReadCIF):
    """Repair the misplaced 1659 host before replication or topology construction."""

    def read_structure(self):
        crystal = super().read_structure()
        for x in ("Br", "I"):
            sites = {s.label: i for i, s in enumerate(crystal) if s.specie.symbol == x}
            if len(crystal) != 3840 or len(sites) != 2304:
                continue
            one, two = sites.get(x + "492"), sites.get(x + "1659")
            if one is None or two is None:
                continue
            if np.allclose(
                crystal[one].frac_coords, [0.08506, 0.24995, 0.36328], atol=0.00002
            ) and np.allclose(
                crystal[two].frac_coords, [0.07957, 0.25, 0.36959], atol=0.00002
            ):
                crystal.translate_sites([two], [0, 0.5, 0])
        return crystal


# Magnitudes (Å) of reference paths along large-cell a,b,c; the second
# coordinate is normal to the boundary. Depths distinguish core and rim.
_BR = np.array(
    [
        [3.55, 0.33, 2.20],
        [0.02, 0.65, 4.51],
        [0.27, 0.71, 3.96],
        [3.51, 0.45, 2.18],
        [1.30, 2.96, 3.03],
        [0.21, 1.13, 4.07],
        [3.52, 0.51, 2.01],
        [1.36, 3.97, 1.19],
    ]
)
_I = np.array(
    [
        [3.73, 0.44, 2.29],
        [0.07, 0.89, 4.80],
        [0.43, 0.93, 4.26],
        [3.66, 0.59, 2.52],
        [1.45, 3.16, 3.33],
        [0.26, 1.22, 4.39],
        [3.77, 0.58, 2.05],
        [1.51, 4.28, 1.11],
    ]
)
_NAMES = ("f1", "f2", "f3", "f4", "i1", "i2", "i3", "i4")


@dataclass(frozen=True)
class Sigma3Geometry:
    halide: str

    def well(self, system):
        return Sigma3Catalogue(self.halide, (), ()).well(system)

    def __call__(self, system):
        x = self.halide
        if x not in ("Br", "I") or not system.periodic:
            raise ValueError("Choose a periodic CsPbBr3 or CsPbI3 Σ3 cell.")
        crystal = Structure(
            system.cell,
            system.neighbor_species.tolist(),
            system.R,
            coords_are_cartesian=True,
        )
        if len(crystal) != 3840 or not np.allclose(crystal.lattice.angles, 90):
            raise ValueError("Expected the unreplicated 3840-site Σ3 simulation cell.")
        raw_frac = crystal.frac_coords
        frac = raw_frac % 1
        symbols = system.neighbor_species
        lengths = np.asarray(crystal.lattice.abc)
        depth = abs((frac[:, 1] + 0.25) % 0.5 - 0.25) * lengths[1]
        gb = set(np.flatnonzero((depth <= 4) & (symbols == x)))
        grain = (frac[:, 1] >= 0.5).astype(int)
        planes = np.array([[-2, 32, -2], [2, 32, 2]])
        phase = np.sum(frac * planes[grain], axis=1)
        apical = np.zeros(len(frac), bool)
        for g in (0, 1):
            lead = (symbols == "Pb") & (grain == g) & (depth > 7)
            mean = np.mean(np.exp(2j * np.pi * phase[lead]))
            if abs(mean) < 0.9:
                raise ValueError("Pb layers do not match the reference Σ3 setting.")
            apical[grain == g] = (
                np.cos(2 * np.pi * phase[grain == g] - np.angle(mean)) < 0
            )

        ii, jj, images, dist = crystal.get_neighbor_list(7.6 if x == "I" else 7.1)
        pb = defaultdict(set)
        ligands = defaultdict(list)
        for n in np.flatnonzero((symbols[ii] == "Pb") & (symbols[jj] == x)):
            ligands[ii[n]].append(n)
        for lead, neighbors in ligands.items():
            for n in sorted(neighbors, key=dist.__getitem__)[:6]:
                pb[jj[n]].add((lead, tuple(-images[n])))
        mask = (symbols[ii] == x) & (symbols[jj] == x) & (ii < jj)
        if np.any(dist[mask] < 1.7):
            raise ValueError(
                "Unresolved halide overlap. Load this structure with ReadSigma3."
            )
        scale = 1.066 if x == "I" else 1.0
        templates = _I if x == "I" else _BR
        depths = np.array([0.15, 0.35, 0.35, 0.15, 1.5, 3.5, 3.5, 2.0]) * scale
        paths, bonds = [], defaultdict(list)
        for n in np.flatnonzero(mask):
            i, j, img, d = ii[n], jj[n], images[n], dist[n]
            # Use coordinates from the neighbor-list frame, including exact images.
            v = raw_frac[j] - raw_frac[i] + img
            components = abs(v * lengths)
            shared = any((lead, tuple(img + shift)) in pb[i] for lead, shift in pb[j])
            close = d < 4.9 * scale and shared
            same = grain[i] == grain[j] and abs(v @ planes[grain[i]]) < 0.27
            ai, aj = apical[i], apical[j]
            if same and ai == aj and ai:
                bulk = "c4" if d >= 4.85 * scale else None
            elif same and ai == aj:
                bulk = (
                    "c1"
                    if close and d < 4.5 * scale
                    else "c2"
                    if d <= 6.5 * scale
                    else None
                )
            else:
                bulk = "c3" if ai != aj and close else None
            core = i in gb or j in gb
            if core:
                # Match displacement and midpoint depth, invariant to reversal
                # and the mirror-related grains. f lies at the core; i2/i3 at its rim.
                mid = (depth[i] + depth[j]) / 2
                scores = (
                    np.sum((templates - components) ** 2, axis=1)
                    + (mid - depths) ** 2 * 0.5
                )
                match = np.argmin(scores)
                if match in (0, 3):
                    # The f1 and f4 oblique bonds have almost the same length.
                    # From their apical ends they point toward opposite a rows.
                    # Orient once per physical bond, including its reverse image.
                    from_i = ai if ai != aj else depth[i] < depth[j]
                    direction = v[0] if from_i else -v[0]
                    boundary_at_half = 0.25 < frac[i, 1] < 0.75
                    match = 0 if (direction < 0) != boundary_at_half else 3
                if d > 5.15 * scale or (
                    not close
                    and np.linalg.norm(templates[match] - components) > 1.2 * scale
                ):
                    continue
                if (i not in gb or j not in gb) and bulk is None:
                    continue
            elif bulk is None:
                continue
            for a, b, image in [(i, j, img), (j, i, -img)]:
                plane = ("A" if apical[a] else "E") + ("A" if apical[b] else "E")
                name = (
                    _NAMES[match]
                    if a in gb
                    else ("c3_" + plane if bulk == "c3" else bulk)
                )
                shift = tuple(map(int, image))
                paths.append(Edge(a, b, shift, "vacancy", name))
                if bulk == "c2" and not core:
                    continue
                inter = plane
                if a in gb:
                    # In-plane oblique rows form the fast family. Transverse
                    # and escape hops use the slower GB barrier as a proxy.
                    inter = (
                        "y"
                        if b in gb
                        and components[1] < 1.6 * scale
                        and components[0] > components[2]
                        else "x"
                    )
                paths.append(Edge(a, b, shift, "interstitial", inter))
                if close:
                    bonds[a].append((b, shift))
        routes = set()
        BulkGeometry._pair_routes(bonds, pb, routes)
        sites = set(np.flatnonzero(symbols == x))
        for species in ("vacancy", "interstitial"):
            if sites != {e.source for e in paths if e.species == species}:
                raise ValueError(f"Unconnected {species} host in Σ3 catalogue.")
        return paths, sorted(routes, key=lambda r: (r.anchor, r.bound, r.second)), gb
