"""Geometry checks and well for the two-boundary Σ3 simulation cells."""

from dataclasses import dataclass, replace

import numpy as np
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from scipy.spatial import cKDTree


@dataclass(frozen=True)
class Sigma3Catalogue:
    """Reviewed directed edges and pair routes in the actual KMC site order.

    hkl is the reciprocal normal to the boundary, offsets are plane positions
    modulo one. For the supplied large CIFs these are (0,1,0) and (0,0.5).
    The width is the distance on *each side* of a boundary, SI section S1.1.
    """

    halide: str
    edges: tuple
    routes: tuple
    hkl: tuple = (0, 1, 0)
    offsets: tuple = (0.0, 0.5)
    width: float = 4.0
    # Positive tolerance (Å) expands representative paths using symmetries
    # of the actual decorated cell. Zero accepts a fully enumerated catalogue.
    symmetry_tolerance: float = 0.0

    def distances(self, system):
        if not system.periodic:
            raise ValueError("The Sigma3 catalogue requires a periodic cell.")
        reciprocal = np.linalg.solve(system.cell, self.hkl)
        phase = system.R @ reciprocal
        delta = phase[:, None] - np.asarray(self.offsets)
        return np.min(np.abs(delta - np.rint(delta)), axis=1) / np.linalg.norm(
            reciprocal
        )

    def well(self, system):
        distance = self.distances(system)
        period = {"Br": 164.597, "I": 176.6145}[self.halide]
        return -0.152283 * ((1 + np.cos(2 * np.pi * distance / period)) / 2) ** 17.144

    def __call__(self, system):
        sites = np.flatnonzero(system.neighbor_species == self.halide)
        structure = Structure(
            system.cell,
            [self.halide] * len(sites),
            system.R[sites],
            coords_are_cartesian=True,
        )
        a, b, _, lengths = structure.get_neighbor_list(1.7)
        if len(lengths):
            index = np.argmin(lengths)
            raise ValueError(
                f"Halide sites {sites[a[index]]}, {sites[b[index]]} "
                f"are only {lengths[index]:.3f} Å apart."
            )
        core = set(sites[self.distances(system)[sites] <= self.width])
        if not core or len(core) == len(sites):
            raise ValueError("Expected both GB and bulk halide hosts.")
        edges, routes = self.edges, self.routes
        if self.symmetry_tolerance:
            crystal = Structure(
                system.cell,
                system.neighbor_species.tolist(),
                system.R,
                coords_are_cartesian=True,
            )
            edges, routes = self._expand(crystal, core)
        for species in ("vacancy", "interstitial"):
            mapped = {edge.source for edge in edges if edge.species == species}
            if missing := set(sites) - mapped:
                raise ValueError(
                    f"Missing {species} paths at {len(missing)} sites, "
                    f"including {min(missing)}."
                )
        return edges, routes, core

    def _expand(self, crystal, core):
        tol = self.symmetry_tolerance
        if not np.isfinite(tol) or tol <= 0:
            raise ValueError("Invalid crystal symmetry tolerance.")
        frac = crystal.frac_coords
        cell = crystal.lattice.matrix
        tree = cKDTree(np.mod(frac, 1.0), boxsize=1.0)
        radius = tol / np.linalg.svd(cell, compute_uv=False).min()
        operations = SpacegroupAnalyzer(crystal, symprec=tol).get_symmetry_operations()
        edges, routes = {}, set()
        for op in operations:
            transformed = op.operate_multi(frac)
            nearby = tree.query_ball_point(np.mod(transformed, 1.0), radius)
            sites, shifts = [], []
            for i, candidates in enumerate(nearby):
                matches = []
                for j in candidates:
                    delta = transformed[i] - frac[j]
                    shift = np.rint(delta).astype(int)
                    if (
                        crystal[i].species == crystal[j].species
                        and np.linalg.norm((delta - shift) @ cell) <= tol
                    ):
                        matches.append((j, shift))
                if len(matches) != 1:
                    raise ValueError(
                        f"Ambiguous or missing symmetry image for CIF site {i}."
                    )
                j, shift = matches[0]
                sites.append(j)
                shifts.append(shift)
            if len(set(sites)) != len(frac):
                raise ValueError("Crystal symmetry does not map sites one-to-one.")
            if {sites[i] for i in core} != core:
                continue
            for edge in self.edges:
                # The transformed endpoint includes its original lattice image.
                image = (
                    shifts[edge.target]
                    - shifts[edge.source]
                    + op.rotation_matrix @ edge.image
                )
                mapped = replace(
                    edge,
                    source=sites[edge.source],
                    target=sites[edge.target],
                    image=tuple(np.rint(image).astype(int)),
                )
                key = mapped.species, mapped.source, mapped.target, mapped.image
                if key in edges and edges[key] != mapped:
                    raise ValueError(
                        f"Conflicting path assignments on periodic edge {key}."
                    )
                edges[key] = mapped
            for r in self.routes:
                routes.add(
                    replace(
                        r,
                        anchor=sites[r.anchor],
                        bound=sites[r.bound],
                        second=sites[r.second],
                    )
                )
        return tuple(edges.values()), sorted(
            routes, key=lambda r: (r.anchor, r.bound, r.second)
        )
