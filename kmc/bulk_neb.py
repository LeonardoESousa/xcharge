"""Geometry catalogue for the orthorhombic bulk CsPbX3 reference structures."""

from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from pymatgen.core import Structure

from kmc.neb import Edge, PairRoute


@dataclass(frozen=True)
class BulkGeometry:
    halide: str
    # Reciprocal-lattice indices of the Pb-rich layers in the input cell.
    layer_hkl: tuple
    include_pairs: bool = True

    def __call__(self, system):
        if not system.periodic:
            raise ValueError("BulkGeometry requires a periodic CIF.")
        lattice = Structure(
            system.cell,
            system.neighbor_species.tolist(),
            system.R,
            coords_are_cartesian=True,
        )
        normal = np.linalg.solve(system.cell, self.layer_hkl)
        if not np.linalg.norm(normal):
            raise ValueError("Missing bulk layer normal.")
        normal /= np.linalg.norm(normal)
        short, low, high, aa_low, aa_high = {
            "Br": (4.5, 4.7, 6.5, 4.9, 7.1),
            "I": (4.9, 5.2, 7.5, 5.3, 7.6),
        }[self.halide]
        # Distances of the confirmed c2 and c4 paths in the 20-site cells.
        # These narrow exceptions handle the reference paths at SI bin edges.
        prototypes = {"I": (4.84, 5.23), "Br": (4.982, 5.138)}
        c2, c4 = prototypes[self.halide]
        origins, targets, images, lengths = lattice.get_neighbor_list(aa_high)
        symbols = system.neighbor_species
        ligands = defaultdict(list)
        for i, j, image, length in zip(origins, targets, images, lengths):
            if symbols[i] == "Pb" and symbols[j] == self.halide:
                ligands[int(i)].append((length, int(j), image))
        octahedra = defaultdict(set)
        apical = {}
        for lead, neighbors in ligands.items():
            neighbors.sort(key=lambda item: item[0])
            if len(neighbors) < 6 or neighbors[5][0] > 4:
                raise ValueError(f"Incomplete bulk octahedron at Pb site {lead}.")
            axial_count = 0
            for length, site, image in neighbors[:6]:
                bond = system.R[site] + image @ system.cell - system.R[lead]
                axial = abs(bond @ normal) / length > 0.75
                axial_count += axial
                if site in apical and axial != apical[site]:
                    raise ValueError(f"Inconsistent Pb layer assignment at {site}.")
                apical[site] = axial
                octahedra[site].add((lead, tuple(-image)))
            if axial_count != 2:
                raise ValueError("Layer normal does not resolve two apical ligands.")
        halides = np.flatnonzero(symbols == self.halide)
        if not len(halides) or any(len(octahedra[s]) != 2 for s in halides):
            raise ValueError("BulkGeometry needs a corner-sharing PbX6 bulk structure.")

        edges, bonds = [], defaultdict(list)
        for i, j, image, distance in zip(origins, targets, images, lengths):
            if symbols[i] != self.halide or symbols[j] != self.halide:
                continue
            if distance < 1.7:
                raise ValueError(f"Overlapping halide sites {i}, {j}.")
            vector = system.R[j] + image @ system.cell - system.R[i]
            same_layer = abs(vector @ normal) < 1.5
            adjacent = any(
                (lead, tuple(image + shift)) in octahedra[i]
                for lead, shift in octahedra[j]
            )
            plane = ("A" if apical[i] else "E") + ("A" if apical[j] else "E")
            if plane == "EE" and same_layer:
                if abs(distance - c2) < 0.02 or low <= distance <= high:
                    path = "c2"
                elif adjacent and distance < short:
                    path = "c1"
                else:
                    continue
            elif (
                plane == "AA"
                and same_layer
                and (aa_low <= distance or abs(distance - c4) < 0.02)
            ):
                path = "c4"
            elif plane in ("EA", "AE") and adjacent:
                path = "c3_" + plane
            else:
                continue
            i, j, image = int(i), int(j), tuple(map(int, image))
            edges.append(Edge(i, j, image, "vacancy", path))
            if path != "c2":
                edges.append(Edge(i, j, image, "interstitial", plane))
            if path == "c1" or path.startswith("c3"):
                bonds[i].append((j, image))
        routes = set()
        if self.include_pairs:
            self._pair_routes(bonds, octahedra, routes)
        return edges, sorted(routes, key=lambda r: (r.anchor, r.bound, r.second)), ()

    @staticmethod
    def _pair_routes(bonds, octahedra, routes):
        # The anchor stays on its split-halide host. The vacancy escapes one
        # edge farther and must cease sharing any Pb image with that anchor.
        for anchor, neighbors in bonds.items():
            for bound, first_image in neighbors:
                for second, next_image in bonds[bound]:
                    end_image = np.add(first_image, next_image)
                    if any(
                        (lead, tuple(end_image + shift)) in octahedra[anchor]
                        for lead, shift in octahedra[second]
                    ):
                        continue
                    route = PairRoute(anchor, bound, second)
                    if len({anchor, bound, second}) < 3 or route in routes:
                        raise ValueError(
                            "Replicate the bulk cell to distinguish FP images."
                        )
                    routes.add(route)
