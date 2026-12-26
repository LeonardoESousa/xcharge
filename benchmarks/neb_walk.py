"""Synthetic periodic NEB walk. Run from the checkout with PYTHONPATH=."""
import sys
import time

import numpy as np

from kmc.neb import Edge, FigureKinetics, PairRoute
from kmc.particles import Vacancy, Interstitial

processes = {}
monomolecular = {}
bimolec = False


def geometry(system):
    grid = np.arange(512).reshape(8, 8, 8)
    for_species = ("vacancy", "interstitial")
    edges = []
    for axis in range(3):
        for sign in (-1, 1):
            for i, j in enumerate(np.roll(grid, -sign, axis).flat):
                image = (system.R[i] + sign * np.eye(3)[axis] - system.R[j]) / 8
                for species, path in zip(for_species, ("c1", "EE")):
                    edges.append(Edge(i, int(j), tuple(image.astype(int)), species, path))
    return edges, [PairRoute(i, (i+1)%512, (i+2)%512) for i in range(512)], []


def run(steps, continuous):
    sys.argv[1:] = [__file__]
    from kmc.__main__ import System, _advance_to_next_event

    s = System()
    s.set_morph(*np.indices((8, 8, 8)).reshape(3, -1), [0]*512, cell=np.eye(3)*8)
    s.neighbor_species = np.full(512, "I")
    s.periodic = s.local_figure_rates = s.particle_condition = True
    s.time_units = "s"
    s.time_limit = s.creation_threshold = np.inf
    s.s1 = np.zeros(512)
    s.set_rng(2468)
    k = FigureKinetics("I", 300., geometry)
    k.assign_to_system(s)
    s._reverse_neighbors = [() for _ in s.mats]  # only figure dependencies
    s.processes = {name: [k] for name in ("vacancy", "interstitial", "frenkelpair0", "frenkelpair2")}
    s.monomolecular = {name: [] for name in s.processes}
    s.generation = [k] if continuous else []
    s.set_particles([Vacancy(0), Interstitial(255)])
    start = time.perf_counter()
    for _ in range(steps):
        if not _advance_to_next_event(s):
            break
    elapsed = time.perf_counter() - start
    print(f"{s.IT / elapsed:.0f} events/s, {s.IT} events, t={s.time:.16g}",
          [(p.position, float(p.Dx), float(p.Dy), float(p.Dz)) for p in s.particles])


if __name__ == "__main__":
    run(int(sys.argv[1]), "--continuous" in sys.argv)
