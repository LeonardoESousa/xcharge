"""Run with python -m kmc input_examples/lotte_bulk_neb.py path/to/bulk.cif Br|I."""

import sys

from kmc.bulk_neb import BulkGeometry
from kmc.morphology import Create_ParticlesFP, Gaussian_energy, ReadCIF
from kmc.neb import FigureKinetics

cif, halide = sys.argv[2:4]
material_label = {"Cs": 0, "Pb": 1, halide: 2}
lattice = ReadCIF(cif, [3, 3, 2], material_label)
# The 20-site reference CIFs stack Pb-rich layers along reciprocal (001).
kinetics = FigureKinetics(halide, 300.0, BulkGeometry(halide, (0, 0, 1)))
processes = {
    species: [kinetics]
    for species in ("vacancy", "interstitial", "frenkelpair2", "frenkelpair0")
}
monomolecular = {species: [] for species in processes}
generation = []  # Pulsed initial population. Use [kinetics] for continuous generation.
initial = Create_ParticlesFP(1, kinetics=kinetics)
s1 = Gaussian_energy({0: (0.0, 0.0), 1: (0.0, 0.0), 2: (0.0, 0.0), "level": "s1"})

identifier = "lotte_bulk_" + halide
time_units = "s"
time_limit = 1e-10
rounds = n_proc = 1
periodic = frozen_lattice = True
bimolec = animation_mode = False
cutoff = 1.0
random_seed = 2468
