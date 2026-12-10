"""Run with python -m kmc input_examples/lotte_gb_neb.py path/to/GB.cif Br|I."""

import sys

from kmc.sigma3 import Sigma3Geometry, ReadSigma3
from kmc.morphology import Create_ParticlesFP, Gaussian_energy
from kmc.neb import FigureKinetics

cif, halide = sys.argv[2:4]
material_label = {"Cs": 0, "Pb": 1, halide: 2}
material_label.update(
    {element + "_GB": value for element, value in material_label.items()}
)
lattice = ReadSigma3(cif, [1, 1, 1], material_label)
geometry = Sigma3Geometry(halide)
kinetics = FigureKinetics(halide, 300.0, geometry, potential=geometry.well)
processes = {
    species: [kinetics]
    for species in ("vacancy", "interstitial", "frenkelpair2", "frenkelpair0")
}
monomolecular = {species: [] for species in processes}
generation = []  # Pulsed initial population. Use [kinetics] for continuous generation.
initial = Create_ParticlesFP(1, kinetics=kinetics)
s1 = Gaussian_energy({0: (0.0, 0.0), 1: (0.0, 0.0), 2: (0.0, 0.0), "level": "s1"})

identifier = "lotte_gb_" + halide
time_units = "s"
time_limit = 1e-10
rounds = n_proc = 1
periodic = frozen_lattice = True
bimolec = animation_mode = False
cutoff = 1.0
random_seed = 2468
