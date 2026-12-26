# Xcharge

**Kinetic Monte Carlo simulations of defects, excitons, and charge carriers.**

Xcharge models stochastic migration and reactions on spatial lattices. It supports
vacancies, interstitials, Frenkel pairs, singlet and triplet excitons, electrons,
and holes. Morphologies can be generated in Python or read from a crystal
structure in CIF format.

Version **1.0.0** is distributed as the Python package `KMC` and provides the
`kmc` command. Input files import the `kmc` module.

## Capabilities

- Defect migration, Frenkel-pair generation, formation, dissociation, and
  annihilation; interstitial-pair formation and dissociation.
- First-neighbor defect processes, with separate rates for bulk and grain-boundary
  environments.
- Periodic boundary conditions using the full lattice cell, including triclinic
  cells; cumulative displacements across periodic boundaries.
- Optional spatial energy profiles for migration, such as attractive GB wells.
- Exciton transfer through Förster and Dexter processes, fluorescence,
  phosphorescence, intersystem crossing, and annihilation.
- Charge hopping through Miller–Abrahams rates and charge dissociation.
- Independent simulation rounds across multiple CPU processes, reproducible
  random seeds, text logs, and animations.

Processes are enabled explicitly in the input. Defining a rate object alone does
not activate that mechanism.

## Installation

Xcharge requires Python 3.10 or later (Python 3.11 and 3.12 are recommended).
The default `main` branch includes the accelerated KMC implementation.
NumPy 1.26 and 2.x are supported; pip installs the runtime dependencies and
uses an isolated build environment with Cython, setuptools and wheel.

### Linux and macOS

Install a C compiler and the Python development headers to enable the native
extensions. On Debian/Ubuntu, for example:

```bash
sudo apt install build-essential python3-dev python3-venv
```

On macOS, install the Xcode command-line tools (`xcode-select --install`).
Use a Python installation with development headers.

```bash
git clone https://github.com/LeonardoESousa/xcharge.git
cd xcharge
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
CC=cc python -m pip install -e .
```

Use `CC=gcc` on Linux or `CC=clang` on macOS if `cc` is unavailable.

### Windows (PowerShell)

For native compilation, install Microsoft Visual Studio Build Tools with
Desktop development with C++. Then run:

```powershell
git clone https://github.com/LeonardoESousa/xcharge.git
cd xcharge
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e .
```

If you only need the installed package and command, without the example
inputs or source checkout, use `python -m pip install git+https://github.com/LeonardoESousa/xcharge.git`
inside an activated virtual environment.

### Verify installation and acceleration

```bash
python -m pip show KMC
python -c "from kmc.backend import native; print('Native KMC:', native.__file__ if native else 'Python fallback')"
python -c "import kmc.utils; print('Utils:', kmc.utils.__file__)"
```

The editable install (`-e .`) builds the extensions in the checkout, so the
example commands and imports use the same code. The native `kmc._fast`
extension is optional: installation can succeed even
if compilation fails. A path ending in `.so` (Linux/macOS) or `.pyd` (Windows)
confirms the compiled extension is loaded. If native KMC is missing despite
having a compiler, reinstall with verbose output (for example,
`CC=gcc python -m pip install -v -e .` on Linux) and inspect the build errors.
The separate `kmc.utils` extension
also has a Python fallback. The `auto` backend uses native KMC when available;
set `KMC_BACKEND=native` to require it (and fail on import if unavailable), or
`KMC_BACKEND=python` to select the reference Python scheduler. In PowerShell,
set the variable with `$env:KMC_BACKEND = "native"`.

On Linux/macOS, for example:

```bash
KMC_BACKEND=native python -c "from kmc.backend import native; print(native.__file__)"
```

To update a clone, activate its environment and run `git pull` followed by
`python -m pip install --upgrade -e .` (use the same compiler setting as
for installation). If you change the Cython source while
developing, reinstall with `python -m pip install -e ".[dev]"` to rebuild.
Use the same Python environment when running `kmc` and installing the package.

## Compiled KMC on Niflheim

Use a separate checkout and environment to leave existing jobs alone.
Load a compatible Python and GCC module combination on the cluster. Use
`module spider Python` and `module spider GCC` to see available versions.
Use the same modules and compatible CPU family for the build and jobs.
Python 3.12 and GCC are a tested combination on Linux.

```bash
git clone https://github.com/LeonardoESousa/xcharge.git "$HOME/xcharge-fast"
cd "$HOME/xcharge-fast"
python3 -m venv "$HOME/venvs/xcharge-fast"
source "$HOME/venvs/xcharge-fast/bin/activate"
python -m pip install --upgrade pip
CC=gcc python -m pip install -e .
KMC_BACKEND=native python -c 'from kmc.backend import native; print(native.__file__)'
```

Build once in an environment where pip can access dependencies. If the
cluster uses an existing environment with all runtime dependencies installed,
install Cython >=3.0, setuptools >=74.1 and wheel into that environment first,
then use `CC=gcc python -m pip install --no-build-isolation --no-deps -e .`.
Rebuild after editing the Cython source or changing Python versions. Do not
upgrade a shared environment or a checkout used by running jobs.

Example Slurm job for an input with `n_proc = 8`. Submit from the simulation
directory with `sbatch run-fast.sh input.py` and append any usual CIF and halide
arguments. Match CPUs per task to the input's worker count.

```bash
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=01:00:00
set -e
# Load the same modules used for installation here.
source "$HOME/venvs/xcharge-fast/bin/activate"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export KMC_BACKEND=native
python -m kmc "$@"
```

The startup banner reports the backend. The default `auto` falls back to
Python if the extension is missing. Set `KMC_BACKEND=native` to fail immediately
in that case, or `KMC_BACKEND=python` to disable the new kernels for comparison.
The existing utils extension is independent of this switch.

Cython compiles rate checks and Fenwick tree updates and searches to C.
For the built-in FigureKinetics model it also filters available generation
sites and builds event lists for species with one FigureKinetics transfer
and no monomolecular channels. Mixed and custom channels retain the generic
builder. The Python input, reaction actions, rate parameters and random
number generator stay in Python. Dissociation products now enter the scheduler
in creation order. Earlier versions used unordered sets, so old seeded runs
with simultaneous products can follow different paths.

From the checkout, benchmark the event loop with a synthetic 512-site
periodic iodide walk. These timings exclude morphology setup and file I/O.
The continuous case scans 512 possible routes per event, even when generation
is rare. Compare both backends using the same interpreter and input.

```bash
PYTHONPATH=. KMC_BACKEND=native python benchmarks/neb_walk.py 40000
PYTHONPATH=. KMC_BACKEND=native python benchmarks/neb_walk.py 10000 --continuous
PYTHONPATH=. KMC_BACKEND=python python benchmarks/neb_walk.py 40000
PYTHONPATH=. KMC_BACKEND=python python benchmarks/neb_walk.py 10000 --continuous
```

## Quick start

Run the self-contained migration-barrier example from the repository directory:

```bash
kmc input_examples/migration_barrier.py
```

The equivalent module invocation is:

```bash
python -m kmc input_examples/migration_barrier.py
```

This example runs four rounds with a vacancy and an interstitial on a periodic
lattice and writes `Simulation_migration_barrier.txt` to the working directory.
The other [input examples](input_examples/) cover excitons, charges, and defects;
some require a structure file or additional command-line arguments.

Inputs are Python programs and can read extra arguments, for example:

```bash
kmc base.py 100
```

The meaning of `100` is defined by `base.py`.

## Input structure

An input defines the morphology, initial particles, enabled processes, and run
settings. These are the main controls:

| Setting | Meaning |
| --- | --- |
| `identifier` | Output filename suffix |
| `rounds` | Number of independent realizations |
| `n_proc` | Number of worker processes on one machine |
| `frozen_lattice` | Reuse the morphology between rounds |
| `periodic` | Enable periodic boundary conditions |
| `time_limit` | Maximum simulated time per round |
| `time_units` | Time label written to the log; default is `"ps"` |
| `random_seed` | Optional seed for reproducible rounds |
| `append_output` | Append new rounds to an existing log; default is `False` |
| `animation_mode` | Display the dynamics instead of running the batch workflow |

**Keep units consistent.** `time_units` labels the output; it does not convert
rates or lifetimes. With CIF coordinates, distances are in ångströms. For rates in
s⁻¹, use times in seconds and set `time_units = "s"`. An Eyring rate can be defined as:

```python
import numpy as np

T = 298.0
kB = 8.617333262e-5  # eV/K
h = 4.135667696e-15  # eV s


def eyring_rate(barrier_eV):
    return (kB * T / h) * np.exp(-barrier_eV / (kB * T))
```

Register spatial processes in `processes`, local reactions in `monomolecular`,
and ongoing particle generation in `generation`. For example:

```python
processes = {
    "vacancy": [vacancy_migration, fp_formation],
    "interstitial": [interstitial_migration],
    "frenkelpair0": [],
    "frenkelpair2": [],
}
monomolecular = {
    "vacancy": [],
    "interstitial": [],
    "frenkelpair0": [fp0_annihilation, fp0_dissociation],
    "frenkelpair2": [fp2_annihilation, fp2_dissociation],
}
generation = []
```

Here, FP formation is initiated only by the vacancy. `generation = []` disables
ongoing generation; initial particles are assigned separately. The process objects
in this snippet must be constructed with the rates appropriate to your model.

### CIF structures and GB labels

```python
from pathlib import Path
import kmc.morphology as morphology

material_label = {"Cs": 0, "Br": 1, "Cs_GB": 2, "Br_GB": 3}
structure_file = Path(__file__).resolve().with_name("grain_boundary.cif")
lattice_func = morphology.ReadCIF(
    str(structure_file), [1, 1, 1], material_label, ["Pb"]
)
```

CIF labels such as `Br123_GB` are normalized to `Br_GB` for material indexing.
These labels select bulk or GB rates. Chemical species define the neighbor
geometry: `Br` and `Br_GB` belong to the same physical sublattice.

`Migration`, `Formation`, `I2Formation`, and `FP_generation` use precomputed
first-neighbor shells. `first_neighbor_rtol` groups distorted shell distances
with a relative tolerance (default `0.15`). Same-sublattice migration edges have
matching reverse edges. The general `cutoff` applies to distance-dependent
processes; it does not set the range of these first-neighbor defect processes.

### Migration energy profiles

To represent a GB well, supply a vectorized site-energy function in eV:

```python
from kmc.potentials import MigrationBarrier


def gb_energy(y, cell_period):
    spacing = 164.597  # Å; set this for the actual structure
    shape = 0.5 * (1.0 + np.cos(2.0 * np.pi * y / spacing))
    return 0.152283 * (1.0 - shape**17.144)


migration_barrier = MigrationBarrier(
    function=gb_energy, temperature=T, axis="y", coupling="symmetric"
)
```

The coordinate origin must align with the GB planes, and the profile must match
the structure's periodicity. Spatial profiles currently require an orthorhombic
cell aligned with the chosen Cartesian axis.

With `coupling="symmetric"`, a hop from site *i* to *j* receives the barrier
correction `(U[j] - U[i]) / 2`. For symmetric base rates this gives detailed
balance. A profile depending only on `y` leaves hops with unchanged `y` unbiased.
No angular weighting is applied to site-energy differences.

The alternative `coupling="destination"` adds an absolute destination barrier
correction; its optional angular weighting has a different interpretation from
a conservative site-energy well. One registered profile applies to both vacancy
and interstitial `Migration` processes. The base material-dependent rates remain
in effect.

## Parallel rounds and SLURM

`n_proc` distributes independent rounds within one node. To use several nodes,
submit independent jobs or a SLURM array with distinct output identifiers.
For four jobs of 250 rounds each, include in the input:

```python
import os

chunk_id = int(os.environ.get("SLURM_ARRAY_TASK_ID", 0))
identifier = f"my_simulation_chunk{chunk_id}"
rounds = 250
n_proc = 40
random_seed = 12345 + chunk_id  # distinct reproducible seed for each job
```

A corresponding submission script is:

```bash
#!/bin/bash
#SBATCH --time=2-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --array=0-3
#SBATCH --output=slurm-%A_%a.out

set -euo pipefail
source /path/to/venv/bin/activate
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

kmc base.py 100
```

Set the partition and load the Python environment required by your cluster.
Ensure each task can access its input and CIF files. Give different parameter
sets distinct identifiers as well. Appending logs adds independent realizations;
it does **not** resume an interrupted trajectory.

## Output and analysis

Each batch writes `Simulation_<identifier>.txt`. It has comment headers,
CSV-formatted records, and an `END` separator after each round. Records include
the simulation time, cumulative displacement, particle type, site information,
process, and final status.

`DeltaX`, `DeltaY`, and `DeltaZ` are signed cumulative hop displacements, including
periodic crossings. `FinalX`, `FinalY`, and `FinalZ` are coordinates inside the
simulation cell. `Time` is measured from the start of the round, not necessarily
from the creation of an individual defect. The reported `Energy` is an assigned
site energy, not a migration activation barrier.

For diffusion analysis, use elapsed particle time and unwrapped displacements.
In GB structures, examine directional mean-squared displacements and their
linear-time regime before interpreting a single scalar diffusion coefficient.

To display an animation, set `animation_mode = True`. To save it, also set
`save_animation = True` and `animation_exten = "gif"` or `"mp4"`. MP4 output
requires an available video writer such as FFmpeg.

## Development and tests

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
```

Custom rate models can provide `rate(...)` and `action(...)` methods, following
the implementations in [kmc/rates.py](kmc/rates.py). Keep new mechanisms covered by
tests of their physical behavior and particle/lattice bookkeeping.

## Authors and license

Developed by **Leonardo Evaristo de Sousa** and **Tiago de Sousa Araújo Cassiano**.
See the [project wiki](https://github.com/LeonardoESousa/xcharge/wiki) for additional
background and older workflows.

Licensed under the [GNU General Public License, version 3 or later](LICENSE).

### Halide Frenkel-pair kinetics

For the 20-site orthorhombic CsPbBr3 and CsPbI3 bulk reference CIFs, run

```sh
python -m kmc input_examples/lotte_bulk_neb.py path/to/bulk.cif Br
```

Choose `I` for the iodide CIF. The example uses seconds, 300 K, a 3×3×2
supercell and one initial FP²⁺. It records particle ages in the CSV
`Lifetime` column. A final row with `Status=alive` gives the age at the run
cutoff. Newly converted species start at age zero.

`kmc.neb.FigureKinetics` implements the strong-hole-injection cycle in
Figures 2 and 3 of the December 9 FP manuscript. BulkGeometry identifies
the six ligands of each periodic Pb octahedron. Supply the reciprocal layer
normal appropriate to the CIF. The confirmed c2 and c4 distances in the
20-site references take precedence where rounding or distortion places them
outside an SI distance bin. Each allowed target image gets its own Eyring
rate. The hop vector follows the defect. The exchanging halide moves in
the opposite direction for vacancy migration.

The bulk reaction model applies the reported escape barrier to each
geometrically allowed vacancy step from a bound contact to a site sharing
no Pb with the interstitial anchor. This extrapolates the measured path to
equivalent local environments. An escaping FP²⁺ immediately exchanges charge
with the reservoir. Free V⁺ and Xᵢ⁻ associate through FP⁰. Figure 2 also
tabulates the held-charge return to FP²⁺ and thermal pristine-to-FP⁰ barriers.
Those rates belong to different charge conditions and are available in the
parameter table. The illustrated cycle uses pristine-to-FP²⁺ generation.
To enable continuous generation, put the kinetics object in `generation`
and configure the time window and empty-system behavior for the run.

Initial placement is uniform over available bound orientations. To weight
initial sites, pass `formation_energies={"bulk": E_bulk, "gb": E_gb}` to
`Create_ParticlesFP(..., kinetics=kinetics)`, with energies in eV for FP²⁺
at the same Fermi level. Both sites of each selected placement are reserved.

For a reviewed Σ3 cell, `kmc.gb_neb.Sigma3Catalogue` accepts periodic
directed edges and reaction triples in the post-replication CIF site order.
Figure 3 defines vacancy paths f1–f4 and i1–i4 and the two local in-plane
interstitial directions x and y. A path name selects its reported barrier.
An edge with a known shared saddle may specify the reverse offset
`-(E_target - E_source)` relative to the reported forward barrier.
Specify each direction separately, using the initial site's region.
Pass `potential=catalogue.well` to FigureKinetics to apply the well only on
bulk-to-GB crossings. FigureKinetics bypasses the legacy MigrationBarrier
multiplier. Use `balance_residual(system, species)` to measure cycle
inconsistency in eV, including winding across periodic boundaries.

For the supplied 3840-atom bicrystals, run

```sh
python -m kmc input_examples/lotte_gb_neb.py grain_boundary.cif Br
python -m kmc input_examples/lotte_gb_neb.py CsPbI3_KMC_unitcell.cif I
```

ReadSigma3 moves the overlapping host 1659 by half a cell along b when the
original labels and coordinates match. This puts it between two Pb atoms
at the vacant periodic counterpart of site 492 and preserves stoichiometry.
Sigma3Geometry fits the layer phase separately to Pb in each grain. In the
4 Å boundary region it estimates vacancy barriers by matching the lengths,
orientation and depths of candidate bonds to representative f/i paths.
The apical-end orientation distinguishes f1 from f4. The oblique in-plane
interstitial row receives the fast y barrier. Transverse hops and exits
use the slow x barrier as a modeling assumption. These local assignments
are inferred from the figures. The bulk-to-GB energy correction is bounded
at a zero activation barrier. The resulting directed rates have nonzero
cycle affinities and cannot predict equilibrium segregation.

Frozen rounds reuse the compiled graph. For figure-only migration and FP
reactions the scheduler refreshes particles affected by occupancy changes.
Models with additional charge-dependent processes retain global refreshes.

Set `symmetry_tolerance` (Å) on Sigma3Catalogue to expand representative
edges and FP triples using symmetries of the actual CIF that preserve its GB
region. The expansion transforms the destination lattice image as well as both
endpoints, merges identical copies and rejects conflicting path assignments.
