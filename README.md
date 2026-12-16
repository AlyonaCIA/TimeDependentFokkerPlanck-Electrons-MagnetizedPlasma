<p align="center">
  <h1 align="center">TDFP — Time-Dependent Fokker-Planck Solver<br>for Electrons in Magnetized Plasma</h1>
  <p align="center"><strong>Numerical solution of the relativistic, time-dependent Fokker-Planck kinetic equation for energetic electrons propagating along converging magnetic loops in solar flares.</strong></p>
  <p align="center">Bachelor's thesis in Mathematics — Pontificia Universidad Javeriana, 2021</p>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/fortran-77%20%7C%20F90-734F96?logo=fortran&logoColor=white" alt="Fortran">
  <img src="https://img.shields.io/badge/python-3.10%2B-3776AB?logo=python&logoColor=white" alt="Python 3.10+">
  <img src="https://img.shields.io/badge/uv-package%20manager-DE5FE9?logo=uv&logoColor=white" alt="uv">
  <img src="https://img.shields.io/badge/NumPy-1.24+-013243?logo=numpy&logoColor=white" alt="NumPy">
  <img src="https://img.shields.io/badge/Matplotlib-3.7+-11557C?logo=python&logoColor=white" alt="Matplotlib">
  <img src="https://img.shields.io/badge/PyVista-0.43+-4C72B0?logo=python&logoColor=white" alt="PyVista">
  <img src="https://img.shields.io/badge/Ruff-linter-D7FF64?logo=ruff&logoColor=black" alt="Ruff">
  <img src="https://img.shields.io/badge/license-Academic%20Free%20%7C%20Commercial-orange" alt="License">
</p>

---

## Table of Contents

- [Overview](#overview)
- [Astrophysical Context](#astrophysical-context)
- [Numerical Methods](#numerical-methods)
- [Project Architecture](#-project-architecture)
- [Repository Structure](#-repository-structure)
- [Getting Started](#-getting-started)
- [Running the Simulation](#running-the-simulation)
- [Post-Processing & Visualization](#-post-processing--visualization)
- [Output Figures](#-output-figures)
- [Configuration](#configuration)
- [Technology Stack](#-technology-stack)
- [References & Credits](#-references--credits)
- [License](#-license)
- [Authors & Contributors](#-authors--contributors)
- [Changelog](#changelog)

---

## Overview

This project implements a **time-dependent Fokker-Planck (TDFP) solver** that evolves the electron velocity distribution function $f(E, \mu, s, t)$ in a magnetized, fully-ionized hydrogen plasma representative of solar flare coronal loops.

The Fortran numerical core was **originally developed** by **R. Hamilton, E. Lu, and V. Petrosian** (Hamilton, Lu & Petrosian 1990, ApJ 354, 726) and subsequently modified by **J. McTiernan** and **L. Ofman**. This repository contains the codebase associated with a **2021 Bachelor's thesis** in Mathematics at the Pontificia Universidad Javeriana, where the code was used to reproduce and extend the foundational results of **Leach & Petrosian (1981)** (LP81).

> **Note:** This thesis was originally completed in 2021. The repository is being uploaded to GitHub in 2025 for archival, reproducibility, and long-term maintenance purposes.

The solver tracks the phase-space evolution of non-thermal electron beams as they:

1. Are **injected** at the loop top with a power-law energy spectrum.
2. **Stream** along the magnetic field (spatial advection in column depth $\tau$).
3. Lose energy via **Coulomb collisions** with the background plasma (systematic loss; energy diffusion is neglected, as in HLP90).
4. Undergo **pitch-angle scattering** (diffusion in $\mu$).
5. Experience **magnetic mirroring** in converging flux tubes ($\nabla B$ force).

### Loop-top boundary: original and corrected injection

The injection routine distributed with the code overwrites $\phi$ at the loop
top ($\tau = 0$) for every pitch angle. While the source is on this is
harmless, but once the injection ends ($t > 2.11$ s) the loop top becomes an
absorber: every electron that returns to it, trapped ones included, is
removed. With the original routine the number of electrons above 100 keV
falls by 8 orders of magnitude between 1.5 s and 3 s.

The corrected routine adds the source as a rate and leaves the symmetric
(mirror) condition at the apex in place. The HLP90 operators are unchanged.
Both behaviours are kept behind the namelist flag `legacy`:

| `legacy` | Source at $\tau = 0$ | Energy flux at $E_{\max}$ | Executable |
|---|---|---|---|
| `.true.` | overwrites $\phi$ (as in the 2021 thesis runs) | centred | `fkrplk_sp.x` (single precision) |
| `.false.` (default) | added as a rate | donor cell | `fkrplk.x` (double precision) |

With the corrected boundary the electrons outside the loss cone stay trapped
for the whole run, and the trapped population hardens the spectrum after the
injection. The article figures and their description are in
[`output/figures/README.md`](output/figures/README.md); run details are in
[`runs/README.md`](runs/README.md).

---

## Astrophysical Context

During a **solar flare**, magnetic reconnection accelerates electrons to non-thermal energies (10 keV – 10 MeV). These electrons propagate along coronal magnetic loops toward the chromosphere, emitting **hard X-ray** (HXR) bremsstrahlung as they interact with the ambient plasma. The shape of the observed HXR spectrum encodes information about the electron transport, acceleration, and energy loss mechanisms.

The **Fokker-Planck kinetic equation** provides the fundamental description of this transport:

$$
\frac{\partial f}{\partial t} + \mu v \frac{\partial f}{\partial s} - \frac{(1-\mu^2)}{2}\frac{d \ln B}{d s} v \frac{\partial f}{\partial \mu} = \left(\frac{\partial f}{\partial t}\right)_{\mathrm{coll}}
$$

where:
| Symbol | Meaning |
|--------|---------|
| $f(E, \mu, s, t)$ | Electron distribution function |
| $E$ | Kinetic energy (keV) |
| $\mu = \cos\theta$ | Pitch-angle cosine |
| $s$ | Distance along the magnetic loop (cm) |
| $B(s)$ | Magnetic field strength along the loop |
| $v$ | Particle velocity ($v = \beta c$) |

The collision term on the right-hand side includes **energy loss** and **pitch-angle diffusion** due to Coulomb interactions, following the formalism of Rosenbluth, MacDonald & Judd (1957). Energy diffusion is smaller than pitch-angle diffusion by a factor of order $\ln\Lambda$ and is neglected, as in HLP90.

---

## Numerical Methods

The code employs **operator splitting** to decompose the full Fokker-Planck equation into four independent sub-operators, each solved sequentially per time step:

| Sub-operator | Physical Process | Numerical Scheme | Source File |
|---|---|---|---|
| **$\tau$-update** | Spatial advection along $B$ | Barton's Monotonic Transport (Upwind) | `tauup.f` |
| **$E$-update** | Coulomb energy losses | Barton's Monotonic Transport (donor-cell flux at $E_{\max}$) | `eup.f` |
| **$B$-update** | Magnetic mirroring ($\nabla B$ drift) | Barton's Monotonic Transport | `bcup.f` |
| **$\mu$-update** | Pitch-angle diffusion | Implicit Crank-Nicolson + Thomas Algorithm (TDMA) | `muup.f` + `cntridag.f` |

### Key Algorithmic Details

- **Barton's Monotonic Transport**: A flux-corrected scheme that prevents numerical oscillations near steep gradients while maintaining conservation. Applied to the advective terms in $\tau$, $E$, and $\mu$ (mirroring).
- **Crank-Nicolson**: A second-order implicit scheme for the diffusive pitch-angle term, unconditionally stable and solved via a tridiagonal matrix (Thomas algorithm / TDMA) implemented in `cntridag.f`.
- **Adaptive Time Stepping**: The time step `dy` is set to satisfy the CFL condition for all sub-operators (Courant, collisional, and mirroring stability limits). Near reporting times, the step is temporarily adjusted for exact output.
- **Symmetric loop top**: `tauup.f` uses a ghost cell at $\tau < 0$ filled with the mirror image $\phi(-\mu)$, so electrons crossing the apex enter the other half of the loop.
- **Particle ledger**: `budget.f` writes, every `nbud` steps, the number of electrons in the half loop, the cumulative injected number, the losses through the footpoint and through $E_{\min}$, the change produced by the mirror and pitch-angle operators (which conserve number), and the count of negative $\phi$ values.

### Verification

`tests/fortran/test_hlp90.f` checks each operator against an analytic solution (`make -C src/fortran test`):

| Operator | Analytic solution | Max. relative error | Tolerance |
|---|---|---|---|
| `muup.f`, pitch-angle diffusion | HLP90 Eq. 16 | 0.34 % | 2 % |
| `bcup.f`, mirror force | HLP90 Eq. 13 | 0.11 % | 2 % |
| `eup.f`, energy loss, $E \ge 3E_{\min}$ | HLP90 Eq. 12 | 1.9 % | 2 % |
| `eup.f`, energy loss, all $E$ | HLP90 Eq. 12 | 3.6 % | 4 % |

---

## 🏗 Project Architecture

The project follows a **dual-language architecture**:

```
┌─────────────────────────────────────────────┐
│              Fortran 77 Core Engine         │
│  (Heavy numerical computation, ~1000 LOC)   │
│                                             │
│  ┌─────────┐   ┌──────┐   ┌──────┐         │
│  │ init.f  │──>│main.f│──>│output│──> .out  │
│  └─────────┘   └──┬───┘   └──────┘  .budget │
│                   │                          │
│    ┌──────────┬───┴───┬──────────┐          │
│    ▼          ▼       ▼          ▼          │
│  tauup.f   eup.f   bcup.f    muup.f        │
│  (space)   (energy) (mirror) (pitch-angle)  │
│                                             │
│  Support: inject.f, bfield.f, dands.f,      │
│           cntridag.f, budget.f, fkrplk.h    │
│  Input:   fkrplk.nml (namelist /run/)       │
└─────────────┬───────────────────────────────┘
              │  writes ASCII output
              ▼
┌─────────────────────────────────────────────┐
│         Python Post-Processing              │
│  (Reads output, integrates, generates plots)│
│                                             │
│  tdfp_reader.py → plot_*.py → figures       │
│  Publication-quality astrophysical plots    │
└─────────────────────────────────────────────┘
```

### Fortran Source Files

| File | Purpose |
|------|---------|
| `main.f` | Program entry point. Reads the namelist `fkrplk.nml`, validates the reporting schedule, controls the time-stepping loop, output and the particle ledger. |
| `fkrplk.h` | Header with `PARAMETER` declarations for grid dimensions (`nemax`, `nmumax`, `ntaumax`), `COMMON` blocks for shared arrays, the `legacy` flag and the ledger accumulators. |
| `init.f` | Initializes all grids ($E$, $\mu$, $\tau$), computes plasma parameters, density profiles, magnetic field, and sets the stable time step. |
| `inject.f` | Loop-top source: power law $(E_0/E)^5$ with $E_0 = 10$ keV, isotropic in $\mu$, triangular pulse ending at 2.11 s. Added as a rate (`legacy = .false.`) or overwriting $\phi(\tau=0)$ (`legacy = .true.`). |
| `tauup.f` | Spatial advection operator ($\partial/\partial\tau$) using monotonic upwind transport with symmetric/asymmetric loop boundary conditions. |
| `eup.f` | Energy update operator ($\partial/\partial E$) for Coulomb losses using Barton's monotonic transport; donor-cell flux at $E_{\max}$ unless `legacy`. |
| `bcup.f` | Magnetic mirroring operator ($\nabla B$ force in $\mu$) using monotonic transport. |
| `muup.f` | Pitch-angle diffusion operator using Crank-Nicolson implicit scheme. |
| `cntridag.f` | Thomas Algorithm (TDMA) solver for the tridiagonal system from the Crank-Nicolson discretization. Adapted from *Numerical Recipes* (Press et al. 1986). |
| `bfield.f` | Returns $B(s)$ and $d\ln B/ds$ for a parabolic magnetic field: $B = B_0[1 + (r_m-1)s^2/L^2]$, $B_0 = 100$ G, $r_m = 2$, $L = 10^9$ cm. |
| `dands.f` | Returns electron number density $\rho(s)$ and spatial coordinate $s$ from column depth $\tau$. Currently assumes constant density $\rho_0 = 10^{11}$ cm$^{-3}$. |
| `budget.f` | Particle ledger: number of electrons in the half loop and the change produced by each operator, written to `fkrplk.budget`. |
| `main.f90` | Modern Fortran 2008 skeleton with modules (`fp_parameters`, `fp_grids`, `fp_physics`, `fp_solver`). Not built by the Makefile and not used for any result. |

### Current Simulation Configuration (Configuration 2)

- **Energy range**: 10 keV – 10 MeV (120 grid points, non-uniform spacing)
- **Pitch-angle range**: $\mu \in [-1, 1]$ (60 points per hemisphere, uniform)
- **Spatial range**: Column depth $\tau \in [0, 2 \times 10^{-3}]$ (120 points)
- **Background**: Fully ionized hydrogen, $n_e = 10^{11}$ cm$^{-3}$, $\ln\Lambda = 20$
- **Magnetic field**: $B_0 = 100$ G, mirror ratio $r_m = 2$, coronal length $L_C = 10^9$ cm
- **Injection**: Power-law index $\delta = 5$ above $E_0 = 10$ keV, isotropic, triangular pulse ending at 2.11 s, loop-top injection

---

## 📁 Repository Structure

```text
TimeDependentFokkerPlanck-Electrons-MagnetizedPlasma/
│
├── README.md                       # This file
├── CHANGELOG.md                    # Project changelog
├── LICENSE                         # Dual license (Academic Free / Commercial)
├── pyproject.toml                  # Python project config (uv, ruff, mypy)
├── Makefile                        # Build & development workflow commands
├── requirements.txt                # Python dependencies (pip-compatible)
│
├── src/fortran/                    # Fortran 77 solver source code
│   ├── fkrplk.h                    #   Grid dimensions, COMMON blocks, legacy flag
│   ├── main.f                      #   Entry point, namelist, time-stepping loop
│   ├── init.f                      #   Grid initialization & CFL time step
│   ├── inject.f                    #   Loop-top source (corrected / legacy)
│   ├── tauup.f                     #   Spatial advection, symmetric loop top
│   ├── eup.f                       #   Energy loss operator
│   ├── bcup.f                      #   Magnetic mirroring operator
│   ├── muup.f                      #   Pitch-angle diffusion (Crank-Nicolson)
│   ├── cntridag.f                  #   Thomas algorithm (TDMA solver)
│   ├── bfield.f                    #   Magnetic field model B(s)
│   ├── dands.f                     #   Density/distance model ρ(s), s(τ)
│   ├── budget.f                    #   Particle ledger
│   ├── main.f90                    #   Modern F2008 skeleton (not built)
│   └── Makefile                    #   fkrplk.x (double), fkrplk_sp.x (single), test
│
├── tests/
│   ├── fortran/test_hlp90.f        #   Operators vs HLP90 analytic solutions
│   └── python/test_tdfp_reader.py  #   Reader round trip and failure paths
│
├── runs/                           # Namelists and ledgers of the article runs
│   ├── README.md                   #   What each run is and how to regenerate it
│   ├── legacy_conforg/, fixed_conforg/            # 60×30×30, 10 keV–1 MeV
│   ├── legacy_conf2/, fixed_conf2/                # 120×60×120, 10 keV–10 MeV
│   └── legacy_conf2_thesis/, fixed_conf2_thesis/  # same, 100 output times
│
├── scripts/python/                 # Python post-processing & visualization
│   ├── tdfp_reader.py              #   Reader for the Fortran ASCII output
│   ├── paper_figures.py            #   Article Figs. 4–6 and paper/numbers.tex
│   ├── comparison_figures.py       #   Article Figs. 2–3 (mosaic, 3-D loop)
│   ├── thesis_figures.py           #   Thesis figures, regenerated (Fig. 1)
│   ├── tdfp_plots.py               #   Plotting functions + CLI
│   └── plot_*.py                   #   Exploratory figures 01–10
│
├── experiments/                    # 2021 thesis runs (data + notebooks)
│   ├── conf2_E10keV_10MeV/         #   Configuration 2: 120×60×120, 10 keV–10 MeV
│   ├── conf_original/              #   Original grid: 60×30×30, 9 snapshots
│   └── conf4/                      #   High-res: 100×100×120
│
├── output/figures/                 # Generated figures (tracked in git)
│   ├── README.md                   #   All figures, in order, with captions
│   ├── paper/                      #   Article figures
│   ├── thesis_2021/                #   Thesis figures, original injection
│   ├── corrected/                  #   Same views, corrected boundary
│   └── 01_*.png … 10_*.png         #   Exploratory figures
│
├── docs/                           # Code documentation (fkrplkdoc.pdf) & references
└── archive/                        # Legacy IDL scripts & historical files
    ├── legacy_idl/                 #   Original IDL plotting scripts
    ├── scratch/                    #   WIP / scratch notebooks
    └── old_structure/              #   Pre-reorganization directories
```

---

## 🚀 Getting Started

### Prerequisites

- **Fortran compiler**: `gfortran` (GCC Fortran) or any F77/F90 compatible compiler
- **Python >= 3.10**
- **[uv](https://docs.astral.sh/uv/)** (modern Python package manager)
- **Git**
- **make** (build tool)

### Install uv

```bash
# macOS / Linux
curl -LsSf https://astral.sh/uv/install.sh | sh

# Or with Homebrew
brew install uv
```

### Installation

1. **Clone the repository:**

   ```bash
   git clone https://github.com/AlyonaCIA/TimeDependentFokkerPlanck-Electrons-MagnetizedPlasma.git
   cd TimeDependentFokkerPlanck-Electrons-MagnetizedPlasma
   ```

2. **Install Fortran compiler** (if not already available):

   ```bash
   # macOS
   brew install gcc

   # Ubuntu/Debian
   # sudo apt-get install -y gfortran
   ```

3. **Install Python dependencies** (uv creates the virtualenv automatically):

   ```bash
   uv sync
   ```

4. **Install with development tools** (Ruff, mypy):

   ```bash
   make install-dev
   # or: uv sync --extra dev
   ```

5. **Compile the Fortran solver:**

   ```bash
   make build
   # or: make -C src/fortran all
   make -C src/fortran test   # HLP90 operator tests
   ```

---

## Running the Simulation

The solver reads its run parameters from `fkrplk.nml` in the working
directory; without that file it uses the built-in defaults (Configuration 2,
corrected boundary, the 100 output times of the thesis). Each directory in
`runs/` holds one namelist:

```bash
make -C src/fortran all test               # build fkrplk.x and fkrplk_sp.x, run the HLP90 tests
cd runs/fixed_conf2  && ../../src/fortran/fkrplk.x      # corrected boundary, double precision
cd runs/legacy_conf2 && ../../src/fortran/fkrplk_sp.x   # original injection, single precision
```

`runs/legacy_conforg` reproduces `experiments/conf_original/fkrplk.test`.
On one Apple-silicon core the original grid takes about 25 s and
Configuration 2 about 16-19 min. The field output `fkrplk.out` is not
tracked (the six runs total about 6 GB); the namelists and ledgers are.

Each run writes two files:

- **`fkrplk.out`** (ASCII): header (`dt`, `tmax`, grid dimensions), the grids
  (energy in keV, $\mu$, $\tau$, $s$, $B$) and the full distribution
  $\phi(E, \mu, \tau)$ at each reporting time $t_r$.
- **`fkrplk.budget`**: the particle ledger (columns described in
  [`runs/README.md`](runs/README.md)). In the corrected run the electrons
  injected equal those in the loop plus those lost, and the mirror and
  pitch-angle operators change the total by less than 2e-6 of it.

---

## 📊 Post-Processing & Visualization

### Python Modules

Reusable Python post-processing tools are in `scripts/python/`:

| Script | Purpose |
|--------|---------|
| `tdfp_reader.py` | Reads Fortran ASCII output into structured `FPOutput` dataclass |
| `paper_figures.py` | Article Figs. 4–6 (population, contours, spectra) and the numbers quoted in the text (`paper/numbers.tex`) |
| `comparison_figures.py` | Article Figs. 2–3: energy–time mosaic original vs corrected, 3-D loop |
| `thesis_figures.py` | Thesis figures regenerated with corrected labels, legends and colour bar (article Fig. 1) |
| `tdfp_plots.py` | Plotting functions + CLI |
| `plot_2d_contours.py` | LP88-style $\log_{10}f(E,\mu)$ contour panels |
| `plot_3d_coronal_loop.py` | 3D volumetric coronal loop (PyVista + VTK) |
| `plot_3d_xray_loop.py` | 3D loop coloured by thin-target emissivity |
| `plot_density_evolution.py` | Electrons per unit length, $\int f\,d\mu\,dE$ |
| `plot_energy_spectrum.py` | Energy spectrum $F(E,t) = \int f\,d\mu\,ds$ |
| `plot_dynamic_spectrogram.py` | Photon spectrogram and spectral index |
| `plot_loss_cone.py` | $f(E,\mu)$ with the loss-cone boundary |

Tests: `uv run pytest tests/python`.

### Quick Start

```python
import sys
sys.path.insert(0, "scripts/python")
from tdfp_reader import read_fkrplk_output

data = read_fkrplk_output("experiments/conf_original/fkrplk.test")
# data.phi.shape → (n_time, n_space, n_pitch, n_energy)
```

### Article figures

```bash
uv run python scripts/python/thesis_figures.py --cuts runs/legacy_conforg \
    --out output/figures/thesis_2021                                   # Fig. 1
uv run python scripts/python/comparison_figures.py \
    --legacy runs/legacy_conf2_thesis --fixed runs/fixed_conf2_thesis --out paper   # Figs. 2-3
uv run python scripts/python/paper_figures.py \
    --fixed runs/fixed_conf2 --legacy runs/legacy_conf2 --out paper    # Figs. 4-6
```

The commands for every other figure are in
[`output/figures/README.md`](output/figures/README.md).

### Jupyter Notebooks

Analysis notebooks from the 2021 thesis are located within each experiment directory:

| Notebook | Experiment | Description |
|----------|------------|-------------|
| `experiments/conf2_E10keV_10MeV/plots_final_conf2_v0.ipynb` | Config 2 | Full analysis: energy, pitch-angle, spatial, and time plots |
| `experiments/conf_original/test_plot.ipynb` | Original | Basic test plotting |
| `experiments/conf_original/pruebaa1confiorg.ipynb` | Original | Comprehensive analysis |
| `experiments/conf4/test_plot_conf4.ipynb` | Config 4 | High-resolution run analysis |

---

## 🖼 Output Figures

All figures are in `output/figures/`, shown in order with captions in
[`output/figures/README.md`](output/figures/README.md).

| Folder | Figures | Run |
|---|---|---|
| `paper/` | Article Figs. 2–6: mosaic original vs corrected, 3-D loop, population and trapped fraction, $f(E,\alpha)$ contours, electron and photon spectra | `runs/*_conf2*` |
| `thesis_2021/` | Thesis figures (four cuts, energy–time mosaic) from the original injection; `cuts.png` is article Fig. 1 | `runs/legacy_*` |
| `corrected/` | The same views with the corrected boundary | `runs/fixed_*` |
| `01_*.png` … `10_*.png` | Exploratory figures from `experiments/conf_original/fkrplk.test` (01–02 use synthetic data) | original injection |

| Article Fig. 2 | Article Fig. 3 |
|---|---|
| ![Mosaic](output/figures/paper/fig_mosaic_compare.png) | ![3-D loop](output/figures/paper/fig_loop3d.png) |

---

## Configuration

Run parameters are read from the namelist group `/run/` in `fkrplk.nml`
(`src/fortran/main.f`); see `runs/*/fkrplk.nml` for examples:

| Variable | Meaning | Default |
|---|---|---|
| `emin`, `emax` | Energy range (keV) | 10, 10000 |
| `taumax` | Half-loop column depth (units of $\lambda_0$) | 2e-3 |
| `ned`, `nmud`, `ntaud` | Grid points in $E$, $\mu$ per hemisphere, $\tau$ | 120, 60, 120 |
| `ntr`, `tr` | Number and list of output times (s) | 99, thesis schedule |
| `newr` | Energy points written to the output | 120 |
| `legacy` | Original injection (`.true.`) or corrected boundary (`.false.`) | `.false.` |
| `symloop` | Symmetric (mirror) condition at the loop top in `tauup.f` | `.true.` |
| `impulsive` | Call the source only at the first step instead of every step | `.false.` |
| `outfile`, `budfile`, `nbud` | Output files and ledger interval (steps) | `fkrplk.out`, `fkrplk.budget`, 100 |

Physical constants remain in the source:

| Parameter | File | Variable | Value |
|-----------|------|----------|---------|
| Maximum grid sizes | `fkrplk.h` | `nemax`, `nmumax`, `ntaumax` | 120, 100, 120 |
| Background density | `dands.f` | `rho0` | $10^{11}$ cm$^{-3}$ |
| Coulomb logarithm | `init.f`, `dands.f` | `aloglmda`, `xlmbda` | 20 |
| Magnetic field at loop top | `bfield.f` | `b0` | 100 G |
| Mirror ratio | `bfield.f` | `rm` | 2.0 |
| Coronal loop length | `bfield.f` | `xc` | $10^9$ cm |
| Injection spectral index, $E_0$ | `inject.f` | `delta`, `e0` | 5.0, 10 keV |
| Injection profile | `inject.f` | `ft0` | triangular, 0 at 2.11 s |

### Available Make Commands

```bash
make help                  # Show all available commands
make build                 # Compile fkrplk.x and fkrplk_sp.x
make run                   # Build and run with the defaults in src/fortran
make clean                 # Remove build artifacts
make install               # Install Python dependencies (uv sync)
make install-dev           # Install with dev tools (ruff, mypy)
make lint                  # Run Ruff linter
make format                # Auto-fix formatting
make check                 # lint + type-check
make plot                  # Generate standard plots
make -C src/fortran test   # Operator tests against HLP90 analytic solutions
```

---

## 🛠 Technology Stack

| Category | Technologies |
|---|---|
| **Numerical Core** | Fortran 77 (original solver), Fortran 2008 (modern skeleton) |
| **Compiler** | gfortran (GCC 15.2+) |
| **Python** | Python 3.10+ |
| **Package Manager** | [uv](https://docs.astral.sh/uv/) |
| **Numerical Computing** | NumPy ≥ 1.24 |
| **Visualization** | Matplotlib ≥ 3.7, Seaborn ≥ 0.13 |
| **3D Visualization** | PyVista ≥ 0.43, VTK |
| **Linting & Formatting** | [Ruff](https://docs.astral.sh/ruff/) |
| **Type Checking** | mypy |
| **Build System** | GNU Make |

---

## 📚 References & Credits

### Original Code Authors

The Fortran numerical solver was **originally developed** by the following researchers. This thesis builds upon their work, and all credit for the core algorithm is due to them:

1. **Hamilton, R. J., Lu, E. T. & Petrosian, V.** (1990). *"Numerical Solution of the Time-Dependent Kinetic Equation for Electrons in Magnetized Plasma."* The Astrophysical Journal, 354, 726. [ADS](https://ui.adsabs.harvard.edu/abs/1990ApJ...354..726H)

2. **McTiernan, J. M. & Petrosian, V.** (1990). *"The Behavior of Beams of Relativistic Nonthermal Electrons Under the Influence of Collisions and Synchrotron Losses."* The Astrophysical Journal, 359, 524. [ADS](https://ui.adsabs.harvard.edu/abs/1990ApJ...359..524M)

### Key Physics References

3. **Leach, J. & Petrosian, V.** (1981). *"Impulsive Phase of Solar Flares. I. Characteristics of High Energy Electrons."* The Astrophysical Journal, 251, 781. [ADS](https://ui.adsabs.harvard.edu/abs/1981ApJ...251..781L)

4. **Leach, J. & Petrosian, V.** (1983). *"Impulsive Phase of Solar Flares. II. Characteristics of the Hard X-Rays."* The Astrophysical Journal, 269, 715. [ADS](https://ui.adsabs.harvard.edu/abs/1983ApJ...269..715L)

5. **Petrosian, V.** (1985). *"Directivity of Bremsstrahlung Radiation from Relativistic Beams and the Gamma Rays from Solar Flares."* The Astrophysical Journal, 299, 987.

6. **Rosenbluth, M. N., MacDonald, W. M. & Judd, D. L.** (1957). *"Fokker-Planck Equation for an Inverse-Square Force."* Physical Review, 107, 1.

7. **Press, W. H., Flannery, B. P., Teukolsky, S. A. & Vetterling, W. T.** (1986). *Numerical Recipes.* Cambridge University Press. (Thomas Algorithm implementation)

### IDL Visualization

8. **Holman, G.** (2001). Original IDL visualization script `tdfp_plot.pro` (archived in `archive/legacy_idl/`).

---

## 📄 License

This project is distributed under a **dual license** model:

| Use Case | License | Cost |
|---|---|---|
| Academic, research, educational, non-profit | **Academic & Non-Commercial License** | Free |
| Commercial, enterprise, revenue-generating | **Commercial License** | Paid (contact author) |

See [LICENSE](LICENSE) for full terms.

**Questions?** Contact: alenacivanovaa@gmail.com

---

## Authors & Contributors

<div align="center">

### Principal Investigator

**Alyona Carolina Ivanova Araujo**

Bachelor's Thesis in Mathematics — Pontificia Universidad Javeriana, 2021

**Email:** alenacivanovaa@gmail.com
**GitHub:** [@AlyonaCIA](https://github.com/AlyonaCIA)

---

### Thesis Director

**Jorge Andrés Plazas Vargas**
Profesor Asistente — Departamento de Matemáticas, Pontificia Universidad Javeriana

### Thesis Co-Director

**Juan Carlos Martínez Oliveros**
Assistant Research Physicist — Space Sciences Laboratory, University of California, Berkeley

### Collaborator

**Juan Camilo Guevara Gómez**
PhD — University of Oslo

</div>

---

## Acknowledgments

This thesis would not have been possible without the foundational work of the original code authors — R. Hamilton, E. Lu, V. Petrosian, J. McTiernan, and L. Ofman — whose Fortran solver forms the numerical core of this project.

Special thanks to:
- **V. Petrosian** and collaborators for the Fokker-Planck formalism and original codebase
- **G. Holman** for the IDL visualization tools
- **Pontificia Universidad Javeriana**, Departamento de Matemáticas
- **Space Sciences Laboratory**, UC Berkeley
- The open-source scientific Python community (NumPy, Matplotlib, PyVista)

---

<div align="center">

**If you use this code in your research, please cite the references listed above.**

Thesis completed in 2021 — uploaded to GitHub in 2025 for archival and maintenance.

</div>

---

## Changelog

See [CHANGELOG.md](CHANGELOG.md) for the full release history.
