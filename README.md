# TDFP: time-dependent Fokker-Planck solver for flare electrons

Relativistic, time-dependent kinetic equation for energetic electrons in a
solar-flare magnetic loop: transport along the field, Coulomb energy loss,
pitch-angle scattering and magnetic mirroring.

[![License: Academic / Commercial](https://img.shields.io/badge/license-academic%20%7C%20commercial-orange)](LICENSE)
[![Fortran 77](https://img.shields.io/badge/solver-Fortran%2077-734F96?logo=fortran&logoColor=white)](src/fortran)
[![Python 3.10+](https://img.shields.io/badge/analysis-Python%203.10%2B-3776AB?logo=python&logoColor=white)](scripts/python)

![Electrons above 100 keV along the loop with the original and the corrected loop-top boundary](output/figures/paper/fig_loop3d.png)

*Electrons above 100 keV per unit length at 1, 3 and 6 s, with the injection
routine distributed with the code (top) and with the corrected loop-top
boundary (bottom). The source stops at 2.11 s.*

The numerical core is the solver of Hamilton, Lu & Petrosian (1990), later
modified by J. M. McTiernan and L. Ofman. This repository is the code of the
undergraduate thesis of A. C. Ivanova Araujo (Pontificia Universidad
Javeriana, 2021) and of the article built on it.

## What it computes

The solver evolves $\phi(E, \mu, s, t)$, the number of electrons per unit
length of flux tube, energy and pitch-angle cosine, in a half loop with
$B(s) = B_0[1 + (r_m - 1)s^2/L^2]$ and uniform density, for a power-law
source at the apex. Everything outside the loss cone is trapped by the
converging field until collisions scatter it in or stop it.

**Loop-top boundary.** The injection routine distributed with the code
overwrites $\phi$ at the apex for every pitch angle. Once the source stops,
the apex becomes an absorber, and the population above 100 keV falls by
8 orders of magnitude between 1.5 and 3 s. The corrected routine adds the
source as a rate, so the trapped electrons survive for seconds and harden
the spectrum. Both are kept behind the namelist flag `legacy`; the HLP90
operators are unchanged. Details: [`docs/solver.md`](docs/solver.md).

## Quick start

Requirements: `gfortran`, [uv](https://docs.astral.sh/uv/), `make`.

```bash
git clone https://github.com/AlyonaCIA/TimeDependentFokkerPlanck-Electrons-MagnetizedPlasma.git
cd TimeDependentFokkerPlanck-Electrons-MagnetizedPlasma
uv sync

make -C src/fortran all test      # build fkrplk.x and fkrplk_sp.x, check the operators against HLP90
cd runs/fixed_conforg && ../../src/fortran/fkrplk.x && cd ../..   # about 25 s
uv run python scripts/python/thesis_figures.py --cuts runs/fixed_conforg --out /tmp/tdfp
```

`make -C src/fortran test` prints the error of each operator against its
analytic solution and ends with `PASS`. The run writes `fkrplk.out` (the
distribution at each output time) and `fkrplk.budget` (the particle ledger).
The article runs take 16-19 min each on one core; see
[`runs/README.md`](runs/README.md).

## Results

| Original vs corrected boundary in energy and time | Trapped electrons and thin-target spectra |
|---|---|
| [![Mosaic](output/figures/paper/fig_mosaic_compare.png)](output/figures/README.md#figure-2-phase-space-in-energy-and-time-original-versus-corrected) | [![Spectra](output/figures/paper/fig_spectra.png)](output/figures/README.md#figure-6-electron-and-thin-target-photon-spectra-corrected-boundary) |

Every figure, with captions and the command that makes it:
[`output/figures/README.md`](output/figures/README.md).

## Repository layout

| Path | Contents |
|---|---|
| [`src/fortran/`](src/fortran) | the solver, `Makefile` (double- and single-precision builds, `test`) |
| [`runs/`](runs) | namelists and particle ledgers of the article runs |
| [`scripts/python/`](scripts/python) | output reader, article and thesis figures |
| [`tests/`](tests) | operator tests against HLP90 (Fortran), reader tests (Python) |
| [`output/figures/`](output/figures) | article, thesis and exploratory figures |
| [`experiments/`](experiments) | the 2021 thesis runs and notebooks |
| [`docs/`](docs) | solver reference and the original program documentation |
| [`archive/`](archive) | the original IDL plotting scripts and earlier files |

## Documentation

- [`docs/solver.md`](docs/solver.md): equation, numerical method, `legacy` flag, verification, run parameters, source files, output format.
- [`docs/fkrplkdoc.pdf`](docs/fkrplkdoc.pdf): documentation of the original program.
- [`runs/README.md`](runs/README.md): what each run is, how to regenerate it, ledger columns, cost.
- [`output/figures/README.md`](output/figures/README.md): all figures in order.
- [`CHANGELOG.md`](CHANGELOG.md): changes to the solver and the analysis.

Python tests: `uv run --with pytest pytest tests/python`. Lint: `make lint`.

## Citing

If you use this code, please cite the paper that introduced the solver and
the thesis this repository belongs to. GitHub's *Cite this repository*
button gives the citation in [`CITATION.cff`](CITATION.cff).

```bibtex
@article{1990ApJ...354..726H,
  author  = {Hamilton, R. J. and Lu, E. T. and Petrosian, V.},
  title   = {Numerical Solution of the Time-dependent Kinetic Equation for Electrons in Magnetized Plasma},
  journal = {The Astrophysical Journal},
  year    = {1990},
  volume  = {354},
  pages   = {726},
  doi     = {10.1086/168729}
}
```

Related work: McTiernan & Petrosian (1990, ApJ 359, 524) add synchrotron
losses to the same equation; Leach & Petrosian (1981, ApJ 251, 781) solve the
steady-state problem; the Coulomb coefficients follow Rosenbluth, MacDonald
& Judd (1957, Phys. Rev. 107, 1).

## Authors and acknowledgements

- **Alyona Carolina Ivanova Araujo** ([@AlyonaCIA](https://github.com/AlyonaCIA)), Departamento de Matemáticas, Pontificia Universidad Javeriana
- **Juan Carlos Martínez Oliveros**, Space Sciences Laboratory, University of California, Berkeley

The thesis was directed by Jorge Andrés Plazas Vargas (Pontificia
Universidad Javeriana) and co-directed by Juan Carlos Martínez Oliveros, with
the collaboration of Juan Camilo Guevara Gómez (University of Oslo). The
solver was written by R. J. Hamilton, E. T. Lu and V. Petrosian and modified
by J. M. McTiernan and L. Ofman; the original IDL plotting script
`tdfp_plot.pro` (in `archive/legacy_idl/`) was revised by G. Holman in 2001.

## License

Free for academic, research, educational and non-profit use; commercial use
requires a licence. See [`LICENSE`](LICENSE). Contact: alenacivanovaa@gmail.com.
