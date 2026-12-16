# Changelog

## Unreleased

### Fixed

- `inject.f`: the source is added as a rate in the loop-top cell. The
  distributed routine overwrote phi at tau = 0 for every pitch angle, which
  made the loop top an absorber once the injection ended (t > 2.11 s). The
  original behaviour is kept behind `legacy = .true.`.
- `eup.f`: donor-cell flux at `emax`, so the face value never exceeds the cell
  content (positivity). The centred flux is kept under `legacy`.
- `main.f`: the reporting schedule is validated; an `ntr` larger than the
  `tr` list no longer reads undefined output times.
- `tdfp_reader.py`: parses Fortran exponents with three digits and raises
  `FileNotFoundError` / a clear error on missing or truncated files.
- Thesis figures: positions labelled km (were cm), time legends, values below
  1e-20 of the maximum no longer drawn, mosaic with a colour bar.

### Added

- Run parameters read from the namelist `fkrplk.nml` (group `/run/`).
- Density, half-loop length, loop-top field, mirror ratio and source index
  in the namelist (`rho0`, `xc`, `b0`, `rm`, `delta`, common `/phys/`), with a
  check that `taumax` matches the density and length. Defaults reproduce the
  previous runs bit for bit.
- `scripts/python/trap_model.py`: bounce-averaged leaky-trap model for the
  parabolic loop (escape eigenmodes, closed-form collisional survival), with
  `tests/python/test_trap_model.py`.
- `scripts/python/bremsstrahlung.py`: Bethe-Heitler cross-sections,
  non-relativistic and relativistic (Koch & Motz 3BN), with
  `tests/python/test_bremsstrahlung.py` against both limits.
- `runs/conv_half`, `runs/conv_quarter`: grid-convergence runs.
- `budget.f`: particle ledger written to `fkrplk.budget`.
- Double-precision build `fkrplk.x` next to the single-precision
  `fkrplk_sp.x` used for the 2021 runs.
- `tests/fortran/test_hlp90.f` (`make -C src/fortran test`): pitch-angle
  diffusion, mirror force and energy loss against the HLP90 analytic
  solutions.
- `tests/python/test_tdfp_reader.py`.
- `runs/`: namelists and ledgers of the six runs used in the article.
- `scripts/python/paper_figures.py`, `comparison_figures.py`,
  `thesis_figures.py` and the figures in `output/figures/paper/`,
  `thesis_2021/` and `corrected/`.

### Changed

- Fortran sources converted from CRLF to LF line endings.
- `output/figures/README.md` shows every figure, in article order, with
  captions; the exploratory figures 01-10 are marked where they depend on
  synthetic data or on the original injection.
