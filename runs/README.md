# Solver runs

Each directory holds the namelist (`fkrplk.nml`) and particle ledger
(`fkrplk.budget`) of one run. The field output `fkrplk.out` is not tracked;
regenerate it with the commands below.

| Run | Executable | What it is |
|---|---|---|
| `legacy_conforg` | `fkrplk_sp.x` | 2021 code path, original grid; reproduces `experiments/conf_original/fkrplk.test` |
| `fixed_conforg` | `fkrplk.x` | corrected solver, original grid (60 x 30 x 30, 10 keV - 1 MeV) |
| `legacy_conf2` | `fkrplk_sp.x` | 2021 code path, Configuration 2 (120 x 60 x 120, 10 keV - 10 MeV) |
| `fixed_conf2` | `fkrplk.x` | corrected solver, Configuration 2; used in the article |
| `legacy_conf2_thesis` | `fkrplk_sp.x` | 2021 code path, Configuration 2 with the 100 output times of the thesis; thesis mosaic |
| `fixed_conf2_thesis` | `fkrplk.x` | corrected solver, same grid and times; corrected mosaic |
| `conv_half` | `fkrplk.x` | convergence: `fixed_conf2` with every grid halved (60 x 30 x 60) |
| `conv_quarter` | `fkrplk.x` | convergence: `fixed_conf2` with every grid quartered (30 x 15 x 30) |

```bash
make -C src/fortran all test          # build both executables, run HLP90 tests
cd runs/fixed_conf2 && ../../src/fortran/fkrplk.x
cd runs/legacy_conf2 && ../../src/fortran/fkrplk_sp.x
uv run python scripts/python/paper_figures.py \
    --fixed runs/fixed_conf2 --legacy runs/legacy_conf2 --out paper
```

Ledger columns: time, electrons in the half loop, cumulative injected,
lost through the footpoint, lost through `emin`, cumulative change produced
by the mirror and pitch-angle operators (both should be ~0), most negative
value of phi, number of negative entries, legacy flag.

Measured cost on one Apple-silicon core: about 25 s for the original grid,
19 min for Configuration 2 corrected and 16 min legacy (run in parallel),
71 s for `conv_half` and 4 s for `conv_quarter`.

Plasma, field and source parameters (`rho0`, `xc`, `b0`, `rm`, `delta`) can
be set in the namelist; see [`docs/solver.md`](../docs/solver.md). The run
stops if `taumax` is not `20*rho0*xc/1e24`.
