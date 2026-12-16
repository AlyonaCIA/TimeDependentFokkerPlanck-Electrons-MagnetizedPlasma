# Solver reference

The Fortran solver `src/fortran/` integrates the kinetic equation of
Hamilton, Lu & Petrosian (1990, ApJ 354, 726; HLP90, Eq. 2) for electrons in
a magnetic loop. The original program documentation is
[`fkrplkdoc.pdf`](fkrplkdoc.pdf).

## Equation and units

With $y = ct/\lambda_0$, $\tau = s/\lambda_0$, $\lambda_0 = 10^{24}\,\mathrm{cm}/(n\ln\Lambda)$
and kinetic energy $E$ in units of $m_ec^2$:

$$
\frac{\partial\phi}{\partial y} = -\beta\mu\frac{\partial\phi}{\partial\tau}
+ \beta\frac{d\ln B}{d\tau}\frac{\partial}{\partial\mu}\left[\frac{1-\mu^2}{2}\phi\right]
+ \frac{\partial}{\partial E}\left(\frac{\phi}{\beta}\right)
+ \frac{1}{\beta^3\gamma^2}\frac{\partial}{\partial\mu}\left[(1-\mu^2)\frac{\partial\phi}{\partial\mu}\right]
+ S
$$

The terms are transport along the field, mirror force, Coulomb energy loss,
pitch-angle scattering and the source. $\phi$ is the number of electrons per
unit length of flux tube, energy and pitch cosine, proportional to $f/B$.
Energy diffusion is smaller than pitch-angle diffusion by a factor of order
$\ln\Lambda$ and is neglected. For $n = 10^{11}\,\mathrm{cm^{-3}}$ and
$\ln\Lambda = 20$ the time unit $\lambda_0/c$ is 16.7 s.

## Numerical method

Operator splitting, one sub-step per term:

| Operator | Term | Scheme | File |
|---|---|---|---|
| $\tau$ | transport along $B$ | monotonic upwind transport | `tauup.f` |
| $E$ | Coulomb energy loss | Barton's monotonic transport, donor-cell flux at $E_{\max}$ | `eup.f` |
| $\mu$ (drift) | mirror force | Barton's monotonic transport | `bcup.f` |
| $\mu$ (diffusion) | pitch-angle scattering | Crank-Nicolson, tridiagonal solve | `muup.f`, `cntridag.f` |

- The time step is the smallest of the transport, mirror and collisional
  stability limits, adjusted to land on each output time.
- The $\mu$ and $\tau$ grids are uniform; the energy grid starts with a step
  $E_{\min}/4$ and grows geometrically to $E_{\max}$.
- Symmetric loop top: `tauup.f` fills a ghost cell at $\tau < 0$ with the
  mirror image $\phi(-\mu)$, so electrons crossing the apex enter the other
  half of the loop.
- Electrons leaving through the footpoint ($\tau = \tau_{\max}$) or through
  $E_{\min}$ are removed.

## Loop-top source: `legacy`

| `legacy` | Source at $\tau = 0$ | Flux at $E_{\max}$ | Executable used in `runs/` |
|---|---|---|---|
| `.true.` | overwrites $\phi$ for every $\mu$ (routine distributed with the code) | centred | `fkrplk_sp.x` (single precision) |
| `.false.` (default) | added as a rate in the apex cell | donor cell | `fkrplk.x` (double precision) |

With `legacy = .true.` the apex is pinned to the source value, so once the
source ends ($t > 2.11$ s) it absorbs every electron that returns to it,
trapped ones included.

## Verification

`make -C src/fortran test` compares each operator with an analytic solution
of HLP90:

| Operator | HLP90 solution | Max. relative error | Tolerance |
|---|---|---|---|
| `muup.f`, pitch-angle diffusion | Eq. 16 | 0.34 % | 2 % |
| `bcup.f`, mirror force | Eq. 13 | 0.11 % | 2 % |
| `eup.f`, energy loss, $E \ge 3E_{\min}$ | Eq. 12 | 1.9 % | 2 % |
| `eup.f`, energy loss, all $E$ | Eq. 12 | 3.6 % | 4 % |

Every run also writes a particle ledger (`budget.f`, file `fkrplk.budget`):
electrons in the half loop, cumulative injected, lost through the footpoint
and through $E_{\min}$, the change produced by the mirror and pitch-angle
operators (which conserve number), and the number of negative $\phi$ values.
Columns are listed in [`runs/README.md`](../runs/README.md).

## Run parameters

The solver reads the namelist group `/run/` from `fkrplk.nml` in the working
directory; without that file it uses the defaults below. Examples are in
`runs/*/fkrplk.nml`.

| Variable | Meaning | Default |
|---|---|---|
| `emin`, `emax` | energy range (keV) | 10, 10000 |
| `taumax` | half-loop column depth, must equal $20\,n L/10^{24}$ | 2e-3 |
| `ned`, `nmud`, `ntaud` | grid points in $E$, $\mu$ per hemisphere, $\tau$ | 120, 60, 120 |
| `ntr`, `tr` | number and list of output times (s) | 99, the thesis schedule |
| `newr` | energy points written to the output | 120 |
| `legacy` | original (`.true.`) or corrected (`.false.`) loop-top source | `.false.` |
| `symloop` | mirror condition at the loop top | `.true.` |
| `impulsive` | call the source only at the first step | `.false.` |
| `rho0` | density $n$ (cm$^{-3}$) | 1e11 |
| `xc` | half-loop length $L$ (cm) | 1e9 |
| `b0` | loop-top field $B_0$ (G) | 100 |
| `rm` | mirror ratio $B(L)/B_0$ | 2 |
| `delta` | source power-law index | 5 |
| `outfile`, `budfile`, `nbud` | output files and ledger interval (steps) | `fkrplk.out`, `fkrplk.budget`, 100 |

The run stops with an error if `taumax` and `rho0`, `xc` disagree by more
than 0.1 %. The field is $B(s) = B_0[1 + (r_m-1)s^2/L^2]$ (`bfield.f`), the
density is uniform (`dands.f`), $\ln\Lambda = 20$, and the source is
$(E_0/E)^\delta$ with $E_0 = 10$ keV, isotropic, with a triangular profile
rising from 0.1 at $t = 0$ to 1 at 1 s and ending at 2.11 s (`inject.f`).
Grid maxima are set in `fkrplk.h` (`nemax`, `nmumax`, `ntaumax` = 120, 100, 120).

## Source files

| File | Purpose |
|---|---|
| `main.f` | namelist, output schedule, time loop, output and ledger |
| `fkrplk.h` | grid maxima and COMMON blocks, including `/ctl/` (grid, `legacy`) and `/phys/` (plasma, field, source) |
| `init.f` | grids, plasma arrays and stable time step |
| `inject.f` | loop-top source |
| `tauup.f`, `eup.f`, `bcup.f`, `muup.f` | the four operators |
| `cntridag.f` | tridiagonal solver (after Numerical Recipes) |
| `bfield.f` | $B(s)$ and $d\ln B/ds$; block data with the physical defaults |
| `dands.f` | density and $s(\tau)$ |
| `budget.f` | particle ledger and the split step `fpstep` |
| `main.f90` | Fortran 2008 skeleton; not built and not used for any result |

## Output format

`fkrplk.out` is ASCII: a header (`dt`, `tmax`, `dy`, density, grid sizes),
the grids (energy in keV, $\mu$, $\tau$, $s$, $B$), then the full
$\phi(E,\mu,\tau)$ at each output time. Read it with
`scripts/python/tdfp_reader.py`:

```python
import sys
sys.path.insert(0, "scripts/python")
from tdfp_reader import read_fkrplk_output

d = read_fkrplk_output("runs/fixed_conf2/fkrplk.out")
d.phi.shape  # (n_time, n_tau, n_mu, n_energy)
```
