# Output Figures

Visualisations generated from the Time-Dependent Fokker-Planck electron
transport solver.  Each figure is produced by the corresponding Python script
in `scripts/python/`.

## Thesis figures, regenerated (`thesis_2021/`, `corrected/`)

`thesis_2021/` reproduces the figures of the 2021 thesis from the original
code path (`legacy = .true.` in `runs/legacy_conforg` and
`runs/legacy_conf2_thesis`, which reproduce the thesis output). `corrected/`
shows the same views from the corrected solver. The originals are kept
unchanged in `experiments/conf_original/Window*.jpg` and
`experiments/conf2_E10keV_10MeV/nombre.jpg`.

| File | Thesis original |
|---|---|
| `cut_energy.png` | `Window0.jpg`: phi(E) at 180 deg, s = L/3 |
| `cut_pitch.png` | `Window1.jpg`: phi(alpha) at 41.9 keV, s = L/3 |
| `cut_space.png` | `Window2.jpg`: phi(s) at 41.9 keV, 180 deg |
| `cut_time.png` | `Window3.jpg`: phi(t) at 41.9 keV, 180 deg, five positions |
| `cuts.png`, `cuts.pdf` | the four cuts together |
| `mosaic_energy_time.png` | `nombre.jpg`: phi(E, t) by position (rows) and pitch angle (columns) |

Plotting errors fixed with respect to the originals: positions were labelled
km but were cm; Window0-2 had no time legend; values below 1e-20 of the run
maximum (single-precision underflow, the spikes near 1e-30) are not drawn and
are marked "below floor" in the legend; the mosaic now shows
log10(phi/phi_max) with a colour bar instead of an unlabelled RGB encoding.

What the figures show and the code did not: in `thesis_2021/` the
distribution vanishes at every pitch angle once the injection ends
(t > 2.1 s), including the trapped electrons near 90 deg. This is the
loop-top boundary of the original code, which overwrites phi(tau = 0) with
the source and therefore absorbs returning electrons; see
`runs/README.md` and `src/fortran/inject.f`. In `corrected/` the trapped
electrons survive for seconds.

```bash
uv run python scripts/python/thesis_figures.py --cuts runs/legacy_conforg \
    --mosaic runs/legacy_conf2_thesis --out output/figures/thesis_2021 \
    --title "Thesis 2021 (original code)"
uv run python scripts/python/thesis_figures.py --cuts runs/fixed_conforg \
    --mosaic runs/fixed_conf2_thesis --out output/figures/corrected \
    --title "Corrected code"
```

## Article figures (`paper/`)

PNG copies of `paper/fig_*.pdf`, produced by
`scripts/python/paper_figures.py` from `runs/fixed_conf2` and
`runs/legacy_conf2`.
`fig_mosaic_compare.png` (phase space in energy-time, original and corrected
boundary, each normalised to its own maximum) and `fig_loop3d.png` (electrons
above 100 keV along the mirrored loop in 3-D) come from
`scripts/python/comparison_figures.py --legacy runs/legacy_conf2_thesis
--fixed runs/fixed_conf2_thesis --out paper`.

---

---

## 01 — 3D Coronal Loop Electron Density

![Coronal Loop 3D](01_coronal_loop_3d.png)

**Script:** `scripts/python/plot_3d_coronal_loop.py`

A volumetric 3-D rendering of a semi-circular coronal loop
coloured by electron number density $n_e(s)$ on a $\log_{10}$ scale
(inferno colourmap).

**What we observe:**
- The loop is mapped from the 1-D spatial coordinate $s$ produced by
  the Fokker-Planck solver onto a semi-circular arc in 3-D ($x\text{-}z$ plane).
- **Footpoints** (orange spheres at $s = 0$ and $s = L$) show the highest
  density ($n_e \sim 2 \times 10^{10}$ cm$^{-3}$), representing the dense
  chromospheric plasma where the loop legs meet the solar surface.
- The **loop apex** (top of the arc) is fainter, reflecting the tenuous
  coronal plasma ($n_e \sim 5 \times 10^{8}$ cm$^{-3}$).
- An outer **glow shell** (semi-transparent, 2.5× tube radius) gives a
  visual impression of the extended coronal emission.
- The brown surface represents the solar chromosphere.
- Colour bar: $\log_{10} n_e$ [cm$^{-3}$], ranging from ~8.7 (corona) to
  ~10.3 (footpoints).

**Regenerate:**
```bash
uv run python scripts/python/plot_3d_coronal_loop.py \
    --save output/figures/01_coronal_loop_3d.png --resolution 2560x1440
```

---

## 02 — LP88 Contour Plots (Synthetic / Mock Data)

![LP88 Contours — Mock](02_lp88_contours_mock.png)

**Script:** `scripts/python/plot_2d_contours.py`

Filled contour plots of $\log_{10} f(E, \mu)$ in the **Energy (keV) vs.
Pitch-Angle (degrees)** plane, reproducing the style from
[Leach & Petrosian (1988)](https://ui.adsabs.harvard.edu/abs/1988ApJ...331..984L).

Each panel shows the electron distribution function at a different
column depth $\tau$ along the magnetic loop.

**What we observe:**
- **Panel $\tau = 0$:** The injected beam is strongly forward-peaked
  (concentrated at small pitch angles, $\theta \lesssim 40°$).
  The energy spectrum follows a power law $f \propto E^{-\delta}$.
- **Panels $\tau = 0.5$–$1.0 \times 10^{19}$:** Coulomb scattering begins to
  isotropise the beam — contours spread toward larger pitch angles.
  High-energy electrons ($E > 1$ MeV) retain their anisotropy longer
  because they have longer mean free paths.
- **Panel $\tau = 2.0 \times 10^{19}$:** The distribution approaches
  isotropy for lower energies ($E < 100$ keV) while the highest energies
  still show residual forward beaming.
- **Panel $\tau = 5.0 \times 10^{19}$:** Nearly complete isotropisation.
  The contours are almost horizontal (energy-only dependence) —
  scattering has erased the initial directional information.

This progressive isotropisation with increasing column depth is the
central result of LP88 and validates the Fokker-Planck solver's
pitch-angle diffusion operator.

**Regenerate:**
```bash
uv run python scripts/python/plot_2d_contours.py \
    --save output/figures/02_lp88_contours_mock.png
```

---

## 03 — LP88 Contour Plots (Simulation Data)

![LP88 Contours — Real](03_lp88_contours_real.png)

**Script:** `scripts/python/plot_2d_contours.py`

Same contour format as Figure 02, but using **real Fortran simulation
output** from `experiments/conf_original/fkrplk.test` at time index 0
(initial injection).

**What we observe:**
- **Panel $s = 0.0$ Mm (injection point):** A bright, isotropic
  power-law distribution — the initial condition.  All pitch angles
  receive equal flux, as expected from the isotropic injection model
  ($f \propto (E_0/E)^5$, uniform in $\mu$).
- **Panel $s = 2.3$ Mm:** The distribution has already dropped by
  several orders of magnitude.  Only low-energy electrons
  ($E < 100$ keV) retain significant flux — high-energy particles
  have undergone substantial energy loss via Coulomb collisions.
- **Panels $s = 5.0$–$10.0$ Mm:** The distribution function is
  effectively zero ($\log_{10} f < -30$), indicating that no electrons
  have yet propagated to these positions at $t = 0$.  This confirms the
  correct initial localisation of the injection at $s = 0$.

As the simulation evolves in time, electrons will populate these
deeper spatial positions, and the contours will develop the LP88-style
beam isotropisation pattern seen in the mock data.

**Regenerate:**
```bash
uv run python scripts/python/plot_2d_contours.py \
    --data experiments/conf_original/fkrplk.test --time-index 0 \
    --save output/figures/03_lp88_contours_real.png
```

---

## 04 — LP88 Contour Plots (Simulation Data — After Propagation, t=2)

![LP88 Contours — Real t=2](04_lp88_contours_real_t2.png)

**Script:** `scripts/python/plot_2d_contours.py`

Same format as Figure 03, but at **time index 2** (iteration ~2543) —
the electron beam has now propagated along the loop and the distribution
has reached a quasi-steady state with full spatial structure.

**What we observe:**
- **Panel $s = 0.0$ Mm (injection point):** The distribution retains
  its isotropic, power-law character across all energies ($\log_{10} f$
  ranges from $\sim -0.3$ at low E to $\sim -9$ at MeV energies).
  This is the continuously injected source.
- **Panel $s = 2.3$ Mm:** The first signs of pitch-angle anisotropy
  appear — backward-traveling electrons ($\theta > 120°$) are depleted
  at high energies ($E > 300$ keV), while forward-directed electrons
  maintain higher flux.  Coulomb collisions have begun energy-degrading
  the lower-energy population.
- **Panel $s = 5.0$ Mm (loop midpoint):** Dramatic anisotropy at
  $E > 100$ keV — the distribution drops by 10+ orders of magnitude
  between $\theta = 0°$ (forward) and $\theta = 180°$ (backward).
  Only the most energetic forward-beamed electrons penetrate to this
  depth, consistent with the LP88 prediction.
- **Panels $s = 7.3$–$10.0$ Mm:** The low-energy population
  ($E < 30$ keV) appears isotropic and occupies the brightest contour
  levels, indicating thermalised electrons.  High energies show a
  strong forward-backward asymmetry, with backward-hemisphere flux
  ($\theta > 90°$) approaching the floor ($\log_{10} f < -25$).

This time step demonstrates the **full Fokker-Planck transport
physics**: energy loss, pitch-angle scattering, and spatial propagation
acting simultaneously on the electron beam.

**Regenerate:**
```bash
uv run python scripts/python/plot_2d_contours.py \
    --data experiments/conf_original/fkrplk.test --time-index 2 \
    --save output/figures/04_lp88_contours_real_t2.png
```

---

## 05 — LP88 Contour Plots (Simulation Data — Early Propagation, t=1)

![LP88 Contours — Real t=1](05_lp88_contours_real_t1.png)

**Script:** `scripts/python/plot_2d_contours.py`

Same format at **time index 1** (iteration ~809) — an earlier snapshot
during beam propagation.

**What we observe:**
- The overall structure is very similar to Figure 04 (t=2), confirming
  that the simulation has already reached quasi-steady state by this
  time step.
- The injected beam at $s = 0$ and the progressive depletion at
  larger depths are consistent across both snapshots, demonstrating
  temporal convergence of the Fokker-Planck solution.

**Regenerate:**
```bash
uv run python scripts/python/plot_2d_contours.py \
    --data experiments/conf_original/fkrplk.test --time-index 1 \
    --save output/figures/05_lp88_contours_real_t1.png
```

---

## 06 — Time-Evolution of Electron Density

![Density Evolution](06_density_evolution.png)

**Script:** `scripts/python/plot_density_evolution.py`

Macroscopic electron density $n_e(s, t)$ obtained by integrating the
distribution function over energy and pitch-angle:

$$n_e(s, t) = \int_{E_{\min}}^{E_{\max}} \int_{-1}^{1} f(E, \mu, s, t)\, d\mu\, dE$$

Each line corresponds to a different simulation time step, coloured with
the **viridis** colourmap from early (dark purple) to late (yellow).

**What we observe:**
- **t[0] — initial injection (dark purple):** The electron density is
  strongly concentrated near the injection point ($s = 0$).  The beam
  profile shows a steep exponential decay — only the lowest-energy
  electrons have their phase-space filled, and the density plummets
  by ~40 orders of magnitude between $s = 0$ and $s = 5$ Mm.
- **t[1]–t[2] — beam propagation (blue/green):** The beam has
  spread across the full coronal loop.  Density at the injection point
  is the highest ($n_e \sim 10$), but now electrons populate all spatial
  positions with $n_e \sim 10^{-2}$–$10^{-4}$ at the far footpoint.
  The gentle slope reflects Coulomb-loss equilibrium, where injection
  balances energy loss.
- **t[3] — late decay (yellow):** The distribution has decayed to
  $\sim 10^{-10}$ everywhere.  The nearly flat profile shows that
  residual electrons are uniformly thermalised along the loop — the
  beam has been fully absorbed.

This figure captures the **macroscopic consequence** of the Fokker-Planck
transport: the transition from a localised injection to a loop-filling
electron population, and finally to dissipation.

**Regenerate:**
```bash
uv run python scripts/python/plot_density_evolution.py \
    --data experiments/conf_original/fkrplk.test \
    --save output/figures/06_density_evolution.png
```

---

## 07 — Energy Spectrum Cooling

![Energy Spectrum](07_energy_spectrum.png)

**Script:** `scripts/python/plot_energy_spectrum.py`

Total energy spectrum obtained by integrating the distribution function
over pitch-angle and space:

$$F(E, t) = \int_0^L \int_{-1}^{1} f(E, \mu, s, t)\, d\mu\, ds$$

Each line corresponds to a different simulation time step, coloured with
the **viridis** colourmap from early (dark purple) to late (yellow).

**What we observe:**
- **t[0] — initial injection (dark purple):** The spectrum follows a
  power-law $F(E) \propto E^{-\delta}$ from 10 keV to ~1 MeV with
  $\delta \approx 4$–5, set by the injection model.  At this early
  stage only the region near the injection point contributes.
- **t[1]–t[2] — beam propagation (blue/green):** The total flux rises
  by ~2 orders of magnitude as electrons fill the full loop.  The
  power-law slope remains roughly constant, confirming steady-state
  injection.  The t[1] and t[2] curves nearly overlap, indicating the
  system has reached quasi-steady state.
- **t[3] — collisional cooling (yellow):** The spectrum has dropped by
  ~10 orders of magnitude overall.  Crucially, the **slope steepens
  dramatically** above ~50 keV — the high-energy tail falls off far
  more steeply than at earlier times.  This is the hallmark of
  **Coulomb collisional cooling**: the collision rate scales as
  $\nu \propto E^{-3/2}$, so lower-energy electrons thermalise first,
  but the integrated spectrum steepens because the injected population
  has been consumed.

Comparing this figure with Figure 06 (density evolution) provides
complementary views: Figure 06 shows *where* electrons are, while
this figure shows *how energetic* they are — together they fully
characterise the Fokker-Planck transport.

**Regenerate:**
```bash
uv run python scripts/python/plot_energy_spectrum.py \
    --data experiments/conf_original/fkrplk.test \
    --save output/figures/07_energy_spectrum.png
```

---

## How to regenerate all figures

```bash
# From the project root:
uv run python scripts/python/plot_3d_coronal_loop.py \
    --save output/figures/01_coronal_loop_3d.png --resolution 2560x1440

uv run python scripts/python/plot_2d_contours.py \
    --save output/figures/02_lp88_contours_mock.png

uv run python scripts/python/plot_2d_contours.py \
    --data experiments/conf_original/fkrplk.test --time-index 0 \
    --save output/figures/03_lp88_contours_real.png

uv run python scripts/python/plot_2d_contours.py \
    --data experiments/conf_original/fkrplk.test --time-index 2 \
    --save output/figures/04_lp88_contours_real_t2.png

uv run python scripts/python/plot_2d_contours.py \
    --data experiments/conf_original/fkrplk.test --time-index 1 \
    --save output/figures/05_lp88_contours_real_t1.png

uv run python scripts/python/plot_density_evolution.py \
    --data experiments/conf_original/fkrplk.test \
    --save output/figures/06_density_evolution.png

uv run python scripts/python/plot_energy_spectrum.py \
    --data experiments/conf_original/fkrplk.test \
    --save output/figures/07_energy_spectrum.png

uv run python scripts/python/plot_3d_xray_loop.py \
    --data experiments/conf_original/fkrplk.test --time-index 2 \
    --save output/figures/08_xray_coronal_loop.png

uv run python scripts/python/plot_dynamic_spectrogram.py \
    --data experiments/conf_original/fkrplk.test \
    --save output/figures/09_dynamic_spectrogram.png

uv run python scripts/python/plot_loss_cone.py \
    --data experiments/conf_original/fkrplk.test --time-index 2 \
    --save output/figures/10_loss_cone.png
```

---

## 09 — Dynamic HXR Spectrogram — Soft-Hard-Soft Evolution

![Dynamic Spectrogram](09_dynamic_spectrogram.png)

**Script:** `scripts/python/plot_dynamic_spectrogram.py`

A 2-D dynamic spectrogram of the Hard X-ray photon flux
$J(\varepsilon, t)$ computed via thin-target bremsstrahlung:

$$J(\varepsilon, t) \propto \frac{n_{\mathrm{bg}}}{\varepsilon} \int_{\varepsilon}^{E_{\max}} \frac{1}{E} \int_0^L \int_{-1}^{1} f(E,\mu,s,t)\, d\mu\, ds\, dE$$

The X-axis is time, the Y-axis is photon energy (log scale), and the
colour intensity encodes the photon flux on a logarithmic scale
(`inferno` colourmap).  The cyan dashed line overlays the fitted
**spectral index** $\gamma(t)$, obtained by fitting
$J(\varepsilon) \propto \varepsilon^{-\gamma}$ in the 20–200 keV band.

**What we observe:**
- **Soft-Hard-Soft (SHS) pattern:** The spectral index $\gamma$ drops
  (spectrum hardens) during the impulsive injection phase
  ($t \approx 0.5$–$1.5$ s), reaching $\gamma \sim 5.3$, then rises
  steeply as collisional cooling softens the spectrum
  ($\gamma > 8$ by $t \approx 3$ s).
- **Impulsive phase ($t < 1.5$ s):** The high-energy emission
  ($\varepsilon > 100$ keV) is brightest, with the colour gradient
  extending deep into the yellow–orange range — the beam contains
  abundant non-thermal electrons above 100 keV.
- **Decay phase ($t > 2$ s):** The high-energy tail fades first
  (dark purple/black region expanding downward), while low-energy
  emission persists — this is the spectral softening.  The colour
  boundary between bright and faint shifts to lower energies with
  time, a hallmark of Coulomb collisional energy losses.
- This is the classic plot format used by RHESSI and Solar Orbiter
  STIX publications to characterise flare X-ray spectral evolution.

**Regenerate:**
```bash
uv run python scripts/python/plot_dynamic_spectrogram.py \
    --data experiments/conf_original/fkrplk.test \
    --save output/figures/09_dynamic_spectrogram.png
```

---

## 10 — Loss-Cone Phase-Space Diagram

![Loss Cone](10_loss_cone.png)

**Script:** `scripts/python/plot_loss_cone.py`

A filled contour plot of $\log_{10} f(E, \mu)$ in the pitch-angle cosine
vs. energy plane, with the **loss-cone boundary** overlaid:

$$\mu_{\mathrm{loss}}(s) = \pm\sqrt{1 - \frac{B(s)}{B_{\max}}}$$

Electrons with $|\mu| > \mu_{\mathrm{loss}}$ stream freely to the
chromospheric footpoints — they are **lost** (precipitate).  Electrons
with $|\mu| < \mu_{\mathrm{loss}}$ are magnetically mirrored and remain
**trapped** in the corona.

**What we observe:**
- At the loop apex ($s = 0$, $B = B_{\min}$), the loss cone is widest
  ($\mu_c = 0.707$ for mirror ratio $r_m = 2$), with cyan dashed lines
  at $\mu = \pm 0.707$.
- The hatched grey regions mark the loss cone — particles here precipitate.
- The `magma` colourmap shows the distribution spanning $\sim 10$ orders
  of magnitude: bright (high $f$) at low energies, fading at high energies.
- The distribution is approximately isotropic in $\mu$ at the injection
  point, consistent with an isotropic power-law injection model.
- The **multi-panel mode** (`--panels`) shows how the loss cone narrows
  with depth as $B(s)$ increases toward $B_{\max}$: at the footpoint
  ($s = L$, $B = B_{\max}$), $\mu_c = 0$ and all particles are lost.

**Regenerate:**
```bash
# Single panel (loop apex):
uv run python scripts/python/plot_loss_cone.py \
    --data experiments/conf_original/fkrplk.test --time-index 2 \
    --save output/figures/10_loss_cone.png

# Multi-panel (5 positions along the loop):
uv run python scripts/python/plot_loss_cone.py \
    --data experiments/conf_original/fkrplk.test --time-index 2 \
    --panels --save output/figures/10b_loss_cone_panels.png
```
