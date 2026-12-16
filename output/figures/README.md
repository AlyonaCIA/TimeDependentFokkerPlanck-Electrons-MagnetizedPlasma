# Output Figures

Figures produced from the solver runs in `runs/` and `experiments/`. They are
grouped in three sets:

1. [Article figures](#1-article-figures), in the order they appear in the manuscript.
2. [Thesis figures, regenerated](#2-thesis-figures-regenerated), with the
   original injection routine and with the corrected loop-top boundary.
3. [Exploratory figures 01-10](#3-exploratory-figures-01-10), made with the
   earlier plotting scripts.

**Original and corrected boundary.** The injection routine distributed with
the code (`src/fortran/inject.f`, `legacy = .true.`) overwrites phi at the
loop top for every pitch angle. Once the injection ends (t > 2.11 s) the
apex then absorbs every electron that returns to it, including the trapped
ones. The corrected routine (`legacy = .false.`) adds the source as a rate
and keeps the apex transparent. During the injection both give the same
distribution; afterwards they differ completely. See `runs/README.md`.

| Run | Grid (E x mu x tau) | Energy range | Used for |
|---|---|---|---|
| `runs/legacy_conforg`, `runs/fixed_conforg` | 60 x 30 x 30 | 10 keV - 1 MeV | four cuts |
| `runs/legacy_conf2_thesis`, `runs/fixed_conf2_thesis` | 120 x 60 x 120, 100 output times | 10 keV - 10 MeV | mosaics, 3-D loop |
| `runs/legacy_conf2`, `runs/fixed_conf2` | 120 x 60 x 120, 22 output times | 10 keV - 10 MeV | population, contours, spectra |

---

## 1. Article figures

### Figure 1. Four cuts of the distribution function (original injection)

![Four cuts, original injection](thesis_2021/cuts.png)

phi normalised to its maximum. Top left: energy dependence at 180 deg and
s = 3,333 km. Top right: pitch-angle dependence at 41.9 keV. Bottom left:
dependence on the distance from the loop top. Bottom right: time dependence
at five positions. Curves below 1e-20 of the maximum are not drawn and are
listed as "below floor".

### Figure 2. Phase space in energy and time, original versus corrected

![Mosaic comparison](paper/fig_mosaic_compare.png)

log10(phi/phi_max) at the apex, half way and at 0.9 L (rows) for four pitch
angles (columns). Top block: original injection; bottom block: corrected
boundary. Each run is normalised to its own maximum, since the two source
treatments inject different absolute numbers. Dashed line: end of the
injection. At 60 and 90 deg (outside the 45 deg loss cone at the apex) the
corrected run keeps the trapped electrons; at 0 and 180 deg they escape
within a transit time.

### Figure 3. Electrons above 100 keV along the loop (3-D)

![3-D loop](paper/fig_loop3d.png)

The simulated half loop mirrored about the apex, coloured by the number of
electrons above 100 keV per unit length at 1, 3 and 6 s. Top: original
injection, empty from 3 s on. Bottom: corrected boundary, the loop stays
populated and fades from the footpoints.

### Figure 4. Number of electrons and trapped fraction

![Population](paper/fig_population.png)

Top: source time profile. Middle: electrons above 100 and 300 keV in the half
loop, corrected (blue) and original (orange). Bottom: fraction above 100 keV
outside the local loss cone.

### Figure 5. Distribution in energy and pitch angle (corrected boundary)

![Contours](paper/fig_contours.png)

log10 phi(E, alpha) at the apex, one and two thirds of the half loop and the
footpoint, during and after the injection.

### Figure 6. Electron and thin-target photon spectra (corrected boundary)

![Spectra](paper/fig_spectra.png)

Left: spatially integrated electron spectrum. Right: thin-target photon
spectrum with the Kramers cross-section, j(eps) ~ eps^-1 Int N(E) v(E) E^-1 dE.
Lighter to darker: increasing time.

The scripts write PDF (and `fig_loop3d.png`) to `paper/`, which is not
tracked; the PNG files in `output/figures/paper/` are copies for this page.

```bash
# Figures 4-6 and paper/numbers.tex
uv run python scripts/python/paper_figures.py \
    --fixed runs/fixed_conf2 --legacy runs/legacy_conf2 --out paper
# Figures 2-3
uv run python scripts/python/comparison_figures.py \
    --legacy runs/legacy_conf2_thesis --fixed runs/fixed_conf2_thesis --out paper
# Figure 1 (no --title for the journal version)
uv run python scripts/python/thesis_figures.py --cuts runs/legacy_conforg \
    --out output/figures/thesis_2021
```

---

## 2. Thesis figures, regenerated

`thesis_2021/` reproduces the figures of the 2021 thesis from the original
injection routine; `corrected/` shows the same views with the corrected
boundary. The original images are kept unchanged in
`experiments/conf_original/Window*.jpg` and
`experiments/conf2_E10keV_10MeV/nombre.jpg`.

Plotting errors fixed with respect to the originals: positions were labelled
km but were cm; the curves had no time legend; values below 1e-20 of the
maximum (single-precision underflow, the spikes near 1e-30) are not drawn;
the mosaic now shows log10(phi/phi_max) with a colour bar instead of an
unlabelled RGB encoding.

### Energy dependence (thesis `Window0.jpg`)

| Original injection | Corrected boundary |
|---|---|
| ![](thesis_2021/cut_energy.png) | ![](corrected/cut_energy.png) |

### Pitch-angle dependence (thesis `Window1.jpg`)

| Original injection | Corrected boundary |
|---|---|
| ![](thesis_2021/cut_pitch.png) | ![](corrected/cut_pitch.png) |

### Spatial dependence (thesis `Window2.jpg`)

| Original injection | Corrected boundary |
|---|---|
| ![](thesis_2021/cut_space.png) | ![](corrected/cut_space.png) |

### Time dependence (thesis `Window3.jpg`)

| Original injection | Corrected boundary |
|---|---|
| ![](thesis_2021/cut_time.png) | ![](corrected/cut_time.png) |

### Energy-time mosaic, 11 positions x 11 pitch angles (thesis `nombre.jpg`)

**Original injection.** The distribution vanishes at every pitch angle and
position shortly after t = 2.11 s.

![Mosaic, original injection](thesis_2021/mosaic_energy_time.png)

**Corrected boundary.** The trapped electrons near 90 deg remain for the
whole run.

![Mosaic, corrected boundary](corrected/mosaic_energy_time.png)

```bash
uv run python scripts/python/thesis_figures.py --cuts runs/legacy_conforg \
    --mosaic runs/legacy_conf2_thesis --out output/figures/thesis_2021 \
    --title "Thesis 2021 (original code)"
uv run python scripts/python/thesis_figures.py --cuts runs/fixed_conforg \
    --mosaic runs/fixed_conf2_thesis --out output/figures/corrected \
    --title "Corrected code"
```

---

## 3. Exploratory figures 01-10

Made with the earlier scripts in `scripts/python/plot_*.py` from
`experiments/conf_original/fkrplk.test`, the stored output of the original
injection routine in single precision. They are kept for reference. Read
them with these caveats:

- Every snapshot after the end of the injection is affected by the
  absorbing loop top, so the late-time decay and spectral softening shown in
  06, 07 and 09 are not physical; see Figures 4 and 6 above for the
  corrected behaviour.
- 01 and 02 are drawn from synthetic profiles, not from the solver.
- The photon spectra of 08 and 09 omit the electron speed v(E) in the
  thin-target integral, which biases the photon index by about +0.5 at
  non-relativistic energies.

### 01. 3-D coronal loop (synthetic density)

![01](01_coronal_loop_3d.png)

`plot_3d_coronal_loop.py` without `--data` uses a mock density profile with
the footpoints at s = 0; in the solver s = 0 is the loop top.

### 02. LP88-style contours (synthetic data)

![02](02_lp88_contours_mock.png)

`plot_2d_contours.py` without `--data`: a synthetic forward-beamed
distribution, used to set up the contour style. It is not a solver output.

### 03-05. Contours of log10 f(E, alpha) from the stored run

| 03: t index 0 | 05: t index 1 | 04: t index 2 |
|---|---|---|
| ![03](03_lp88_contours_real.png) | ![05](05_lp88_contours_real_t1.png) | ![04](04_lp88_contours_real_t2.png) |

Five positions along the loop at the first three output times of
`fkrplk.test` (0, 0.48 and 1.5 s), all during the injection.

### 06. Electrons per unit length along the loop

![06](06_density_evolution.png)

Integral of phi over energy and pitch angle at each output time. The last
curve (3 s) is after the injection and shows the effect of the absorbing
loop top.

### 07. Spatially integrated energy spectrum

![07](07_energy_spectrum.png)

Integral of phi over pitch angle and position. The drop and steepening at
3 s come from the absorbing loop top; with the corrected boundary the
spectrum hardens instead (Figure 6).

### 08. 3-D loop coloured by thin-target emissivity

![08](08_xray_coronal_loop.png)

### 09. Dynamic photon spectrogram

![09](09_dynamic_spectrogram.png)

The softening after the injection is produced by the absorbing loop top and
the photon index is biased by the missing v(E) factor; Figure 6 gives the
corrected evolution.

### 10. Loss cone in the (mu, E) plane

![10](10_loss_cone.png)

log10 f(E, mu) with the loss-cone boundary mu_c(s) = (1 - B(s)/B_max)^(1/2),
0.707 at the apex for mirror ratio 2.

```bash
uv run python scripts/python/plot_3d_coronal_loop.py \
    --save output/figures/01_coronal_loop_3d.png --resolution 2560x1440
uv run python scripts/python/plot_2d_contours.py \
    --save output/figures/02_lp88_contours_mock.png
for i in 0 1 2; do
  uv run python scripts/python/plot_2d_contours.py \
      --data experiments/conf_original/fkrplk.test --time-index $i \
      --save output/figures/contours_t$i.png
done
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
