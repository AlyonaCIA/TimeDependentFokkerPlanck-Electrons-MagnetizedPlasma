"""Original versus corrected loop-top boundary: compact phase-space mosaic and 3-D loop.

Reads two runs with many output times (``runs/legacy_conf2_thesis`` and
``runs/fixed_conf2_thesis``) and writes, into ``--out``:

* ``fig_mosaic_compare.pdf``: log10(phi/phi_max) in the energy-time plane at
  three positions and four pitch angles, original boundary above, corrected
  below, one colour scale;
* ``fig_loop3d.png``: the half loop mirrored into a full semicircular loop
  in 3-D, the tube coloured by the number of electrons above 100 keV per
  unit length, at three times, original boundary above, corrected below.

Usage::

    uv run python scripts/python/comparison_figures.py \
        --legacy runs/legacy_conf2_thesis --fixed runs/fixed_conf2_thesis --out paper
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from numpy.typing import NDArray
from paper_figures import weights

from tdfp_reader import FPOutput, read_fkrplk_output

DECADES = 10
CMAP = "magma"
POSITIONS_FRAC = (0.0, 0.5, 0.9)  # footpoint cell excluded: its backward hemisphere is a boundary value
PITCH_DEG = (0, 60, 90, 180)
LOOP_TIMES = (1.0, 3.0, 6.0)
E_CUT_KEV = 100.0
INJECTION_END_S = 2.11
LOOP_RADIUS = 1.0
TUBE_RADIUS = 0.10

plt.rcParams.update({"font.size": 8, "savefig.bbox": "tight", "savefig.dpi": 300})


def nearest(values: NDArray[np.float64], target: float) -> int:
    return int(np.argmin(np.abs(values - target)))


def log_norm_phi(d: FPOutput, vmax: float) -> NDArray[np.float64]:
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.log10(np.where(np.isfinite(d.phi) & (d.phi > 0), d.phi / vmax, np.nan))
    out[out < -DECADES] = np.nan
    return out


def finite_max(*runs: FPOutput) -> float:
    return max(float(np.nanmax(np.where(np.isfinite(r.phi), r.phi, np.nan))) for r in runs)


def fig_mosaic_compare(lg: FPOutput, fx: FPOutput, out: Path) -> None:
    # Each run is normalised to its own maximum: the two source treatments
    # inject different absolute numbers, so only shapes are comparable.
    rows = [(lab, run, nearest(run.soft, f * run.soft[-1]), f)
            for lab, run in (("Original boundary", lg), ("Corrected boundary", fx))
            for f in POSITIONS_FRAC]
    fig, axes = plt.subplots(len(rows), len(PITCH_DEG), figsize=(7.0, 8.4), sharex=True,
                             sharey=True, constrained_layout=True)
    cmap = plt.get_cmap(CMAP).copy()
    cmap.set_bad("black")
    mesh = None
    for r, (lab, run, js, frac) in enumerate(rows):
        lp = log_norm_phi(run, finite_max(run))
        for c, alpha in enumerate(PITCH_DEG):
            ax = axes[r, c]
            ip = nearest(run.pad, float(alpha))
            mesh = ax.pcolormesh(run.tr, run.ekev, lp[:, js, ip, :].T, cmap=cmap,
                                 vmin=-DECADES, vmax=0, shading="nearest", rasterized=True)
            ax.axvline(INJECTION_END_S, color="white", lw=0.6, ls="--")
            ax.set_yscale("log")
            if r == 0:
                ax.set_title(rf"$\alpha$ = {run.pad[ip]:.0f}°")
            if c == 0:
                ax.set_ylabel(f"s = {frac:.1f} L\nE [keV]")
            if r == len(rows) - 1:
                ax.set_xlabel("t [s]")
        if r % len(POSITIONS_FRAC) == 0:
            axes[r, 0].annotate(lab, xy=(0, 1.18), xycoords="axes fraction", fontsize=9,
                                fontweight="bold", annotation_clip=False)
    if mesh is not None:
        cb = fig.colorbar(mesh, ax=axes, shrink=0.5, pad=0.02)
        cb.set_label(r"$\log_{10}(\phi/\phi_{\max})$ per run; black: below $10^{-10}$")
    fig.savefig(out / "fig_mosaic_compare.pdf")
    plt.close(fig)


def density_above(d: FPOutput, e_cut: float) -> NDArray[np.float64]:
    """Electrons above e_cut per unit column depth, shape (time, position)."""
    w = weights(d)
    k = d.ekev >= e_cut
    return np.einsum("tmlk,l,k->tm", np.nan_to_num(d.phi[..., k]), w.pitch, w.energy[k])


def tube(s_frac: NDArray[np.float64], n_around: int = 24
         ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Full loop: s_frac in [-1, 1], -1 and 1 the footpoints, 0 the apex at the top."""
    theta = 0.5 * np.pi * (1.0 - s_frac)  # pi at one footpoint, 0 at the other
    phi = np.linspace(0.0, 2.0 * np.pi, n_around)
    th, ph = np.meshgrid(theta, phi, indexing="ij")
    cx, cz = LOOP_RADIUS * np.cos(th), LOOP_RADIUS * np.sin(th)
    nx, nz = np.cos(th), np.sin(th)  # outward normal of the centre line
    x = cx + TUBE_RADIUS * np.cos(ph) * nx
    y = TUBE_RADIUS * np.sin(ph)
    z = cz + TUBE_RADIUS * np.cos(ph) * nz
    return x, y, z


def fig_loop3d(lg: FPOutput, fx: FPOutput, out: Path) -> None:
    dens = {"Original boundary": (lg, density_above(lg, E_CUT_KEV)),
            "Corrected boundary": (fx, density_above(fx, E_CUT_KEV))}
    norm = Normalize(vmin=-6, vmax=0)
    cmap = plt.get_cmap("inferno")
    fig = plt.figure(figsize=(7.2, 3.6))
    fig.subplots_adjust(left=0.03, right=0.86, bottom=0.0, top=0.95, wspace=0.0, hspace=0.0)
    for r, (lab, (run, n)) in enumerate(dens.items()):
        frac = run.soft / run.soft[-1]
        s_full = np.concatenate([-frac[::-1], frac[1:]])
        x, y, z = tube(s_full)
        for c, t in enumerate(LOOP_TIMES):
            it = nearest(run.tr, t)
            with np.errstate(divide="ignore"):
                lv = np.log10(np.clip(n[it] / np.nanmax(n), 1e-12, None))
            lv_full = np.concatenate([lv[::-1], lv[1:]])
            colours = cmap(norm(np.repeat(lv_full[:, None], x.shape[1], axis=1)))
            # Lambert-like shading around the tube so it reads as 3-D.
            light = 0.78 + 0.22 * np.clip(np.cos(np.linspace(0, 2 * np.pi, x.shape[1]) - 0.8),
                                          0, None)
            colours[..., :3] *= light[None, :, None]
            ax = fig.add_subplot(2, len(LOOP_TIMES), r * len(LOOP_TIMES) + c + 1, projection="3d")
            ax.computed_zorder = False  # floor first, loop always drawn on top of it
            gx, gy = np.meshgrid([-1.4, 1.4], [-0.45, 0.45])
            ax.plot_surface(gx, gy, np.full_like(gx, -0.02), color="#d9c3a5", shade=False,
                            zorder=0)
            ax.plot_surface(x, y, z, facecolors=colours, rstride=1, cstride=1, linewidth=0,
                            antialiased=False, shade=False, zorder=1)
            ax.set_box_aspect((2.8, 0.9, 1.3))
            ax.set_xlim(-1.4, 1.4)
            ax.set_ylim(-0.45, 0.45)
            ax.set_zlim(0, 1.3)
            ax.view_init(elev=24, azim=-58)
            ax.set_axis_off()
            ax.set_title(f"t = {run.tr[it]:.1f} s", fontsize=8, pad=-4)
            if c == 0:
                ax.text2D(-0.05, 0.5, lab, transform=ax.transAxes, rotation=90, va="center",
                          fontsize=8, fontweight="bold")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, cax=fig.add_axes((0.88, 0.15, 0.015, 0.7)))
    cb.set_label(r"$\log_{10}$ electrons above 100 keV per unit length" "\n"
                 "(normalised to the maximum of each run)")
    fig.savefig(out / "fig_loop3d.png", dpi=250)
    plt.close(fig)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--legacy", type=Path, required=True)
    p.add_argument("--fixed", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    lg = read_fkrplk_output(a.legacy / "fkrplk.out")
    fx = read_fkrplk_output(a.fixed / "fkrplk.out")
    fig_mosaic_compare(lg, fx, a.out)
    fig_loop3d(lg, fx, a.out)


if __name__ == "__main__":
    main()
