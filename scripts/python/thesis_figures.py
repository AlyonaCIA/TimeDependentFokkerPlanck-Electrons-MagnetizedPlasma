"""Thesis figures (2021) regenerated from a solver run, with the plotting errors fixed.

Reproduces the five figures of the thesis: the four one-dimensional cuts of
phi(E, alpha, s, t) (``experiments/conf_original/Window0..3.jpg``) and the
energy-time mosaic by position and pitch angle
(``experiments/conf2_E10keV_10MeV/nombre.jpg``). Fixes with respect to the
originals:

* positions were labelled km but were cm; they are now converted to km;
* the curves of Window0-2 had no time legend;
* values below ``FLOOR`` times the run maximum (single-precision underflow,
  which drew spikes near 1e-30) are not drawn;
* the mosaic used an RGB encoding without a scale; it now shows
  log10(phi / max) with a colour bar.

Usage::

    uv run python scripts/python/thesis_figures.py \
        --cuts runs/legacy_conforg --mosaic runs/legacy_conf2_thesis \
        --out output/figures/thesis_2021 --title "2021 code"
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.colors import Colormap
from numpy.typing import NDArray

from tdfp_reader import FPOutput, read_fkrplk_output

FLOOR = 1e-20
MOSAIC_DECADES = 12
CUT_TIMES = (0.0, 0.48, 1.5, 3.0, 6.0, 10.5)
CUT_ENERGY_KEV = 41.86
MOSAIC_PITCH = (180, 143, 127, 114, 102, 90, 78, 66, 53, 37, 0)
MOSAIC_KM = tuple(range(0, 10001, 1000))
CM_PER_KM = 1e5

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.labelsize": 9,
        "legend.fontsize": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "#e5e5e5",
        "grid.linewidth": 0.5,
        "lines.linewidth": 1.4,
        "savefig.bbox": "tight",
        "savefig.dpi": 300,
    }
)


def nearest(values: NDArray[np.float64], targets: Sequence[float]) -> list[int]:
    return list(dict.fromkeys(int(np.argmin(np.abs(values - t))) for t in targets))


def ramp(n: int, cmap: str = "Blues") -> list[tuple[float, ...]]:
    """n ordered colours from a single-hue ramp, skipping its near-white end."""
    cm: Colormap = plt.get_cmap(cmap)
    return [cm(x) for x in np.linspace(0.35, 1.0, n)]


def masked(y: NDArray[np.float64], vmax: float) -> NDArray[np.float64]:
    out = np.array(y, dtype=float)
    out[~np.isfinite(out) | (out < FLOOR * vmax)] = np.nan
    return out


def plot_if_any(ax: Axes, x: NDArray[np.float64], y: NDArray[np.float64], label: str,
                **kw: object) -> None:
    """Draw y; curves entirely below FLOOR are listed as such in the legend."""
    if np.isfinite(y).any():
        ax.plot(x, y, label=label, **kw)
    else:
        ax.plot([], [], label=f"{label} (below floor)", alpha=0.4, **kw)


def legend(ax: Axes) -> None:
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))


def finite_max(d: FPOutput) -> float:
    return float(np.nanmax(np.where(np.isfinite(d.phi), d.phi, np.nan)))


def km(s_cm: float) -> str:
    return f"{s_cm / CM_PER_KM:,.0f} km"


def cut_energy(ax: Axes, d: FPOutput, vmax: float, ip: int, js: int) -> None:
    its = nearest(d.tr, CUT_TIMES)
    for c, it in zip(ramp(len(its)), its, strict=True):
        plot_if_any(ax, d.ekev, masked(d.phi[it, js, ip, :], vmax), f"t = {d.tr[it]:.2f} s", color=c)
    ax.set(xscale="log", yscale="log", xlabel="Energy [keV]", ylabel=r"$\phi$ (normalised)")
    ax.set_title(rf"$\alpha$ = {d.pad[ip]:.0f}°, s = {km(d.soft[js])}", fontsize=8)


def cut_pitch(ax: Axes, d: FPOutput, vmax: float, ie: int, js: int) -> None:
    its = nearest(d.tr, CUT_TIMES)
    for c, it in zip(ramp(len(its)), its, strict=True):
        plot_if_any(ax, d.pad, masked(d.phi[it, js, :, ie], vmax), f"t = {d.tr[it]:.2f} s", color=c)
    ax.set(yscale="log", xlabel="Pitch angle [deg]", ylabel=r"$\phi$ (normalised)", xlim=(0, 180))
    ax.set_title(f"E = {d.ekev[ie]:.1f} keV, s = {km(d.soft[js])}", fontsize=8)


def cut_space(ax: Axes, d: FPOutput, vmax: float, ie: int, ip: int) -> None:
    its = nearest(d.tr, CUT_TIMES)
    for c, it in zip(ramp(len(its)), its, strict=True):
        plot_if_any(ax, d.soft / CM_PER_KM, masked(d.phi[it, :, ip, ie], vmax),
                    f"t = {d.tr[it]:.2f} s", color=c)
    ax.set(yscale="log", xlabel="Distance from the loop top [km]", ylabel=r"$\phi$ (normalised)")
    ax.set_title(rf"E = {d.ekev[ie]:.1f} keV, $\alpha$ = {d.pad[ip]:.0f}°", fontsize=8)


def cut_time(ax: Axes, d: FPOutput, vmax: float, ie: int, ip: int) -> None:
    js_all = nearest(d.soft, np.linspace(0, d.soft[-1], 5))
    for c, js in zip(ramp(len(js_all), "Oranges"), js_all, strict=True):
        plot_if_any(ax, d.tr, masked(d.phi[:, js, ip, ie], vmax), f"s = {km(d.soft[js])}",
                    color=c, marker="o", ms=2.5)
    ax.set(yscale="log", xlabel="Time [s]", ylabel=r"$\phi$ (normalised)")
    ax.set_title(rf"E = {d.ekev[ie]:.1f} keV, $\alpha$ = {d.pad[ip]:.0f}°", fontsize=8)


def figure_cuts(d: FPOutput, out: Path, title: str) -> None:
    vmax = finite_max(d)
    ip = int(np.argmin(np.abs(d.pad - 180.0)))
    ie = int(np.argmin(np.abs(d.ekev - CUT_ENERGY_KEV)))
    js = int(np.argmin(np.abs(d.soft - d.soft[-1] / 3)))
    panels = {
        "energy": lambda ax: cut_energy(ax, d, vmax, ip, js),
        "pitch": lambda ax: cut_pitch(ax, d, vmax, ie, js),
        "space": lambda ax: cut_space(ax, d, vmax, ie, ip),
        "time": lambda ax: cut_time(ax, d, vmax, ie, ip),
    }
    fig, axes = plt.subplots(2, 2, figsize=(9.0, 5.6), constrained_layout=True)
    for ax, (name, draw) in zip(axes.flat, panels.items(), strict=True):
        draw(ax)
        legend(ax)
        single, sax = plt.subplots(figsize=(6.0, 3.4), constrained_layout=True)
        draw(sax)
        legend(sax)
        if title:
            sax.figure.suptitle(title, fontsize=9)
        single.savefig(out / f"cut_{name}.png")
        plt.close(single)
    if title:
        fig.suptitle(title, fontsize=10)
    fig.savefig(out / "cuts.png")
    fig.savefig(out / "cuts.pdf")
    plt.close(fig)


def figure_mosaic(d: FPOutput, out: Path, title: str) -> None:
    vmax = finite_max(d)
    with np.errstate(divide="ignore", invalid="ignore"):
        logphi = np.log10(np.where(np.isfinite(d.phi) & (d.phi > 0), d.phi / vmax, np.nan))
    logphi[logphi < -MOSAIC_DECADES] = np.nan  # white: empty or below the colour scale
    rows = nearest(d.soft / CM_PER_KM, MOSAIC_KM)
    cols = nearest(d.pad, MOSAIC_PITCH)
    fig, axes = plt.subplots(len(rows), len(cols), figsize=(14, 13), sharex=True, sharey=True,
                             constrained_layout=True)
    mesh = None
    for r, js in enumerate(rows):
        for c, ip in enumerate(cols):
            ax = axes[r, c]
            ax.grid(False)
            mesh = ax.pcolormesh(d.tr, d.ekev, logphi[:, js, ip, :].T, cmap="Blues",
                                 vmin=-MOSAIC_DECADES, vmax=0, shading="nearest")
            ax.set_yscale("log")
            if r == 0:
                ax.set_title(f"{d.pad[ip]:.0f}°", fontsize=9)
            if c == len(cols) - 1:
                ax.yaxis.set_label_position("right")
                ax.set_ylabel(km(d.soft[js]), fontsize=8, rotation=270, labelpad=12)
            elif c == 0:
                ax.set_ylabel("E [keV]", fontsize=8)
            if r == len(rows) - 1:
                ax.set_xlabel("t [s]", fontsize=8)
    if mesh is not None:
        cb = fig.colorbar(mesh, ax=axes, shrink=0.4, pad=0.01)
        cb.set_label(r"$\log_{10}(\phi/\phi_{\max})$")
    if title:
        fig.suptitle(f"{title}: columns pitch angle, rows distance from the loop top", fontsize=11)
    fig.savefig(out / "mosaic_energy_time.png", dpi=200)
    plt.close(fig)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--cuts", type=Path, required=True, help="run directory for the 1-D cuts")
    p.add_argument("--mosaic", type=Path, help="run directory with many snapshots for the mosaic")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--title", default="", help="figure title; omit for journal figures")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    figure_cuts(read_fkrplk_output(a.cuts / "fkrplk.out"), a.out, a.title)
    if a.mosaic is not None:
        figure_mosaic(read_fkrplk_output(a.mosaic / "fkrplk.out"), a.out, a.title)


if __name__ == "__main__":
    main()
