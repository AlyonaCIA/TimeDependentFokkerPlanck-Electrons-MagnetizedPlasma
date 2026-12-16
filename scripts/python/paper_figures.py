"""Figures and numbers for the article, from the runs in ``runs/``.

Every number quoted in the manuscript is written by this script to
``paper/numbers.tex`` as a LaTeX macro, next to the figure it belongs to,
so text and figures cannot drift apart.

Usage::

    uv run python scripts/python/paper_figures.py \
        --fixed runs/fixed_conf2 --legacy runs/legacy_conf2 --out paper
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray

from tdfp_reader import FPOutput, read_fkrplk_output

FIXED_COLOR = "#257de0"
LEGACY_COLOR = "#f47230"
TEXT_SECONDARY = "#666666"
MC2_KEV = 510.99
WIDTH_IN = 4.8  # Solar Physics text width (~12.2 cm)

plt.rcParams.update(
    {
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 8,
        "legend.fontsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.linewidth": 0.6,
        "lines.linewidth": 1.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.bbox": "tight",
        "savefig.dpi": 300,
    }
)


def source_profile(t: NDArray[np.float64]) -> NDArray[np.float64]:
    """Triangular injection profile ft0(t) of ``inject.f``."""
    f = np.where(t <= 1.0, 0.1 + 0.9 * t, 1.9 - 0.9 * t)
    return np.clip(f, 0.0, None)


@dataclass(frozen=True)
class Weights:
    """Dual-cell quadrature weights identical to ``budget.f``."""

    energy: NDArray[np.float64]
    pitch: NDArray[np.float64]
    tau: NDArray[np.float64]


def weights(d: FPOutput) -> Weights:
    eta = d.ekev / MC2_KEV
    we = np.empty_like(eta)
    we[1:-1] = 0.5 * (eta[2:] - eta[:-2])
    we[0] = 0.5 * (eta[1] - 0.75 * eta[0])  # e(-1) = e(0) - e(0)/4 in init.f
    we[-1] = eta[-1] - eta[-2]
    wmu = np.empty_like(d.amu)
    wmu[1:-1] = 0.5 * (d.amu[2:] - d.amu[:-2])
    wmu[0] = 0.5 * (d.amu[1] - d.amu[0])
    wmu[-1] = 0.5 * (d.amu[-1] - d.amu[-2])
    wt = np.full(d.tau.shape, d.tau[1] - d.tau[0])
    wt[0] *= 0.5
    return Weights(we, wmu, wt)


def number_above(d: FPOutput, w: Weights, e_cut: float) -> NDArray[np.float64]:
    """N(E >= e_cut, t) in the half loop."""
    k = d.ekev >= e_cut
    phi = np.nan_to_num(d.phi[..., k], nan=0.0)
    return np.einsum("tmlk,m,l,k->t", phi, w.tau, w.pitch, w.energy[k])


def trapped_fraction(d: FPOutput, w: Weights, e_cut: float) -> NDArray[np.float64]:
    """Fraction of N(E >= e_cut) with |mu| below the local loss-cone cosine."""
    mu_c = np.sqrt(np.clip(1.0 - d.bm / d.bm[-1], 0.0, None))
    trapped = np.abs(d.amu)[None, :] < mu_c[:, None]
    k = d.ekev >= e_cut
    fm = np.einsum("tmlk,k->tml", np.nan_to_num(d.phi[..., k]), w.energy[k])
    tot = np.einsum("tml,m,l->t", fm, w.tau, w.pitch)
    trp = np.einsum("tml,ml,m,l->t", fm, trapped, w.tau, w.pitch)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(tot > 0, trp / tot, np.nan)


def read_budget(run: Path) -> NDArray[np.float64]:
    rows = [
        [float(x) for x in line.split()[:9]]
        for line in (run / "fkrplk.budget").read_text().splitlines()
        if not line.startswith("#")
    ]
    return np.array(rows)


def efold_time(t: NDArray[np.float64], n: NDArray[np.float64], t0: float) -> float:
    """Least-squares e-folding time of n(t) for t >= t0."""
    m = (t >= t0) & (n > 0)
    slope = np.polyfit(t[m], np.log(n[m]), 1)[0]
    return -1.0 / slope


def thin_target_photons(
    d: FPOutput, w: Weights, it: int, eps: NDArray[np.float64]
) -> NDArray[np.float64]:
    """Thin-target photon spectrum with the Kramers cross-section.

    j(eps) ∝ ∫ N(E) v(E) σ(eps, E) dE with σ ∝ 1/(eps E); N is the
    spatially and angle integrated electron number per unit energy.
    """
    n_e = np.einsum("mlk,m,l->k", np.nan_to_num(d.phi[it]), w.tau, w.pitch)
    integrand = np.clip(n_e, 1e-300, None) * d.beta / d.ekev
    # log-log interpolation onto a fine grid so the lower limit eps does not
    # snap to the nearest energy node
    efine = np.logspace(np.log10(d.ekev[0]), np.log10(d.ekev[-1]), 4000)
    gfine = np.exp(np.interp(np.log(efine), np.log(d.ekev), np.log(integrand)))
    tail = np.concatenate(([0.0], np.cumsum(0.5 * (gfine[1:] + gfine[:-1]) * np.diff(efine))))
    above = tail[-1] - np.interp(eps, efine, tail)
    return above / eps


def fig_population(fx: FPOutput, lg: FPOutput, out: Path, macros: dict[str, str]) -> None:
    wf, wl = weights(fx), weights(lg)
    fig, axes = plt.subplots(
        3, 1, figsize=(WIDTH_IN, 4.6), sharex=True,
        gridspec_kw={"height_ratios": [0.6, 1.4, 1.0]},
    )
    tt = np.linspace(0, fx.tr[-1], 400)
    axes[0].plot(tt, source_profile(tt), color=TEXT_SECONDARY, lw=1.0)
    axes[0].set_ylabel("$f_t(t)$")
    axes[0].set_ylim(0, 1.1)

    for e_cut, ls in ((100.0, "-"), (300.0, ":")):
        nf = number_above(fx, wf, e_cut)
        nl = number_above(lg, wl, e_cut)
        axes[1].semilogy(fx.tr, nf / nf.max(), color=FIXED_COLOR, ls=ls,
                         label=f"corrected, $E\\geq{e_cut:.0f}$ keV")
        good = nl > 0
        axes[1].semilogy(lg.tr[good], nl[good] / nl.max(), color=LEGACY_COLOR,
                         ls="--" if ls == "-" else ls,
                         label=f"2021 code, $E\\geq{e_cut:.0f}$ keV")
        tag = "Hundred" if e_cut == 100 else "ThreeHundred"
        macros[f"tauFixed{tag}"] = f"{efold_time(fx.tr, nf, 3.0):.1f}"
        macros[f"decayLegacy{tag}"] = f"{np.log10(nl[np.argmin(abs(lg.tr - 1.5))] / max(nl[np.argmin(abs(lg.tr - 3.0))], 1e-300)):.0f}"
    axes[1].set_ylabel("$N(\\geq E)/\\max N$")
    axes[1].set_ylim(1e-12, 2)
    axes[1].legend(frameon=False, ncol=2, loc="lower left")

    trf = trapped_fraction(fx, wf, 100.0)
    trl = trapped_fraction(lg, wl, 100.0)
    nl100 = number_above(lg, wl, 100.0)
    trl = np.where(nl100 > 1e-8 * nl100.max(), trl, np.nan)  # below this it is round-off
    axes[2].plot(fx.tr, trf, color=FIXED_COLOR, label="corrected")
    axes[2].plot(lg.tr, trl, color=LEGACY_COLOR, ls="--", label="2021 code")
    axes[2].axhline(np.sqrt(0.5), color=TEXT_SECONDARY, lw=0.6, ls=":")
    axes[2].text(4.0, np.sqrt(0.5) - 0.02, "isotropic, $|\\mu|<\\mu_c=0.707$ at loop top",
                 ha="left", va="top", color=TEXT_SECONDARY, fontsize=6.5)
    axes[2].set_ylabel("trapped fraction\n($E\\geq100$ keV)")
    axes[2].set_xlabel("$t$ (s)")
    axes[2].set_ylim(0.5, 1.02)
    axes[2].legend(frameon=False, loc="center right")
    macros["trapFixedEnd"] = f"{trf[-1]:.2f}"
    fig.align_ylabels(axes)
    fig.savefig(out / "fig_population.pdf")
    plt.close(fig)


def fig_contours(d: FPOutput, out: Path, times: tuple[float, ...]) -> None:
    m_idx = [0, d.ntau // 3, 2 * d.ntau // 3, d.ntau]
    fig, axes = plt.subplots(len(times), len(m_idx), figsize=(WIDTH_IN, 1.35 * len(times) + 0.5),
                             sharex=True, sharey=True)
    levels = np.arange(-16, 2, 1.0)
    for r, t in enumerate(times):
        it = int(np.argmin(np.abs(d.tr - t)))
        for c, m in enumerate(m_idx):
            ax = axes[r, c]
            f = np.nan_to_num(d.phi[it, m]).T
            lf = np.log10(np.clip(f / np.nanmax(d.phi[it]), 1e-30, None))
            cs = ax.contourf(d.pad, d.ekev, lf, levels=levels, cmap="Blues", extend="min")
            ax.set_yscale("log")
            if r == 0:
                ax.set_title(f"$s={d.soft[m] / 1e8:.1f}$ Mm")
            if c == 0:
                ax.set_ylabel(f"$t={d.tr[it]:.2f}$ s\n$E$ (keV)")
            if r == len(times) - 1:
                ax.set_xlabel("$\\alpha$ (deg)")
            ax.set_xticks([0, 90, 180])
            ax.set_xticklabels(["0", "90", "180" if c == len(m_idx) - 1 else ""])
    cb = fig.colorbar(cs, ax=axes, shrink=0.8, pad=0.02)
    cb.set_label("$\\log_{10}\\,\\phi/\\phi_{\\max}(t)$")
    fig.savefig(out / "fig_contours.pdf")
    plt.close(fig)


def fig_spectra(d: FPOutput, out: Path, macros: dict[str, str]) -> None:
    w = weights(d)
    times = [t for t in (0.5, 1.0, 2.0, 3.0, 5.0, 10.0) if t <= d.tr[-1] + 1e-6]
    cmap = plt.get_cmap("Blues")
    eps = np.logspace(np.log10(d.ekev[0]), np.log10(0.8 * d.ekev[-1]), 60)
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH_IN, 2.2))
    gam = []
    for j, t in enumerate(times):
        it = int(np.argmin(np.abs(d.tr - t)))
        color = cmap(0.35 + 0.65 * j / max(len(times) - 1, 1))
        n_e = np.einsum("mlk,m,l->k", np.nan_to_num(d.phi[it]), w.tau, w.pitch)
        axes[0].loglog(d.ekev, n_e, color=color, label=f"{d.tr[it]:g} s")
        j_eps = thin_target_photons(d, w, it, eps)
        axes[1].loglog(eps, j_eps, color=color)
        band = (eps >= 20) & (eps <= 100)
        gam.append((d.tr[it], -np.polyfit(np.log(eps[band]), np.log(j_eps[band]), 1)[0]))
    handles, labels = axes[0].get_legend_handles_labels()
    axes[1].legend(handles, labels, frameon=False, fontsize=6, loc="upper right",
                   title="$t$", title_fontsize=6)
    axes[0].set_xlabel("$E$ (keV)")
    axes[0].set_ylabel("$N(E)$ (arb.)")
    axes[1].set_xlabel("$\\varepsilon$ (keV)")
    axes[1].set_ylabel("$j(\\varepsilon)$, thin target (arb.)")
    fig.tight_layout()
    fig.savefig(out / "fig_spectra.pdf")
    plt.close(fig)
    for t, g in gam:
        macros[f"gammaT{str(t).replace('.', 'p')}"] = f"{g:.2f}"


def legacy_gamma_macros(d: FPOutput, macros: dict[str, str]) -> None:
    """Thin-target photon index (20-100 keV) of the 2021 code path."""
    w = weights(d)
    eps = np.logspace(1.0, np.log10(0.8 * d.ekev[-1]), 60)
    band = (eps >= 20) & (eps <= 100)
    for t, tag in ((1.5, "OnepFive"), (3.0, "ThreepZero")):
        it = int(np.argmin(np.abs(d.tr - t)))
        j = thin_target_photons(d, w, it, eps)
        macros[f"gammaLegacy{tag}"] = f"{-np.polyfit(np.log(eps[band]), np.log(j[band]), 1)[0]:.1f}"


def latex_sci(x: float) -> str:
    """1.5e-06 -> 1.5\\times10^{-6} (math mode)."""
    mant, exp = f"{x:.1e}".split("e")
    return f"{mant}\\times10^{{{int(exp)}}}"


def budget_macros(fixed: Path, legacy: Path, macros: dict[str, str]) -> None:
    b = read_budget(fixed)[-1]
    inj = b[2]
    macros["fracLostEmin"] = f"{100 * b[4] / inj:.1f}"
    macros["fracLostFoot"] = f"{100 * b[3] / inj:.2f}"
    macros["errMirrorRel"] = latex_sci(abs(b[5]) / inj)
    macros["errPitchRel"] = latex_sci(abs(b[6]) / inj)
    ledger = read_budget(fixed)
    macros["nNegativeFixed"] = f"{int(ledger[:, 8].max())}"
    macros["minPhiFixed"] = latex_sci(ledger[:, 7].min())
    macros["minPhiFixedTime"] = f"{ledger[np.argmin(ledger[:, 7]), 0]:.3f}"


def write_macros(macros: dict[str, str], out: Path) -> None:
    lines = ["% Generated by scripts/python/paper_figures.py; do not edit."]
    words = dict(zip("0123456789", ("Zero", "One", "Two", "Three", "Four",
                                     "Five", "Six", "Seven", "Eight", "Nine"), strict=True))
    for k, v in sorted(macros.items()):
        name = "".join(words.get(ch, ch) for ch in k if ch.isalnum())
        lines.append(f"\\newcommand{{\\{name}}}{{{v}}}")
    (out / "numbers.tex").write_text("\n".join(lines) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fixed", type=Path, required=True)
    ap.add_argument("--legacy", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=Path("paper"))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    fx = read_fkrplk_output(args.fixed / "fkrplk.out")
    lg = read_fkrplk_output(args.legacy / "fkrplk.out")
    macros: dict[str, str] = {}
    fig_population(fx, lg, args.out, macros)
    fig_contours(fx, args.out, (1.0, 3.0, 8.0))
    fig_spectra(fx, args.out, macros)
    legacy_gamma_macros(lg, macros)
    budget_macros(args.fixed, args.legacy, macros)
    write_macros(macros, args.out)
    for k, v in sorted(macros.items()):
        print(f"{k:24s} {v}")


if __name__ == "__main__":
    main()
