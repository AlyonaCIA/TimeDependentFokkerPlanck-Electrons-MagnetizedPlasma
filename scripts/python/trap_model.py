"""Bounce-averaged leaky-trap model for the parabolic loop of ``bfield.f``.

Weak-diffusion limit of HLP90 Eq. (2): trapped electrons bounce many times
per scattering time, so phi is constant along an orbit and depends on the
loop-top pitch cosine mu0 only. With B = B0 [1 + (rm - 1) s^2 / L^2] the
orbit integrals are elementary and the escape problem

    -(W f')' = lam w f  on (0, mu_c),  f(mu_c) = 0,
    W = mu0 sqrt(1 - mu0^2),  w = mu0 (2 - mu0^2) / (1 - mu0^2)^(3/2),

depends on the mirror ratio only through mu_c = sqrt(1 - 1/rm); L and the
density drop out. Mode n escapes at the rate lam_n / (beta^3 gamma^2) per
unit y = c t / lambda_0, and Coulomb losses (dE/dy = -1/beta) give the
survival factor [E (E' + 2) / (E' (E + 2))]^(lam_n / 2) from E' to E
(energies in m c^2). The model therefore fails where the bounce time is not
short compared with the scattering time, i.e. at low energy.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True)
class EscapeModes:
    """Eigenvalues lam_n and the source and number projections of each mode.

    A source uniform in mu0 at rate q per unit mu0 feeds mode n at q * p_n;
    mode amplitude a_n holds a_n * m_n electrons. sum(p * m) = mu_c.
    """

    mu_c: float
    lam: NDArray[np.float64]
    p: NDArray[np.float64]
    m: NDArray[np.float64]


def escape_modes(mu_c: float, n_modes: int = 40, n_cells: int = 1500) -> EscapeModes:
    """Finite-volume solution of the escape eigenproblem on (0, mu_c)."""
    if not 0.0 < mu_c < 1.0:
        raise ValueError(f"mu_c must lie in (0, 1), got {mu_c}")
    if n_modes > n_cells // 4:
        raise ValueError("n_modes must be well below n_cells")
    h = mu_c / n_cells
    x = (np.arange(n_cells) + 0.5) * h
    faces = np.arange(n_cells + 1) * h
    big_w = faces * np.sqrt(1.0 - faces**2)
    small_w = x * (2.0 - x**2) / (1.0 - x**2) ** 1.5
    # -(W f')' with zero flux at mu0 = 0 and f = 0 at mu0 = mu_c (half cell)
    diag = np.empty(n_cells)
    diag[:-1] = (big_w[:-2] + big_w[1:-1]) / h**2
    diag[-1] = (big_w[-2] + 2.0 * big_w[-1]) / h**2
    off = -big_w[1:-1] / h**2
    # symmetrise A f = lam diag(w) f with D = diag(w)^(-1/2)
    d = 1.0 / np.sqrt(small_w)
    a = np.diag(diag * d * d) + np.diag(off * d[:-1] * d[1:], 1) + np.diag(off * d[:-1] * d[1:], -1)
    lam, vec = np.linalg.eigh(a)
    lam, vec = lam[:n_modes], vec[:, :n_modes]
    f = vec * d[:, None] / np.sqrt(h)  # normalised: sum(w f^2) h = 1
    return EscapeModes(
        mu_c=mu_c,
        lam=lam,
        p=f.sum(axis=0) * h,
        m=(small_w[:, None] * f).sum(axis=0) * h,
    )


def collisional_range(eta: NDArray[np.float64]) -> NDArray[np.float64]:
    """R(E) = int_0^E beta dE = p - arctan p with p = gamma beta (E in m c^2)."""
    p = np.sqrt(eta * (eta + 2.0))
    return p - np.arctan(p)


def _inverse_range(eta_max: float) -> Callable[[NDArray[np.float64]], NDArray[np.float64]]:
    grid = np.logspace(-8, np.log10(eta_max), 20000)
    r = collisional_range(grid)

    def inv(rr: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.exp(np.interp(np.log(rr), np.log(r), np.log(grid), right=np.inf))

    return inv


def trapped_spectrum(
    eta: NDArray[np.float64],
    y: float,
    source_rate: Callable[[NDArray[np.float64]], NDArray[np.float64]],
    spectrum: Callable[[NDArray[np.float64]], NDArray[np.float64]],
    modes: EscapeModes,
    eta_max: float,
    n_quad: int = 2000,
) -> NDArray[np.float64]:
    """Trapped electrons per unit eta at time y in the half loop.

    The source injects ``source_rate(y') * spectrum(eta')`` electrons per unit
    y, eta and mu, isotropically at the loop top, for eta' <= eta_max.
    """
    inv = _inverse_range(eta_max * 1.01)
    r_eta = collisional_range(eta)
    beta = np.sqrt(eta * (eta + 2.0)) / (1.0 + eta)
    yq = np.linspace(0.0, y, n_quad + 1)
    wq = np.full(yq.shape, y / n_quad)
    wq[[0, -1]] *= 0.5
    out = np.zeros_like(eta)
    for yp, wp in zip(yq, wq, strict=True):
        rate = source_rate(np.asarray(yp))
        if rate <= 0.0:
            continue
        eta_p = inv(r_eta + (y - yp))
        ok = eta_p <= eta_max
        ep = eta_p[ok]
        beta_p = np.sqrt(ep * (ep + 2.0)) / (1.0 + ep)
        ratio = eta[ok] * (ep + 2.0) / (ep * (eta[ok] + 2.0))
        survive = (modes.p * modes.m)[None, :] * ratio[:, None] ** (0.5 * modes.lam[None, :])
        # factor 2: the |mu0| orbit is fed from mu = +mu0 and mu = -mu0
        out[ok] += wp * 2.0 * rate * spectrum(ep) * beta[ok] / beta_p * survive.sum(axis=1)
    return out
