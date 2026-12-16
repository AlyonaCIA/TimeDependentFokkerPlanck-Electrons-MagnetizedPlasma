"""Electron-ion bremsstrahlung cross-sections, differential in photon energy.

Both return d sigma / d eps in cm^2 keV^-1 for a hydrogen target (Z = 1),
with electron kinetic energy E and photon energy eps in keV; zero where
eps >= E. Neither includes the Elwert factor, which matters only near the
tip eps -> E.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

MC2_KEV = 510.99895
R0_CM = 2.8179403262e-13
ALPHA = 7.2973525693e-3


def bethe_heitler_nonrel(eps: ArrayLike, e_kin: ArrayLike) -> NDArray[np.float64]:
    """Non-relativistic Bethe-Heitler cross-section (Brown 1971, Eq. 6)."""
    eps_a, e_a = np.broadcast_arrays(np.asarray(eps, float), np.asarray(e_kin, float))
    out = np.zeros(eps_a.shape)
    ok = (eps_a > 0) & (eps_a < e_a)
    s = np.sqrt(1.0 - eps_a[ok] / e_a[ok])
    out[ok] = (
        8.0 / 3.0 * ALPHA * R0_CM**2 * MC2_KEV / (eps_a[ok] * e_a[ok])
        * np.log((1.0 + s) / (1.0 - s))
    )
    return out


def bethe_heitler_3bn(eps: ArrayLike, e_kin: ArrayLike) -> NDArray[np.float64]:
    """Relativistic Bethe-Heitler cross-section, Koch & Motz (1959) formula 3BN."""
    eps_a, e_a = np.broadcast_arrays(np.asarray(eps, float), np.asarray(e_kin, float))
    out = np.zeros(eps_a.shape)
    ok = (eps_a > 0) & (eps_a < e_a)
    k = eps_a[ok] / MC2_KEV
    g0 = 1.0 + e_a[ok] / MC2_KEV  # total energies and momenta in m c^2, m c
    g = g0 - k
    p0 = np.sqrt(g0**2 - 1.0)
    p = np.sqrt(g**2 - 1.0)
    big_l = 2.0 * np.log((g0 * g + p0 * p - 1.0) / k)
    e0 = np.log((g0 + p0) / (g0 - p0))
    e1 = np.log((g + p) / (g - p))
    bracket = (
        4.0 / 3.0
        - 2.0 * g0 * g * (p**2 + p0**2) / (p**2 * p0**2)
        + e0 * g / p0**3
        + e1 * g0 / p**3
        - e1 * e0 / (p0 * p)
        + big_l
        * (
            8.0 * g0 * g / (3.0 * p0 * p)
            + k**2 * (g0**2 * g**2 + p0**2 * p**2) / (p0**3 * p**3)
            + k / (2.0 * p0 * p)
            * (
                e0 * (g0 * g + p0**2) / p0**3
                - e1 * (g0 * g + p**2) / p**3
                + 2.0 * k * g0 * g / (p**2 * p0**2)
            )
        )
    )
    out[ok] = ALPHA * R0_CM**2 / eps_a[ok] * (p / p0) * bracket
    return out
