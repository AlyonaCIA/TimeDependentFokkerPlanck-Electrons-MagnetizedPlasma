"""Tests for the bremsstrahlung cross-sections against their known limits."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "python"))

from bremsstrahlung import (  # noqa: E402
    ALPHA,
    MC2_KEV,
    R0_CM,
    bethe_heitler_3bn,
    bethe_heitler_nonrel,
)


@pytest.mark.parametrize("ratio", [0.05, 0.3, 0.7, 0.95])
def test_3bn_reduces_to_nonrelativistic_formula(ratio: float) -> None:
    e_kin = 1.0  # keV, beta ~ 0.06
    assert bethe_heitler_3bn(ratio * e_kin, e_kin) == pytest.approx(
        bethe_heitler_nonrel(ratio * e_kin, e_kin), rel=3e-3
    )


@pytest.mark.parametrize("ratio", [0.1, 0.5, 0.9])
def test_3bn_reduces_to_ultrarelativistic_formula(ratio: float) -> None:
    g0 = 1.0e4
    k = ratio * g0
    g = g0 - k
    ultra = (
        4 * ALPHA * R0_CM**2 / (k * MC2_KEV)
        * (1 + (g / g0) ** 2 - 2 / 3 * g / g0)
        * (np.log(2 * g0 * g / k) - 0.5)
    )
    assert bethe_heitler_3bn(k * MC2_KEV, (g0 - 1) * MC2_KEV) == pytest.approx(ultra, rel=1e-5)


def test_zero_above_kinematic_limit_and_for_nonpositive_photon_energy() -> None:
    eps = np.array([-1.0, 0.0, 100.0, 150.0])
    for sigma in (bethe_heitler_3bn, bethe_heitler_nonrel):
        out = sigma(eps, 100.0)
        assert np.all(out[[0, 1, 2, 3]] == 0.0)


def test_cross_sections_are_positive_below_the_limit() -> None:
    e_kin = np.logspace(1, 4, 30)
    for frac in (0.01, 0.5, 0.99):
        assert np.all(bethe_heitler_3bn(frac * e_kin, e_kin) > 0.0)
        assert np.all(bethe_heitler_nonrel(frac * e_kin, e_kin) > 0.0)
