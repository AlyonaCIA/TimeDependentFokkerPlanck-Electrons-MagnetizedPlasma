"""Tests for the bounce-averaged leaky-trap model."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "python"))

from trap_model import collisional_range, escape_modes, trapped_spectrum  # noqa: E402

J01 = 2.404825557695773  # first zero of J0


def test_small_loss_cone_reduces_to_bessel() -> None:
    # W -> mu0, w -> 2 mu0 for mu0 << 1: lam_1 -> j01^2 / (2 mu_c^2)
    mu_c = 0.01
    lam1 = escape_modes(mu_c, n_modes=2, n_cells=1000).lam[0]
    assert lam1 == pytest.approx(J01**2 / (2 * mu_c**2), rel=1e-3)


def test_mode_projections_sum_to_trapped_fraction() -> None:
    modes = escape_modes(np.sqrt(0.5), n_modes=300, n_cells=1500)
    assert np.sum(modes.p * modes.m) == pytest.approx(np.sqrt(0.5), rel=2e-3)


def test_mirror_ratio_two_eigenvalue_is_grid_converged() -> None:
    coarse = escape_modes(np.sqrt(0.5), n_modes=3, n_cells=750).lam
    fine = escape_modes(np.sqrt(0.5), n_modes=3, n_cells=3000).lam
    np.testing.assert_allclose(coarse, fine, rtol=1e-4)


def test_range_is_integral_of_beta() -> None:
    eta = np.linspace(1e-2, 20.0, 200001)
    beta = np.sqrt(eta * (eta + 2.0)) / (1.0 + eta)
    numeric = collisional_range(eta[0]) + np.concatenate(
        ([0.0], np.cumsum(0.5 * (beta[1:] + beta[:-1]) * np.diff(eta)))
    )
    np.testing.assert_allclose(collisional_range(eta), numeric, rtol=1e-6)


def test_single_mode_matches_direct_integration() -> None:
    # One injection at y = 0 of electrons at eta0; integrate dE/dy = -1/beta
    # and dN/dy = -lam N / (beta^3 gamma^2) with small steps.
    lam, eta0, y_end = 4.0, 0.3, 0.05
    eta, n, dy = eta0, 1.0, 1e-6
    for _ in range(int(y_end / dy)):
        g = 1.0 + eta
        b = np.sqrt(1.0 - 1.0 / g**2)
        n -= dy * lam * n / (b**3 * g**2)
        eta -= dy / b
    closed = (eta * (eta0 + 2.0) / (eta0 * (eta + 2.0))) ** (lam / 2)
    assert n == pytest.approx(closed, rel=1e-4)


def test_no_source_gives_no_electrons() -> None:
    modes = escape_modes(np.sqrt(0.5), n_modes=5, n_cells=500)
    eta = np.logspace(-1.5, 1.0, 20)
    out = trapped_spectrum(
        eta, 0.1, lambda y: np.zeros_like(y), lambda e: e**-5, modes, eta_max=19.6
    )
    assert np.all(out == 0.0)


@pytest.mark.parametrize("mu_c", [0.0, 1.0, -0.2])
def test_rejects_loss_cone_outside_unit_interval(mu_c: float) -> None:
    with pytest.raises(ValueError, match="mu_c"):
        escape_modes(mu_c)
