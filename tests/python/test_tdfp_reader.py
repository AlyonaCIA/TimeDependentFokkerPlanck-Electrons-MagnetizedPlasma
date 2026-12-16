"""Round trip of the fkrplk output format through ``read_fkrplk_output``."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "python"))
from tdfp_reader import read_fkrplk_output  # noqa: E402


def write_fortran_like(path: Path, values: list[float], per_line: int = 6) -> None:
    lines = ["  5.90340E-004  1.05070E+001  3.54204E-005  1.00000E+011", "    2    1    1    1"]
    for i in range(0, len(values), per_line):
        lines.append("".join(f"{v:14.5E}" for v in values[i : i + per_line]))
    path.write_text("\n".join(lines) + "\n")


def test_round_trip_with_three_digit_exponents(tmp_path: Path) -> None:
    newr, nmu, ntau, ntr = 2, 1, 1, 1
    n_amu = 2 * nmu + 1
    chunk = (newr + 1) * n_amu * (ntau + 1)
    rng = np.random.default_rng(0)
    phi = 10.0 ** rng.uniform(-200, 0, size=(ntr + 1, chunk))
    grids = [10.0, 20.0, 40.0, -1.0, 0.0, 1.0, 1e-3, 1e-3, 1e9, 100.0, 200.0]
    body: list[float] = list(grids)
    for itr in range(ntr + 1):
        body += [float(itr), float(10 * itr)] + list(phi[itr])
    out = tmp_path / "fkrplk.out"
    write_fortran_like(out, body)

    d = read_fkrplk_output(out)

    assert (d.newr, d.nmu, d.ntau, d.ntr) == (newr, nmu, ntau, ntr)
    np.testing.assert_allclose(d.ekev, [10.0, 20.0, 40.0])
    np.testing.assert_allclose(d.pad, [180.0, 90.0, 0.0])
    np.testing.assert_allclose(d.tr, [0.0, 1.0])
    np.testing.assert_allclose(d.phi.reshape(ntr + 1, -1), phi, rtol=1e-5)


def test_truncated_file_keeps_complete_snapshots(tmp_path: Path) -> None:
    grids = [10.0, 20.0, 40.0, -1.0, 0.0, 1.0, 1e-3, 1e-3, 1e9, 100.0, 200.0]
    snap = [0.0, 0.0] + [1.0] * 18
    out = tmp_path / "fkrplk.out"
    write_fortran_like(out, grids + snap + snap[:7])

    d = read_fkrplk_output(out)

    assert d.phi.shape[0] == 1
    assert d.ntr == 0


def test_missing_file_raises(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        read_fkrplk_output(tmp_path / "absent.out")
