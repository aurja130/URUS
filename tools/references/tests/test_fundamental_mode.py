# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the independent fundamental-mode CMFD reference and its committed table."""

from __future__ import annotations

import csv
from functools import cache
from typing import Final, cast

import numpy as np
import pytest

from tools.references import fundamental_mode as fm

REFERENCE_TOLERANCE = 1.0e-12
REFLECTIVE_FACES: Final = ((0.0, 0.0), (0.0, 0.0), (0.0, 0.0))


@cache
def _large_grid_modes() -> fm.Modes:
    """The E1 modes, computed once for the tests that need them (about one second)."""
    return fm.large_grid_modes()


def _dense_dominant(grid: fm.Grid) -> float:
    """The largest real eigenvalue of M^-1 F by dense algebra (small grids only)."""
    m, f = fm.assemble(grid)
    # scipy's sparse arrays are not fully typed; the dense check is the independent oracle.
    operator = np.linalg.solve(
        cast(fm.Array, m.toarray()),  # pyright: ignore[reportUnknownMemberType]
        cast(fm.Array, f.toarray()),  # pyright: ignore[reportUnknownMemberType]
    )
    return float(np.max(np.linalg.eigvals(operator).real))


def test_homogeneous_reflective_box_reproduces_k_infinity() -> None:
    """All faces reflective, one material: the flat flux is the mode and k is the closed form
    k_inf = (nuSigma_f1 Sigma_r2 + nuSigma_f2 Sigma_12) / (Sigma_r1 Sigma_r2)."""
    removal = (0.026, 0.08)
    down_scatter = 0.017
    nu_fission = (0.0065, 0.12)
    material = fm.Material(
        diffusion_cm=(1.4, 0.4),
        removal_per_cm=removal,
        down_scatter_per_cm=down_scatter,
        nu_fission_per_cm=nu_fission,
    )
    grid = fm.Grid(
        widths_cm=(np.array([2.0, 3.0]), np.array([1.5, 2.5, 1.0]), np.array([4.0, 1.0])),
        composition=np.zeros((2, 3, 2), dtype=np.int64),
        albedos=REFLECTIVE_FACES,
        materials=(material,),
    )
    expected = (nu_fission[0] * removal[1] + nu_fission[1] * down_scatter) / (
        removal[0] * removal[1]
    )
    assert _dense_dominant(grid) == pytest.approx(expected, rel=REFERENCE_TOLERANCE, abs=0.0)


@pytest.mark.parametrize(
    ("temperature_k", "boron_ppm", "i_t", "i_b"),
    [(600.0, 0.0, 0, 0), (600.0, 1000.0, 0, 1), (900.0, 0.0, 1, 0), (900.0, 1000.0, 1, 1)],
)
def test_interpolation_at_a_table_corner_is_the_corner_value(
    temperature_k: float, boron_ppm: float, i_t: int, i_b: int
) -> None:
    """At a corner of the table the multilinear interpolation returns the table value, which is
    base (1 + 0.01 s) with s = 2 i_T + i_B (fixture library, make_valid_fixture)."""
    state = 2 * i_t + i_b
    for base in (1.4, 0.009, 0.0065):
        expected = base * (1.0 + 0.01 * state)
        assert fm.interpolated(base, temperature_k, boron_ppm) == pytest.approx(
            expected, rel=REFERENCE_TOLERANCE, abs=0.0
        )
        transport_corner = 1.0 / (3.0 * base * (1.0 + 0.01 * state))
        assert fm.interpolated_diffusion(base, temperature_k, boron_ppm) == pytest.approx(
            1.0 / (3.0 * transport_corner), rel=REFERENCE_TOLERANCE, abs=0.0
        )


def test_interpolation_coordinates_map_the_axes_to_the_unit_square() -> None:
    """sqrt(T_D) is the temperature coordinate (TM Eq. (7.1)); boron is linear."""
    assert fm.interpolation_coordinates(600.0, 0.0) == pytest.approx((0.0, 0.0), abs=1e-15)
    assert fm.interpolation_coordinates(900.0, 1000.0) == pytest.approx((1.0, 1.0), abs=1e-15)
    t_temperature, t_boron = fm.interpolation_coordinates(750.0, 500.0)
    assert t_temperature == pytest.approx(
        (np.sqrt(750.0) - np.sqrt(600.0)) / (np.sqrt(900.0) - np.sqrt(600.0)), rel=1e-15
    )
    assert t_boron == pytest.approx(0.5, abs=1e-15)


def test_mode_zero_eigenvector_is_positive() -> None:
    """The fundamental eigenvector has one sign, and the ARPACK vector agrees."""
    modes = _large_grid_modes()
    assert modes.mode0.shape == (2272,)
    assert bool(np.all(modes.mode0 > 0.0))
    assert modes.mode0_positive
    assert modes.arpack_mode0_non_positive == 0


def test_committed_table_matches_a_fresh_run() -> None:
    """The committed CSV holds the modes 0..5 of a fresh run, and the harmonic 1.1148782200 is
    mode 1 of it."""
    modes = _large_grid_modes()
    with fm.REFERENCE_CSV.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle)
        assert next(reader) == ["case", "mode", "k_eff"]
        rows = list(reader)
    assert [row[0] for row in rows] == [fm.CASE_NAME] * fm.MODE_COUNT
    assert [int(row[1]) for row in rows] == list(range(fm.MODE_COUNT))
    committed = [float(row[2]) for row in rows]
    assert committed == pytest.approx(list(modes.k_eff), rel=0.0, abs=REFERENCE_TOLERANCE)
    assert committed[0] > committed[1] > committed[-1]
    assert fm.harmonic_mode(modes) == 1
