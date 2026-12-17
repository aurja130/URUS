# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the closed-form critical boron reference table."""

from __future__ import annotations

import csv
import io
from dataclasses import replace

import pytest

from tools.references import critical_boron as cb


def _committed_rows() -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(cb.REFERENCE_CSV.read_text(encoding="utf-8"))))


def _case_from_row(row: dict[str, str]) -> cb.Case:
    medium = cb.Medium(
        d1_cm=float(row["d1_cm"]),
        d2_cm=float(row["d2_cm"]),
        sigma_a1_per_cm=float(row["sigma_a1_per_cm"]),
        sigma_s12_per_cm=float(row["sigma_s12_per_cm"]),
        nu_sigma_f1_per_cm=float(row["nu_sigma_f1_per_cm"]),
        nu_sigma_f2_per_cm=float(row["nu_sigma_f2_per_cm"]),
        sigma_a2_at_zero_per_cm=float(row["sigma_a2_at_zero_per_cm"]),
        sigma_a2_slope_per_cm_ppm=float(row["sigma_a2_slope_per_cm_ppm"]),
    )
    return cb.Case(
        name=row["case"],
        target_eigenvalue=float(row["target_eigenvalue"]),
        medium=medium,
        boron_axis_high_ppm=float(row["boron_axis_high_ppm"]),
        start_ppm=float(row["start_ppm"]),
    )


def test_committed_table_is_what_the_script_writes() -> None:
    assert cb.REFERENCE_CSV.read_text(encoding="utf-8") == cb.render_csv(cb.build_cases())


def test_table_round_trips_the_case_constants_exactly() -> None:
    rows = _committed_rows()
    assert [row["case"] for row in rows] == [case.name for case in cb.build_cases()]
    for row, case in zip(rows, cb.build_cases(), strict=True):
        assert _case_from_row(row) == case
        assert float(row["critical_boron_ppm"]) == cb.critical_boron(case)


def test_critical_boron_makes_the_infinite_medium_critical() -> None:
    for case in cb.build_cases():
        boron = cb.critical_boron(case)
        assert cb.k_infinity(case.medium, boron) == pytest.approx(
            case.target_eigenvalue, abs=1e-14
        ), case.name


def test_boron_worth_at_critical_boron_is_positive_everywhere() -> None:
    for case in cb.build_cases():
        assert cb.boron_worth(case.medium, cb.critical_boron(case)) > 0.0, case.name


def test_boron_worth_at_in_range_critical_boron_is_at_least_one_hundredth_per_ppm() -> None:
    for case in cb.build_cases():
        boron = cb.critical_boron(case)
        if not 0.0 <= boron <= case.boron_axis_high_ppm:
            continue
        assert cb.boron_worth(case.medium, boron) >= 1e-2, case.name


def test_critical_boron_lies_inside_the_axis_except_in_the_two_out_of_range_cases() -> None:
    for case in cb.build_cases():
        boron = cb.critical_boron(case)
        if case.name == "beyond_range":
            assert boron < 0.0
        elif case.name == "above_range":
            assert boron > case.boron_axis_high_ppm
        else:
            assert 0.0 < boron < case.boron_axis_high_ppm, case.name


def test_critical_boron_of_a_hand_medium() -> None:
    # Sigma_r1 = 0.5, nuSigma_f1 / Sigma_r1 = 0.4, Sigma_12 nuSigma_f2 = 0.12, a0 = 0.1, a1 = 0.2:
    # Sigma_a2* = 0.12 / (0.5 * 0.6) = 0.4, so C* = (0.4 - 0.1) / 0.2 = 1.5 ppm.
    medium = cb.Medium(
        d1_cm=1.0,
        d2_cm=0.5,
        sigma_a1_per_cm=0.3,
        sigma_s12_per_cm=0.2,
        nu_sigma_f1_per_cm=0.2,
        nu_sigma_f2_per_cm=0.6,
        sigma_a2_at_zero_per_cm=0.1,
        sigma_a2_slope_per_cm_ppm=0.2,
    )
    case = cb.Case("hand", 1.0, medium)
    assert cb.critical_boron(case) == pytest.approx(1.5, abs=1e-14)
    assert cb.k_infinity(medium, 1.5) == pytest.approx(1.0, abs=1e-14)


def test_replaced_target_moves_the_critical_boron() -> None:
    case = cb.build_cases()[0]
    lower = replace(case, target_eigenvalue=0.98)
    assert cb.critical_boron(lower) > cb.critical_boron(case)
