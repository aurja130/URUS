# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the infinite-medium kinetics reference table."""

from __future__ import annotations

import csv
import math

import pytest

from tools.references import infinite_medium_kinetics as kinetics


def _rows(table: str) -> list[dict[str, str]]:
    with kinetics.REFERENCE_CSV.open(encoding="utf-8", newline="") as file:
        return [row for row in csv.DictReader(file) if row["table"] == table]


def test_committed_weights_are_what_the_script_gives() -> None:
    rows = _rows("weights")
    assert len(rows) == len(kinetics.WEIGHT_EXPONENTS) * len(kinetics.WEIGHT_RATIOS)
    for row in rows:
        weights = kinetics.precursor_weights(float(row["x"]), float(row["ratio"]))
        assert weights == tuple(float(row[c]) for c in ("before_previous", "previous", "current"))


def test_committed_transients_are_what_the_script_gives() -> None:
    rows = _rows("transient")
    assert [row["case"] for row in rows] == [case[0] for case in kinetics.CASES]
    for row, (_, dollars, ramp_s, end_s) in zip(rows, kinetics.CASES, strict=True):
        change = kinetics.boron_change(dollars)
        assert float(row["boron_change_ppm"]) == change
        # Radau's last digits depend on the BLAS, its error does not.
        assert float(row["power_ratio"]) == pytest.approx(
            kinetics.power_ratio(change, ramp_s, end_s), rel=1.0e-9
        )


@pytest.mark.parametrize("row", _rows("weights"))
def test_weights_carry_a_constant_source_exactly(row: dict[str, str]) -> None:
    # A constant source emits 1 - e^-x of its equilibrium.
    total = math.fsum(float(row[c]) for c in ("before_previous", "previous", "current"))
    assert total == pytest.approx(-math.expm1(-float(row["x"])), rel=1.0e-14)


def test_the_boron_changes_give_the_stated_reactivity() -> None:
    start = kinetics.k_infinity(kinetics.START_BORON_PPM)
    for _, dollars, _, _ in kinetics.CASES:
        k = kinetics.k_infinity(kinetics.START_BORON_PPM + kinetics.boron_change(dollars))
        assert 1.0 - start / k == pytest.approx(dollars * kinetics.BETA, rel=1.0e-11)
