# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The ROCOM inlet maps: their shape, and their agreement with the loop flows they came from."""

from __future__ import annotations

import math

import pytest

from tools.references import rocom


def test_every_run_has_one_share_per_core_position() -> None:
    assert len(rocom.positions()) == 193
    for run in rocom.FLOWS:
        assert len(rocom.shares(run)) == 193


def test_shares_are_percentages() -> None:
    for run in rocom.FLOWS:
        assert all(0.0 <= share <= 100.0 for share in rocom.shares(run))


@pytest.mark.parametrize("run", list(rocom.FLOWS))
def test_mean_share_of_loop_one_follows_its_flow_share(run: str) -> None:
    flows = rocom.FLOWS[run]
    flow_share = 100.0 * flows[0] / sum(flows)
    mean_share = sum(rocom.shares(run)) / 193
    assert math.isclose(mean_share, flow_share, abs_tol=4.0)  # the maps are read by eye


def test_positions_are_centred_on_the_core() -> None:
    points = rocom.positions()
    assert math.isclose(sum(x for x, _ in points), 0.0, abs_tol=1e-9)
    assert math.isclose(sum(y for _, y in points), 0.0, abs_tol=1e-9)


def test_committed_file_is_current() -> None:
    lines = rocom.REFERENCE_CSV.read_text().splitlines()
    assert lines[0] == ",".join(rocom.CSV_COLUMNS)
    assert lines[1:] == [",".join(map(str, row)) for row in rocom.rows()]
