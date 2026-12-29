# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The rodded assembly study's steps, worths and verdict, without the engine."""

from dataclasses import replace
from pathlib import Path

import pytest

from tools.comparisons import rodded_study as study

GOOD = study.Solve(k_eff=1.0, converged=True, eigenvalue_change=1e-11, residual=1e-11)
REFERENCES = {"A16": study.Reference(1.0, 1e-4), "A16-AIC": study.Reference(0.97, 1e-4)}


def _solves(rodded: float) -> dict[tuple[str, str], study.Solve]:
    solves = {("A16", step): GOOD for step in study.STEPS}
    return solves | {("A16-AIC", step): replace(GOOD, k_eff=rodded) for step in study.STEPS}


def test_each_step_changes_only_what_it_names() -> None:
    middle = [study.source(step, 1, 1) for step in study.STEPS]
    beside = [study.source(step, 2, 1) for step in study.STEPS]
    assert middle == ["lattice", "sections", "run", "run"]
    assert beside == ["lattice", "lattice", "lattice", "run"]


def test_the_map_places_every_node_at_its_own_position() -> None:
    case = study.problem(Path("study.h5"), 21.5, "B24-AIC", "factors")
    reactor = case.reactor.reactor
    names = [c.library_composition for c in case.reactor.library.compositions]
    assert names[int(reactor.composition_map[0, 1, 2])] == "B24-AIC/21/lattice"
    assert names[int(reactor.composition_map[0, 2, 1])] == "B24-AIC/12/lattice"
    assert names[int(reactor.composition_map[0, 1, 1])] == "B24-AIC/11/run"


@pytest.mark.parametrize(("rodded", "passes"), [(0.9705, True), (0.971, False)])
def test_the_worth_of_the_last_step_decides(rodded: float, passes: bool) -> None:
    # The worth is 3093 pcm; 0.9705 misses it by 1.7 %, 0.971 by 3.4 %.
    lines, good = study.report(REFERENCES, _solves(rodded))
    assert good is passes
    assert any(line.startswith("| A16-AIC | 3093 ± 15 |") for line in lines)


def test_a_run_that_did_not_converge_fails_the_study() -> None:
    solves = _solves(0.97)
    solves["A16", "lattice"] = replace(GOOD, converged=False)
    lines, good = study.report(REFERENCES, solves)
    assert not good
    assert any("NOT all converged" in line for line in lines)
