# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the reference of the pressurizer with and without steam."""

from __future__ import annotations

import csv
import math
from functools import cache
from itertools import pairwise
from pathlib import Path

import pytest

from tools.references import full_pressurizer as reference
from tools.references.secondary_side import region1, region2

CASES = tuple(reference.cases())
VOLUME = 10.0
MASS_SLACK = 1e-8  # kg, of some 8e3
HEAT_SLACK = 1e-2  # J, of some 8e9


@cache
def _run(name: str) -> list[reference.State]:
    return reference.run(reference.cases()[name])


def _steam_volume(state: reference.State) -> float:
    if state.steam_mass == 0.0:
        return 0.0
    return state.steam_mass * reference.steam_volume(state.pressure, state.steam_enthalpy)


def _first(name: str, *, steam: bool) -> int:
    """The first step that ends with steam, or without."""
    return next(n for n, state in enumerate(_run(name)) if (state.steam_mass > 0.0) == steam)


# ----- Water ----------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("pressure_mpa", "temperature_k"),
    [(0.1, 372.755919), (1.0, 453.035632), (10.0, 584.149488)],
)
def test_saturation_temperature_matches_if97_table36(
    pressure_mpa: float, temperature_k: float
) -> None:
    assert reference.boiling(1e6 * pressure_mpa)[0] == pytest.approx(temperature_k, rel=2e-9)


@pytest.mark.parametrize("temperature_k", [300.0, 400.0, 498.0])
def test_water_volume_inverts_the_enthalpy(temperature_k: float) -> None:
    phase = region1(3.0e6, temperature_k)
    assert reference.water_volume(3.0e6, phase.enthalpy) == pytest.approx(phase.volume, rel=1e-14)


@pytest.mark.parametrize("temperature_k", [510.0, 700.0, 1000.0])
def test_steam_volume_inverts_the_enthalpy(temperature_k: float) -> None:
    phase = region2(3.0e6, temperature_k)
    assert reference.steam_volume(3.0e6, phase.enthalpy) == pytest.approx(phase.volume, rel=1e-13)


# ----- The equations --------------------------------------------------------------------------


def _valve(case: reference.Case, flows: reference.Flows, pressure: float) -> float:
    opening = flows.opening
    if opening is None:
        low, high = case.valve.shut_pa, case.valve.open_pa
        assert low is not None
        assert high is not None
        opening = min(max((pressure - low) / (high - low), 0.0), 1.0)
    return case.valve.capacity_kg_s * opening


def _check_with_steam(
    case: reference.Case,
    flows: reference.Flows,
    before: reference.State,
    after: reference.State,
) -> None:
    """TM Eqs. (17.4a), (17.4b): M_b and M_c from the masses, then what they are allowed to be."""
    dt, p = case.step_s, after.pressure
    at = reference.boiling(p)[1]
    h_f, h_g = at.liquid.enthalpy, at.steam.enthalpy
    donor = flows.surge_enthalpy if flows.surge > 0.0 else min(before.water_enthalpy, h_f)
    rise = p - before.pressure
    v_w = after.water_mass * reference.water_volume(p, after.water_enthalpy)
    v_s = VOLUME - v_w
    h_s = after.steam_enthalpy
    w_co = flows.spray * (h_f - flows.spray_enthalpy) / (h_s - h_f)
    w_v = _valve(case, flows, p)
    assert after.valve_steam == pytest.approx(w_v, rel=1e-14)
    assert after.valve_water == 0.0

    steam_heat = before.steam_mass * before.steam_enthalpy + v_s * rise
    condensate = max(0.0, (before.steam_mass * h_g - steam_heat) / (h_g - h_f))
    boiled = before.water_mass + dt * (flows.surge + flows.spray + w_co) + condensate
    boiled -= after.water_mass
    assert boiled > -MASS_SLACK
    if boiled > MASS_SLACK:
        assert after.water_enthalpy == pytest.approx(h_f, rel=1e-14)
    assert after.water_enthalpy <= h_f * (1.0 + 1e-14)
    assert h_s >= h_g * (1.0 - 1e-14)
    steam = before.steam_mass - dt * (w_co + w_v) + boiled - condensate
    assert after.steam_mass == pytest.approx(steam, abs=MASS_SLACK)

    heat = before.water_mass * before.water_enthalpy
    heat += dt * (flows.surge * donor + (flows.spray + w_co) * h_f + flows.heater)
    heat += condensate * h_f - boiled * h_g + v_w * rise
    found = after.water_mass * after.water_enthalpy
    assert found == pytest.approx(heat, abs=HEAT_SLACK)
    steam_heat += boiled * h_g - condensate * h_f - dt * (w_co + w_v) * h_s
    assert after.steam_mass * h_s == pytest.approx(steam_heat, abs=HEAT_SLACK)


def _check_without_steam(
    case: reference.Case,
    flows: reference.Flows,
    before: reference.State,
    after: reference.State,
) -> None:
    """TM Eq. (17.4e)."""
    dt, p = case.step_s, after.pressure
    at = reference.boiling(p)[1]
    h_f, h_g = at.liquid.enthalpy, at.steam.enthalpy
    donor = flows.surge_enthalpy if flows.surge > 0.0 else min(before.water_enthalpy, h_f)
    r_s, r_w = dt * after.valve_steam, dt * after.valve_water
    let_off = dt * _valve(case, flows, p)
    assert r_s + r_w == pytest.approx(let_off, rel=1e-13)

    # No work on steam that is gone at the end, no boiling where this is used with steam before.
    mass = before.mass + dt * (flows.surge + flows.spray)
    heat = before.enthalpy + VOLUME * (p - before.pressure)
    heat += dt * (flows.surge * donor + flows.spray * flows.spray_enthalpy + flows.heater)
    if before.steam_mass > 0.0:
        assert after.water_enthalpy < h_f
        h_s = max(before.steam_enthalpy, h_g)
        there = before.steam_mass * min(1.0, (before.steam_enthalpy - h_f) / (h_g - h_f))
        by_spray = dt * flows.spray * (h_f - flows.spray_enthalpy) / (h_s - h_f)
        left = max(0.0, there - by_spray)
        assert after.steam_mass == 0.0
    else:
        h_s = h_g
        left = max(0.0, (heat - mass * h_f) / (h_g - h_f))
    assert r_s == pytest.approx(min(left, let_off), abs=MASS_SLACK)
    mass -= r_s
    heat -= r_s * h_s
    if heat / mass <= h_f * (1.0 + 1e-15):
        boiled, h_w = 0.0, heat / mass
    else:
        boiled, h_w = (heat - mass * h_f) / (h_g - h_f), h_f
        assert after.steam_enthalpy == h_g
    assert after.steam_mass == pytest.approx(boiled, abs=MASS_SLACK)
    assert after.water_enthalpy == pytest.approx(h_w, rel=1e-13)
    assert after.water_mass == pytest.approx(mass - boiled - r_w, rel=1e-13)


@pytest.mark.parametrize("name", CASES)
def test_every_step_satisfies_the_equations(name: str) -> None:
    case = reference.cases()[name]
    states = _run(name)
    assert 20 <= len(states) - 1 <= 60
    for flows, (before, after) in zip(case.flows, pairwise(states), strict=True):
        if before.steam_mass > 0.0 and after.steam_mass > 0.0:
            assert _steam_volume(before) > 1e-9 * VOLUME
            _check_with_steam(case, flows, before, after)
        else:
            _check_without_steam(case, flows, before, after)


@pytest.mark.parametrize("name", CASES)
def test_the_contents_fill_the_vessel(name: str) -> None:
    for state in _run(name):
        water = state.water_mass * reference.water_volume(state.pressure, state.water_enthalpy)
        assert water + _steam_volume(state) == pytest.approx(VOLUME, rel=1e-12)


@pytest.mark.parametrize("name", CASES)
def test_the_run_conserves_mass_and_energy(name: str) -> None:
    states = _run(name)
    _, mass_left, _, energy_left = reference.balance(reference.cases()[name], states)
    assert abs(mass_left) < 1e-12 * states[-1].mass
    assert abs(energy_left) < 1e-12 * states[-1].enthalpy


@pytest.mark.parametrize("name", CASES)
def test_the_steps_where_steam_comes_or_goes_have_one_solution(name: str) -> None:
    case = reference.cases()[name]
    for flows, (before, after) in zip(case.flows, pairwise(_run(name)), strict=True):
        if (before.steam_mass > 0.0) != (after.steam_mass > 0.0):
            (only,) = reference.Step(case, flows, before).every_solution(100)
            assert only.pressure == pytest.approx(after.pressure, rel=1e-11)


# ----- What the cases are for -----------------------------------------------------------------


def test_water_added_raises_the_pressure_of_a_full_vessel() -> None:
    states = _run("water_added")
    assert all(state.steam_mass == 0.0 for state in states)
    assert all(after.pressure > before.pressure for before, after in pairwise(states))
    assert states[-1].pressure - states[0].pressure > 2e6


def test_the_first_steam_forms_and_grows() -> None:
    states = _run("first_steam")
    first = _first("first_steam", steam=True)
    assert 15 <= first <= 25
    volumes = [_steam_volume(state) for state in states[first:]]
    assert all(after > before for before, after in pairwise(volumes))
    assert volumes[-1] >= 0.5
    assert all(1e6 < state.pressure < 6e6 for state in states)
    last = states[-1]
    assert last.steam_enthalpy > reference.boiling(last.pressure)[1].steam.enthalpy + 1e3


def test_the_spray_takes_the_last_steam() -> None:
    states = _run("collapse")
    gone = _first("collapse", steam=False)
    assert 20 <= gone <= 40
    assert reference.cases()["collapse"].flows[gone - 1].spray > 0.0
    assert all(state.steam_mass == 0.0 for state in states[gone:])
    assert max(state.pressure for state in states) < 1.5e7


def test_the_relief_valve_settles_passing_water() -> None:
    states = _run("valve_passes_water")
    last = states[-1]
    assert 3.0e6 < last.pressure < 3.5e6
    assert last.pressure == pytest.approx(states[-2].pressure, rel=1e-5)
    assert last.valve_steam == 0.0
    assert last.valve_water == pytest.approx(8.0, rel=0.05)


def test_the_valve_takes_the_last_steam_and_then_water() -> None:
    states = _run("valve_takes_the_last_steam")
    gone = _first("valve_takes_the_last_steam", steam=False)
    assert 1e-4 * VOLUME < _steam_volume(states[gone - 1]) < 2e-3 * VOLUME
    assert states[gone].valve_steam > 0.0
    assert states[gone].valve_water > 0.0
    for state in states[gone + 1 :]:
        assert state.valve_steam == 0.0
        assert state.valve_water == 12.0


def test_the_water_flashes_through_the_valve() -> None:
    states = _run("flash_through_the_valve")
    assert states[0].steam_mass == 0.0
    assert _first("flash_through_the_valve", steam=True) < 20
    assert all(after.pressure < before.pressure for before, after in pairwise(states))
    last = states[-1]
    assert last.valve_steam == 5.0
    assert last.water_enthalpy == pytest.approx(
        reference.boiling(last.pressure)[1].liquid.enthalpy, rel=1e-14
    )


def test_squeezed_steam_is_superheated_and_then_saturated() -> None:
    states = _run("squeezed")
    excess = [s.steam_enthalpy - reference.boiling(s.pressure)[1].steam.enthalpy for s in states]
    below = [reference.boiling(s.pressure)[1].liquid.enthalpy - s.water_enthalpy for s in states]
    assert excess[20] > 1e5
    assert any(e < 1e-3 and b > 1e3 for e, b in zip(excess[21:], below[21:], strict=True))
    assert below[-1] < 1e-3


# ----- The file -------------------------------------------------------------------------------


def test_main_writes_the_same_bytes_twice(tmp_path: Path) -> None:
    one, two = tmp_path / "one.csv", tmp_path / "two.csv"
    assert reference.main([str(one)]) == 0
    assert reference.main([str(two)]) == 0
    assert one.read_bytes() == two.read_bytes()


def test_committed_file_is_current() -> None:
    """The input and the layout exactly; numbers to what round-off in another libm may change."""
    lines = reference.REFERENCE_CSV.read_text().splitlines()
    data = [line for line in lines if not line.startswith("#")]
    assert lines[: len(lines) - len(data)] == reference.header()
    assert data[0] == ",".join(reference.CSV_COLUMNS)
    fresh_lines = [
        line
        for name, case in reference.cases().items()
        for line in reference.rows(name, case, _run(name))
    ]
    committed = list(csv.DictReader(data))
    fresh = list(csv.DictReader([data[0], *fresh_lines]))
    assert len(committed) == len(fresh)
    for old, new in zip(committed, fresh, strict=True):
        for column in reference.CSV_COLUMNS[:9]:
            assert old[column] == new[column]
        for column in reference.CSV_COLUMNS[9:]:
            assert math.isfinite(float(old[column]))
            assert float(old[column]) == pytest.approx(float(new[column]), rel=1e-10, abs=1e-9)
