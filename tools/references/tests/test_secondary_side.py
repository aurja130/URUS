# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the reference of the secondary side of the steam generators."""

from __future__ import annotations

import csv
import math
from dataclasses import replace
from functools import cache
from itertools import pairwise

import pytest

from tools.references import secondary_side as reference

CASES = tuple(reference.cases())


@cache
def _run(name: str) -> list[reference.State]:
    return reference.run(reference.cases()[name])


# ----- Water ----------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("temperature_k", "pressure_mpa", "volume", "enthalpy_kj", "energy_kj"),
    [
        (300.0, 3.0, 0.100215168e-2, 0.115331273e3, 0.112324818e3),
        (300.0, 80.0, 0.971180894e-3, 0.184142828e3, 0.106448356e3),
        (500.0, 3.0, 0.120241800e-2, 0.975542239e3, 0.971934985e3),
    ],
)
def test_region1_matches_if97_table5(
    temperature_k: float, pressure_mpa: float, volume: float, enthalpy_kj: float, energy_kj: float
) -> None:
    phase = reference.region1(1e6 * pressure_mpa, temperature_k)
    assert phase.volume == pytest.approx(volume, rel=1e-8)
    assert phase.enthalpy == pytest.approx(1e3 * enthalpy_kj, rel=1e-8)
    assert phase.energy == pytest.approx(1e3 * energy_kj, rel=1e-8)


@pytest.mark.parametrize(
    ("temperature_k", "pressure_mpa", "volume", "enthalpy_kj", "energy_kj"),
    [
        (300.0, 0.0035, 0.394913866e2, 0.254991145e4, 0.241169160e4),
        (700.0, 0.0035, 0.923015898e2, 0.333568375e4, 0.301262819e4),
        (700.0, 30.0, 0.542946619e-2, 0.263149474e4, 0.246861076e4),
    ],
)
def test_region2_matches_if97_table15(
    temperature_k: float, pressure_mpa: float, volume: float, enthalpy_kj: float, energy_kj: float
) -> None:
    phase = reference.region2(1e6 * pressure_mpa, temperature_k)
    assert phase.volume == pytest.approx(volume, rel=1e-8)
    assert phase.enthalpy == pytest.approx(1e3 * enthalpy_kj, rel=1e-8)
    assert phase.energy == pytest.approx(1e3 * energy_kj, rel=1e-8)


@pytest.mark.parametrize(
    ("temperature_k", "pressure_mpa"),
    [(300.0, 0.353658941e-2), (500.0, 0.263889776e1), (600.0, 0.123443146e2)],
)
def test_saturation_pressure_matches_if97_table35(
    temperature_k: float, pressure_mpa: float
) -> None:
    pressure = reference.saturated(temperature_k).pressure
    assert pressure == pytest.approx(1e6 * pressure_mpa, rel=1e-8)


@pytest.mark.parametrize("temperature_k", [320.0, 450.0, 500.0, 545.0, 570.0, 600.0])
def test_the_phases_fit_the_saturation_line(temperature_k: float) -> None:
    """Clausius-Clapeyron, where the three equations of IF97 must agree among themselves."""
    at = reference.saturated(temperature_k)
    above = reference.saturated(temperature_k + 0.01).pressure
    below = reference.saturated(temperature_k - 0.01).pressure
    evaporation = temperature_k * (at.steam.volume - at.liquid.volume) * (above - below) / 0.02
    assert at.steam.enthalpy - at.liquid.enthalpy == pytest.approx(evaporation, rel=2e-4)


# ----- The equations --------------------------------------------------------------------------


def _valve(valve: reference.Valve | None, pressure: float) -> float:
    if valve is None:
        return 0.0
    opening = valve.by_hand
    if opening is None:
        opening = (pressure - valve.shut_pa) / (valve.open_pa - valve.shut_pa)
        opening = min(max(opening, 0.0), 1.0)
    return valve.flow_kg_s * opening * pressure / valve.flow_pressure_pa


def _check_step(case: reference.Case, before: reference.State, after: reference.State) -> None:
    """TM Eqs. (17.14)-(17.18), written with their limits and not with branches."""
    dt = case.step_s
    full = 441.0
    feed_saturation = reference.saturated(case.feedwater_k).pressure
    for n, tubes in enumerate(case.tubes_k):
        t = after.temperature[n]
        at = reference.saturated(t)
        water, steam = at.liquid, at.steam
        m_w = after.water_mass[n]
        m_g = (166.0 - m_w * water.volume) / steam.volume
        assert m_w > 0.0
        assert m_g > 0.0
        assert after.pressure[n] == at.pressure
        assert after.water_volume[n] == pytest.approx(m_w * water.volume, rel=1e-14)
        assert after.mass[n] == pytest.approx(m_w + m_g, rel=1e-14)  # (17.14)
        assert after.energy[n] == pytest.approx(m_w * water.energy + m_g * steam.energy, rel=1e-14)

        out = after.steam[n] + after.valve[n]
        feed = after.feedwater[n]
        heat = sum(29.8e6 / len(tubes) * (cell - t) for cell in tubes)
        h_feed = reference.region1(max(before.pressure[n], feed_saturation), case.feedwater_k)
        gain = feed * h_feed.enthalpy - out * steam.enthalpy + heat
        assert after.heat[n] == pytest.approx(heat, rel=1e-13, abs=1e-3)
        stored = (after.mass[n] - before.mass[n]) / dt
        assert stored - (feed - out) == pytest.approx(0.0, abs=1e-10 * full)  # (17.15)
        stored = (after.energy[n] - before.energy[n]) / dt
        assert stored - gain == pytest.approx(0.0, abs=1e-10 * full * steam.enthalpy)

        volume = 99.8 + (52.0 - 99.8) * min(case.demand, 1.0)
        wanted = out + (volume / water.volume - m_w) / 120.0
        limited = min(max(wanted, 0.0), 1.4 * full)
        assert feed == pytest.approx(limited, abs=1e-10 * full)  # (17.16)

        assert after.steam[n] >= -1e-10 * full  # (17.17)
        assert t <= after.line_temperature * (1.0 + 1e-13)
        below = t < after.line_temperature * (1.0 - 1e-13)
        assert not below or abs(after.steam[n]) < 1e-10 * full
        assert after.valve[n] == pytest.approx(
            _valve(case.own_valve, at.pressure), abs=1e-10 * full
        )
    line_pressure = reference.saturated(after.line_temperature).pressure
    assert after.line_valve == pytest.approx(  # (17.18)
        _valve(case.line_valve, line_pressure), abs=1e-10 * full
    )
    drawn = case.demand * full * len(case.tubes_k) + after.line_valve
    assert math.fsum(after.steam) == pytest.approx(drawn, abs=1e-10 * full)
    assert max(after.temperature) == pytest.approx(after.line_temperature, rel=1e-13)


@pytest.mark.parametrize("name", CASES)
def test_every_step_satisfies_the_equations(name: str) -> None:
    case = reference.cases()[name]
    states = _run(name)
    assert len(states) == case.steps + 1
    for before, after in pairwise(states):
        _check_step(case, before, after)


@pytest.mark.parametrize("name", CASES)
def test_the_run_conserves_mass_and_energy(name: str) -> None:
    states = _run(name)
    _, mass_left, _, energy_left = reference.balance(reference.cases()[name], states)
    assert abs(mass_left) < 1e-12 * math.fsum(states[-1].mass)
    assert abs(energy_left) < 1e-12 * math.fsum(states[-1].energy)


def test_a_step_has_one_solution() -> None:
    dump = reference.cases()["dump"]
    two = replace(reference.cases()["two_unequal"], own_valve=None)
    for case in (dump, two):
        solutions = reference.Step(case, reference.start(case)).every_solution()
        assert len(solutions) == 1


# ----- What the cases are for -----------------------------------------------------------------


def test_the_colder_steam_generator_is_shut_off() -> None:
    last = _run("two_unequal")[-1]
    assert last.temperature[1] < last.line_temperature - 1.0
    assert last.steam[1] == pytest.approx(0.0, abs=1e-9)
    assert last.steam[0] == pytest.approx(0.5 * 441.0, rel=1e-12)


def test_a_demand_beyond_the_feedwater_empties_the_steam_generator() -> None:
    states = _run("demand_beyond_feedwater")
    for before, after in pairwise(states):
        assert after.feedwater[0] == pytest.approx(1.4 * 441.0, rel=1e-12)
        assert after.water_mass[0] < before.water_mass[0]


def test_a_shut_off_steam_generator_above_its_programme_takes_no_feedwater() -> None:
    for state in _run("no_load_start")[1:]:
        assert state.feedwater[1] == pytest.approx(0.0, abs=1e-9)
        assert state.feedwater[0] > 100.0


def test_two_steam_generators_share_the_line_and_their_relief_valves_open() -> None:
    states = _run("both_on_line")
    assert states[0].pressure[0] < 7.858e6 < states[1].pressure[0] < 8.168e6
    assert states[-1].pressure[0] > 8.168e6
    for state in states[1:]:
        assert state.temperature[0] == pytest.approx(state.temperature[1], rel=1e-13)
        assert min(state.steam) > 1.0
        assert min(state.valve) > 1.0


def test_hotter_steam_gives_its_heat_back_until_the_temperatures_meet() -> None:
    states = _run("heat_backwards")
    assert states[1].heat[0] < 0.0
    assert states[-1].temperature[0] == pytest.approx(500.0, abs=0.02)


def test_the_dump_opens_between_its_pressures() -> None:
    last = _run("dump")[-1]
    assert 7.63e6 < last.pressure[0] < 8.32e6
    assert 0.0 < last.line_valve < 176.4


# ----- The file -------------------------------------------------------------------------------


def test_committed_file_is_current() -> None:
    """The input and the layout exactly; numbers to what round-off in another libm may change."""
    comments: list[str] = []
    data: list[str] = []
    for line in reference.REFERENCE_CSV.read_text().splitlines():
        (comments if line.startswith("#") else data).append(line)
    assert comments == reference.header()
    committed = list(csv.DictReader(data))
    assert data[0] == ",".join(reference.CSV_COLUMNS)
    fresh_lines = [
        line
        for name, case in reference.cases().items()
        for line in reference.rows(name, case, _run(name))
    ]
    fresh = list(csv.DictReader([data[0], *fresh_lines]))
    assert len(committed) == len(fresh)
    for old, new in zip(committed, fresh, strict=True):
        for column in reference.CSV_COLUMNS[:3]:
            assert old[column] == new[column]
        for column in reference.CSV_COLUMNS[3:]:
            slack = 1e-2 if column == "heat_w" else 1e-8 if column.endswith("_kg_s") else 0.0
            assert float(old[column]) == pytest.approx(float(new[column]), rel=1e-11, abs=slack)
