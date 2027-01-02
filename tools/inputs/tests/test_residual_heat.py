# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The trains of residual heat removal against the approved data set (milestone 5 plan §3 5.4)."""

from __future__ import annotations

import pytest

from tools.inputs import plant as loop
from tools.inputs import residual_heat, second_plant, zion_plant
from tools.references.primary_loop import curve

PSI_PA = 6894.757
TRAIN = residual_heat.Train("hot_a", ("cold_a", "cold_b"))


def _second_with(train: residual_heat.Train) -> loop.Plant:
    return residual_heat.with_residual_heat_removal(second_plant.plant(3.0), {"train": train})


def _valve(plant: loop.Plant, name: str) -> loop.Valve:
    part = plant.components[name]
    assert isinstance(part, loop.Valve)
    return part


def _lost_psi(coefficient: float, area_m2: float, flow_kg_s: float) -> float:
    density = residual_heat.DENSITY_KG_M3
    return coefficient * (flow_kg_s / area_m2) ** 2 / (2.0 * density) / PSI_PA


def test_the_losses_are_those_of_wolf_creek() -> None:
    parts = _second_with(TRAIN).components
    flow = 1.87e6 * 0.45359237 / 3600.0  # lb/h
    for name, psi, share in (
        ("train_discharge", 7.0, 1.0),
        ("train_exchanger", 20.0, 1.0),
        ("train_valve", 36.0, 1.0),
        ("train_return_1", 84.0, 0.5),
    ):
        part = parts[name]
        assert isinstance(part, loop.Pipe | loop.Valve)
        lost = _lost_psi(part.loss_coefficient, part.flow_area_m2, share * flow)
        assert lost == pytest.approx(psi, rel=2e-3)


def test_the_pump_has_its_design_point_and_shutoff_head() -> None:
    pump = _second_with(TRAIN).components["train_pump"]
    assert isinstance(pump, loop.Pump)
    assert pump.rated_flow_m3_s == pytest.approx(3800 * 3.785411784e-3 / 60.0, rel=1e-3)
    assert pump.rated_head_m == pytest.approx(350 * 0.3048, rel=1e-3)
    assert curve(pump.head_curve, 1.0, 1.0) == pytest.approx(1.0)
    assert curve(pump.head_curve, 0.0, 1.0) == pytest.approx(1.195)
    assert pump.drives_core_flow == 0


@pytest.mark.parametrize("opening", [0.1, 0.5, 1.0])
def test_the_bypass_valve_keeps_the_flow_of_the_train(opening: float) -> None:
    beside = residual_heat.bypass_opening(opening)
    plant = _second_with(
        residual_heat.Train("hot_a", ("cold_a",), opening=opening, bypass_opening=beside)
    )
    exchanger = plant.components["train_exchanger"]
    assert isinstance(exchanger, loop.Pipe)
    valve = _valve(plant, "train_valve")
    past = _valve(plant, "train_bypass_valve")
    through = (exchanger.loss_coefficient + valve.loss_coefficient / opening**2) ** -0.5
    around = beside * past.loss_coefficient**-0.5
    whole = (exchanger.loss_coefficient + valve.loss_coefficient) ** -0.5
    assert through + around == pytest.approx(whole, rel=1e-12)


def test_a_train_out_of_service_is_shut() -> None:
    plant = _second_with(
        residual_heat.Train("hot_a", ("cold_a",), in_service=False, holds_temperature=True)
    )
    assert _valve(plant, "train_isolation").opening == 0.0
    assert _valve(plant, "train_valve").opening == 0.0
    assert _valve(plant, "train_valve").holds_temperature is None


def test_a_train_takes_its_size() -> None:
    whole, tenth = (
        _second_with(residual_heat.Train("hot_a", ("cold_a",), size=size)) for size in (1.0, 0.1)
    )
    name = "train_heat_exchanger"
    ratio = tenth.heat_connections[name].conductance_w_k or 0.0
    assert ratio == pytest.approx(0.1 * (whole.heat_connections[name].conductance_w_k or 0.0))
    large, small = (_valve(plant, "train_valve") for plant in (whole, tenth))
    assert small.flow_area_m2 == pytest.approx(0.1 * large.flow_area_m2)
    assert small.loss_coefficient == pytest.approx(large.loss_coefficient)


def test_the_trains_of_the_zion_plant_join_the_legs_of_wolf_creek() -> None:
    plant = residual_heat.with_residual_heat_removal(
        zion_plant.plant(3.6576), residual_heat.zion_trains()
    )
    joined = {(start.partition(".")[0], end.partition(".")[0]) for start, end in plant.connections}
    assert {("hot_leg_1", "rhr_1_suction"), ("hot_leg_4", "rhr_4_suction")} <= joined
    for train, legs in (("rhr_1", (1, 2)), ("rhr_4", (3, 4))):
        for number, leg in enumerate(legs, start=1):
            assert (f"{train}_return_{number}", f"cold_leg_{leg}") in joined


def test_the_bypass_as_a_pipe_loses_what_lies_between_the_plena() -> None:
    bypass = residual_heat.BypassPipe(850.0, 1.5, 1.1e5, 740.0)
    base = zion_plant.plant(3.6576)
    plant = residual_heat.with_bypass_pipe(base, 3.6576, bypass)
    pipe = plant.components["core_bypass"]
    assert isinstance(pipe, loop.Pipe)
    lost = pipe.loss_coefficient * (850.0 / 1.5) ** 2 / (2.0 * 740.0)
    assert lost == pytest.approx(1.1e5, rel=1e-12)
    assert plant.connections[len(base.connections) :] == (
        ("lower_plenum", "core_bypass.inlet"),
        ("core_bypass.outlet", "upper_plenum"),
    )
