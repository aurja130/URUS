# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the coolant channel reference: IAPWS tables, closures, and channel balances."""

from __future__ import annotations

import csv
from collections import defaultdict

import pytest

from tools.references import coolant_channel as cc


@pytest.fixture(scope="module")
def committed() -> dict[str, dict[str, dict[int, float]]]:
    table: dict[str, dict[str, dict[int, float]]] = defaultdict(lambda: defaultdict(dict))
    with cc.REFERENCE_CSV.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            table[row["case"]][row["quantity"]][int(row["index"])] = float(row["value"])
    return table


def _series(case: dict[str, dict[int, float]], quantity: str) -> list[float]:
    values = case[quantity]
    return [values[i] for i in range(len(values))]


@pytest.mark.parametrize(
    ("pressure_pa", "temperature_k", "enthalpy_kj_per_kg", "specific_volume_m3_per_kg"),
    [
        (3.0e6, 300.0, 115.331273, 0.100215168e-2),
        (80.0e6, 300.0, 184.142828, 0.971180894e-3),
        (3.0e6, 500.0, 975.542239, 0.120241800e-2),
    ],
)
def test_region1_matches_iapws_table5(
    pressure_pa: float,
    temperature_k: float,
    enthalpy_kj_per_kg: float,
    specific_volume_m3_per_kg: float,
) -> None:
    assert cc.region1_enthalpy(pressure_pa, temperature_k) == pytest.approx(
        1.0e3 * enthalpy_kj_per_kg, abs=5e-4
    )
    assert 1.0 / cc.region1_density(pressure_pa, temperature_k) == pytest.approx(
        specific_volume_m3_per_kg, rel=1e-8
    )


@pytest.mark.parametrize(
    ("pressure_pa", "temperature_k"),
    [(3.0e6, 391.798509), (80.0e6, 378.108626), (80.0e6, 611.041229)],
)
def test_temperature_ph_inverts_enthalpy(pressure_pa: float, temperature_k: float) -> None:
    enthalpy_j_per_kg = cc.region1_enthalpy(pressure_pa, temperature_k)
    assert cc.temperature_ph(pressure_pa, enthalpy_j_per_kg) == pytest.approx(
        temperature_k, abs=1e-10
    )


@pytest.mark.parametrize(
    ("temperature_k", "pressure_mpa"),
    [(300.0, 0.353658941e-2), (500.0, 0.263889776e1), (600.0, 0.123443146e2)],
)
def test_saturation_pressure_matches_iapws_table35(
    temperature_k: float, pressure_mpa: float
) -> None:
    assert cc.saturation_pressure_pa(temperature_k) == pytest.approx(1.0e6 * pressure_mpa, rel=1e-8)


@pytest.mark.parametrize(
    ("temperature_k", "density_kg_per_m3", "viscosity_upa_s"),
    [
        (298.15, 998.0, 889.735100),
        (298.15, 1200.0, 1437.649467),
        (433.15, 1000.0, 217.685358),
        (873.15, 100.0, 35.802262),
        (1173.15, 400.0, 64.154608),
    ],
)
def test_viscosity_matches_iapws_table4(
    temperature_k: float, density_kg_per_m3: float, viscosity_upa_s: float
) -> None:
    assert cc.viscosity_pa_s(temperature_k, density_kg_per_m3) == pytest.approx(
        1.0e-6 * viscosity_upa_s, rel=1e-8
    )


def test_friction_is_laminar_at_low_reynolds() -> None:
    f, out_of_range = cc.darcy_friction(1000.0, cc.FRICTION_A, cc.FRICTION_B)
    assert f == pytest.approx(64.0 / 1000.0, rel=1e-12)
    assert not out_of_range


def test_friction_turbulent_value_and_range_flag() -> None:
    f, out_of_range = cc.darcy_friction(1.0e4, cc.FRICTION_A, cc.FRICTION_B)
    assert f == pytest.approx(0.184 * 1.0e4 ** (-0.2), rel=1e-12)
    assert not out_of_range
    _, flagged = cc.darcy_friction(4.5e5, cc.FRICTION_A, cc.FRICTION_B)
    assert flagged


def test_dittus_boelter_flag_switches_above_2100() -> None:
    _, in_range_at_limit = cc.dittus_boelter(2100.0, 0.9, 0.55, 0.01222)
    _, in_range_above = cc.dittus_boelter(2100.5, 0.9, 0.55, 0.01222)
    assert not in_range_at_limit
    assert in_range_above


def test_thom_pressure_flag_at_psi_bounds() -> None:
    assert not cc.thom_out_of_range(cc.THOM_MIN_PA)
    assert cc.thom_out_of_range(cc.THOM_MIN_PA - 1.0)
    assert not cc.thom_out_of_range(cc.THOM_MAX_PA)
    assert cc.thom_out_of_range(cc.THOM_MAX_PA + 1.0)


def test_wall_temperature_nucleate_branch_takes_minimum() -> None:
    p_pa = cc.PRESSURE_OUT_PA
    t_sat = cc.saturation_temperature_k(p_pa)
    state = cc.wall_temperature(2.0e6, 600.0, t_sat, p_pa, 4.5e5, 0.9, 0.55, 0.01222)
    t_nucleate = t_sat + (2.0e6 / cc.thom_coefficient_w_per_m2_k2(p_pa)) ** 0.5
    assert state.nucleate_boiling
    assert state.wall_temperature_k == pytest.approx(t_nucleate, rel=1e-12)


def test_wall_temperature_single_phase_has_no_boiling() -> None:
    p_pa = cc.PRESSURE_OUT_PA
    t_sat = cc.saturation_temperature_k(p_pa)
    state = cc.wall_temperature(1.0e6, 560.0, t_sat, p_pa, 4.5e5, 0.9, 0.55, 0.01222)
    assert not state.nucleate_boiling
    assert state.effective_coefficient_w_per_m2_k == pytest.approx(
        1.0e6 / (state.wall_temperature_k - 560.0), rel=1e-12
    )


def test_homogeneous_multiplier_is_liquid_over_homogeneous_density() -> None:
    assert cc.homogeneous_multiplier(0.1, 600.0, 100.0) == pytest.approx(1.5, rel=1e-12)


def test_channel_a_energy_balance_and_pressure_sum(
    committed: dict[str, dict[str, dict[int, float]]],
) -> None:
    case = committed["A"]
    heat = [
        w + d
        for w, d in zip(_series(case, "wall_heat_w"), _series(case, "direct_heat_w"), strict=True)
    ]
    flow = case["mass_flow_kg_per_s"][0]
    h_edge = _series(case, "edge_enthalpy_j_per_kg")
    assert h_edge[-1] - h_edge[0] == pytest.approx(sum(heat) / flow, rel=1e-12)

    totals = _series(case, "total_pa")
    for k, total in enumerate(totals):
        parts = (
            case["acceleration_pa"][k]
            + case["gravity_pa"][k]
            + case["friction_pa"][k]
            + case["form_pa"][k]
        )
        assert total == pytest.approx(parts, rel=1e-10)
    drop = case["pressure_drop_pa"][0]
    assert drop == pytest.approx(
        sum(totals) + case["inlet_loss_pa"][0] + case["outlet_loss_pa"][0], rel=1e-10
    )


def test_solver_reproduces_committed_case_a(
    committed: dict[str, dict[str, dict[int, float]]],
) -> None:
    case = committed["A"]
    sol = cc.solve_channel(
        cc.base_channel(cc.CHANNEL_POWER_W, cc.INLET_LOSS_A, cc.MASS_FLOW_KG_PER_S)
    )
    assert sol.pressure_drop_pa == pytest.approx(case["pressure_drop_pa"][0], rel=1e-10)
    for e, p in enumerate(sol.edge_pressure_pa):
        assert p == pytest.approx(case["edge_pressure_pa"][e], rel=1e-10)
    for e, h in enumerate(sol.edge_enthalpy_j_per_kg):
        assert h == pytest.approx(case["edge_enthalpy_j_per_kg"][e], rel=1e-12)
    for k, t in enumerate(sol.cell_temperature_k):
        assert t == pytest.approx(case["temperature_k"][k], rel=1e-10)


@pytest.mark.parametrize("split_case", ["B1", "B2"])
def test_flow_split_balances_mass_and_channel_drops(
    committed: dict[str, dict[str, dict[int, float]]], split_case: str
) -> None:
    case = committed[split_case]
    flows = _series(case, "mass_flow_kg_per_s")
    drops = _series(case, "channel_pressure_drop_pa")
    bypass = case["bypass_fraction"][0]
    core_flow = len(cc.B_INLET_LOSS) * cc.MASS_FLOW_KG_PER_S
    assert sum(flows) == pytest.approx((1.0 - bypass) * core_flow, rel=1e-12)
    for dp in drops:
        assert dp == pytest.approx(case["core_pressure_drop_pa"][0], rel=1e-12)
