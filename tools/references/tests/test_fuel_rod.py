# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the fuel-rod reference: committed table, Kirchhoff integrals, closed forms, gas gap."""

from __future__ import annotations

import math
from collections.abc import Callable
from pathlib import Path

import pytest

from tools.references import fuel_rod as fr


def _simpson(function: Callable[[float], float], low: float, high: float, n: int = 4000) -> float:
    """Composite Simpson rule, independent of the quadrature the reference uses."""
    h = (high - low) / n
    total = function(low) + function(high)
    for i in range(1, n):
        total += (4.0 if i % 2 else 2.0) * function(low + i * h)
    return total * h / 3.0


def _rod(name: str) -> fr.RodCase:
    return next(rod for rod in fr.rod_cases() if rod.name == name)


def test_committed_table_matches_generator() -> None:
    committed = fr.REFERENCE_CSV.read_text(encoding="utf-8")
    assert committed == fr.render_csv(fr.build_cases())


def test_main_regenerates_committed_table(tmp_path: Path) -> None:
    output = tmp_path / "fuel_rod.csv"
    assert fr.main([str(output)]) == 0
    assert output.read_text(encoding="utf-8") == fr.REFERENCE_CSV.read_text(encoding="utf-8")


def test_fink_centreline_satisfies_kirchhoff_integral() -> None:
    rod = _rod("fink_f10")
    temps = fr.solve_rod(rod)
    assert isinstance(rod.fuel, fr.FinkFuel)
    porosity = rod.fuel.porosity
    integral = _simpson(
        lambda t: fr.uo2_conductivity(t, porosity)[0],
        temps.pellet_surface_k,
        temps.centreline_k,
    )
    expected = rod.linear_power_w_per_m / (4.0 * math.pi)
    assert integral == pytest.approx(expected, rel=1e-9)


def test_matpro_inner_satisfies_kirchhoff_integral() -> None:
    rod = _rod("matpro_c4")
    temps = fr.solve_rod(rod)
    integral = _simpson(
        lambda t: fr.zircaloy_conductivity(t)[0],
        temps.clad_outer_k,
        temps.clad_inner_k,
    )
    expected = rod.linear_power_w_per_m * math.log(fr.R_CLAD_OUTER_M / fr.R_CLAD_INNER_M)
    assert integral == pytest.approx(expected / (2.0 * math.pi), rel=1e-12)


def test_constant_rod_satisfies_closed_forms() -> None:
    rod = _rod("const_f5_c3")
    temps = fr.solve_rod(rod)
    q = rod.linear_power_w_per_m
    k_c = fr.CONSTANT_CLAD_W_PER_M_K
    k_f = fr.CONSTANT_FUEL_W_PER_M_K
    h_w = fr.WALL_HTC_W_PER_M2_K
    h_gap = fr.GAP_CONDUCTANCE_W_PER_M2_K
    wall_flow = (temps.clad_outer_k - fr.BULK_TEMPERATURE_K) * 2.0 * math.pi * fr.R_CLAD_OUTER_M
    assert wall_flow * h_w == pytest.approx(q, rel=1e-12)
    clad_flow = (temps.clad_inner_k - temps.clad_outer_k) * 2.0 * math.pi * k_c
    assert clad_flow == pytest.approx(
        q * math.log(fr.R_CLAD_OUTER_M / fr.R_CLAD_INNER_M), rel=1e-12
    )
    gap_flow = (temps.pellet_surface_k - temps.clad_inner_k) * 2.0 * math.pi * fr.R_FUEL_M
    assert gap_flow * h_gap == pytest.approx(q, rel=1e-12)
    assert (temps.centreline_k - temps.pellet_surface_k) * 4.0 * math.pi * k_f == pytest.approx(
        q, rel=1e-12
    )
    assert (temps.pellet_average_k - temps.pellet_surface_k) * 8.0 * math.pi * k_f == pytest.approx(
        q, rel=1e-12
    )
    omega = fr.DOPPLER_WEIGHT
    expected_doppler = omega * temps.centreline_k + (1.0 - omega) * temps.pellet_surface_k
    assert temps.doppler_k == pytest.approx(expected_doppler, rel=1e-14)


def test_constant_rod_is_independent_of_ring_count() -> None:
    coarse = fr.solve_rod(_rod("const_f1_c1"))
    fine = fr.solve_rod(_rod("const_f10_c3"))
    assert coarse == fine


def test_gas_gap_fixed_point_residual_is_tiny() -> None:
    rod = _rod("gasrod_hexe_f3_c2")
    temps = fr.solve_rod(rod)
    assert isinstance(rod.gap, fr.GasGap)
    gap = rod.gap
    h = fr.gas_gap_conductance(
        temps.pellet_surface_k,
        temps.clad_inner_k,
        gap.width_m,
        gap.mole_fractions,
        gap.fuel_emissivity,
        gap.clad_emissivity,
    )
    residual = (
        temps.pellet_surface_k
        - temps.clad_inner_k
        - rod.linear_power_w_per_m / (2.0 * math.pi * fr.R_FUEL_M * h)
    )
    assert abs(residual) <= 1e-9
    assert temps.gap_conductance_w_per_m2_k == pytest.approx(h, rel=1e-14)


@pytest.mark.parametrize("gas", fr.GASES, ids=lambda gas: gas.name)
def test_mason_saxena_of_pure_gas_is_its_conductivity(gas: fr.Gas) -> None:
    fractions = [1.0 if g is gas else 0.0 for g in fr.GASES]
    assert fr.mason_saxena_conductivity(800.0, fractions) == pytest.approx(
        fr.pure_gas_conductivity(gas, 800.0), rel=1e-15
    )


def test_radiation_term_at_equal_temperatures_is_the_linearised_form() -> None:
    temperature = 900.0
    factor = 1.0 / 0.8 + 1.0 / 0.9 - 1.0
    expected = 4.0 * fr.STEFAN_BOLTZMANN_W_PER_M2_K4 * temperature**3 / factor
    assert fr.radiation_coefficient(temperature, temperature, 0.8, 0.9) == pytest.approx(
        expected, rel=1e-14
    )


def test_uo2_clamp_is_flagged_and_evaluated_at_the_bound() -> None:
    value, clamped = fr.uo2_conductivity(2670.5, 0.06)
    bound, bound_clamped = fr.uo2_conductivity(2670.0, 0.06)
    assert clamped
    assert not bound_clamped
    assert value == bound


def test_zircaloy_clamp_is_flagged_and_evaluated_at_the_bound() -> None:
    value, clamped = fr.zircaloy_conductivity(299.5)
    bound, bound_clamped = fr.zircaloy_conductivity(300.0)
    assert clamped
    assert not bound_clamped
    assert value == bound


def test_theoretical_density_and_porosity() -> None:
    assert fr.theoretical_density_kg_per_m3() == pytest.approx(10971.14, abs=0.01)
    assert fr.porosity_from_density(fr.theoretical_density_kg_per_m3()) == 0.0
    with pytest.raises(ValueError, match="outside"):
        fr.porosity_from_density(0.5 * fr.theoretical_density_kg_per_m3())


def test_mole_fractions_must_sum_to_one() -> None:
    with pytest.raises(ValueError, match="sum to 1"):
        fr.mason_saxena_conductivity(700.0, [0.5, 0.0, 0.0, 0.0, 0.0])


@pytest.mark.parametrize(("power", "fraction", "rods", "height"), fr.SPLIT_CASES)
def test_split_conserves_the_node_power(
    power: float, fraction: float, rods: int, height: float
) -> None:
    linear, direct = fr.split_power(power, fraction, rods, height)
    assert linear * rods * height + direct == pytest.approx(power, rel=1e-12, abs=1e-12)
