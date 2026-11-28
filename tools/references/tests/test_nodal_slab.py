# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the analytic nodal slab reference and its committed table."""

from __future__ import annotations

import csv
from itertools import pairwise
from typing import cast

import numpy as np
import pytest
from scipy.integrate import (  # pyright: ignore[reportMissingTypeStubs]
    quad,  # pyright: ignore[reportUnknownVariableType]
)

from tools.references import nodal_slab as ns

REFERENCE_K_NO_FACTORS = 1.0507067
RICHARDSON_TOLERANCE = 2.0e-7
FD_CELLS_CM = (0.5, 0.25)
# The Marshak residual is limited by the conditioning of W(k) (cancellation between transfer
# matrix terms of order e^5), not by the physics: the flux there is accurate to about 1e-10.
MARSHAK_RTOL = 1.0e-9


def _fd_k(cell_cm: float, with_factors: bool) -> float:
    """Cell-centred finite-difference k of the slab, written independently of nodal_slab."""
    fuel_cells = round(120.0 / cell_cm)
    cells = fuel_cells + round(30.0 / cell_cm)
    h = cell_cm
    diffusion = np.array([[1.5, 0.4]] * fuel_cells + [[2.0, 0.3]] * (cells - fuel_cells))
    factor = np.ones((cells, 2))
    if with_factors:
        factor[:fuel_cells] = (1.05, 0.92)
        factor[fuel_cells:] = (0.97, 1.15)
    size = 2 * cells

    def idx(i: int, g: int) -> int:
        return g * cells + i

    stiffness = np.zeros((size, size))
    gain = np.zeros((size, size))
    for i in range(cells - 1):
        for g in range(2):
            den = (
                0.5 * h * (factor[i, g] / diffusion[i, g] + factor[i + 1, g] / diffusion[i + 1, g])
            )
            a = factor[i, g] / den
            b = factor[i + 1, g] / den
            # J_{i+1/2} = a phi_i - b phi_{i+1}
            stiffness[idx(i, g), idx(i, g)] += a
            stiffness[idx(i, g), idx(i + 1, g)] -= b
            stiffness[idx(i + 1, g), idx(i, g)] -= a
            stiffness[idx(i + 1, g), idx(i + 1, g)] += b
    for g in range(2):
        # Marshak: J = (1/2) f phi_s with phi_s = phi_c - h J / (2 D), so J = alpha phi_c
        d_last = diffusion[-1, g]
        f_last = factor[-1, g]
        alpha = 0.5 * f_last / (1.0 + f_last * h / (4.0 * d_last))
        stiffness[idx(cells - 1, g), idx(cells - 1, g)] += alpha
    for i in range(cells):
        if i < fuel_cells:
            r1, r2, s12, nf1, nf2 = 0.03, 0.085, 0.02, 0.0, 0.135
        else:
            r1, r2, s12, nf1, nf2 = 0.04, 0.01, 0.04, 0.0, 0.0
        stiffness[idx(i, 0), idx(i, 0)] += h * r1
        stiffness[idx(i, 1), idx(i, 0)] += h * (-s12)
        stiffness[idx(i, 1), idx(i, 1)] += h * r2
        gain[idx(i, 0), idx(i, 0)] += h * nf1
        gain[idx(i, 0), idx(i, 1)] += h * nf2

    # stiffness phi = lambda gain phi, so k is the dominant eigenvalue of stiffness^-1 gain
    operator = np.linalg.solve(stiffness, gain)
    phi = np.ones(size)
    k_value = 1.0
    for _ in range(100_000):
        y = operator @ phi
        norm = float(np.linalg.norm(y))
        k_new = norm / float(np.linalg.norm(phi))
        phi = y / norm
        if abs(k_new - k_value) <= 1.0e-15 * k_new:
            return k_new
        k_value = k_new
    raise RuntimeError("power iteration did not converge")


def _richardson(k_coarse: float, k_fine: float) -> float:
    return (4.0 * k_fine - k_coarse) / 3.0


def _factors(name: str) -> ns.Factors:
    return next(case.factors for case in ns.CASES if case.name == name)


@pytest.fixture(scope="module")
def solutions() -> dict[str, ns.SlabSolution]:
    return {case.name: ns.solve_case(case) for case in ns.CASES}


def test_no_factor_k_matches_reference_to_seven_digits(
    solutions: dict[str, ns.SlabSolution],
) -> None:
    k = solutions["no_factors"].k_eff
    assert f"{k:.7g}" == f"{REFERENCE_K_NO_FACTORS:.7g}"


def test_factors_change_k_measurably(solutions: dict[str, ns.SlabSolution]) -> None:
    difference = abs(solutions["factors"].k_eff - solutions["no_factors"].k_eff)
    assert difference > 1.0e-5


@pytest.mark.parametrize("with_factors", [False, True])
def test_finite_difference_converges_to_analytic_k(
    with_factors: bool, solutions: dict[str, ns.SlabSolution]
) -> None:
    name = "factors" if with_factors else "no_factors"
    analytic = solutions[name].k_eff
    coarse = _fd_k(FD_CELLS_CM[0], with_factors)
    fine = _fd_k(FD_CELLS_CM[1], with_factors)
    assert abs(fine - analytic) < abs(coarse - analytic)
    assert abs(fine - analytic) < 1.0e-5
    assert abs(_richardson(coarse, fine) - analytic) < RICHARDSON_TOLERANCE


def test_fuel_modes_satisfy_the_eigenproblem() -> None:
    k_eff = 1.05
    modes = ns.fuel_modes(k_eff)
    a = ns.operator(ns.FUEL, k_eff)
    d = np.diag(np.asarray(ns.FUEL.diffusion_cm))
    for column, s in zip(modes.vectors.T, modes.s, strict=True):
        np.testing.assert_allclose(a @ column, s * (d @ column), rtol=1e-12, atol=1e-14)


@pytest.mark.parametrize("name", ["no_factors", "factors"])
def test_ode_residual_holds_in_both_regions(
    name: str, solutions: dict[str, ns.SlabSolution]
) -> None:
    solution = solutions[name]
    step = 1.0e-3
    samples = [(float(x), ns.FUEL) for x in np.linspace(1.0, 119.0, 7)]
    samples += [(float(x), ns.REFLECTOR) for x in np.linspace(121.0, 149.0, 5)]
    for x, material in samples:
        # fourth-order central difference of J: dJ/dx = -A phi
        dj = (
            -solution.current_at(x + 2 * step)
            + 8.0 * solution.current_at(x + step)
            - 8.0 * solution.current_at(x - step)
            + solution.current_at(x - 2 * step)
        ) / (12.0 * step)
        a_phi = ns.operator(material, solution.k_eff) @ solution.flux_at(x)
        scale = float(np.max(np.abs(a_phi)))
        np.testing.assert_allclose(dj, -a_phi, rtol=0.0, atol=1e-8 * scale)


@pytest.mark.parametrize("name", ["no_factors", "factors"])
def test_interface_flux_and_current_continuity(
    name: str, solutions: dict[str, ns.SlabSolution]
) -> None:
    solution = solutions[name]
    factors = _factors(name)
    fuel_state = solution.fuel_state(ns.FUEL_WIDTH_CM)
    refl_state = solution.reflector_state(ns.FUEL_WIDTH_CM)
    scale = float(np.max(np.abs(fuel_state[:2])))
    np.testing.assert_allclose(
        np.asarray(factors.fuel) * fuel_state[:2],
        np.asarray(factors.reflector) * refl_state[:2],
        rtol=1e-12,
        atol=1e-14 * scale,
    )
    np.testing.assert_allclose(fuel_state[2:], refl_state[2:], rtol=1e-12, atol=1e-14 * scale)


@pytest.mark.parametrize("name", ["no_factors", "factors"])
def test_marshak_condition_at_vacuum_surface(
    name: str, solutions: dict[str, ns.SlabSolution]
) -> None:
    solution = solutions[name]
    state = solution.reflector_state(ns.SLAB_WIDTH_CM)
    f_refl = np.asarray(_factors(name).reflector)
    np.testing.assert_allclose(state[2:], 0.5 * f_refl * state[:2], rtol=MARSHAK_RTOL, atol=0.0)


@pytest.mark.parametrize("name", ["no_factors", "factors"])
def test_reflective_surface_has_zero_current(
    name: str, solutions: dict[str, ns.SlabSolution]
) -> None:
    solution = solutions[name]
    flux_max = float(np.max(solution.flux_at(0.0)))
    assert float(np.max(np.abs(solution.current_at(0.0)))) <= 1e-10 * flux_max


@pytest.mark.parametrize("name", ["no_factors", "factors"])
def test_fluxes_are_positive(name: str, solutions: dict[str, ns.SlabSolution]) -> None:
    solution = solutions[name]
    xs = np.linspace(0.0, ns.SLAB_WIDTH_CM, 301)
    assert all(float(np.min(solution.flux_at(float(x)))) > 0.0 for x in xs)


@pytest.mark.parametrize("name", ["no_factors", "factors"])
@pytest.mark.parametrize("width", ns.MESH_WIDTHS_CM)
def test_node_averages_match_numerical_quadrature(
    name: str, width: int, solutions: dict[str, ns.SlabSolution]
) -> None:
    solution = solutions[name]
    for a, b in pairwise(ns.node_edges(width)):
        analytic = solution.node_average_flux(a, b)
        for group in range(2):

            def integrand(x: float, g: int = group) -> float:
                return float(solution.flux_at(x)[g])

            value, _ = cast(
                "tuple[float, float]",
                quad(integrand, a, b, epsabs=0.0, epsrel=1e-13, limit=400),  # pyright: ignore[reportUnknownArgumentType]
            )
            np.testing.assert_allclose(analytic[group], value / (b - a), rtol=1e-12)


@pytest.mark.parametrize("width", ns.MESH_WIDTHS_CM)
def test_fission_source_normalisation(width: int, solutions: dict[str, ns.SlabSolution]) -> None:
    nu = np.asarray(ns.FUEL.nu_fission_per_cm)
    for solution in solutions.values():
        total = 0.0
        for a, b in pairwise(ns.node_edges(width)):
            if b <= ns.FUEL_WIDTH_CM:  # the reflector has no fission source
                total += (b - a) * float(np.dot(nu, solution.node_average_flux(a, b)))
        assert total == pytest.approx(1.0, rel=1e-13)


def test_committed_table_matches_generator() -> None:
    with ns.REFERENCE_CSV.open(encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    assert lines[0] == "case,node_width_cm,k_eff,node,flux_fast,flux_thermal"
    rows = list(csv.DictReader(lines))
    fresh = ns.reference_rows()
    assert len(rows) == len(fresh) == 30
    for row, expected in zip(rows, fresh, strict=True):
        assert row["case"] == expected.case
        assert int(row["node_width_cm"]) == expected.node_width_cm
        assert int(row["node"]) == expected.node
        assert float(row["k_eff"]) == pytest.approx(expected.k_eff, rel=1e-14)
        assert float(row["flux_fast"]) == pytest.approx(expected.flux_fast, rel=1e-14)
        assert float(row["flux_thermal"]) == pytest.approx(expected.flux_thermal, rel=1e-14)
