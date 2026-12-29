# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Independent reference of the steady fuel rod (milestone 2.3, TM Section 14).

The rod temperatures are continuum values: the exact solution of the radial conduction problem
for each closure, not the ring solution of TM Eqs. (14.3)-(14.9), so the verification test
measures the discretisation error of the engine. Constant conductivities give closed forms. The
Fink UO2 conductivity (Kolev Eq. (17.2.34) with the porosity factor of Eq. (17.2.36)) and the
MATPRO-11 Zircaloy conductivity (Eq. (B-2.1)) enter through the Kirchhoff transform: the
integral of k over temperature is equated to the heat flow and solved by quadrature and a
bracketed root. The gas-gap conductance (TM Section 14.8, Kolev Section 2.1 items (e)-(g)) uses
the Mason-Saxena mixture of the five gases of Kolev Table 2.5; the gap temperature is a scalar
root. The theoretical density (Kolev Eq. (17.2.30)) gives the porosity of the BEAVRS pellets.

The cases and their values are written to tests/verification/fuel_rod_reference.csv by
`python3 -m tools.references.fuel_rod`; an optional path argument writes elsewhere. The
verification test reads that file. This module shares no code with the engine.
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Final, cast

from scipy.integrate import (  # pyright: ignore[reportMissingTypeStubs]
    quad,  # pyright: ignore[reportUnknownVariableType]
)
from scipy.optimize import (  # pyright: ignore[reportMissingTypeStubs]
    brentq,  # pyright: ignore[reportUnknownVariableType]
)

DESCRIPTION: Final = "Continuum reference of the steady fuel rod (milestone 2.3)."
REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "fuel_rod_reference.csv"
CSV_COLUMNS: Final = ("case", "quantity", "index", "value")

type Row = tuple[str, str, int, float]

# Geometry, operating point and tolerances of the BEAVRS rod (plan section 3, 2.3 and 1.3).
R_FUEL_M: Final = 0.0039218
R_CLAD_INNER_M: Final = 0.0040005
R_CLAD_OUTER_M: Final = 0.0045720
LINEAR_POWER_W_PER_M: Final = 17600.0
BULK_TEMPERATURE_K: Final = 580.0
WALL_HTC_W_PER_M2_K: Final = 34000.0
DOPPLER_WEIGHT: Final = 0.42
GAP_CONDUCTANCE_W_PER_M2_K: Final = 1.0e4
CONSTANT_FUEL_W_PER_M_K: Final = 3.0
CONSTANT_CLAD_W_PER_M_K: Final = 16.0
BEAVRS_PELLET_DENSITY_KG_PER_M3: Final = 10313.41
GAS_WIDTH_M: Final = 7.87e-5
ROOT_XTOL: Final = 1.0e-14  # absolute bracket width of every root; Newton polish follows
FINK_EPSABS: Final = 1.0e-12  # Kirchhoff integrals are about q'/(4 pi) = 1.4e3 W/m
FINK_EPSREL: Final = 1.2e-14  # just above QUADPACK's floor of 50 machine epsilon
AVERAGE_EPSREL: Final = 1.0e-12  # outer quadrature of the pellet average over s

STEFAN_BOLTZMANN_W_PER_M2_K4: Final = 5.670374419e-8
UO2_T_MAX_K: Final = 2670.0
ZIRCALOY_T_MIN_K: Final = 300.0
ZIRCALOY_T_MAX_K: Final = 1800.0

# Kolev Eq. (17.2.30) at 293.15 K: theoretical density of UO2.
THEORETICAL_DENSITY_REF_K: Final = 293.15
THEORETICAL_DENSITY_SCALE_KG_PER_M3: Final = 10970.0

# MATPRO-11 Eq. (B-2.1): k = A + B T + C T^2 + D T^3 (c1 = 2.09e-2, the MATPRO value, TM 14.7).
MATPRO_A: Final = 7.51
MATPRO_B: Final = 2.09e-2
MATPRO_C: Final = -1.45e-5
MATPRO_D: Final = 7.67e-9


@dataclass(frozen=True)
class Gas:
    """A pure gas of Kolev Table 2.5: molar mass, lambda_0 (W m^-1 K^-1) and exponent m."""

    name: str
    molar_mass: float
    lambda0_w_per_m_k: float
    exponent: float


# The fixed gas order of every mole-fraction vector: index 0 to 4.
GASES: Final = (
    Gas("helium", 4.003, 2.639e-3, 0.7085),
    Gas("argon", 39.944, 2.986e-4, 0.7224),
    Gas("nitrogen", 28.02, 5.314e-4, 0.6898),
    Gas("xenon", 131.3, 4.351e-5, 0.8616),
    Gas("krypton", 83.8, 8.247e-5, 0.8363),
)
HELIUM: Final = (1.0, 0.0, 0.0, 0.0, 0.0)
HELIUM_XENON: Final = (0.7, 0.0, 0.0, 0.3, 0.0)
XENON: Final = (0.0, 0.0, 0.0, 1.0, 0.0)
FIVE_GASES: Final = (0.2, 0.2, 0.2, 0.2, 0.2)


@dataclass(frozen=True)
class ConstantFuel:
    conductivity_w_per_m_k: float


@dataclass(frozen=True)
class FinkFuel:
    porosity: float


@dataclass(frozen=True)
class ConstantCladding:
    conductivity_w_per_m_k: float


@dataclass(frozen=True)
class MatproCladding:
    """The MATPRO-11 Zircaloy conductivity of Eq. (B-2.1), no parameters."""


@dataclass(frozen=True)
class ConstantGap:
    conductance_w_per_m2_k: float


@dataclass(frozen=True)
class GasGap:
    width_m: float
    mole_fractions: tuple[float, ...]
    fuel_emissivity: float
    clad_emissivity: float


type Fuel = ConstantFuel | FinkFuel
type Cladding = ConstantCladding | MatproCladding
type Gap = ConstantGap | GasGap


@dataclass(frozen=True)
class RodCase:
    """One rod of the reference table; the radii are the BEAVRS rod (module constants)."""

    name: str
    pellet_rings: int
    clad_rings: int
    linear_power_w_per_m: float
    fuel: Fuel
    cladding: Cladding
    gap: Gap


@dataclass(frozen=True)
class RodTemperatures:
    centreline_k: float
    pellet_surface_k: float
    clad_inner_k: float
    clad_outer_k: float
    pellet_average_k: float
    doppler_k: float
    gap_conductance_w_per_m2_k: float


# Scipy ships no type stubs here; the wrappers narrow the untyped results.


def _integrate(
    function: Callable[[float], float], low: float, high: float, epsabs: float, epsrel: float
) -> float:
    """Adaptive Gauss-Kronrod quadrature (QUADPACK qags) of function over [low, high]."""
    result = cast(
        "tuple[float, float]",
        quad(function, low, high, epsabs=epsabs, epsrel=epsrel),  # pyright: ignore[reportUnknownArgumentType]
    )
    return result[0]


def _root(function: Callable[[float], float], low: float, high: float) -> float:
    """Root of function in [low, high] by Brent's method, bracket width ROOT_XTOL."""
    return cast(
        "float",
        brentq(function, low, high, xtol=ROOT_XTOL),  # pyright: ignore[reportUnknownArgumentType]
    )


def _newton(
    function: Callable[[float], float], derivative: Callable[[float], float], x: float
) -> float:
    """Two Newton steps from a bracketed root: the polish to the last bits of the temperature."""
    for _ in range(2):
        x -= function(x) / derivative(x)
    return x


def _require_inside(value: float, low: float, high: float, what: str) -> None:
    if not low <= value <= high:
        raise ValueError(f"{what} {value} K outside [{low}, {high}] K")


# Materials (TM Section 14.7, Kolev Section 17.2 and MATPRO-11).


def theoretical_density_kg_per_m3() -> float:
    """Theoretical density of UO2 at 293.15 K, Kolev Eq. (17.2.30) (about 10971.14 kg m^-3)."""
    t = THEORETICAL_DENSITY_REF_K
    polynomial = 1.0056 - 1.6324e-5 * t - 8.3281e-9 * t * t + 2.0176e-13 * t * t * t
    return THEORETICAL_DENSITY_SCALE_KG_PER_M3 * polynomial


def porosity_from_density(density_kg_per_m3: float) -> float:
    """P = 1 - rho / rho_TD; a density outside (0.6 rho_TD, rho_TD] is invalid."""
    theoretical = theoretical_density_kg_per_m3()
    if not 0.6 * theoretical < density_kg_per_m3 <= theoretical:
        raise ValueError(f"pellet density {density_kg_per_m3} kg/m3 outside (0.6, 1] rho_TD")
    return 1.0 - density_kg_per_m3 / theoretical


def uo2_conductivity(temperature_k: float, porosity: float) -> tuple[float, bool]:
    """UO2 conductivity, Kolev Eq. (17.2.34) times 1 - 2.5 P (Eq. (17.2.36)).

    Above 2670 K the value at 2670 K is used and the flag is set. Porosity in [0, 0.4).
    """
    if not 0.0 <= porosity < 0.4:
        raise ValueError(f"porosity {porosity} outside [0, 0.4)")
    clamped = temperature_k > UO2_T_MAX_K
    t = min(temperature_k, UO2_T_MAX_K)
    base = 1.0 / (6.8337e-2 + 1.6693e-4 * t + 3.1886e-8 * t * t)
    base += 1.2783e-1 * t * math.exp(-1.1608 / (8.6144e-5 * t))
    return base * (1.0 - 2.5 * porosity), clamped


def zircaloy_conductivity(temperature_k: float) -> tuple[float, bool]:
    """MATPRO-11 Eq. (B-2.1) Zircaloy conductivity; outside 300-1800 K the bound is used."""
    clamped = not ZIRCALOY_T_MIN_K <= temperature_k <= ZIRCALOY_T_MAX_K
    t = min(max(temperature_k, ZIRCALOY_T_MIN_K), ZIRCALOY_T_MAX_K)
    return MATPRO_A + MATPRO_B * t + MATPRO_C * t * t + MATPRO_D * t**3, clamped


# Gas mixtures and the gas-gap conductance (TM Section 14.8, Kolev Section 2.1).


def _check_mole_fractions(fractions: Sequence[float]) -> tuple[float, ...]:
    if len(fractions) != len(GASES):
        raise ValueError(f"expected {len(GASES)} mole fractions, got {len(fractions)}")
    if any(y < 0.0 for y in fractions) or abs(sum(fractions) - 1.0) > 1e-12:
        raise ValueError("mole fractions must be >= 0 and sum to 1 within 1e-12")
    return tuple(fractions)


def pure_gas_conductivity(gas: Gas, temperature_k: float) -> float:
    """lambda_i = lambda_0,i T^m_i (Kolev Table 2.5), W m^-1 K^-1."""
    return gas.lambda0_w_per_m_k * temperature_k**gas.exponent


def _mason_saxena_phi(gas_i: Gas, gas_k: Gas, lambda_i: float, lambda_k: float) -> float:
    """Phi_ik of the Mason-Saxena mixture rule, as written in the 2.3 contract (Kolev 2.1 (g))."""
    m_i = gas_i.molar_mass
    m_k = gas_k.molar_mass
    first = 1.0 + 2.41 * (m_i - m_k) * (m_i - 0.142 * m_k) / (m_i + m_k) ** 2
    second = (1.0 + math.sqrt(lambda_i / lambda_k) * (m_i / m_k) ** 0.25) ** 2
    return first * second / (2.0**1.5 * math.sqrt(1.0 + m_i / m_k))


def mason_saxena_conductivity(temperature_k: float, mole_fractions: Sequence[float]) -> float:
    """Mixture conductivity lambda_mix = sum_i y_i lambda_i / (y_i + sum_{k != i} y_k Phi_ik).

    Gases with y = 0 contribute nothing and are left out of every sum.
    """
    fractions = _check_mole_fractions(mole_fractions)
    lambdas = [pure_gas_conductivity(gas, temperature_k) for gas in GASES]
    present = [k for k, y in enumerate(fractions) if y > 0.0]
    total = 0.0
    for i in present:
        denominator = fractions[i]
        for k in present:
            if k != i:
                phi = _mason_saxena_phi(GASES[i], GASES[k], lambdas[i], lambdas[k])
                denominator += fractions[k] * phi
        total += fractions[i] * lambdas[i] / denominator
    return total


def _emissivity_factor(fuel_emissivity: float, clad_emissivity: float) -> float:
    for emissivity in (fuel_emissivity, clad_emissivity):
        if not 0.0 < emissivity <= 1.0:
            raise ValueError(f"emissivity {emissivity} outside (0, 1]")
    return 1.0 / fuel_emissivity + 1.0 / clad_emissivity - 1.0


def radiation_coefficient(
    fuel_surface_k: float,
    clad_inner_k: float,
    fuel_emissivity: float = 0.8,
    clad_emissivity: float = 0.9,
) -> float:
    """sigma (T_fs^2 + T_ci^2)(T_fs + T_ci) / (1/eps_f + 1/eps_c - 1), W m^-2 K^-1.

    This is the radiation term of Kolev Section 2.1 item (e) without the division by
    T_fs - T_ci, so it is finite at T_fs = T_ci.
    """
    factor = _emissivity_factor(fuel_emissivity, clad_emissivity)
    hot = fuel_surface_k * fuel_surface_k + clad_inner_k * clad_inner_k
    return STEFAN_BOLTZMANN_W_PER_M2_K4 * hot * (fuel_surface_k + clad_inner_k) / factor


def gas_gap_conductance(
    fuel_surface_k: float,
    clad_inner_k: float,
    width_m: float,
    mole_fractions: Sequence[float],
    fuel_emissivity: float = 0.8,
    clad_emissivity: float = 0.9,
) -> float:
    """h_gap = lambda_mix(T_g) / delta_eff + radiation (TM Eq. of Section 14.8), W m^-2 K^-1.

    The gas is taken at T_g = (T_fs + T_ci) / 2 [OURS], as the contract states.
    """
    if width_m <= 0.0:
        raise ValueError(f"gap width {width_m} m must be positive")
    t_gas = 0.5 * (fuel_surface_k + clad_inner_k)
    conduction = mason_saxena_conductivity(t_gas, mole_fractions) / width_m
    return conduction + radiation_coefficient(
        fuel_surface_k, clad_inner_k, fuel_emissivity, clad_emissivity
    )


# Rod continuum solution (TM Section 14.4 and 14.9, in the continuum limit).


def _fink_k(temperature_k: float, porosity: float) -> float:
    return uo2_conductivity(temperature_k, porosity)[0]


def _fink_kirchhoff(low_k: float, high_k: float, porosity: float) -> float:
    """Integral of the Fink conductivity from low_k to high_k (the Kirchhoff transform)."""
    return _integrate(lambda t: _fink_k(t, porosity), low_k, high_k, FINK_EPSABS, FINK_EPSREL)


def _fink_centreline(surface_k: float, linear_power_w_per_m: float, porosity: float) -> float:
    """T_cl from the integral of k over [T_fs, T_cl] = q'/(4 pi) (the Kirchhoff form of 14.1)."""
    target = linear_power_w_per_m / (4.0 * math.pi)

    def residual(t: float) -> float:
        return _fink_kirchhoff(surface_k, t, porosity) - target

    if residual(UO2_T_MAX_K) <= 0.0:
        raise ValueError(f"Fink centreline above {UO2_T_MAX_K} K: the conductivity is clamped")
    root = _root(residual, surface_k, UO2_T_MAX_K)
    return _newton(residual, lambda t: _fink_k(t, porosity), root)


def _fink_average(
    surface_k: float, centreline_k: float, linear_power_w_per_m: float, porosity: float
) -> float:
    """T_bar_f = (1/R_f^2) int_0^{R_f^2} T(s) ds, T(s) from int_T^{T_cl} k = q' s / (4 pi R_f^2)."""
    per_s = linear_power_w_per_m / (4.0 * math.pi * R_FUEL_M * R_FUEL_M)

    def temperature_at(s: float) -> float:
        target = per_s * s

        def residual(t: float) -> float:
            return _fink_kirchhoff(t, centreline_k, porosity) - target

        return _root(residual, surface_k, centreline_k)

    integral = _integrate(temperature_at, 0.0, R_FUEL_M * R_FUEL_M, 0.0, AVERAGE_EPSREL)
    return integral / (R_FUEL_M * R_FUEL_M)


def _matpro_primitive(temperature_k: float) -> float:
    """Antiderivative of the MATPRO Zircaloy conductivity (B-2.1)."""
    t = temperature_k
    return MATPRO_A * t + MATPRO_B * t * t / 2.0 + MATPRO_C * t**3 / 3.0 + MATPRO_D * t**4 / 4.0


def _matpro_k(temperature_k: float) -> float:
    t = temperature_k
    return MATPRO_A + MATPRO_B * t + MATPRO_C * t * t + MATPRO_D * t**3


def _matpro_inner(outer_k: float, linear_power_w_per_m: float) -> float:
    """T_ci from int_{T_co}^{T_ci} k = q' ln(R_co/R_ci) / (2 pi), the Kirchhoff form of (14.6)."""
    _require_inside(outer_k, ZIRCALOY_T_MIN_K, ZIRCALOY_T_MAX_K, "cladding outer temperature")
    heat = linear_power_w_per_m * math.log(R_CLAD_OUTER_M / R_CLAD_INNER_M) / (2.0 * math.pi)
    target = _matpro_primitive(outer_k) + heat

    def residual(t: float) -> float:
        return _matpro_primitive(t) - target

    root = _root(residual, outer_k, ZIRCALOY_T_MAX_K)
    inner = _newton(residual, _matpro_k, root)
    _require_inside(inner, ZIRCALOY_T_MIN_K, ZIRCALOY_T_MAX_K, "cladding inner temperature")
    return inner


def _gas_conductance(surface_k: float, clad_inner_k: float, gap: GasGap) -> float:
    return gas_gap_conductance(
        surface_k,
        clad_inner_k,
        gap.width_m,
        gap.mole_fractions,
        gap.fuel_emissivity,
        gap.clad_emissivity,
    )


def _gas_surface(
    clad_inner_k: float, linear_power_w_per_m: float, gap: GasGap
) -> tuple[float, float]:
    """T_fs and h_gap: the root in T_fs of T_fs - T_ci - q'/(2 pi R_f h_gap(T_fs, T_ci)) = 0."""

    def residual(t_fs: float) -> float:
        h = _gas_conductance(t_fs, clad_inner_k, gap)
        return t_fs - clad_inner_k - linear_power_w_per_m / (2.0 * math.pi * R_FUEL_M * h)

    # h rises with T_fs, so the bracket starts at the width the gap would need at h(T_ci, T_ci)
    # and doubles until the residual changes sign [OURS].
    width = linear_power_w_per_m / (
        2.0 * math.pi * R_FUEL_M * _gas_conductance(clad_inner_k, clad_inner_k, gap)
    )
    upper = clad_inner_k + width
    while residual(upper) <= 0.0:
        upper = clad_inner_k + 2.0 * (upper - clad_inner_k)
    surface = _root(residual, clad_inner_k, upper)
    return surface, _gas_conductance(surface, clad_inner_k, gap)


def solve_rod(rod: RodCase) -> RodTemperatures:
    """The continuum temperatures of one rod, outward from the centreline to the bulk."""
    q = rod.linear_power_w_per_m
    clad_outer = BULK_TEMPERATURE_K + q / (2.0 * math.pi * R_CLAD_OUTER_M * WALL_HTC_W_PER_M2_K)

    match rod.cladding:
        case ConstantCladding(conductivity_w_per_m_k=k_c):
            clad_inner = clad_outer + q * math.log(R_CLAD_OUTER_M / R_CLAD_INNER_M) / (
                2.0 * math.pi * k_c
            )
        case MatproCladding():
            clad_inner = _matpro_inner(clad_outer, q)

    match rod.gap:
        case ConstantGap(conductance_w_per_m2_k=h):
            surface = clad_inner + q / (2.0 * math.pi * R_FUEL_M * h)
            h_gap = h
        case GasGap() as gas:
            surface, h_gap = _gas_surface(clad_inner, q, gas)

    match rod.fuel:
        case ConstantFuel(conductivity_w_per_m_k=k_f):
            centreline = surface + q / (4.0 * math.pi * k_f)
            average = surface + q / (8.0 * math.pi * k_f)
        case FinkFuel(porosity=porosity):
            centreline = _fink_centreline(surface, q, porosity)
            average = _fink_average(surface, centreline, q, porosity)

    doppler = DOPPLER_WEIGHT * centreline + (1.0 - DOPPLER_WEIGHT) * surface
    return RodTemperatures(
        centreline_k=centreline,
        pellet_surface_k=surface,
        clad_inner_k=clad_inner,
        clad_outer_k=clad_outer,
        pellet_average_k=average,
        doppler_k=doppler,
        gap_conductance_w_per_m2_k=h_gap,
    )


# Split of the node power (TM Eq. (14.2)).


def split_power(
    node_power_w: float, direct_fraction: float, rod_count: int, height_m: float
) -> tuple[float, float]:
    """Linear power per rod (W m^-1) and the direct heat to the coolant (W), Eq. (14.2)."""
    linear = (1.0 - direct_fraction) * node_power_w / (rod_count * height_m)
    return linear, direct_fraction * node_power_w


# Case tables.

UO2_CASES: Final = (
    (300.0, 0.06),
    (600.0, 0.06),
    (1200.0, 0.06),
    (2000.0, 0.06),
    (2669.5, 0.06),
    (2670.0, 0.06),
    (2670.5, 0.06),
    (3000.0, 0.06),
    (900.0, 0.0),
)
ZIRCALOY_TEMPERATURES_K: Final = (
    250.0,
    299.5,
    300.0,
    300.5,
    600.0,
    1200.0,
    1799.5,
    1800.0,
    1800.5,
    2000.0,
)
GASMIX_CASES: Final = (
    (600.0, HELIUM),
    (700.0, HELIUM_XENON),
    (800.0, FIVE_GASES),
    (650.0, XENON),
)


@dataclass(frozen=True)
class GapPoint:
    surface_k: float
    clad_inner_k: float
    width_m: float
    mole_fractions: tuple[float, ...]
    fuel_emissivity: float
    clad_emissivity: float


GASGAP_CASES: Final = (
    GapPoint(900.0, 650.0, 7.87e-5, HELIUM, 0.8, 0.9),
    GapPoint(700.0, 700.0, 5.0e-5, HELIUM_XENON, 0.8, 0.9),
    GapPoint(1100.0, 600.0, 2.0e-5, HELIUM, 0.5, 1.0),
)
PELLET_DENSITIES_KG_PER_M3: Final = (10313.41, 10297.48, 10301.66)
# (node power W, direct heating fraction, fuel rod count, node height m)
SPLIT_CASES: Final = (
    (17.0e6, 0.038, 264, 0.2),
    (0.0, 0.038, 264, 0.2),
    (2.5e6, 0.0, 1, 0.05),
)


def rod_cases() -> list[RodCase]:
    """The rod families of the table, in the order they are written."""
    constant = ConstantFuel(CONSTANT_FUEL_W_PER_M_K)
    constant_clad = ConstantCladding(CONSTANT_CLAD_W_PER_M_K)
    constant_gap = ConstantGap(GAP_CONDUCTANCE_W_PER_M2_K)
    cases: list[RodCase] = []
    for pellet_rings in (1, 2, 5, 10):
        for clad_rings in (1, 3):
            cases.append(
                RodCase(
                    f"const_f{pellet_rings}_c{clad_rings}",
                    pellet_rings,
                    clad_rings,
                    LINEAR_POWER_W_PER_M,
                    constant,
                    constant_clad,
                    constant_gap,
                )
            )
    # Zero porosity: the plan §5 bound of 0.01 K at 20 rings rests on the freeze-time prototype,
    # P = 0. At the BEAVRS porosity 0.0600 the 20-ring error is 0.0113 K; order 2 holds either way.
    porosity = 0.0
    for pellet_rings in (5, 10, 20, 40):
        cases.append(
            RodCase(
                f"fink_f{pellet_rings}",
                pellet_rings,
                2,
                LINEAR_POWER_W_PER_M,
                FinkFuel(porosity),
                constant_clad,
                constant_gap,
            )
        )
    for clad_rings in (2, 4, 8, 16):
        cases.append(
            RodCase(
                f"matpro_c{clad_rings}",
                5,
                clad_rings,
                LINEAR_POWER_W_PER_M,
                constant,
                MatproCladding(),
                constant_gap,
            )
        )
    for name, fractions in (("he", HELIUM), ("hexe", HELIUM_XENON), ("xe", XENON)):
        gas = GasGap(GAS_WIDTH_M, fractions, 0.8, 0.9)
        cases.append(
            RodCase(
                f"gasrod_{name}_f3_c2",
                3,
                2,
                LINEAR_POWER_W_PER_M,
                constant,
                constant_clad,
                gas,
            )
        )
    return cases


def _row(case: str, quantity: str, value: float, index: int = 0) -> Row:
    return (case, quantity, index, value)


def _fraction_rows(case: str, fractions: Sequence[float]) -> list[Row]:
    return [_row(case, "gas_mole_fraction", y, index) for index, y in enumerate(fractions)]


def _rod_rows(rod: RodCase) -> list[Row]:
    name = rod.name
    rows: list[Row] = [
        _row(name, "pellet_radius_m", R_FUEL_M),
        _row(name, "clad_inner_radius_m", R_CLAD_INNER_M),
        _row(name, "clad_outer_radius_m", R_CLAD_OUTER_M),
        _row(name, "pellet_rings", float(rod.pellet_rings)),
        _row(name, "clad_rings", float(rod.clad_rings)),
        _row(name, "linear_power_w_per_m", rod.linear_power_w_per_m),
        _row(name, "bulk_temperature_k", BULK_TEMPERATURE_K),
        _row(name, "wall_htc_w_per_m2_k", WALL_HTC_W_PER_M2_K),
        _row(name, "doppler_weight", DOPPLER_WEIGHT),
    ]
    match rod.fuel:
        case ConstantFuel(conductivity_w_per_m_k=k_f):
            rows += [
                _row(name, "fuel_model", 0.0),
                _row(name, "fuel_conductivity_w_per_m_k", k_f),
            ]
        case FinkFuel(porosity=porosity):
            rows += [_row(name, "fuel_model", 1.0), _row(name, "porosity", porosity)]
    match rod.cladding:
        case ConstantCladding(conductivity_w_per_m_k=k_c):
            rows += [
                _row(name, "clad_model", 0.0),
                _row(name, "clad_conductivity_w_per_m_k", k_c),
            ]
        case MatproCladding():
            rows.append(_row(name, "clad_model", 1.0))
    match rod.gap:
        case ConstantGap(conductance_w_per_m2_k=h):
            rows += [
                _row(name, "gap_model", 0.0),
                _row(name, "gap_conductance_w_per_m2_k", h),
            ]
        case GasGap(
            width_m=width, mole_fractions=fractions, fuel_emissivity=eps_f, clad_emissivity=eps_c
        ):
            rows.append(_row(name, "gap_model", 1.0))
            rows.append(_row(name, "gap_width_m", width))
            rows += _fraction_rows(name, fractions)
            rows += [
                _row(name, "fuel_emissivity", eps_f),
                _row(name, "clad_emissivity", eps_c),
            ]
    temps = solve_rod(rod)
    rows += [
        _row(name, "centreline_temperature_k", temps.centreline_k),
        _row(name, "pellet_surface_temperature_k", temps.pellet_surface_k),
        _row(name, "clad_inner_temperature_k", temps.clad_inner_k),
        _row(name, "clad_outer_temperature_k", temps.clad_outer_k),
        _row(name, "pellet_average_temperature_k", temps.pellet_average_k),
        _row(name, "doppler_temperature_k", temps.doppler_k),
    ]
    if isinstance(rod.gap, GasGap):
        rows.append(
            _row(name, "gap_conductance_w_per_m2_k_result", temps.gap_conductance_w_per_m2_k)
        )
    return rows


def _material_rows() -> list[Row]:
    rows: list[Row] = []
    for index, (temperature, porosity) in enumerate(UO2_CASES, start=1):
        name = f"uo2_{index}"
        k, clamped = uo2_conductivity(temperature, porosity)
        rows += [
            _row(name, "temperature_k", temperature),
            _row(name, "porosity", porosity),
            _row(name, "conductivity_w_per_m_k", k),
            _row(name, "clamped", float(clamped)),
        ]
    for index, temperature in enumerate(ZIRCALOY_TEMPERATURES_K, start=1):
        name = f"zircaloy_{index}"
        k, clamped = zircaloy_conductivity(temperature)
        rows += [
            _row(name, "temperature_k", temperature),
            _row(name, "conductivity_w_per_m_k", k),
            _row(name, "clamped", float(clamped)),
        ]
    rows.append(_row("theoretical_density", "density_kg_per_m3", theoretical_density_kg_per_m3()))
    for index, density in enumerate(PELLET_DENSITIES_KG_PER_M3, start=1):
        name = f"density_{index}"
        rows += [
            _row(name, "pellet_density_kg_per_m3", density),
            _row(name, "porosity", porosity_from_density(density)),
        ]
    return rows


def _gas_rows() -> list[Row]:
    rows: list[Row] = []
    for index, (temperature, fractions) in enumerate(GASMIX_CASES, start=1):
        name = f"gasmix_{index}"
        rows.append(_row(name, "temperature_k", temperature))
        rows += _fraction_rows(name, fractions)
        rows.append(
            _row(name, "conductivity_w_per_m_k", mason_saxena_conductivity(temperature, fractions))
        )
    for index, point in enumerate(GASGAP_CASES, start=1):
        name = f"gasgap_{index}"
        rows += [
            _row(name, "pellet_surface_temperature_k", point.surface_k),
            _row(name, "clad_inner_temperature_k", point.clad_inner_k),
            _row(name, "gap_width_m", point.width_m),
        ]
        rows += _fraction_rows(name, point.mole_fractions)
        rows += [
            _row(name, "fuel_emissivity", point.fuel_emissivity),
            _row(name, "clad_emissivity", point.clad_emissivity),
            _row(
                name,
                "gap_conductance_w_per_m2_k",
                gas_gap_conductance(
                    point.surface_k,
                    point.clad_inner_k,
                    point.width_m,
                    point.mole_fractions,
                    point.fuel_emissivity,
                    point.clad_emissivity,
                ),
            ),
        ]
    return rows


def _split_rows() -> list[Row]:
    rows: list[Row] = []
    for index, (power, fraction, rod_count, height) in enumerate(SPLIT_CASES, start=1):
        name = f"split_{index}"
        linear, direct = split_power(power, fraction, rod_count, height)
        rows += [
            _row(name, "node_power_w", power),
            _row(name, "direct_heating_fraction", fraction),
            _row(name, "fuel_rod_count", float(rod_count)),
            _row(name, "node_height_m", height),
            _row(name, "linear_power_w_per_m", linear),
            _row(name, "direct_heat_w", direct),
        ]
    return rows


def build_cases() -> list[Row]:
    """Every row of the table, families in the order of the 2.3 contract."""
    rows: list[Row] = []
    for rod in rod_cases():
        rows += _rod_rows(rod)
    rows += _material_rows()
    rows += _gas_rows()
    rows += _split_rows()
    return rows


def render_csv(rows: Sequence[Row]) -> str:
    """Long-format CSV: case, quantity, index, value with 17 significant digits."""
    lines = [",".join(CSV_COLUMNS)]
    lines += [f"{case},{quantity},{index},{value:.17g}" for case, quantity, index, value in rows]
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    """Write the reference table; the default path is the committed verification table."""
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument("output", nargs="?", type=Path, default=REFERENCE_CSV)
    args = parser.parse_args(argv)
    args.output.write_text(render_csv(build_cases()), encoding="utf-8")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
