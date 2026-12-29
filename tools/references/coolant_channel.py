# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Independent reference of the steady coolant channel and closures (milestone 2.2).

Implements TM Sections 15-16 for compressed liquid. Water properties come from the IAPWS
releases: IF97 region 1 (density, enthalpy, cp), IF97 region 4 (saturation pressure, used only
to verify that every state is compressed liquid) and IAPWS R12-08 (viscosity). The channel is
solved by the pressure sweeps of TM Eqs. (15.8), (15.9) and (15.13), iterated to round-off; the
flow split of TM Eq. (15.15) is solved by a finite-difference Newton iteration on the bordered
system. Closures are TM Section 16: friction, Dittus-Boelter, Thom, wall temperature, onset of
nucleate boiling, and the homogeneous two-phase multiplier. Two-phase and vapour states raise.

Cases (CSV ``case`` column). ``lattice``: assembly geometry. ``A``: heated BEAVRS assembly
channel. ``B1_channel<i>`` and ``B1``: four unheated channels with different inlet loss
coefficients and their flow split. ``B2_channel<i>``, ``B2_bypass`` and ``B2``: the same four
channels heated with powers 0.8, 1.0, 1.2 and 1.1 times 17 MW, with a 5 % bypass. ``C_*``:
closures at stated states. Quantities are SI. ``index`` is the cell or edge index, the channel
index for flow-split quantities, and 0 for scalars. Each channel case carries its inputs and its
outputs, so the C++ test reads everything from the committed table.

The module shares no code with the C++ engine. Regenerate the committed table with
``python3 -m tools.references.coolant_channel``.
"""

from __future__ import annotations

import argparse
import math
import sys
from bisect import bisect_right
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Final

import numpy as np
import numpy.typing as npt

type Row = tuple[str, str, int, float]
type Array = npt.NDArray[np.float64]

REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "coolant_channel_reference.csv"
CSV_COLUMNS: Final = ("case", "quantity", "index", "value")

GRAVITY_M_PER_S2: Final = 9.80665
EPS: Final = sys.float_info.epsilon
SWEEP_LIMIT: Final = 500
CONVERGENCE_RELATIVE: Final = 1e-15
NEWTON_LIMIT: Final = 60
NEWTON_RESIDUAL: Final = 1e-13
TURBULENT_MIN_RE: Final = 5000.0
TURBULENT_MAX_RE: Final = 2.0e5
DITTUS_BOELTER_MAX_RE: Final = 2100.0
PSI_TO_PA: Final = 6894.757293168
THOM_MIN_PA: Final = 750.0 * PSI_TO_PA
THOM_MAX_PA: Final = 2000.0 * PSI_TO_PA

# IF97 region 1, Table 2 (terms 1..34: I_i, J_i, n_i), p* = 16.53 MPa, T* = 1386 K, R = 461.526.
REGION1_PSTAR_PA: Final = 16.53e6
REGION1_TSTAR_K: Final = 1386.0
REGION1_R_J_PER_KG_K: Final = 461.526
REGION1_I: Final = (
    0, 0, 0, 0, 0, 0, 0, 0,
    1, 1, 1, 1, 1, 1,
    2, 2, 2, 2, 2,
    3, 3, 3,
    4, 4, 4,
    5,
    8, 8,
    21, 23, 29, 30, 31, 32,
)  # fmt: skip
REGION1_J: Final = (
    -2, -1, 0, 1, 2, 3, 4, 5,
    -9, -7, -1, 0, 1, 3,
    -3, 0, 1, 3, 17,
    -4, 0, 6,
    -5, -2, 10,
    -8,
    -11, -6,
    -29, -31, -38, -39, -40, -41,
)  # fmt: skip
REGION1_N: Final = (
    0.14632971213167,
    -0.84548187169114,
    -0.37563603672040e1,
    0.33855169168385e1,
    -0.95791963387872,
    0.15772038513228,
    -0.16616417199501e-1,
    0.81214629983568e-3,
    0.28319080123804e-3,
    -0.60706301565874e-3,
    -0.18990068218419e-1,
    -0.32529748770505e-1,
    -0.21841717175414e-1,
    -0.52838357969930e-4,
    -0.47184321073267e-3,
    -0.30001780793026e-3,
    0.47661393906987e-4,
    -0.44141845330846e-5,
    -0.72694996297594e-15,
    -0.31679644845054e-4,
    -0.28270797985312e-5,
    -0.85205128120103e-9,
    -0.22425281908000e-5,
    -0.65171222895601e-6,
    -0.14341729937924e-12,
    -0.40516996860117e-6,
    -0.12734301741641e-8,
    -0.17424871230634e-9,
    -0.68762131295531e-18,
    0.14478307828521e-19,
    0.26335781662795e-22,
    -0.11947622640071e-22,
    0.18228094581404e-23,
    -0.93537087292458e-25,
)  # fmt: skip

# IF97 region 4, Table 34: saturation pressure, Eq. (30).
REGION4_N: Final = (
    0.11670521452767e4,
    -0.72421316703206e6,
    -0.17073846940092e2,
    0.12020824702470e5,
    -0.32325550322333e7,
    0.14915108613530e2,
    -0.48232657361591e4,
    0.40511340542057e6,
    -0.23855557567849,
    0.65017534844798e3,
)

# IAPWS R12-08 viscosity, Tables 1-2 (T* = 647.096 K, rho* = 322 kg/m^3, mu* = 1e-6 Pa s).
VISC_T_STAR_K: Final = 647.096
VISC_RHO_STAR_KG_PER_M3: Final = 322.0
VISC_MU_STAR_PA_S: Final = 1.0e-6
VISC_H0: Final = (1.67752, 2.20462, 0.6366564, -0.241605)
VISC_H1: Final = {
    (0, 0): 5.20094e-1,
    (1, 0): 8.50895e-2,
    (2, 0): -1.08374,
    (3, 0): -2.89555e-1,
    (0, 1): 2.22531e-1,
    (1, 1): 9.99115e-1,
    (2, 1): 1.88797,
    (3, 1): 1.26613,
    (5, 1): 1.20573e-1,
    (0, 2): -2.81378e-1,
    (1, 2): -9.06851e-1,
    (2, 2): -7.72479e-1,
    (3, 2): -4.89837e-1,
    (4, 2): -2.57040e-1,
    (0, 3): 1.61913e-1,
    (1, 3): 2.57399e-1,
    (0, 4): -3.25372e-2,
    (3, 4): 6.98452e-2,
    (4, 5): 8.72102e-3,
    (3, 6): -4.35673e-3,
    (5, 6): -5.93264e-4,
}

# Assembly and channel inputs (Cases A and B). BEAVRS-like lattice; powers in W.
PITCH_M: Final = 0.2150364
FUEL_ROD_COUNT: Final = 264
FUEL_ROD_RADIUS_M: Final = 0.004572
TUBE_COUNT: Final = 25
TUBE_RADIUS_M: Final = 0.0060198
PRESSURE_OUT_PA: Final = 15.51e6
INLET_TEMPERATURE_K: Final = 565.0
MASS_FLOW_KG_PER_S: Final = 84.09
CHANNEL_POWER_W: Final = 17.0e6
WALL_FRACTION: Final = 0.962
CELL_HEIGHTS_M: Final = (0.25,) * 6 + (0.3596,) * 6
GRID_ELEVATIONS_M: Final = (0.05, 0.6, 1.0, 1.6, 2.1, 2.6, 3.1, 3.6)
GRID_LOSS_COEFFICIENTS: Final = (0.9070, 0.9065, 0.9065, 0.9065, 0.9065, 0.9065, 0.9065, 0.9070)
INLET_LOSS_A: Final = 1.5
OUTLET_LOSS: Final = 1.0
FRICTION_A: Final = 0.184
FRICTION_B: Final = 0.2
B_INLET_LOSS: Final = (1.0, 1.5, 2.5, 4.0)
B2_POWER_FACTORS: Final = (0.8, 1.0, 1.2, 1.1)
BYPASS_FRACTION: Final = 0.05
BYPASS_FLOW_AREA_M2: Final = 0.002
BYPASS_WETTED_PERIMETER_M: Final = 0.3
CLOSURE_HEAT_FLUX_W_PER_M2: Final = 0.0  # placeholder replaced below; see _closure_rows


@dataclass(frozen=True)
class Fluid:
    """Compressed-liquid state."""

    temperature_k: float
    density_kg_per_m3: float
    viscosity_pa_s: float


def bisect_root(function: Callable[[float], float], low: float, high: float, xtol: float) -> float:
    """Bisection on a sign-changing bracket to absolute tolerance xtol."""
    f_low = function(low)
    if f_low * function(high) > 0.0:
        raise ValueError(f"no sign change on [{low}, {high}]")
    while high - low > xtol:
        mid = 0.5 * (low + high)
        if mid <= low or mid >= high:
            break
        f_mid = function(mid)
        if f_mid == 0.0:
            return mid
        if f_mid * f_low < 0.0:
            high = mid
        else:
            low = mid
            f_low = f_mid
    return 0.5 * (low + high)


def region1_gibbs_derivatives(pressure_pa: float, temperature_k: float) -> tuple[float, ...]:
    """Return gamma, gamma_pi, gamma_pipi, gamma_tau, gamma_tautau, gamma_pitau (IF97 Eq. (7))."""
    pi = pressure_pa / REGION1_PSTAR_PA
    tau = REGION1_TSTAR_K / temperature_k
    a = 7.1 - pi
    b = tau - 1.222
    gamma = 0.0
    gamma_pi = 0.0
    gamma_pipi = 0.0
    gamma_tau = 0.0
    gamma_tautau = 0.0
    gamma_pitau = 0.0
    for i, j, n in zip(REGION1_I, REGION1_J, REGION1_N, strict=True):
        gamma += n * a**i * b**j
        gamma_pi += -n * i * a ** (i - 1) * b**j
        gamma_pipi += n * i * (i - 1) * a ** (i - 2) * b**j
        gamma_tau += n * j * a**i * b ** (j - 1)
        gamma_tautau += n * j * (j - 1) * a**i * b ** (j - 2)
        gamma_pitau += -n * i * j * a ** (i - 1) * b ** (j - 1)
    return (gamma, gamma_pi, gamma_pipi, gamma_tau, gamma_tautau, gamma_pitau)


def region1_density(pressure_pa: float, temperature_k: float) -> float:
    """Density 1/v with v = (R T / p) pi gamma_pi (IF97 Table 3), kg/m^3."""
    gamma_pi = region1_gibbs_derivatives(pressure_pa, temperature_k)[1]
    pi = pressure_pa / REGION1_PSTAR_PA
    specific_volume = REGION1_R_J_PER_KG_K * temperature_k / pressure_pa * pi * gamma_pi
    return 1.0 / specific_volume


def region1_enthalpy(pressure_pa: float, temperature_k: float) -> float:
    """Specific enthalpy h = R T tau gamma_tau (IF97 Table 3), J/kg."""
    gamma_tau = region1_gibbs_derivatives(pressure_pa, temperature_k)[3]
    tau = REGION1_TSTAR_K / temperature_k
    return REGION1_R_J_PER_KG_K * temperature_k * tau * gamma_tau


def region1_cp(pressure_pa: float, temperature_k: float) -> float:
    """Isobaric heat capacity cp = -R tau^2 gamma_tautau (IF97 Table 3), J/(kg K)."""
    gamma_tautau = region1_gibbs_derivatives(pressure_pa, temperature_k)[4]
    tau = REGION1_TSTAR_K / temperature_k
    return -REGION1_R_J_PER_KG_K * tau * tau * gamma_tautau


def temperature_ph(pressure_pa: float, enthalpy_j_per_kg: float) -> float:
    """Temperature of region 1 at (p, h): root of h(p, T) = h, to 1e-13 K."""

    def residual(temperature_k: float) -> float:
        return region1_enthalpy(pressure_pa, temperature_k) - enthalpy_j_per_kg

    try:
        return bisect_root(residual, 273.15, 623.15, 1e-13)
    except ValueError as error:
        raise ValueError(
            f"(p={pressure_pa:.6g} Pa, h={enthalpy_j_per_kg:.6g} J/kg) outside region 1"
        ) from error


def saturation_pressure_pa(temperature_k: float) -> float:
    """Saturation pressure of IF97 region 4, Eq. (30), Pa."""
    n1, n2, n3, n4, n5, n6, n7, n8, n9, n10 = REGION4_N
    theta = temperature_k + n9 / (temperature_k - n10)
    a = theta * theta + n1 * theta + n2
    b = n3 * theta * theta + n4 * theta + n5
    c = n6 * theta * theta + n7 * theta + n8
    ratio = 2.0 * c / (-b + math.sqrt(b * b - 4.0 * a * c))
    return ratio**4 * 1.0e6


def saturation_temperature_k(pressure_pa: float) -> float:
    """Inverse of Eq. (30) over 273.15-647.096 K."""
    return bisect_root(
        lambda t: saturation_pressure_pa(t) - pressure_pa, 273.15, VISC_T_STAR_K, 1e-12
    )


def viscosity_pa_s(temperature_k: float, density_kg_per_m3: float) -> float:
    """IAPWS R12-08 viscosity, Eqs. (11)-(12) with mu2 = 1, Pa s."""
    t_bar = temperature_k / VISC_T_STAR_K
    rho_bar = density_kg_per_m3 / VISC_RHO_STAR_KG_PER_M3
    mu0 = 100.0 * math.sqrt(t_bar) / sum(h / t_bar**i for i, h in enumerate(VISC_H0))
    excess = sum(
        c * (1.0 / t_bar - 1.0) ** i * (rho_bar - 1.0) ** j for (i, j), c in VISC_H1.items()
    )
    return VISC_MU_STAR_PA_S * mu0 * math.exp(rho_bar * excess)


def liquid_state(pressure_pa: float, enthalpy_j_per_kg: float) -> Fluid:
    """Compressed-liquid state at (p, h); raises for saturated or vapour states."""
    temperature_k = temperature_ph(pressure_pa, enthalpy_j_per_kg)
    if pressure_pa <= saturation_pressure_pa(temperature_k):
        raise ValueError(
            f"state p={pressure_pa:.6g} Pa, h={enthalpy_j_per_kg:.6g} J/kg is not liquid"
        )
    density = region1_density(pressure_pa, temperature_k)
    return Fluid(temperature_k, density, viscosity_pa_s(temperature_k, density))


def darcy_friction(reynolds: float, coefficient: float, exponent: float) -> tuple[float, bool]:
    """Friction factor max(64/Re, a Re^-b) and its range flag (TM Section 16)."""
    laminar = 64.0 / reynolds
    turbulent = coefficient * reynolds ** (-exponent)
    out_of_range = turbulent > laminar and not (TURBULENT_MIN_RE <= reynolds <= TURBULENT_MAX_RE)
    return max(laminar, turbulent), out_of_range


def dittus_boelter(
    reynolds: float, prandtl: float, conductivity: float, dh_m: float
) -> tuple[float, bool]:
    """Dittus-Boelter coefficient (16.1) and in-range flag Re > 2100."""
    coefficient = 0.023 * (conductivity / dh_m) * reynolds**0.8 * prandtl**0.4
    return coefficient, reynolds > DITTUS_BOELTER_MAX_RE


def thom_coefficient_w_per_m2_k2(pressure_pa: float) -> float:
    """Thom coefficient C(p) of (16.2), W m^-2 K^-2."""
    return 1942.0 * math.exp(pressure_pa / 4.35e6)


def thom_heat_flux(pressure_pa: float, wall_k: float, saturation_k: float) -> float:
    """Thom boiling heat flux q'' = C (T_w - T_sat)^2 for T_w > T_sat (16.2), W/m^2."""
    if wall_k <= saturation_k:
        return 0.0
    return thom_coefficient_w_per_m2_k2(pressure_pa) * (wall_k - saturation_k) ** 2


def thom_out_of_range(pressure_pa: float) -> bool:
    """Thom applicability flag: pressure outside 750-2000 psi."""
    return pressure_pa < THOM_MIN_PA or pressure_pa > THOM_MAX_PA


@dataclass(frozen=True)
class WallState:
    """Wall temperature of the boiling closure."""

    wall_temperature_k: float
    effective_coefficient_w_per_m2_k: float
    nucleate_boiling: bool
    thom_out_of_range: bool
    dittus_boelter_out_of_range: bool


def wall_temperature(
    heat_flux_w_per_m2: float,
    bulk_k: float,
    saturation_k: float,
    pressure_pa: float,
    reynolds: float,
    prandtl: float,
    conductivity: float,
    dh_m: float,
) -> WallState:
    """Wall temperature with the Dittus-Boelter and Thom closures (TM Section 16)."""
    h_db, db_in_range = dittus_boelter(reynolds, prandtl, conductivity, dh_m)
    t_convective = bulk_k + heat_flux_w_per_m2 / h_db
    nucleate = False
    if heat_flux_w_per_m2 > 0.0 and t_convective > saturation_k:
        t_nucleate = saturation_k + math.sqrt(
            heat_flux_w_per_m2 / thom_coefficient_w_per_m2_k2(pressure_pa)
        )
        wall_k = min(t_convective, t_nucleate)
        nucleate = t_nucleate < t_convective
    else:
        wall_k = t_convective
    thom_flag = t_convective > saturation_k and thom_out_of_range(pressure_pa)
    effective = h_db if heat_flux_w_per_m2 == 0.0 else heat_flux_w_per_m2 / (wall_k - bulk_k)
    return WallState(wall_k, effective, nucleate, thom_flag, not db_in_range)


def onset_nucleate_heat_flux(
    subcooling_k: float, coefficient_w_per_m2_k: float, pressure_pa: float
) -> float:
    """Onset of nucleate boiling heat flux q'' = s^2 (W/m^2), with s from the Thom relation."""
    c = thom_coefficient_w_per_m2_k2(pressure_pa)
    h = coefficient_w_per_m2_k
    s = 0.5 * h * (c**-0.5 + math.sqrt(1.0 / c + 4.0 * subcooling_k / h))
    return s * s


def homogeneous_multiplier(quality: float, liquid_density: float, vapour_density: float) -> float:
    """Homogeneous two-phase multiplier rho_f v_hom, with v_hom = x/rho_g + (1-x)/rho_f."""
    return liquid_density * (quality / vapour_density + (1.0 - quality) / liquid_density)


def assembly_flow_area_m2() -> float:
    """Assembly flow area: pitch squared minus rods and guide tubes, m^2."""
    return PITCH_M**2 - math.pi * (
        FUEL_ROD_COUNT * FUEL_ROD_RADIUS_M**2 + TUBE_COUNT * TUBE_RADIUS_M**2
    )


def assembly_wetted_perimeter_m() -> float:
    """Wetted perimeter of the assembly flow area, m."""
    return 2.0 * math.pi * (FUEL_ROD_COUNT * FUEL_ROD_RADIUS_M + TUBE_COUNT * TUBE_RADIUS_M)


def assembly_heated_perimeter_m() -> float:
    """Heated perimeter: fuel rod surfaces, m."""
    return 2.0 * math.pi * FUEL_ROD_COUNT * FUEL_ROD_RADIUS_M


@dataclass(frozen=True)
class Channel:
    """Channel geometry, axial mesh, grids, loss and friction data, flow, inlet, and heat."""

    flow_area_m2: float
    wetted_perimeter_m: float
    heated_perimeter_m: float
    cell_heights_m: tuple[float, ...]
    grid_elevations_m: tuple[float, ...]
    grid_loss_coefficients: tuple[float, ...]
    inlet_loss_coefficient: float
    outlet_loss_coefficient: float
    friction_coefficient: float
    friction_exponent: float
    mass_flow_kg_per_s: float
    inlet_enthalpy_j_per_kg: float
    outlet_pressure_pa: float
    wall_heat_w: tuple[float, ...]
    direct_heat_w: tuple[float, ...]

    @property
    def hydraulic_diameter_m(self) -> float:
        """D_h = 4 A / P_w, m."""
        return 4.0 * self.flow_area_m2 / self.wetted_perimeter_m


@dataclass(frozen=True)
class ChannelSolution:
    """Converged channel. Cell quantities come from the final sweep, at its input pressures."""

    edge_enthalpy_j_per_kg: tuple[float, ...]
    edge_pressure_pa: tuple[float, ...]
    inlet_pressure_pa: float
    inlet_loss_pa: float
    outlet_loss_pa: float
    mass_flux_kg_per_m2_s: float
    cell_pressure_pa: tuple[float, ...]
    cell_enthalpy_j_per_kg: tuple[float, ...]
    cell_temperature_k: tuple[float, ...]
    cell_density_kg_per_m3: tuple[float, ...]
    cell_viscosity_pa_s: tuple[float, ...]
    cell_reynolds: tuple[float, ...]
    cell_friction_factor: tuple[float, ...]
    cell_form_coefficient: tuple[float, ...]
    cell_acceleration_pa: tuple[float, ...]
    cell_gravity_pa: tuple[float, ...]
    cell_friction_pa: tuple[float, ...]
    cell_form_pa: tuple[float, ...]
    cell_total_pa: tuple[float, ...]
    sweeps: int
    last_pressure_change_pa: float

    @property
    def pressure_drop_pa(self) -> float:
        """Plenum inlet pressure minus outlet pressure, Pa."""
        return self.inlet_pressure_pa - self.edge_pressure_pa[-1] + self.outlet_loss_pa


def cell_edges_m(bottom_m: float, heights_m: Sequence[float]) -> list[float]:
    """Axial edges by sequential accumulation from the bottom elevation, double precision."""
    edges = [bottom_m]
    for dz in heights_m:
        edges.append(edges[-1] + dz)
    return edges


def cell_form_coefficients(
    edges: Sequence[float], grid_z: Sequence[float], grid_k: Sequence[float]
) -> list[float]:
    """Sum of grid loss coefficients per cell; z_s in cell k when z_{k-1/2} <= z_s < z_{k+1/2}."""
    n = len(edges) - 1
    form = [0.0] * n
    for z, k in zip(grid_z, grid_k, strict=True):
        if not edges[0] <= z <= edges[-1]:
            raise ValueError(f"grid elevation {z} m outside the channel")
        cell = min(bisect_right(edges, z) - 1, n - 1)
        form[cell] += k
    return form


def solve_channel(ch: Channel) -> ChannelSolution:
    """Solve TM Eqs. (15.8), (15.9), (15.13) by pressure sweeps iterated to round-off."""
    edges = cell_edges_m(0.0, ch.cell_heights_m)
    n = len(ch.cell_heights_m)
    form = cell_form_coefficients(edges, ch.grid_elevations_m, ch.grid_loss_coefficients)
    heat = [w + d for w, d in zip(ch.wall_heat_w, ch.direct_heat_w, strict=True)]
    g_flux = ch.mass_flow_kg_per_s / ch.flow_area_m2
    g2 = g_flux * g_flux
    dh = ch.hydraulic_diameter_m
    p_out = ch.outlet_pressure_pa

    # TM Eq. (15.8): edge enthalpies upward from the inlet.
    h_edge = [ch.inlet_enthalpy_j_per_kg]
    for q in heat:
        h_edge.append(h_edge[-1] + q / ch.mass_flow_kg_per_s)

    p_edge = [p_out] * (n + 1)
    p_inlet = p_out
    floor_pa = 8.0 * EPS * p_out
    for sweep in range(1, SWEEP_LIMIT + 1):
        edge = [liquid_state(p_edge[e], h_edge[e]) for e in range(n + 1)]
        v_edge = [1.0 / s.density_kg_per_m3 for s in edge]
        cells: list[Fluid] = []
        cell_p: list[float] = []
        cell_h: list[float] = []
        for k in range(n):
            cell_p.append(0.5 * (p_edge[k] + p_edge[k + 1]))
            cell_h.append(0.5 * (h_edge[k] + h_edge[k + 1]))
            cells.append(liquid_state(cell_p[-1], cell_h[-1]))
        reynolds: list[float] = []
        friction_factor: list[float] = []
        accel: list[float] = []
        gravity: list[float] = []
        fric: list[float] = []
        formp: list[float] = []
        total: list[float] = []
        for k in range(n):
            state = cells[k]
            v_cell = 1.0 / state.density_kg_per_m3
            re = g_flux * dh / state.viscosity_pa_s
            f, _ = darcy_friction(re, ch.friction_coefficient, ch.friction_exponent)
            dz = ch.cell_heights_m[k]
            a_k = g2 * (v_edge[k + 1] - v_edge[k])
            g_k = state.density_kg_per_m3 * GRAVITY_M_PER_S2 * dz
            f_k = f * dz / dh * g2 * v_cell / 2.0
            form_k = form[k] * g2 * v_cell / 2.0
            reynolds.append(re)
            friction_factor.append(f)
            accel.append(a_k)
            gravity.append(g_k)
            fric.append(f_k)
            formp.append(form_k)
            total.append(a_k + g_k + f_k + form_k)
        # TM Eq. (15.9) march downward from the outlet edge; outlet loss at edge K.
        p_new = [0.0] * (n + 1)
        p_new[n] = p_out + ch.outlet_loss_coefficient * g2 * v_edge[n] / 2.0
        for k in reversed(range(n)):
            p_new[k] = p_new[k + 1] + total[k]
        p_inlet_new = p_new[0] + ch.inlet_loss_coefficient * g2 * v_edge[0] / 2.0
        change = max(
            max(abs(a - b) for a, b in zip(p_new, p_edge, strict=True)),
            abs(p_inlet_new - p_inlet),
        )
        p_edge = p_new
        p_inlet = p_inlet_new
        if change <= max(CONVERGENCE_RELATIVE * abs(p_inlet - p_out), floor_pa):
            return ChannelSolution(
                edge_enthalpy_j_per_kg=tuple(h_edge),
                edge_pressure_pa=tuple(p_edge),
                inlet_pressure_pa=p_inlet,
                inlet_loss_pa=p_inlet - p_edge[0],
                outlet_loss_pa=p_edge[n] - p_out,
                mass_flux_kg_per_m2_s=g_flux,
                cell_pressure_pa=tuple(cell_p),
                cell_enthalpy_j_per_kg=tuple(cell_h),
                cell_temperature_k=tuple(c.temperature_k for c in cells),
                cell_density_kg_per_m3=tuple(c.density_kg_per_m3 for c in cells),
                cell_viscosity_pa_s=tuple(c.viscosity_pa_s for c in cells),
                cell_reynolds=tuple(reynolds),
                cell_friction_factor=tuple(friction_factor),
                cell_form_coefficient=tuple(form),
                cell_acceleration_pa=tuple(accel),
                cell_gravity_pa=tuple(gravity),
                cell_friction_pa=tuple(fric),
                cell_form_pa=tuple(formp),
                cell_total_pa=tuple(total),
                sweeps=sweep,
                last_pressure_change_pa=change,
            )
    raise RuntimeError(f"pressure sweeps did not converge in {SWEEP_LIMIT} sweeps")


@dataclass(frozen=True)
class FlowSplit:
    """Converged flow split of TM Eq. (15.15)."""

    mass_flow_kg_per_s: tuple[float, ...]
    channel_pressure_drop_pa: tuple[float, ...]
    core_pressure_drop_pa: float
    bypass_mass_flow_kg_per_s: float
    bypass_pressure_drop_pa: float
    residual: float
    newton_iterations: int


def _drop(ch: Channel, mass_flow_kg_per_s: float) -> float:
    return solve_channel(replace(ch, mass_flow_kg_per_s=mass_flow_kg_per_s)).pressure_drop_pa


def split_flow(
    channels: Sequence[Channel],
    core_mass_flow_kg_per_s: float,
    bypass: Channel | None,
    bypass_fraction: float,
) -> FlowSplit:
    """Solve Delta p_i(W_i) = Delta p_c and sum W_i = (1 - f_b) W_core by Newton iteration."""
    n = len(channels)
    core_flow = (1.0 - bypass_fraction) * core_mass_flow_kg_per_s
    area = sum(ch.flow_area_m2 for ch in channels)
    w0 = [core_flow * ch.flow_area_m2 / area for ch in channels]
    dp0 = [_drop(ch, w) for ch, w in zip(channels, w0, strict=True)]
    dp_c0 = sum(w * dp for w, dp in zip(w0, dp0, strict=True)) / sum(w0)
    w_ref = core_flow / n
    dp_ref = dp_c0

    def residual(u: Array) -> Array:
        flows = u[:n] * w_ref
        dp_c = u[n] * dp_ref
        r = [(_drop(ch, float(w)) - dp_c) / dp_ref for ch, w in zip(channels, flows, strict=True)]
        r.append((float(np.sum(flows)) - core_flow) / w_ref)
        return np.asarray(r, dtype=np.float64)

    u = np.asarray([w / w_ref for w in w0] + [dp_c0 / dp_ref], dtype=np.float64)
    iterations = 0
    for iteration in range(1, NEWTON_LIMIT + 1):
        iterations = iteration
        r = residual(u)
        if float(np.max(np.abs(r))) <= NEWTON_RESIDUAL:
            break
        jac = np.empty((n + 1, n + 1), dtype=np.float64)
        for j in range(n + 1):
            step = 1.0e-7 * max(abs(float(u[j])), 1.0)
            perturbed = u.copy()
            perturbed[j] += step
            jac[:, j] = (residual(perturbed) - r) / step
        u = u - np.linalg.solve(jac, r)
    else:
        raise RuntimeError("flow split Newton iteration did not converge")

    flows = [float(x) * w_ref for x in u[:n]]
    drops = [_drop(ch, w) for ch, w in zip(channels, flows, strict=True)]
    bypass_flow = bypass_fraction * core_mass_flow_kg_per_s
    bypass_drop = _drop(bypass, bypass_flow) if bypass is not None else 0.0
    return FlowSplit(
        mass_flow_kg_per_s=tuple(flows),
        channel_pressure_drop_pa=tuple(drops),
        core_pressure_drop_pa=sum(drops) / n,
        bypass_mass_flow_kg_per_s=bypass_flow,
        bypass_pressure_drop_pa=bypass_drop,
        residual=float(np.max(np.abs(residual(u)))),
        newton_iterations=iterations,
    )


def sine_heat_split(edges: Sequence[float], power_w: float) -> tuple[list[float], list[float]]:
    """Cosine axial shape Q_k = P [cos(pi z_lo/H) - cos(pi z_hi/H)] / 2; wall 0.962 Q_k."""
    top = edges[-1]
    wall: list[float] = []
    direct: list[float] = []
    for k in range(len(edges) - 1):
        shape = math.cos(math.pi * edges[k] / top) - math.cos(math.pi * edges[k + 1] / top)
        q = power_w * shape / 2.0
        wall.append(WALL_FRACTION * q)
        direct.append(q - WALL_FRACTION * q)
    return wall, direct


def base_channel(power_w: float, inlet_loss: float, mass_flow: float) -> Channel:
    """Assembly channel with the BEAVRS-like geometry and the common axial mesh."""
    edges = cell_edges_m(0.0, CELL_HEIGHTS_M)
    wall, direct = sine_heat_split(edges, power_w)
    return Channel(
        flow_area_m2=assembly_flow_area_m2(),
        wetted_perimeter_m=assembly_wetted_perimeter_m(),
        heated_perimeter_m=assembly_heated_perimeter_m(),
        cell_heights_m=CELL_HEIGHTS_M,
        grid_elevations_m=GRID_ELEVATIONS_M,
        grid_loss_coefficients=GRID_LOSS_COEFFICIENTS,
        inlet_loss_coefficient=inlet_loss,
        outlet_loss_coefficient=OUTLET_LOSS,
        friction_coefficient=FRICTION_A,
        friction_exponent=FRICTION_B,
        mass_flow_kg_per_s=mass_flow,
        inlet_enthalpy_j_per_kg=region1_enthalpy(PRESSURE_OUT_PA, INLET_TEMPERATURE_K),
        outlet_pressure_pa=PRESSURE_OUT_PA,
        wall_heat_w=tuple(wall),
        direct_heat_w=tuple(direct),
    )


def bypass_channel(ref: Channel) -> Channel:
    """Unheated bypass: own flow area and wetted perimeter, no grids, no heat."""
    zeros = (0.0,) * len(ref.cell_heights_m)
    return replace(
        ref,
        flow_area_m2=BYPASS_FLOW_AREA_M2,
        wetted_perimeter_m=BYPASS_WETTED_PERIMETER_M,
        heated_perimeter_m=0.0,
        grid_elevations_m=(),
        grid_loss_coefficients=(),
        inlet_loss_coefficient=1.0,
        outlet_loss_coefficient=1.0,
        wall_heat_w=zeros,
        direct_heat_w=zeros,
    )


def _channel_rows(case: str, ch: Channel, sol: ChannelSolution) -> list[Row]:
    rows: list[Row] = []

    def add(quantity: str, index: int, value: float) -> None:
        rows.append((case, quantity, index, value))

    add("flow_area_m2", 0, ch.flow_area_m2)
    add("wetted_perimeter_m", 0, ch.wetted_perimeter_m)
    add("heated_perimeter_m", 0, ch.heated_perimeter_m)
    add("bottom_elevation_m", 0, 0.0)
    for k, dz in enumerate(ch.cell_heights_m):
        add("cell_height_m", k, dz)
    for i, (z, kg) in enumerate(zip(ch.grid_elevations_m, ch.grid_loss_coefficients, strict=True)):
        add("grid_elevation_m", i, z)
        add("grid_loss_coefficient", i, kg)
    add("inlet_loss_coefficient", 0, ch.inlet_loss_coefficient)
    add("outlet_loss_coefficient", 0, ch.outlet_loss_coefficient)
    add("friction_turbulent_coefficient", 0, ch.friction_coefficient)
    add("friction_turbulent_exponent", 0, ch.friction_exponent)
    add("mass_flow_kg_per_s", 0, ch.mass_flow_kg_per_s)
    add("inlet_enthalpy_j_per_kg", 0, ch.inlet_enthalpy_j_per_kg)
    add("outlet_pressure_pa", 0, ch.outlet_pressure_pa)
    for k, (w, d) in enumerate(zip(ch.wall_heat_w, ch.direct_heat_w, strict=True)):
        add("wall_heat_w", k, w)
        add("direct_heat_w", k, d)
    for e, (h, p) in enumerate(zip(sol.edge_enthalpy_j_per_kg, sol.edge_pressure_pa, strict=True)):
        add("edge_enthalpy_j_per_kg", e, h)
        add("edge_pressure_pa", e, p)
    add("inlet_pressure_pa", 0, sol.inlet_pressure_pa)
    add("inlet_loss_pa", 0, sol.inlet_loss_pa)
    add("outlet_loss_pa", 0, sol.outlet_loss_pa)
    add("pressure_drop_pa", 0, sol.pressure_drop_pa)
    add("mass_flux_kg_per_m2_s", 0, sol.mass_flux_kg_per_m2_s)
    cell_columns: tuple[tuple[str, tuple[float, ...]], ...] = (
        ("cell_pressure_pa", sol.cell_pressure_pa),
        ("mean_enthalpy_j_per_kg", sol.cell_enthalpy_j_per_kg),
        ("temperature_k", sol.cell_temperature_k),
        ("density_kg_per_m3", sol.cell_density_kg_per_m3),
        ("viscosity_pa_s", sol.cell_viscosity_pa_s),
        ("reynolds", sol.cell_reynolds),
        ("friction_factor", sol.cell_friction_factor),
        ("form_loss_coefficient", sol.cell_form_coefficient),
        ("acceleration_pa", sol.cell_acceleration_pa),
        ("gravity_pa", sol.cell_gravity_pa),
        ("friction_pa", sol.cell_friction_pa),
        ("form_pa", sol.cell_form_pa),
        ("total_pa", sol.cell_total_pa),
    )
    for quantity, values in cell_columns:
        for k, value in enumerate(values):
            add(quantity, k, value)
    return rows


def _lattice_rows() -> list[Row]:
    area = assembly_flow_area_m2()
    wetted = assembly_wetted_perimeter_m()
    values = (
        ("assembly_pitch_m", PITCH_M),
        ("fuel_rod_count", float(FUEL_ROD_COUNT)),
        ("fuel_rod_outer_radius_m", FUEL_ROD_RADIUS_M),
        ("tube_count", float(TUBE_COUNT)),
        ("tube_outer_radius_m", TUBE_RADIUS_M),
        ("flow_area_m2", area),
        ("wetted_perimeter_m", wetted),
        ("heated_perimeter_m", assembly_heated_perimeter_m()),
        ("hydraulic_diameter_m", 4.0 * area / wetted),
    )
    return [("lattice", quantity, 0, value) for quantity, value in values]


def _flow_split_rows(case: str, split: FlowSplit, bypass_fraction: float) -> list[Row]:
    rows: list[Row] = [
        (case, "bypass_fraction", 0, bypass_fraction),
        (case, "core_pressure_drop_pa", 0, split.core_pressure_drop_pa),
    ]
    for i, (w, dp) in enumerate(
        zip(split.mass_flow_kg_per_s, split.channel_pressure_drop_pa, strict=True)
    ):
        rows.append((case, "mass_flow_kg_per_s", i, w))
        rows.append((case, "channel_pressure_drop_pa", i, dp))
    if bypass_fraction > 0.0:
        rows.append((case, "bypass_mass_flow_kg_per_s", 0, split.bypass_mass_flow_kg_per_s))
        rows.append((case, "bypass_pressure_drop_pa", 0, split.bypass_pressure_drop_pa))
    return rows


def _closure_rows() -> list[Row]:
    rows: list[Row] = []

    def case(name: str, pairs: Sequence[tuple[str, float]]) -> None:
        rows.extend((name, quantity, 0, value) for quantity, value in pairs)

    for name, re, a in (
        ("C_friction_re1000", 1000.0, FRICTION_A),
        ("C_friction_re10000", 1.0e4, FRICTION_A),
        ("C_friction_re450000", 4.5e5, FRICTION_A),
        ("C_friction_re450000_a0204", 4.5e5, 0.204),
        ("C_friction_re5000", 5000.0, FRICTION_A),
        ("C_friction_re4999_9", 4999.9, FRICTION_A),
        ("C_friction_re200000", 2.0e5, FRICTION_A),
        ("C_friction_re200000_1", 200000.1, FRICTION_A),
    ):
        f, flag = darcy_friction(re, a, FRICTION_B)
        case(
            name,
            (
                ("reynolds", re),
                ("turbulent_coefficient", a),
                ("friction_factor", f),
                ("out_of_range", float(flag)),
            ),
        )

    for name, re in (
        ("C_dittus_boelter", 4.5e5),
        ("C_dittus_boelter_re2100", 2100.0),
        ("C_dittus_boelter_re2100_5", 2100.5),
    ):
        h, in_range = dittus_boelter(re, 0.9, 0.55, 0.01222)
        case(
            name,
            (
                ("reynolds", re),
                ("prandtl", 0.9),
                ("conductivity_w_per_m_k", 0.55),
                ("hydraulic_diameter_m", 0.01222),
                ("coefficient_w_per_m2_k", h),
                ("out_of_range", float(not in_range)),
            ),
        )

    p_15 = PRESSURE_OUT_PA
    t_sat = saturation_temperature_k(p_15)
    superheat_k = 5.0
    case(
        "C_thom_p15_51MPa",
        (
            ("pressure_pa", p_15),
            ("saturation_temperature_k", t_sat),
            ("superheat_k", superheat_k),
            ("thom_coefficient", thom_coefficient_w_per_m2_k2(p_15)),
            ("heat_flux_w_per_m2", thom_heat_flux(p_15, t_sat + superheat_k, t_sat)),
            ("out_of_range", float(thom_out_of_range(p_15))),
        ),
    )
    for name, p in (
        ("C_thom_p_min", THOM_MIN_PA),
        ("C_thom_p_min_below", THOM_MIN_PA - 1.0),
        ("C_thom_p_max", THOM_MAX_PA),
        ("C_thom_p_max_above", THOM_MAX_PA + 1.0),
    ):
        case(name, (("pressure_pa", p), ("out_of_range", float(thom_out_of_range(p)))))

    for name, q, t_bulk in (
        ("C_wall_nucleate", 2.0e6, 600.0),
        ("C_wall_single", 1.0e6, 560.0),
    ):
        state = wall_temperature(q, t_bulk, t_sat, p_15, 4.5e5, 0.9, 0.55, 0.01222)
        case(
            name,
            (
                ("heat_flux_w_per_m2", q),
                ("bulk_temperature_k", t_bulk),
                ("saturation_temperature_k", t_sat),
                ("pressure_pa", p_15),
                ("wall_temperature_k", state.wall_temperature_k),
                ("effective_coefficient_w_per_m2_k", state.effective_coefficient_w_per_m2_k),
                ("nucleate_boiling", float(state.nucleate_boiling)),
                ("thom_out_of_range", float(state.thom_out_of_range)),
                ("dittus_boelter_out_of_range", float(state.dittus_boelter_out_of_range)),
            ),
        )

    case(
        "C_onb",
        (
            ("subcooling_k", 10.0),
            ("coefficient_w_per_m2_k", 4.0e4),
            ("pressure_pa", p_15),
            ("onset_heat_flux_w_per_m2", onset_nucleate_heat_flux(10.0, 4.0e4, p_15)),
        ),
    )
    case(
        "C_homogeneous",
        (
            ("quality", 0.1),
            ("liquid_density_kg_per_m3", 600.0),
            ("vapour_density_kg_per_m3", 100.0),
            ("multiplier", homogeneous_multiplier(0.1, 600.0, 100.0)),
        ),
    )
    return rows


def build_cases() -> tuple[list[Row], dict[str, ChannelSolution], dict[str, FlowSplit]]:
    """Solve every case. Returns CSV rows, channel solutions and flow splits keyed by case."""
    rows: list[Row] = _lattice_rows()
    solutions: dict[str, ChannelSolution] = {}
    splits: dict[str, FlowSplit] = {}

    channel_a = base_channel(CHANNEL_POWER_W, INLET_LOSS_A, MASS_FLOW_KG_PER_S)
    sol_a = solve_channel(channel_a)
    solutions["A"] = sol_a
    rows += _channel_rows("A", channel_a, sol_a)

    unheated = [base_channel(0.0, k, MASS_FLOW_KG_PER_S) for k in B_INLET_LOSS]
    core_flow = len(B_INLET_LOSS) * MASS_FLOW_KG_PER_S
    split_b1 = split_flow(unheated, core_flow, None, 0.0)
    splits["B1"] = split_b1
    for i, ch0 in enumerate(unheated):
        ch = replace(ch0, mass_flow_kg_per_s=split_b1.mass_flow_kg_per_s[i])
        sol = solve_channel(ch)
        solutions[f"B1_channel{i}"] = sol
        rows += _channel_rows(f"B1_channel{i}", ch, sol)
    rows += _flow_split_rows("B1", split_b1, 0.0)

    heated = [
        base_channel(f * CHANNEL_POWER_W, k, MASS_FLOW_KG_PER_S)
        for f, k in zip(B2_POWER_FACTORS, B_INLET_LOSS, strict=True)
    ]
    bypass = bypass_channel(heated[0])
    split_b2 = split_flow(heated, core_flow, bypass, BYPASS_FRACTION)
    splits["B2"] = split_b2
    for i, ch0 in enumerate(heated):
        ch = replace(ch0, mass_flow_kg_per_s=split_b2.mass_flow_kg_per_s[i])
        sol = solve_channel(ch)
        solutions[f"B2_channel{i}"] = sol
        rows += _channel_rows(f"B2_channel{i}", ch, sol)
    bypass = replace(bypass, mass_flow_kg_per_s=split_b2.bypass_mass_flow_kg_per_s)
    bypass_sol = solve_channel(bypass)
    solutions["B2_bypass"] = bypass_sol
    rows += _channel_rows("B2_bypass", bypass, bypass_sol)
    rows += _flow_split_rows("B2", split_b2, BYPASS_FRACTION)

    rows += _closure_rows()
    return rows, solutions, splits


def render_csv(rows: Sequence[Row]) -> str:
    """Long-format CSV: case, quantity, index, value with 17 significant digits."""
    lines = [",".join(CSV_COLUMNS)]
    lines += [f"{case},{quantity},{index},{value:.17g}" for case, quantity, index, value in rows]
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    """Write the reference table; the default path is the committed verification table."""
    parser = argparse.ArgumentParser(description="Coolant channel reference table (milestone 2.2).")
    parser.add_argument("output", nargs="?", type=Path, default=REFERENCE_CSV)
    args = parser.parse_args(argv)
    rows, _, _ = build_cases()
    args.output.write_text(render_csv(rows), encoding="utf-8")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
