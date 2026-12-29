# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The generic four-loop plant: Zion's primary loop (milestone 4 plan §8).

`DATA` holds every value of plan §8.2 that a source prints, as printed, with its source; its SI
value is computed from it, so that a conversion stands in one place (`UNIT_SI`). `plant` builds the
plant document from them for a core of a given heated length. What no source gives is marked [OURS]
with the way it was derived (plan §8.3).

Sources: UFSAR, Zion Station Updated Final Safety Analysis Report, volume 3 (ML081370016); BEMUSE,
NEA/CSNI/R(2008)6/VOL2, a RELAP5 model of Zion; FLECHT, NUREG/CR-2401 (a like plant); MSLB,
NEA/NSC/DOC(99)8.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass, replace
from typing import Final

from tools.inputs import plant as loop

INCH_M: Final = 0.0254
FOOT_M: Final = 0.3048
POUND_KG: Final = 0.45359237
GALLON_M3: Final = 231.0 * INCH_M**3
PSI_PA: Final = 6894.757293168
ATMOSPHERE_PA: Final = 101325.0
BTU_J: Final = 1055.05585262
HORSEPOWER_W: Final = 745.6998715822702
GRAVITY_M_S2: Final = 9.80665
HOUR_S: Final = 3600.0
MINUTE_S: Final = 60.0

# Printed unit -> (factor, offset): SI value = factor * printed + offset.
UNIT_SI: Final[Mapping[str, tuple[float, float]]] = {
    "1": (1.0, 0.0),
    "m": (1.0, 0.0),
    "m^2": (1.0, 0.0),
    "kg/s": (1.0, 0.0),
    "K": (1.0, 0.0),
    "MPa": (1.0e6, 0.0),
    "MW": (1.0e6, 0.0),
    "kW": (1.0e3, 0.0),
    "in": (INCH_M, 0.0),
    "ft": (FOOT_M, 0.0),
    "ft^2": (FOOT_M**2, 0.0),
    "ft^3": (FOOT_M**3, 0.0),
    "gal/min": (GALLON_M3 / MINUTE_S, 0.0),
    "lb/h": (POUND_KG / HOUR_S, 0.0),
    "lb ft^2": (POUND_KG * FOOT_M**2, 0.0),
    "Btu/h": (BTU_J / HOUR_S, 0.0),
    "hp": (HORSEPOWER_W, 0.0),
    "rpm": (2.0 * math.pi / MINUTE_S, 0.0),
    "psi": (PSI_PA, 0.0),
    "psig": (PSI_PA, ATMOSPHERE_PA),
    "degF": (5.0 / 9.0, 459.67 * 5.0 / 9.0),
}


@dataclass(frozen=True)
class Printed:
    """A value as its source prints it."""

    value: float
    unit: str
    source: str

    @property
    def si(self) -> float:
        factor, offset = UNIT_SI[self.unit]
        return factor * self.value + offset


DATA: Final[Mapping[str, Printed]] = {
    "thermal_power": Printed(3250.0, "MW", "BEMUSE Table A.1"),
    "coolant_flow": Printed(135.0e6, "lb/h", "UFSAR Table 5.1-1"),
    "vessel_inlet_temperature": Printed(530.2, "degF", "UFSAR Table 5.1-1"),
    "vessel_outlet_temperature": Printed(594.2, "degF", "UFSAR Table 5.1-1"),
    # Pipes, per loop.
    "hot_leg_diameter": Printed(29.0, "in", "UFSAR Table 5.4-13"),
    "hot_leg_length": Printed(6.86, "m", "FLECHT Table 4-3"),
    "suction_leg_diameter": Printed(31.0, "in", "UFSAR Table 5.4-13"),
    "suction_leg_length": Printed(11.3, "m", "FLECHT Table 4-3"),
    "cold_leg_diameter": Printed(27.5, "in", "UFSAR Table 5.4-13"),
    "cold_leg_length_one_loop": Printed(7.47, "m", "FLECHT Table 4-3, broken loop"),
    "cold_leg_length_three_loops": Printed(8.69, "m", "FLECHT Table 4-3, unbroken loops"),
    # Heights above the bottom of the heated fuel.
    "leg_elevation": Printed(5.224, "m", "FLECHT Table 4-3, cold leg centre"),
    "suction_leg_lowest_elevation": Printed(2.024, "m", "FLECHT Table 4-3"),
    "steam_generator_plenum_elevation": Printed(5.694, "m", "FLECHT Table 4-3"),
    "tube_sheet_elevation": Printed(7.291, "m", "FLECHT Table 4-3"),
    # Steam generator, each.
    "tube_count": Printed(3388.0, "1", "UFSAR Table 5.4-2"),
    "tube_outer_diameter": Printed(0.875, "in", "UFSAR Table 5.4-2"),
    "tube_wall": Printed(0.050, "in", "UFSAR Table 5.4-2"),
    "heat_transfer_area": Printed(51500.0, "ft^2", "UFSAR Table 5.4-2"),
    "steam_generator_volume": Printed(1080.0, "ft^3", "UFSAR Table 5.4-2"),
    "steam_generator_heat": Printed(2772.0e6, "Btu/h", "UFSAR Table 5.4-2"),
    "steam_temperature": Printed(506.3, "degF", "UFSAR Table 5.4-2"),
    # Pump, each.
    "pump_head": Printed(267.0, "ft", "UFSAR Table 5.4-1"),
    "pump_flow": Printed(87500.0, "gal/min", "UFSAR Table 5.4-1"),
    "pump_speed": Printed(1190.0, "rpm", "UFSAR Table 5.4-1"),
    "pump_suction_temperature": Printed(539.0, "degF", "UFSAR Table 5.4-1"),
    "pump_inertia": Printed(82000.0, "lb ft^2", "UFSAR Table 5.4-1"),
    "pump_volume": Printed(56.0, "ft^3", "UFSAR Table 5.4-1"),
    "motor_power": Printed(6000.0, "hp", "UFSAR Table 5.4-1"),
    # Vessel.
    "vessel_diameter": Printed(173.0, "in", "UFSAR Table 5.3-1, ID at shell"),
    "lower_plenum_volume": Printed(1050.0, "ft^3", "UFSAR Table 5.3-1"),
    "core_water_volume": Printed(665.0, "ft^3", "UFSAR Table 5.3-1"),
    "vessel_water_volume": Printed(4945.0, "ft^3", "UFSAR Table 5.3-1"),
    "downcomer_area": Printed(4.84, "m^2", "FLECHT Table 4-2"),
    "upper_plenum_area": Printed(11.098, "m^2", "FLECHT Table 4-2"),
    "upper_plenum_length": Printed(2.13, "m", "FLECHT Table 4-3"),
    "upper_head_flow": Printed(22.2, "kg/s", "BEMUSE Table A.5"),
    # Pressurizer; not in the plant document yet (plan §3 4.6).
    "pressurizer_water_volume": Printed(624.0, "ft^3", "UFSAR Table 5.4-22"),
    "pressurizer_steam_volume": Printed(1176.0, "ft^3", "UFSAR Table 5.4-22"),
    "pressurizer_diameter": Printed(84.0, "in", "UFSAR Table 5.4-22"),
    "heater_power": Printed(1800.0, "kW", "UFSAR Table 5.4-22"),
    "largest_spray": Printed(800.0, "gal/min", "UFSAR Table 5.4-22"),
    "surge_line_diameter": Printed(11.188, "in", "UFSAR Table 5.4-13"),
    "operating_pressure": Printed(2235.0, "psig", "UFSAR Table 5.1-2"),
    "proportional_heaters_begin": Printed(2250.0, "psig", "UFSAR Table 5.1-2"),
    "proportional_heaters_full": Printed(2220.0, "psig", "UFSAR Table 5.1-2"),
    "backup_heaters_on": Printed(2185.0, "psig", "UFSAR Table 5.1-2"),
    "spray_begins": Printed(2260.0, "psig", "UFSAR Table 5.1-2"),
    "spray_full": Printed(2310.0, "psig", "UFSAR Table 5.1-2"),
    "relief_valve_opens": Printed(2335.0, "psig", "UFSAR Table 5.1-2"),
    "relief_valve_flow": Printed(210000.0, "lb/h", "UFSAR Table 5.4-23, per valve"),
    # Pressure drops at full flow, which the report calls estimated.
    "hot_leg_drop": Printed(3.0, "psi", "UFSAR Table 5.3-2"),
    "steam_generator_drop": Printed(30.1, "psi", "UFSAR Table 5.3-2"),
    "suction_leg_drop": Printed(2.6, "psi", "UFSAR Table 5.3-2"),
    "cold_leg_drop": Printed(3.8, "psi", "UFSAR Table 5.3-2, pump discharge leg"),
    "vessel_drop": Printed(52.0, "psi", "UFSAR Table 5.3-2; not used, see plan Proposal 8"),
    # The same plant in BEMUSE's steady state, for the losses in the vessel.
    "bemuse_coolant_flow": Printed(17357.0, "kg/s", "BEMUSE Table A.1"),
    "bemuse_core_outlet_temperature": Printed(603.0, "K", "BEMUSE Table A.1"),
    "bemuse_core_bypass_flow": Printed(220.7, "kg/s", "BEMUSE Table A.4"),
    "bemuse_cold_leg_outlet_pressure": Printed(15.77, "MPa", "BEMUSE Table A.2"),
    "bemuse_lower_plenum_pressure": Printed(15.81, "MPa", "BEMUSE Table A.2"),
    "bemuse_core_bottom_pressure": Printed(15.75, "MPa", "BEMUSE Table A.2"),
    "bemuse_core_top_pressure": Printed(15.65, "MPa", "BEMUSE Table A.2"),
    "bemuse_hot_leg_inlet_pressure": Printed(15.53, "MPa", "BEMUSE Table A.2"),
    "bemuse_lower_plenum_height": Printed(0.2, "m", "BEMUSE Table A.2, above the vessel's bottom"),
    "system_volume": Printed(12710.0, "ft^3", "UFSAR Table 5.1-1"),
}

LOOPS: Final = 4

# Water at the operating pressure (IAPWS-IF97 region 1): at the vessel's inlet and outlet
# temperature, their mean, at the pumps' rated suction temperature, and saturated.
COLD_DENSITY_KG_M3: Final = 769.837
HOT_DENSITY_KG_M3: Final = 699.342
MEAN_DENSITY_KG_M3: Final = 0.5 * (COLD_DENSITY_KG_M3 + HOT_DENSITY_KG_M3)
PUMP_RATED_DENSITY_KG_M3: Final = 761.383
# Water in BEMUSE's steady state: in the cold leg, at the top of the core, and in the hot leg behind
# the mixing with the bypass; the first and the last from the heat balance.
BEMUSE_COLD_DENSITY_KG_M3: Final = 731.374
BEMUSE_CORE_TOP_DENSITY_KG_M3: Final = 652.558
BEMUSE_HOT_DENSITY_KG_M3: Final = 653.501
SATURATED_ENTHALPY_J_KG: Final = 1.6303e6

# BEMUSE Tables A.41 and A.42 (RELAP5's Westinghouse pump), octants 3 and 1, 2, and 4: the rotor
# turning forward or at rest.
HEAD_CURVE: Final = loop.HomologousCurve(
    by_speed=(
        (-1.0, 3.55),
        (-0.60, 2.73),
        (-0.32, 2.20),
        (-0.18, 2.00),
        (0.0, 1.73),
        (0.20, 1.50),
        (0.46, 1.24),
        (0.52, 1.23),
        (0.60, 1.24),
        (0.66, 1.24),
        (0.80, 1.17),
        (0.90, 1.10),
        (1.0, 1.00),
    ),
    by_forward_flow=(
        (0.0, -0.96),
        (0.10, -0.90),
        (0.20, -0.81),
        (0.30, -0.70),
        (0.40, -0.54),
        (0.53, -0.30),
        (0.65, 0.00),
        (0.80, 0.37),
        (1.0, 1.00),
    ),
    by_reversed_flow=(
        (-1.0, 3.55),
        (-0.89, 3.20),
        (-0.74, 2.80),
        (-0.60, 2.47),
        (-0.46, 2.20),
        (-0.20, 1.73),
        (0.0, 1.40),
    ),
)
TORQUE_CURVE: Final = loop.HomologousCurve(
    by_speed=(
        (-1.0, 2.98),
        (-0.82, 2.40),
        (-0.60, 1.87),
        (-0.46, 1.60),
        (-0.34, 1.40),
        (-0.20, 1.21),
        (-0.10, 1.10),
        (0.0, 1.01),
        (0.10, 0.96),
        (0.20, 0.92),
        (0.30, 0.90),
        (0.40, 0.89),
        (0.50, 0.91),
        (0.70, 0.99),
        (0.80, 1.02),
        (0.90, 1.02),
        (1.0, 1.00),
    ),
    by_forward_flow=(
        (0.0, -0.87),
        (0.10, -0.76),
        (0.20, -0.63),
        (0.30, -0.48),
        (0.40, -0.31),
        (0.74, 0.40),
        (1.0, 1.00),
    ),
    by_reversed_flow=(
        (-1.0, 2.98),
        (-0.91, 2.80),
        (-0.80, 2.60),
        (-0.70, 2.42),
        (-0.60, 2.25),
        (-0.42, 2.00),
        (0.0, 1.42),
    ),
)

# [OURS] Mesh: cells of about the length the water covers in 0.1 to 0.3 s.
HOT_LEG_CELLS: Final = 4
SUCTION_CELLS: Final = 3  # each of its two parts
COLD_LEG_CELLS: Final = 4
DOWNCOMER_CELLS: Final = 4
TUBE_CELLS: Final = 20
# [OURS] The surge line leaves the hot leg in its middle. It is on loop 4
# (SAIC 89/1532, the RCS interfaces); its length follows from BEMUSE Table A.26 (plan §8.3).
SURGE_POSITION: Final = 0.5
SURGE_LINE_LENGTH_M: Final = 20.2
SURGE_LINE_LOSS: Final = 1.5
# [OURS] The upper head's two paths are openings with the loss of a sharp entrance and an exit; the
# inlet's area follows from its flow. Their lengths are only an inertia.
OPENING_LOSS: Final = 1.5
OPENING_LENGTH_M: Final = 0.2
HEAD_OUTLET_AREA_M2: Final = 0.1
# Zion's core, whose water volume and height give its flow area.
ZION_HEATED_LENGTH_M: Final = 3.6576
# Of the loss from the cold leg to the lower plenum, the part at the inlet nozzle; the rest is the
# downcomer's: 0.372 and 0.124 bar at Doel 2, NUREG/IA-0008 Table 4.4. BEMUSE does not divide it.
INLET_NOZZLE_SHARE: Final = 0.75


def _si(name: str) -> float:
    return DATA[name].si


def circle_area(diameter_m: float) -> float:
    return 0.25 * math.pi * diameter_m**2


def loss_coefficient(drop_pa: float, flow_kg_s: float, area_m2: float, density: float) -> float:
    """K of drop = K W^2 / (2 rho A^2)."""
    return 2.0 * density * area_m2**2 * drop_pa / flow_kg_s**2


@dataclass(frozen=True)
class VesselLosses:
    """Pressure lost in the vessel outside the fuel in BEMUSE's steady state, Pa, and the loss
    coefficients that follow (plan §8.3)."""

    cold_leg_to_plenum_pa: float
    plenum_to_core_pa: float
    core_pa: float
    core_to_hot_leg_pa: float
    inlet_nozzle: float  # on the cold leg's area
    downcomer: float  # on the downcomer's area
    core_inlet: float  # on the core's flow area
    outlet_nozzle: float  # on the hot leg's area


def _core_flow_area() -> float:
    return _si("core_water_volume") / ZION_HEATED_LENGTH_M


def _lower_plenum_depth() -> float:
    """[OURS] The lower plenum is the hemispherical bottom and a cylinder on it."""
    radius = 0.5 * _si("vessel_diameter")
    cylinder = _si("lower_plenum_volume") - 2.0 / 3.0 * math.pi * radius**3
    return radius + cylinder / circle_area(_si("vessel_diameter"))


def vessel_losses() -> VesselLosses:
    """The losses between BEMUSE's points: the difference of pressure + rho g z + rho v^2 / 2.
    What height and speed do to the pressure is thereby left out; the engine computes it itself."""
    flow = _si("bemuse_coolant_flow")
    through_core = flow - _si("upper_head_flow")
    through_fuel = through_core - _si("bemuse_core_bypass_flow")
    cold, top, hot = (
        BEMUSE_COLD_DENSITY_KG_M3,
        BEMUSE_CORE_TOP_DENSITY_KG_M3,
        BEMUSE_HOT_DENSITY_KG_M3,
    )
    cold_area = LOOPS * circle_area(_si("cold_leg_diameter"))
    hot_area = LOOPS * circle_area(_si("hot_leg_diameter"))
    core_area = _core_flow_area()

    def velocity_head(mass_flow: float, density: float, area: float) -> float:
        return mass_flow**2 / (2.0 * density * area**2)

    def weight(density: float, height: float) -> float:
        return density * GRAVITY_M_S2 * height

    leg = _si("leg_elevation")
    plenum = _si("bemuse_lower_plenum_height") - _lower_plenum_depth()
    bottom_head = velocity_head(through_fuel, cold, core_area)
    top_head = velocity_head(through_fuel, top, core_area)
    to_plenum = (
        _si("bemuse_cold_leg_outlet_pressure")
        - _si("bemuse_lower_plenum_pressure")
        + velocity_head(flow, cold, cold_area)
        + weight(cold, leg - plenum)
    )
    to_core = (
        _si("bemuse_lower_plenum_pressure")
        - _si("bemuse_core_bottom_pressure")
        - bottom_head
        + weight(cold, plenum)
    )
    in_core = (
        _si("bemuse_core_bottom_pressure")
        - _si("bemuse_core_top_pressure")
        + bottom_head
        - top_head
        - weight(0.5 * (cold + top), ZION_HEATED_LENGTH_M)
    )
    to_hot_leg = (
        _si("bemuse_core_top_pressure")
        - _si("bemuse_hot_leg_inlet_pressure")
        + top_head
        - velocity_head(flow, hot, hot_area)
        - weight(hot, leg - ZION_HEATED_LENGTH_M)
    )
    nozzle = INLET_NOZZLE_SHARE * to_plenum
    return VesselLosses(
        cold_leg_to_plenum_pa=to_plenum,
        plenum_to_core_pa=to_core,
        core_pa=in_core,
        core_to_hot_leg_pa=to_hot_leg,
        inlet_nozzle=nozzle / velocity_head(flow, cold, cold_area),
        downcomer=(to_plenum - nozzle) / velocity_head(flow, cold, _si("downcomer_area")),
        core_inlet=to_core / velocity_head(through_core, cold, core_area),
        outlet_nozzle=to_hot_leg / velocity_head(flow, hot, hot_area),
    )


def _steam_generator(loop_flow: float, count: int) -> loop.SteamGenerator:
    """Mean tube length from the heat transfer area, the plena from the volume left after the
    tubes, the conductance from the heat over the logarithmic mean temperature difference, the
    tubes' top as if the bend were straight (plan §8.3)."""
    tubes = DATA["tube_count"].si
    outer = _si("tube_outer_diameter")
    inner = outer - 2.0 * _si("tube_wall")
    length = _si("heat_transfer_area") / (tubes * math.pi * outer)
    area = tubes * circle_area(inner)
    plenum = 0.5 * (_si("steam_generator_volume") - area * length)
    hot = _si("vessel_outlet_temperature") - _si("steam_temperature")
    cold = _si("vessel_inlet_temperature") - _si("steam_temperature")
    mean_difference = (hot - cold) / math.log(hot / cold)
    sheet = _si("tube_sheet_elevation")
    return loop.SteamGenerator(
        tube_count=round(tubes),
        tube_inner_diameter_m=inner,
        tube_length_m=length,
        tube_cells=TUBE_CELLS,
        inlet_plenum_volume_m3=plenum,
        outlet_plenum_volume_m3=plenum,
        loss_coefficient=loss_coefficient(
            _si("steam_generator_drop"), loop_flow, area, MEAN_DENSITY_KG_M3
        ),
        conductance_w_k=_si("steam_generator_heat") / mean_difference,
        nozzle_elevation_m=_si("steam_generator_plenum_elevation"),
        tube_sheet_elevation_m=sheet,
        tube_top_elevation_m=sheet + 0.5 * length,
        count=count,
    )


def _pump(count: int) -> loop.Pump:
    speed = _si("pump_speed")
    return loop.Pump(
        elevation_m=_si("leg_elevation"),
        volume_m3=_si("pump_volume"),
        rated_head_m=_si("pump_head"),
        rated_flow_m3_s=_si("pump_flow"),
        rated_speed_rad_s=speed,
        rated_torque_n_m=_si("motor_power") / speed,  # the motor's rating (plan §8.3)
        rated_density_kg_m3=PUMP_RATED_DENSITY_KG_M3,
        inertia_kg_m2=_si("pump_inertia"),
        head_curve=HEAD_CURVE,
        torque_curve=TORQUE_CURVE,
        count=count,
    )


def _loop_components(suffix: str, count: int) -> dict[str, loop.Component]:
    """One loop with its quarter of the downcomer, or `count` equal ones."""
    flow = _si("coolant_flow") / LOOPS
    leg, low = _si("leg_elevation"), _si("suction_leg_lowest_elevation")
    nozzle = _si("steam_generator_plenum_elevation")
    hot_area = circle_area(_si("hot_leg_diameter"))
    suction_area = circle_area(_si("suction_leg_diameter"))
    cold_area = circle_area(_si("cold_leg_diameter"))
    downcomer_area = _si("downcomer_area") / LOOPS
    # [OURS] The suction leg is two pipes that meet at its lowest point, each with half of the
    # horizontal length and half of the loss.
    suction_loss = 0.5 * loss_coefficient(
        _si("suction_leg_drop"), flow, suction_area, COLD_DENSITY_KG_M3
    )
    horizontal = 0.5 * (_si("suction_leg_length") - (nozzle - low) - (leg - low))
    cold_length = (
        _si("cold_leg_length_one_loop") + (LOOPS - 1) * _si("cold_leg_length_three_loops")
    ) / LOOPS
    head_flow = _si("upper_head_flow") / LOOPS
    losses = vessel_losses()
    # From the top of the downcomer to the upper plenum, past the upper head: the downcomer, the
    # core's inlet and the core. The flow and the losses are both BEMUSE's.
    across = (
        (1.0 - INLET_NOZZLE_SHARE) * losses.cold_leg_to_plenum_pa
        + losses.plenum_to_core_pa
        + losses.core_pa
    )
    opening = head_flow * math.sqrt(OPENING_LOSS / (2.0 * BEMUSE_COLD_DENSITY_KG_M3 * across))
    return {
        f"hot_leg{suffix}": loop.Pipe(
            length_m=_si("hot_leg_length"),
            flow_area_m2=hot_area,
            # The vessel's outlet nozzle and the leg.
            loss_coefficient=losses.outlet_nozzle
            + loss_coefficient(_si("hot_leg_drop"), flow, hot_area, HOT_DENSITY_KG_M3),
            inlet_elevation_m=leg,
            outlet_elevation_m=nozzle,
            cells=HOT_LEG_CELLS,
            count=count,
        ),
        f"steam_generator{suffix}": _steam_generator(flow, count),
        f"suction_down{suffix}": loop.Pipe(
            length_m=nozzle - low + horizontal,
            flow_area_m2=suction_area,
            loss_coefficient=suction_loss,
            inlet_elevation_m=nozzle,
            outlet_elevation_m=low,
            cells=SUCTION_CELLS,
            count=count,
        ),
        f"suction_up{suffix}": loop.Pipe(
            length_m=leg - low + horizontal,
            flow_area_m2=suction_area,
            loss_coefficient=suction_loss,
            inlet_elevation_m=low,
            outlet_elevation_m=leg,
            cells=SUCTION_CELLS,
            count=count,
        ),
        f"pump{suffix}": _pump(count),
        f"cold_leg{suffix}": loop.Pipe(
            length_m=cold_length,
            flow_area_m2=cold_area,
            # The leg and the vessel's inlet nozzle.
            loss_coefficient=loss_coefficient(
                _si("cold_leg_drop"), flow, cold_area, COLD_DENSITY_KG_M3
            )
            + losses.inlet_nozzle,
            inlet_elevation_m=leg,
            outlet_elevation_m=leg,
            cells=COLD_LEG_CELLS,
            count=count,
        ),
        f"downcomer{suffix}": loop.Pipe(
            length_m=leg,
            flow_area_m2=downcomer_area,
            loss_coefficient=losses.downcomer,
            inlet_elevation_m=leg,
            outlet_elevation_m=0.0,
            cells=DOWNCOMER_CELLS,
            side_position=0.0,
            count=count,
        ),
        f"head_inlet{suffix}": loop.Pipe(
            length_m=OPENING_LENGTH_M,
            flow_area_m2=opening,
            loss_coefficient=OPENING_LOSS,
            inlet_elevation_m=leg,
            outlet_elevation_m=leg,
            cells=1,
            count=count,
        ),
    }


def _shared_components(heated_length_m: float) -> dict[str, loop.Component]:
    """The vessel's plena, the upper head's outlet, the surge line and the pressure boundary."""
    leg = _si("leg_elevation")
    vessel_area = circle_area(_si("vessel_diameter"))
    lower_volume = _si("lower_plenum_volume")
    # [OURS] The last piece of the way to the core, where the flows of all loops have joined.
    core_inlet = loop.Pipe(
        length_m=OPENING_LENGTH_M,
        flow_area_m2=_core_flow_area(),
        loss_coefficient=vessel_losses().core_inlet,
        inlet_elevation_m=-OPENING_LENGTH_M,
        outlet_elevation_m=0.0,
        cells=1,
    )
    upper_volume = _si("upper_plenum_area") * _si("upper_plenum_length")
    upper_top = heated_length_m + _si("upper_plenum_length")
    # The upper head is all vessel water outside the flow path (plan, Proposal 2).
    head_volume = _si("vessel_water_volume") - (
        lower_volume + _si("core_water_volume") + upper_volume + _si("downcomer_area") * leg
    )
    surge_height = leg + SURGE_POSITION * (_si("steam_generator_plenum_elevation") - leg)
    return {
        "lower_plenum": loop.Plenum(
            lower_volume - core_inlet.flow_area_m2 * core_inlet.length_m,
            -_lower_plenum_depth(),
            0.0,
        ),
        "core_inlet": core_inlet,
        "core": loop.Core(),
        "upper_plenum": loop.Plenum(upper_volume, heated_length_m, upper_top),
        # [OURS] From the legs' height up, as high as its water stands in the vessel.
        "upper_head": loop.Plenum(head_volume, leg, leg + head_volume / vessel_area),
        "head_outlet": loop.Pipe(
            length_m=OPENING_LENGTH_M,
            flow_area_m2=HEAD_OUTLET_AREA_M2,
            loss_coefficient=OPENING_LOSS,
            inlet_elevation_m=upper_top,
            outlet_elevation_m=upper_top,
            cells=1,
        ),
        "surge_line": loop.Pipe(
            length_m=SURGE_LINE_LENGTH_M,
            flow_area_m2=circle_area(_si("surge_line_diameter")),
            loss_coefficient=SURGE_LINE_LOSS,
            inlet_elevation_m=surge_height,
            outlet_elevation_m=surge_height,
            cells=1,
        ),
        "pressure_boundary": loop.PressureBoundary(SATURATED_ENTHALPY_J_KG),
    }


def plant(heated_length_m: float, *, merged: bool = False) -> loop.Plant:
    """Zion's loops around a core of `heated_length_m`: four, or with `merged` one that stands for
    four. The losses of the core itself are the engine's (plan, Proposal 8)."""
    components = _shared_components(heated_length_m)
    connections = loop.chain("=lower_plenum", "core_inlet", "core", "=upper_plenum")
    connections += loop.chain("=upper_head", "head_outlet", "=upper_plenum")
    suffixes = [""] if merged else [f"_{number}" for number in range(1, LOOPS + 1)]
    for suffix in suffixes:
        components |= _loop_components(suffix, LOOPS if merged else 1)
        around = ("hot_leg", "steam_generator", "suction_down", "suction_up", "pump", "cold_leg")
        names = [f"{name}{suffix}" for name in (*around, "downcomer")]
        connections += loop.chain("=upper_plenum", *names, "=lower_plenum")
        connections.append((f"downcomer{suffix}.side", f"head_inlet{suffix}.inlet"))
        connections += loop.chain(f"head_inlet{suffix}", "=upper_head")
    surge_leg = f"hot_leg{suffixes[-1]}"
    leg = components[surge_leg]
    assert isinstance(leg, loop.Pipe)
    components[surge_leg] = replace(leg, side_position=SURGE_POSITION)
    connections.append((f"{surge_leg}.side", "surge_line.inlet"))
    connections += loop.chain("surge_line", "=pressure_boundary")
    return loop.Plant(components=components, connections=tuple(connections))
