# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The generic four-loop plant: Zion's primary loop (milestone 4 plan §8).

`DATA` holds every value of plan §8.2 that a source prints, as printed, with its source; its SI
value is computed from it, so that a conversion stands in one place (`UNIT_SI`). `plant` builds the
plant document from them for a core of a given heated length. What no source gives is marked [OURS]
with the way it was derived (plan §8.3).

The secondary side (milestone 5 plan §8) is Zion's, with the steam valves of the plant that the
Westinghouse manual describes, the shell of Surry's like steam generators and the feedwater
temperatures of McGuire and Catawba.

Sources: UFSAR, Zion Station Updated Final Safety Analysis Report, volume 3 (ML081370016); BEMUSE,
NEA/CSNI/R(2008)6/VOL2, a RELAP5 model of Zion; FLECHT, NUREG/CR-2401 (a like plant); MSLB,
NEA/NSC/DOC(99)8; Westinghouse manual, NRC Westinghouse Technology Systems Manual, §3.2 and §10.2
(ML11223A213, ML11223A287), and all its sections (ML20057E160); McGuire/Catawba, RETRAN benchmark
analyses (ML010040120); Surry, steam generator repair program (ML19093A567); Turkey Point, safety
report (ML011130297).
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
    "t": (1000.0, 0.0),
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
    # Charging, seal water and letdown (plan §3 4.7).
    "charging_flow": Printed(
        55.0, "gal/min", "Westinghouse manual (ML11223A214) §4.1, into one cold leg"
    ),
    "charging_temperature": Printed(500.0, "degF", "Westinghouse manual (ML11223A214) §4.1"),
    "seal_flow": Printed(5.0, "gal/min", "Westinghouse manual (ML11223A214) §4.1, into each pump"),
    # Milestone 5 plan §8: the UFSAR gives the largest flows by the ratios of a leak of 10 gal/min.
    "largest_charging_flow": Printed(100.0, "gal/min", "UFSAR §5.2.5.1, without seal water"),
    "largest_letdown": Printed(120.0, "gal/min", "UFSAR §5.2.5.1"),
    "cold_charging_temperature": Printed(
        130.0, "degF", "Westinghouse manual (ML11223A214) §4.1.3.1, before its heat exchanger"
    ),
    "seal_temperature": Printed(130.0, "degF", "Westinghouse manual (ML11223A214) §4.1"),
    # Vessel.
    "vessel_diameter": Printed(173.0, "in", "UFSAR Table 5.3-1, ID at shell"),
    "lower_plenum_volume": Printed(1050.0, "ft^3", "UFSAR Table 5.3-1"),
    "core_water_volume": Printed(665.0, "ft^3", "UFSAR Table 5.3-1"),
    "vessel_water_volume": Printed(4945.0, "ft^3", "UFSAR Table 5.3-1"),
    "downcomer_area": Printed(4.84, "m^2", "FLECHT Table 4-2"),
    "upper_plenum_area": Printed(11.098, "m^2", "FLECHT Table 4-2"),
    "upper_plenum_length": Printed(2.13, "m", "FLECHT Table 4-3"),
    "upper_head_flow": Printed(22.2, "kg/s", "BEMUSE Table A.5"),
    # Pressurizer. UFSAR's division belongs to Zion's cooler water; the manual's to about BEAVRS's
    # and is used (plan §8.5).
    "pressurizer_water_volume": Printed(624.0, "ft^3", "UFSAR Table 5.4-22; not used"),
    "pressurizer_steam_volume": Printed(1176.0, "ft^3", "UFSAR Table 5.4-22; not used"),
    "full_power_water_volume": Printed(1080.0, "ft^3", "Westinghouse manual Table 3.2-2"),
    "full_power_steam_volume": Printed(720.0, "ft^3", "Westinghouse manual Table 3.2-2"),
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
    "relief_valve_full": Printed(2350.0, "psig", "UFSAR Table 5.4-23, pressure of the flow"),
    "safety_valve_opens": Printed(2485.0, "psig", "UFSAR Table 5.4-23"),
    "safety_valve_flow": Printed(420000.0, "lb/h", "UFSAR Table 5.4-23, per valve"),
    "relief_tank_volume": Printed(1800.0, "ft^3", "UFSAR Table 5.4-22"),
    "relief_tank_temperature": Printed(120.0, "degF", "UFSAR Table 5.4-22, the highest"),
    "relief_tank_nitrogen": Printed(3.0, "psig", "Westinghouse manual §3.2"),
    "relief_tank_rupture": Printed(100.0, "psig", "UFSAR Table 5.4-22"),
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
    # Heat structures of BEMUSE (plan §8.3), the whole vessel: radii; areas of the water on the
    # left (inner) and right (outer) side of a cylinder; thickness and area of a plate.
    "bemuse_3000_inner_radius": Printed(2.172, "m", "BEMUSE heat structure 3000"),
    "bemuse_3000_outer_radius": Printed(2.445, "m", "BEMUSE heat structure 3000"),
    "bemuse_3000_left_area": Printed(53.37, "m^2", "BEMUSE heat structure 3000"),
    "bemuse_3150_inner_radius": Printed(2.013, "m", "BEMUSE heat structure 3150"),
    "bemuse_3150_outer_radius": Printed(2.083, "m", "BEMUSE heat structure 3150"),
    "bemuse_3150_left_area": Printed(70.03, "m^2", "BEMUSE heat structure 3150"),
    "bemuse_3150_right_area": Printed(72.46, "m^2", "BEMUSE heat structure 3150"),
    "bemuse_3160_inner_radius": Printed(2.197, "m", "BEMUSE heat structure 3160"),
    "bemuse_3160_outer_radius": Printed(2.416, "m", "BEMUSE heat structure 3160"),
    "bemuse_3160_left_area": Printed(76.44, "m^2", "BEMUSE heat structure 3160"),
    "bemuse_3200_inner_radius": Printed(1.880, "m", "BEMUSE heat structure 3200"),
    "bemuse_3200_outer_radius": Printed(1.937, "m", "BEMUSE heat structure 3200"),
    "bemuse_3200_left_area": Printed(48.14, "m^2", "BEMUSE heat structure 3200"),
    "bemuse_3200_right_area": Printed(49.61, "m^2", "BEMUSE heat structure 3200"),
    "bemuse_3220_inner_radius": Printed(2.240, "m", "BEMUSE heat structure 3220"),
    "bemuse_3220_outer_radius": Printed(2.382, "m", "BEMUSE heat structure 3220"),
    "bemuse_3220_left_area": Printed(7.79, "m^2", "BEMUSE heat structure 3220"),
    "bemuse_3230_inner_radius": Printed(2.240, "m", "BEMUSE heat structure 3230, hemisphere"),
    "bemuse_3230_outer_radius": Printed(2.382, "m", "BEMUSE heat structure 3230, hemisphere"),
    "bemuse_3250_inner_radius": Printed(1.880, "m", "BEMUSE heat structure 3250"),
    "bemuse_3250_outer_radius": Printed(1.937, "m", "BEMUSE heat structure 3250"),
    "bemuse_3250_left_area": Printed(17.25, "m^2", "BEMUSE heat structure 3250"),
    "bemuse_3250_right_area": Printed(17.78, "m^2", "BEMUSE heat structure 3250"),
    "bemuse_3270_thickness": Printed(0.076, "m", "BEMUSE heat structure 3270"),
    "bemuse_3270_area": Printed(117.69, "m^2", "BEMUSE heat structure 3270"),
    "bemuse_3350_inner_radius": Printed(2.044, "m", "BEMUSE heat structure 3350"),
    "bemuse_3350_outer_radius": Printed(2.072, "m", "BEMUSE heat structure 3350"),
    "bemuse_3350_left_area": Printed(47.00, "m^2", "BEMUSE heat structure 3350"),
    "bemuse_3350_right_area": Printed(47.66, "m^2", "BEMUSE heat structure 3350"),
    "bemuse_3500_inner_radius": Printed(1.880, "m", "BEMUSE heat structure 3500"),
    "bemuse_3500_outer_radius": Printed(1.937, "m", "BEMUSE heat structure 3500"),
    "bemuse_3500_left_area": Printed(46.20, "m^2", "BEMUSE heat structure 3500"),
    "bemuse_3500_right_area": Printed(47.60, "m^2", "BEMUSE heat structure 3500"),
    "bemuse_3510_thickness": Printed(0.015, "m", "BEMUSE heat structure 3510"),
    "bemuse_3510_area": Printed(354.81, "m^2", "BEMUSE heat structure 3510"),
    "bemuse_3550_inner_radius": Printed(2.178, "m", "BEMUSE heat structure 3550, hemisphere"),
    "bemuse_3550_outer_radius": Printed(2.367, "m", "BEMUSE heat structure 3550, hemisphere"),
    "bemuse_3560_thickness": Printed(0.144, "m", "BEMUSE heat structure 3560"),
    "bemuse_3560_area": Printed(46.57, "m^2", "BEMUSE heat structure 3560"),
    "bemuse_3570_inner_radius": Printed(2.178, "m", "BEMUSE heat structure 3570"),
    "bemuse_3570_outer_radius": Printed(2.367, "m", "BEMUSE heat structure 3570"),
    "bemuse_3570_left_area": Printed(11.25, "m^2", "BEMUSE heat structure 3570"),
    # Pipe walls, per pipe.
    "inlet_piping_wall": Printed(2.38, "in", "UFSAR Table 5.4-13"),
    "outlet_piping_wall": Printed(2.50, "in", "UFSAR Table 5.4-13"),
    "pump_suction_wall": Printed(2.66, "in", "UFSAR Table 5.4-13"),
    "surge_line_wall": Printed(1.406, "in", "UFSAR Table 5.4-13"),
    # Tube sheet of a steam generator.
    "tube_sheet_thickness": Printed(21.03, "in", "EPRI 1014982 Table 3-11, series 51"),
    "tube_sheet_diameter": Printed(135.00, "in", "EPRI 1014982 Table 3-11, series 51"),
    # Pump casing: a sphere shell of Doel 2's heat structure 1400 (the four layers sum to 0.282 m).
    "channel_head_inner_radius": Printed(1.5954, "m", "NUREG-1922, inlet plenum of a model 51"),
    "pump_casing_inner_radius": Printed(1.228, "m", "NUREG/IA-0008 heat structure 1400, Doel 2"),
    "pump_casing_thickness": Printed(0.282, "m", "NUREG/IA-0008 heat structure 1400, Doel 2"),
    "pump_casing_mass": Printed(52.0, "t", "NUREG/IA-0008 Table 4.2, Doel 2"),
    # Secondary side, each steam generator.
    "full_load_water_volume": Printed(1838.0, "ft^3", "UFSAR Table 5.4-2"),
    "full_load_steam_volume": Printed(4030.0, "ft^3", "UFSAR Table 5.4-2"),
    "no_load_water_volume": Printed(3524.0, "ft^3", "UFSAR Table 5.4-2"),
    "full_steam_flow": Printed(3.5e6, "lb/h", "UFSAR Table 5.4-2"),
    "full_steam_pressure": Printed(705.0, "psig", "UFSAR Table 5.4-2"),
    "steam_generator_height": Printed(812.0, "in", "UFSAR Table 5.4-2, 67 ft 8 in"),
    "upper_shell_diameter": Printed(175.75, "in", "UFSAR Table 5.4-2, outer"),
    "lower_shell_diameter": Printed(135.0, "in", "UFSAR Table 5.4-2, outer"),
    "lower_shell_thickness": Printed(2.813, "in", "Surry Table 4.2-1"),
    "turkey_point_upper_thickness": Printed(3.5, "in", "Turkey Point Table 4.1-4"),
    "turkey_point_upper_diameter": Printed(166.0, "in", "Turkey Point Table 4.1-4, outer"),
    # Of full power; zero power is the condensate. McGuire's and Catawba's own full load is 438.65,
    # the mean of two runs.
    "feedwater_full_load": Printed(428.6, "degF", "UFSAR Table 5.4-2"),
    "like_feedwater_at_89": Printed(429.5, "degF", "McGuire/Catawba chapter 5"),
    "like_feedwater_at_66.5": Printed(400.0, "degF", "McGuire/Catawba chapter 5"),
    "like_feedwater_at_29.7": Printed(344.0, "degF", "McGuire/Catawba chapter 5"),
    "like_feedwater_at_24": Printed(320.0, "degF", "McGuire/Catawba chapter 5"),
    "condensate": Printed(120.0, "degF", "Westinghouse manual §7.2.2.1"),
    # Steam valves; 5 safety valves and 1 relief valve per steam line.
    "steam_valves_open_1": Printed(1170.0, "psig", "Westinghouse manual §7.1.3.4"),
    "steam_valves_open_2": Printed(1200.0, "psig", "Westinghouse manual §7.1.3.4"),
    "steam_valves_open_3": Printed(1210.0, "psig", "Westinghouse manual §7.1.3.4"),
    "steam_valves_open_4": Printed(1220.0, "psig", "Westinghouse manual §7.1.3.4"),
    "steam_valves_open_5": Printed(1230.0, "psig", "Westinghouse manual §7.1.3.4"),
    "steam_safety_flow": Printed(16467380.0, "lb/h", "Westinghouse manual §7.1.3.4, all 20"),
    "manual_steam_flow": Printed(15.07e6, "lb/h", "Westinghouse manual §7.1.2, full power"),
    "steam_relief_opens": Printed(1125.0, "psig", "Westinghouse manual §7.1.3.3"),
    "no_load_steam_pressure": Printed(1092.0, "psig", "Westinghouse manual §11.2.2.1"),
    "steam_dump_band": Printed(100.0, "psi", "Westinghouse manual §11.2.2.1"),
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
# The division of the heaters, W: 18 proportional and 60 backup ones of 23.08 kW (manual §3.2; plan
# §8.3). The backup heaters go off this much above the pressure that turns them on, the
# dead band of the manual's §10.2.5.5.
PROPORTIONAL_HEATERS_W: Final = 415.0e3
BACKUP_HEATERS_W: Final = 1385.0e3
BACKUP_DEAD_BAND_PSI: Final = 7.0
RELIEF_VALVES: Final = 2
SAFETY_VALVES: Final = 3
SAFETY_VALVE_ACCUMULATION: Final = 0.03  # full this part above the set pressure (manual §3.2)
RELIEF_TANK_WATER_SHARE: Final = 0.75
# [OURS] The spray lines leave the cold legs of loops 1 and 2, as at the SNUPPS plant, whose surge
# line is on loop 4 too (OSTI 6980402).
SPRAY_LOOPS: Final = (1, 2)
CHARGING_LOOP: Final = 3
CHARGED_DENSITY_KG_M3: Final = 1000.0  # of the cold water the manual's gallons measure [OURS]
BORIC_ACID_TANK_PPM: Final = 7000.0  # 4 % boric acid by weight, Westinghouse manual §4.1
# [OURS] The upper head's two paths are openings with the loss of a sharp entrance and an exit; the
# inlet's area follows from its flow. Their lengths are only an inertia.
OPENING_LOSS: Final = 1.5
OPENING_LENGTH_M: Final = 0.2
HEAD_OUTLET_AREA_M2: Final = 0.1
# Secondary side (milestone 5 plan §3 5.2, §8).
STEAM_DUMP_SHARE: Final = 0.40  # of the full steam flow, UFSAR vol. 4 §7.7.1.1.1.6.1
STEAM_RELIEF_SHARE: Final = 0.10  # Westinghouse manual §7.1.3.3
STEAM_SAFETY_VALVES: Final = 5
# [OURS] The steam dump opens from the saturation pressure of BEAVRS's hot zero power, 560 degF, as
# the manual's does from that of its own 557 degF.
STEAM_DUMP_OPENS_PA: Final = 7.80975e6
FEEDWATER_CONTROL_TIME_S: Final = 120.0  # the integral time of the manual's §11.1.2.1 [OURS]
LARGEST_FEEDWATER_FLOW: Final = 1.4  # two pumps of 70 %, manual §7.2.2.2
LIKE_FEEDWATER_DROP_DEGF: Final = 10.0  # [OURS] Zion's feedwater below that of the like plants
# The powers of the temperatures above as steam demands: power times the heat per kilogram at full
# load over that at the temperature, steam at 705 psig, IAPWS-IF97 (tools/references/
# secondary_side.py).
FEEDWATER_DEMANDS: Final = (0.0, 0.20729, 0.26362, 0.63182, 0.87900, 1.0)
BOILING_W_M2_K: Final = 1.0e4  # [OURS] between the shell and its boiling water
# Zion's core, whose water volume and height give its flow area.
ZION_HEATED_LENGTH_M: Final = 3.6576
# Of the loss from the cold leg to the lower plenum, the part at the inlet nozzle; the rest is the
# downcomer's: 0.372 and 0.124 bar at Doel 2, NUREG/IA-0008 Table 4.4. BEMUSE does not divide it.
INLET_NOZZLE_SHARE: Final = 0.75

# [OURS] Water in the Dittus-Boelter correlation at 15.5 MPa: the viscosity and the Prandtl number
# come from tools/references/coolant_channel.py at the vessel's inlet (549.9 K, cold), the mean
# (567.7 K) and the outlet (585.5 K, hot). The conductivity is an estimate, not computed.
WATER_CONDUCTIVITY_W_M_K: Final = 0.55


@dataclass(frozen=True)
class Water:
    """Water at the plant's pressure, at one temperature."""

    viscosity_pa_s: float
    prandtl: float


COLD_WATER: Final = Water(viscosity_pa_s=9.781e-5, prandtl=0.894)
MEAN_WATER: Final = Water(viscosity_pa_s=9.068e-5, prandtl=0.879)
HOT_WATER: Final = Water(viscosity_pa_s=8.361e-5, prandtl=0.885)

# The materials of the walls. All steel counts as stainless, as in BEMUSE.
STAINLESS: Final = "stainless_steel"
INCONEL: Final = "inconel"
# BEMUSE Tables A.8 and A.10 between their points about 560 K; the engine has the whole tables.
HEAT_CAPACITY_J_M3_K: Final[Mapping[str, float]] = {
    STAINLESS: 4.114e6 + (560.0 - 477.59) / (588.59 - 477.59) * 0.110e6,
    INCONEL: 4.086e6 + (560.0 - 473.0) / 100.0 * 0.115e6,
}
# [OURS] A wall has layers of at most this thickness, m: half a minute after a step of the water's
# temperature the heat is then right within 2 %.
LAYER_M: Final = 0.005
# [OURS] The channel head of a steam generator, m: the thickness of a model D5 (WCAP-17091), since
# the reports on the series 51 blank theirs out. Decided by the Captain, 2026-12-30.
CHANNEL_HEAD_THICKNESS_M: Final = 7.5 * INCH_M
# [OURS] Natural convection on the upper head and on the surge line, W/(m^2 K).
NATURAL_CONVECTION_W_M2_K: Final = 1000.0
# [OURS] The core bypass takes this share of the coolant flow.
BYPASS_FRACTION: Final = 0.05
# [OURS] Mixing width of a plenum's sectors.
MIXING_WIDTH: Final = 0.2
# Where the legs of loops 1 to 4 join the vessel, in degrees. 67 and 22 are the inlet and the outlet
# nozzle of Diablo Canyon 1, another four-loop Westinghouse vessel (ML26180A296, Figs. 6-3 and 6-4);
# the others follow by symmetry. [OURS] Which side of the core map is 0, and the numbers of the
# loops; approved by the Captain 2026-12-30.
COLD_LEG_DIRECTIONS: Final = (67.0, 113.0, 247.0, 293.0)
HOT_LEG_DIRECTIONS: Final = (22.0, 158.0, 202.0, 338.0)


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


def _upper_plenum_volume() -> float:
    """The upper plenum's water: its cross-section times its height."""
    return _si("upper_plenum_area") * _si("upper_plenum_length")


def _casing_metal_m3() -> float:
    """The metal of the pump casing, a sphere shell of the printed inner radius and thickness."""
    inner = _si("pump_casing_inner_radius")
    outer = inner + _si("pump_casing_thickness")
    return 4.0 / 3.0 * math.pi * (outer**3 - inner**3)


def metal_heat_capacity_j_k(wall: loop.Wall) -> float:
    """The heat capacity of a wall's metal at 560 K, J/K, from the points of BEMUSE's tables."""
    return wall.area_m2 * wall.thickness_m * HEAT_CAPACITY_J_M3_K[wall.material]


def _wall(metal_m3: float, area_m2: float, material: str, coefficient: float) -> loop.Wall:
    """A wall of `metal_m3` wetted over `area_m2`. Its thickness is the metal over the area, so the
    heat capacity of a curved wall stays right (plan §8.3)."""
    thickness = metal_m3 / area_m2
    return loop.Wall(
        area_m2=area_m2,
        thickness_m=thickness,
        material=material,
        layers=max(1, math.ceil(thickness / LAYER_M)),
        heat_transfer_coefficient_w_m2_k=coefficient,
    )


def _dittus_boelter(mass_flux_kg_m2_s: float, diameter_m: float, water: Water) -> float:
    """[OURS] The heat transfer coefficient of water along a wall of this diameter, W/(m^2 K)."""
    reynolds = mass_flux_kg_m2_s * diameter_m / water.viscosity_pa_s
    nusselt = 0.023 * reynolds**0.8 * water.prandtl**0.4
    return nusselt * WATER_CONDUCTIVITY_W_M_K / diameter_m


def _plenum_coefficient(volume_m3: float, height_m: float, water: Water) -> float:
    """[OURS] A plenum's water crosses its horizontal section, volume over height, at the whole
    flow; the vessel's diameter is the diameter."""
    flux = _si("coolant_flow") / (volume_m3 / height_m)
    return _dittus_boelter(flux, _si("vessel_diameter"), water)


def _downcomer_coefficient() -> float:
    """[OURS] The downcomer at the whole flow; its wetted perimeter from BEMUSE's radii."""
    perimeter = 2.0 * math.pi * (_si("bemuse_3160_inner_radius") + _si("bemuse_3200_outer_radius"))
    diameter = 4.0 * _si("downcomer_area") / perimeter
    return _dittus_boelter(_si("coolant_flow") / _si("downcomer_area"), diameter, COLD_WATER)


def _bypass_coefficient() -> float:
    """[OURS] The gap between the barrel and the baffle, with the bypass's share of the flow."""
    inner = _si("bemuse_3200_inner_radius")
    outer = _si("bemuse_3350_outer_radius")
    area = math.pi * (outer**2 - inner**2)
    diameter = 4.0 * area / (2.0 * math.pi * (inner + outer))
    return _dittus_boelter(BYPASS_FRACTION * _si("coolant_flow") / area, diameter, COLD_WATER)


def _cylinder_metal_m3(number: int) -> float:
    """The metal of BEMUSE heat structure `number`, a cylinder as tall as its left area says."""
    inner = _si(f"bemuse_{number}_inner_radius")
    outer = _si(f"bemuse_{number}_outer_radius")
    height = _si(f"bemuse_{number}_left_area") / (2.0 * math.pi * inner)
    return math.pi * (outer**2 - inner**2) * height


def _cylinder_wall(number: int, side: str, sides: int, coefficient: float) -> loop.Wall:
    """A cylinder's wall on its `side` ("left" inner, "right" outer). `sides` is 2 when the water
    is on both sides, and then the wall takes half the metal."""
    area = _si(f"bemuse_{number}_{side}_area")
    return _wall(_cylinder_metal_m3(number) / sides, area, STAINLESS, coefficient)


def _sphere_wall(number: int, coefficient: float) -> loop.Wall:
    """A hemisphere's wall on its inside."""
    inner = _si(f"bemuse_{number}_inner_radius")
    outer = _si(f"bemuse_{number}_outer_radius")
    metal = 2.0 / 3.0 * math.pi * (outer**3 - inner**3)
    return _wall(metal, 2.0 * math.pi * inner**2, STAINLESS, coefficient)


def _plate_wall(number: int, coefficient: float) -> loop.Wall:
    """A flat plate of BEMUSE heat structure `number`."""
    area = _si(f"bemuse_{number}_area")
    return _wall(area * _si(f"bemuse_{number}_thickness"), area, STAINLESS, coefficient)


def _vessel_walls(metal: bool) -> dict[str, dict[str, loop.Wall]]:
    """BEMUSE's heat structures for the whole vessel, by the component they wet. A wall wetted on
    both sides is two walls of half the metal, each on its own area. Without metal all are empty."""
    walls: dict[str, dict[str, loop.Wall]] = {
        "lower_plenum": {},
        "upper_plenum": {},
        "upper_head": {},
        "downcomer": {},
        "core": {},
    }
    if not metal:
        return walls
    lower = _plenum_coefficient(_si("lower_plenum_volume"), _lower_plenum_depth(), COLD_WATER)
    upper = _plenum_coefficient(_upper_plenum_volume(), _si("upper_plenum_length"), HOT_WATER)
    downcomer = _downcomer_coefficient()
    bypass = _bypass_coefficient()
    natural = NATURAL_CONVECTION_W_M2_K
    lower_walls = walls["lower_plenum"]
    lower_walls["vessel_head"] = _sphere_wall(3230, lower)
    lower_walls["vessel_cylinder"] = _cylinder_wall(3220, "left", 1, lower)
    lower_walls["internals"] = _plate_wall(3270, lower)
    lower_walls["barrel_inner"] = _cylinder_wall(3250, "left", 2, lower)
    walls["upper_plenum"]["barrel_inner"] = _cylinder_wall(3500, "left", 2, upper)
    walls["upper_plenum"]["internals"] = _plate_wall(3510, upper)
    head = walls["upper_head"]
    head["vessel_head"] = _sphere_wall(3550, natural)
    head["vessel_cylinder"] = _cylinder_wall(3570, "left", 1, natural)
    head["support_plates"] = _plate_wall(3560, natural)
    down = walls["downcomer"]
    down["vessel_upper"] = _cylinder_wall(3000, "left", 1, downcomer)
    down["thermal_shield_inner"] = _cylinder_wall(3150, "left", 2, downcomer)
    down["thermal_shield_outer"] = _cylinder_wall(3150, "right", 2, downcomer)
    down["vessel_lower"] = _cylinder_wall(3160, "left", 1, downcomer)
    down["barrel_beside_core"] = _cylinder_wall(3200, "right", 2, downcomer)
    down["barrel_below_core"] = _cylinder_wall(3250, "right", 2, downcomer)
    down["barrel_above_core"] = _cylinder_wall(3500, "right", 2, downcomer)
    core = walls["core"]
    core["barrel"] = _cylinder_wall(3200, "left", 2, bypass)
    core["baffle_inner"] = _cylinder_wall(3350, "left", 2, bypass)
    core["baffle_outer"] = _cylinder_wall(3350, "right", 2, bypass)
    return walls


def _per_loop(walls: Mapping[str, loop.Wall]) -> dict[str, loop.Wall]:
    """One loop's share of walls of the whole vessel: a quarter of the area, the same thickness."""
    return {name: replace(wall, area_m2=wall.area_m2 / LOOPS) for name, wall in walls.items()}


def _pipe_walls(
    metal: bool, inner_m: float, wall_m: float, length_m: float, coefficient: float
) -> dict[str, loop.Wall]:
    """A steel pipe's wall on the water inside, of one pipe of `length_m`."""
    if not metal:
        return {}
    outer = inner_m + 2.0 * wall_m
    metal_m3 = 0.25 * math.pi * (outer**2 - inner_m**2) * length_m
    return {"pipe": _wall(metal_m3, math.pi * inner_m * length_m, STAINLESS, coefficient)}


def _steam_generator_walls(
    loop_flow: float, tubes: float, outer: float, inner: float, length: float, flow_area: float
) -> dict[str, loop.Wall]:
    """The tubes, wetted inside, through both passages of the tube sheet, and the tube sheet, wetted
    in its 2 x tubes holes (plan §8.3). `length` is that of a tube outside the sheet. Inside
    the sheet both walls count the same bore; the tubes follow their water within 0.2 s either way.
    The sheet's metal is its disc less the holes of the tubes' outer diameter. The channel head is a
    half sphere, half of it on the hot side and half on the cold; its heat is spread along the
    tubes like that of the sheet."""
    coefficient = _dittus_boelter(loop_flow / flow_area, inner, MEAN_WATER)
    holes = 2.0 * tubes
    sheet = _si("tube_sheet_thickness")
    whole = length + 2.0 * sheet
    tube_metal = tubes * 0.25 * math.pi * (outer**2 - inner**2) * whole
    sheet_metal = (circle_area(_si("tube_sheet_diameter")) - holes * circle_area(outer)) * sheet
    radius = _si("channel_head_inner_radius")
    shell = 2.0 / 3.0 * math.pi * ((radius + CHANNEL_HEAD_THICKNESS_M) ** 3 - radius**3)
    # Each side of the head is half a disc across.
    half_disc = 0.5 * math.pi * radius**2
    head = _dittus_boelter(
        loop_flow / half_disc, 4.0 * half_disc / ((math.pi + 2.0) * radius), MEAN_WATER
    )
    return {
        "channel_head": _wall(shell, 2.0 * math.pi * radius**2, STAINLESS, head),
        "tubes": _wall(tube_metal, tubes * math.pi * inner * whole, INCONEL, coefficient),
        "tube_sheet": _wall(sheet_metal, holes * math.pi * inner * sheet, STAINLESS, coefficient),
    }


def _pump_casing(loop_flow: float) -> loop.Wall:
    """The casing of a pump of Doel 2, wetted inside (plan §8.3). [OURS] Its water's flux is the
    loop's flow over the sphere's cross-section."""
    inner = _si("pump_casing_inner_radius")
    coefficient = _dittus_boelter(loop_flow / (math.pi * inner**2), 2.0 * inner, COLD_WATER)
    return _wall(_casing_metal_m3(), 4.0 * math.pi * inner**2, STAINLESS, coefficient)


def shell_walls() -> dict[str, loop.Wall]:
    """The shell of a steam generator, two cylinders and a flat elliptical head of depth D / 4
    (plan §8). Surry gives the lower thickness; [OURS] the upper one is Turkey Point's in
    proportion to the diameter, and the cylinders' lengths are those that hold the known volume of
    water, steam and tubes within the known height."""
    lower_outer, upper_outer = _si("lower_shell_diameter"), _si("upper_shell_diameter")
    lower, upper = (
        _si("lower_shell_thickness"),
        _si("turkey_point_upper_thickness") * upper_outer / _si("turkey_point_upper_diameter"),
    )
    lower_inner, upper_inner = lower_outer - 2.0 * lower, upper_outer - 2.0 * upper
    tubes = _si("heat_transfer_area") * _si("tube_outer_diameter") / 4.0
    volume = _si("full_load_water_volume") + _si("full_load_steam_volume") + tubes
    height = (
        _si("steam_generator_height")
        - _si("channel_head_inner_radius")
        - CHANNEL_HEAD_THICKNESS_M
        - _si("tube_sheet_thickness")
        - upper
    )
    cylinders = height - upper_inner / 4.0
    head_volume = math.pi * upper_inner**3 / 24.0
    lower_area, upper_area = circle_area(lower_inner), circle_area(upper_inner)
    upper_length = (volume - head_volume - lower_area * cylinders) / (upper_area - lower_area)
    lower_length = cylinders - upper_length

    def cylinder(inner: float, outer: float, length: float) -> tuple[float, float]:
        return 0.25 * math.pi * (outer**2 - inner**2) * length, math.pi * inner * length

    lower_metal, lower_wetted = cylinder(lower_inner, lower_outer, lower_length)
    upper_metal, upper_wetted = cylinder(upper_inner, upper_outer, upper_length)
    head = 1.084 * upper_inner**2  # area of a 2 : 1 elliptical head
    return {
        "lower_shell": _wall(lower_metal, lower_wetted, STAINLESS, BOILING_W_M2_K),
        "upper_shell": _wall(
            upper_metal + head * upper, upper_wetted + head, STAINLESS, BOILING_W_M2_K
        ),
    }


def _shell(metal: bool) -> loop.Shell:
    water = _si("full_load_water_volume")
    return loop.Shell(
        volume_m3=water + _si("full_load_steam_volume"),
        full_load_water_volume_m3=water,
        no_load_water_volume_m3=_si("no_load_water_volume"),
        full_steam_flow_kg_s=_si("full_steam_flow"),
        walls=shell_walls() if metal else {},
    )


def steam_side(generators: tuple[str, ...]) -> loop.SteamSide:
    """Feedwater, steam dump at the common line, and relief and safety valves at each of the steam
    generators named."""
    full = _si("full_steam_flow")
    drop = LIKE_FEEDWATER_DROP_DEGF * UNIT_SI["degF"][0]
    like = [_si(f"like_feedwater_at_{power}") - drop for power in ("24", "29.7", "66.5", "89")]
    safety_flow = full * _si("steam_safety_flow") / _si("manual_steam_flow") / STEAM_SAFETY_VALVES
    valves = {
        "dump": loop.SteamValve(
            capacity_kg_s=STEAM_DUMP_SHARE * LOOPS * full,
            capacity_pressure_pa=_si("full_steam_pressure"),
            shut_at_pa=STEAM_DUMP_OPENS_PA,
            open_at_pa=STEAM_DUMP_OPENS_PA + _si("steam_dump_band"),
        ),
        "relief": loop.SteamValve(
            capacity_kg_s=STEAM_RELIEF_SHARE * full,
            capacity_pressure_pa=_si("no_load_steam_pressure"),
            shut_at_pa=_si("steam_relief_opens"),
            open_at_pa=_si("steam_valves_open_1"),
            at=generators,
        ),
    }
    for number in range(1, STEAM_SAFETY_VALVES + 1):
        opens = DATA[f"steam_valves_open_{number}"]
        # Its flow is taken at the pressure of full opening [OURS].
        open_at = opens.si + SAFETY_VALVE_ACCUMULATION * opens.value * PSI_PA
        valves[f"safety_{number}"] = loop.SteamValve(
            capacity_kg_s=safety_flow,
            capacity_pressure_pa=open_at,
            shut_at_pa=opens.si,
            open_at_pa=open_at,
            at=generators,
        )
    return loop.SteamSide(
        feedwater=loop.Feedwater(
            steam_demand=FEEDWATER_DEMANDS,
            temperature_k=(_si("condensate"), *like, _si("feedwater_full_load")),
            control_time_s=FEEDWATER_CONTROL_TIME_S,
            largest_flow=LARGEST_FEEDWATER_FLOW,
        ),
        valves=valves,
    )


def _steam_generator(
    loop_flow: float, count: int, metal: bool, secondary: bool
) -> loop.SteamGenerator:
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
    walls = _steam_generator_walls(loop_flow, tubes, outer, inner, length, area) if metal else {}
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
        walls=walls,
        count=count,
        shell=_shell(metal) if secondary else None,
    )


def _pump(count: int, metal: bool) -> loop.Pump:
    speed = _si("pump_speed")
    walls = {"casing": _pump_casing(_si("coolant_flow") / LOOPS)} if metal else {}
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
        walls=walls,
        count=count,
    )


def _loop_components(
    suffix: str, count: int, metal: bool, secondary: bool
) -> dict[str, loop.Component]:
    """One loop with its quarter of the downcomer, or `count` equal ones."""
    flow = _si("coolant_flow") / LOOPS
    leg, low = _si("leg_elevation"), _si("suction_leg_lowest_elevation")
    nozzle = _si("steam_generator_plenum_elevation")
    hot_diameter = _si("hot_leg_diameter")
    suction_diameter = _si("suction_leg_diameter")
    cold_diameter = _si("cold_leg_diameter")
    hot_area = circle_area(hot_diameter)
    suction_area = circle_area(suction_diameter)
    cold_area = circle_area(cold_diameter)
    downcomer_area = _si("downcomer_area") / LOOPS
    # [OURS] The suction leg is two pipes that meet at its lowest point, each with half of the
    # horizontal length and half of the loss.
    suction_loss = 0.5 * loss_coefficient(
        _si("suction_leg_drop"), flow, suction_area, COLD_DENSITY_KG_M3
    )
    horizontal = 0.5 * (_si("suction_leg_length") - (nozzle - low) - (leg - low))
    down_length = nozzle - low + horizontal
    up_length = leg - low + horizontal
    suction_coefficient = _dittus_boelter(flow / suction_area, suction_diameter, COLD_WATER)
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
    walls = _vessel_walls(metal)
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
            walls=_pipe_walls(
                metal,
                hot_diameter,
                _si("outlet_piping_wall"),
                _si("hot_leg_length"),
                _dittus_boelter(flow / hot_area, hot_diameter, HOT_WATER),
            ),
            count=count,
        ),
        f"steam_generator{suffix}": _steam_generator(flow, count, metal, secondary),
        f"suction_down{suffix}": loop.Pipe(
            length_m=down_length,
            flow_area_m2=suction_area,
            loss_coefficient=suction_loss,
            inlet_elevation_m=nozzle,
            outlet_elevation_m=low,
            cells=SUCTION_CELLS,
            walls=_pipe_walls(
                metal, suction_diameter, _si("pump_suction_wall"), down_length, suction_coefficient
            ),
            count=count,
        ),
        f"suction_up{suffix}": loop.Pipe(
            length_m=up_length,
            flow_area_m2=suction_area,
            loss_coefficient=suction_loss,
            inlet_elevation_m=low,
            outlet_elevation_m=leg,
            cells=SUCTION_CELLS,
            walls=_pipe_walls(
                metal, suction_diameter, _si("pump_suction_wall"), up_length, suction_coefficient
            ),
            count=count,
        ),
        f"pump{suffix}": _pump(count, metal),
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
            walls=_pipe_walls(
                metal,
                cold_diameter,
                _si("inlet_piping_wall"),
                cold_length,
                _dittus_boelter(flow / cold_area, cold_diameter, COLD_WATER),
            ),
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
            walls=_per_loop(walls["downcomer"]),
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


def _shared_components(
    heated_length_m: float,
    metal: bool,
    lower_sectors: loop.Sectors | None,
    upper_sectors: loop.Sectors | None,
    pressure: dict[str, loop.Component],
) -> dict[str, loop.Component]:
    """The vessel's plena, the core, the upper head's outlet, the surge line and `pressure`, what
    holds the pressure at its end."""
    leg = _si("leg_elevation")
    vessel_area = circle_area(_si("vessel_diameter"))
    lower_volume = _si("lower_plenum_volume")
    upper_volume = _upper_plenum_volume()
    upper_top = heated_length_m + _si("upper_plenum_length")
    # The upper head is all vessel water outside the flow path (plan, Proposal 2).
    head_volume = _si("vessel_water_volume") - (
        lower_volume + _si("core_water_volume") + upper_volume + _si("downcomer_area") * leg
    )
    surge_height = leg + SURGE_POSITION * (_si("steam_generator_plenum_elevation") - leg)
    walls = _vessel_walls(metal)
    return {
        "lower_plenum": loop.Plenum(
            lower_volume,
            -_lower_plenum_depth(),
            0.0,
            sectors=lower_sectors,
            walls=walls["lower_plenum"],
        ),
        "core": loop.Core(
            inlet_loss_coefficient=vessel_losses().core_inlet,
            inlet_flow_area_m2=_core_flow_area(),
            walls=walls["core"],
        ),
        "upper_plenum": loop.Plenum(
            upper_volume,
            heated_length_m,
            upper_top,
            sectors=upper_sectors,
            walls=walls["upper_plenum"],
        ),
        # [OURS] From the legs' height up, as high as its water stands in the vessel.
        "upper_head": loop.Plenum(
            head_volume,
            leg,
            leg + head_volume / vessel_area,
            walls=walls["upper_head"],
        ),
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
            walls=_pipe_walls(
                metal,
                _si("surge_line_diameter"),
                _si("surge_line_wall"),
                SURGE_LINE_LENGTH_M,
                NATURAL_CONVECTION_W_M2_K,
            ),
        ),
        **pressure,
    }


def _pressurizer(spray_from: tuple[str, ...], full_at_k: float | None) -> loop.Pressurizer:
    """The pressurizer with its devices and its relief tank, full of water of a temperature or at
    its level of full power."""
    water = _si("full_power_water_volume")
    safety = DATA["safety_valve_opens"]
    tank = _si("relief_tank_volume")
    return loop.Pressurizer(
        volume_m3=water + _si("full_power_steam_volume"),
        water_volume_m3=water if full_at_k is None else water + _si("full_power_steam_volume"),
        water_temperature_k=full_at_k,
        proportional_heaters=loop.Heaters(
            PROPORTIONAL_HEATERS_W,
            none_at_pa=_si("proportional_heaters_begin"),
            full_at_pa=_si("proportional_heaters_full"),
        ),
        backup_heaters=loop.Heaters(
            BACKUP_HEATERS_W,
            none_at_pa=_si("backup_heaters_on") + BACKUP_DEAD_BAND_PSI * PSI_PA,
            full_at_pa=_si("backup_heaters_on"),
        ),
        spray=loop.Spray(
            _si("largest_spray") * COLD_DENSITY_KG_M3,
            none_at_pa=_si("spray_begins"),
            full_at_pa=_si("spray_full"),
            from_pipes=spray_from,
        ),
        relief_valves=loop.Valves(
            RELIEF_VALVES * _si("relief_valve_flow"),
            none_at_pa=_si("relief_valve_opens"),
            full_at_pa=_si("relief_valve_full"),
        ),
        safety_valves=loop.Valves(
            SAFETY_VALVES * _si("safety_valve_flow"),
            none_at_pa=safety.si,
            full_at_pa=safety.si + SAFETY_VALVE_ACCUMULATION * safety.value * PSI_PA,
        ),
        relief_tank=loop.ReliefTank(
            tank,
            water_volume_m3=RELIEF_TANK_WATER_SHARE * tank,
            temperature_k=_si("relief_tank_temperature"),
            pressure_pa=_si("relief_tank_nitrogen"),
            rupture_pressure_pa=_si("relief_tank_rupture"),
        ),
    )


def largest_letdown_kg_s() -> float:
    return _si("largest_letdown") * CHARGED_DENSITY_KG_M3


def _charging(leg: str, cold: bool) -> loop.Charging:
    """The flows of the manual, whose gallons are of cold water; the letdown takes the same. The
    letdown warms the charging water, but not that of the auxiliary spray, nor in a `cold` plant
    [OURS]: there most of the letdown goes another way."""
    return loop.Charging(
        into=leg,
        letdown_from=leg,
        flow_kg_s=_si("charging_flow") * CHARGED_DENSITY_KG_M3,
        temperature_k=_si("cold_charging_temperature" if cold else "charging_temperature"),
        seal_flow_kg_s=_si("seal_flow") * CHARGED_DENSITY_KG_M3,
        seal_temperature_k=_si("seal_temperature"),
        largest_flow_kg_s=_si("largest_charging_flow") * CHARGED_DENSITY_KG_M3,
        largest_letdown_kg_s=largest_letdown_kg_s(),
        auxiliary_spray_temperature_k=_si("cold_charging_temperature"),
    )


def _sectors(directions: tuple[float, ...], name: str, mixing_width: float) -> loop.Sectors:
    """The loop-own parts of a plenum: `name_n` at the direction of loop n."""
    return loop.Sectors(
        component=tuple(f"{name}_{number}" for number in range(1, LOOPS + 1)),
        direction_degree=directions,
        mixing_width=mixing_width,
    )


def plant(
    heated_length_m: float,
    *,
    merged: bool = False,
    mixing_width: float = MIXING_WIDTH,
    metal: bool = True,
    sectors: bool = True,
    pressurizer: bool = True,
    charging: bool = True,
    secondary: bool = False,
    full_at_k: float | None = None,
) -> loop.Plant:
    """Zion's loops around a core of `heated_length_m`: four, or with `merged` one that stands for
    four. The losses of the core itself are the engine's (plan, Proposal 8). The heat structures
    are kept unless `metal` is False; the plena's sectors per loop unless `sectors` is False or the
    plant is merged. Without the `pressurizer` the pressure is imposed at the end of the surge
    line. With `charging`, water enters the end of the cold leg of loop 3 and the pumps, and the
    letdown leaves the start of that leg, as much unless a schedule says otherwise. With
    `secondary` the steam generators have a secondary side, and the steam demand takes the place of
    the heat load. With `full_at_k` the plant is cold, its pressurizer full of water of that
    temperature."""
    split = sectors and not merged
    spray_from = ("cold_leg",) if merged else tuple(f"cold_leg_{number}" for number in SPRAY_LOOPS)
    end = "pressurizer" if pressurizer else "pressure_boundary"
    components = _shared_components(
        heated_length_m,
        metal,
        _sectors(COLD_LEG_DIRECTIONS, "downcomer", mixing_width) if split else None,
        _sectors(HOT_LEG_DIRECTIONS, "hot_leg", mixing_width) if split else None,
        {
            end: _pressurizer(spray_from, full_at_k)
            if pressurizer
            else loop.PressureBoundary(SATURATED_ENTHALPY_J_KG)
        },
    )
    connections = loop.chain("=lower_plenum", "core", "=upper_plenum")
    connections += loop.chain("=upper_head", "head_outlet", "=upper_plenum")
    suffixes = [""] if merged else [f"_{number}" for number in range(1, LOOPS + 1)]
    for suffix in suffixes:
        components |= _loop_components(suffix, LOOPS if merged else 1, metal, secondary)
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
    connections += loop.chain("surge_line", f"={end}")
    charged_leg = "cold_leg" if merged else f"cold_leg_{CHARGING_LOOP}"
    return loop.Plant(
        components=components,
        connections=tuple(connections),
        charging=_charging(charged_leg, full_at_k is not None) if charging else None,
        steam_side=(
            steam_side(tuple(f"steam_generator{suffix}" for suffix in suffixes))
            if secondary
            else None
        ),
    )
