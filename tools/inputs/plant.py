# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The primary loop as data: loop components and connections (problem input contract §9a).

SI units; elevations in m, upwards from the bottom of the core's heated length. Each field that is
written carries the name of its dataset and its units in the field's metadata, so that
`problem_input` writes and reads every kind the same way. Nothing is validated here: the engine
is the authority.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from itertools import pairwise
from typing import ClassVar, Final

type Point = tuple[float, float]  # argument, value

DATASET: Final = "dataset"
UNITS: Final = "units"  # None for an integer

WALLS: Final = "walls"  # dataset names of two groups
SECTORS: Final = "sectors"


def _stored(dataset: str, units: str | None) -> dict[str, str | None]:
    return {DATASET: dataset, UNITS: units}


@dataclass(frozen=True)
class HomologousCurve:
    """Head or torque of a pump, over its rated value, with v = flow / rated flow and
    a = speed / rated speed: over a^2 against v/a, or over v^2 against a/v."""

    by_speed: tuple[Point, ...]  # v/a from -1 to 1
    by_forward_flow: tuple[Point, ...]  # a/v from 0 to 1
    by_reversed_flow: tuple[Point, ...]  # a/v from -1 to 0


@dataclass(frozen=True)
class Wall:
    """A slab of metal touched by water on one side, insulated on the other (TM 17.2)."""

    area_m2: float = field(metadata=_stored("area", "m^2"))  # of one component of `count`
    thickness_m: float = field(metadata=_stored("thickness", "m"))
    material: str = field(metadata=_stored("material", None))  # "stainless_steel" | "inconel"
    layers: int = field(metadata=_stored("layers", None))
    heat_transfer_coefficient_w_m2_k: float = field(
        metadata=_stored("heat_transfer_coefficient", "W m^-2 K^-1")
    )


@dataclass(frozen=True)
class Sectors:
    """The loops' own parts of a plenum beside the core (TM 17.2a)."""

    component: tuple[str, ...] = field(metadata=_stored("component", None))
    direction_degree: tuple[float, ...] = field(metadata=_stored("direction", "degree"))
    mixing_width: float = field(metadata=_stored("mixing_width", "1"))  # over the core radius


@dataclass(frozen=True)
class DividingWall:
    """A slab of metal between the waters of the two pipes of a heat connection (TM 17.10)."""

    area_m2: float = field(metadata=_stored("area", "m^2"))  # of one pair of pipes
    thickness_m: float = field(metadata=_stored("thickness", "m"))
    material: str = field(metadata=_stored("material", None))
    layers: int = field(metadata=_stored("layers", None))
    heat_transfer_coefficient_from_w_m2_k: float = field(
        metadata=_stored("heat_transfer_coefficient_from", "W m^-2 K^-1")
    )
    heat_transfer_coefficient_to_w_m2_k: float = field(
        metadata=_stored("heat_transfer_coefficient_to", "W m^-2 K^-1")
    )


@dataclass(frozen=True)
class Pipe:
    KIND: ClassVar[str] = "pipe"
    length_m: float = field(metadata=_stored("length", "m"))
    flow_area_m2: float = field(metadata=_stored("flow_area", "m^2"))
    loss_coefficient: float = field(metadata=_stored("loss_coefficient", "1"))
    inlet_elevation_m: float = field(metadata=_stored("inlet_elevation", "m"))
    outlet_elevation_m: float = field(metadata=_stored("outlet_elevation", "m"))
    cells: int = field(metadata=_stored("cells", None))
    side_position: float | None = field(default=None, metadata=_stored("side_position", "1"))
    count: int = field(default=1, metadata=_stored("count", None))
    walls: Mapping[str, Wall] = field(
        default_factory=dict[str, Wall], metadata=_stored(WALLS, None)
    )
    # Into the water of one pipe, as from heaters.
    heat_w: float | None = field(default=None, metadata=_stored("heat", "W"))


@dataclass(frozen=True)
class Plenum:
    KIND: ClassVar[str] = "plenum"
    volume_m3: float = field(metadata=_stored("volume", "m^3"))
    bottom_elevation_m: float = field(metadata=_stored("bottom_elevation", "m"))
    top_elevation_m: float = field(metadata=_stored("top_elevation", "m"))
    count: int = field(default=1, metadata=_stored("count", None))
    walls: Mapping[str, Wall] = field(
        default_factory=dict[str, Wall], metadata=_stored(WALLS, None)
    )
    sectors: Sectors | None = field(default=None, metadata=_stored(SECTORS, None))


@dataclass(frozen=True)
class Shell:
    """The secondary side of one steam generator: water and steam around its tubes (TM 17.11)."""

    volume_m3: float = field(metadata=_stored("volume", "m^3"))  # of water and steam
    full_load_water_volume_m3: float = field(metadata=_stored("full_load_water_volume", "m^3"))
    no_load_water_volume_m3: float = field(metadata=_stored("no_load_water_volume", "m^3"))
    full_steam_flow_kg_s: float = field(metadata=_stored("full_steam_flow", "kg s^-1"))
    walls: Mapping[str, Wall] = field(
        default_factory=dict[str, Wall], metadata=_stored(WALLS, None)
    )


@dataclass(frozen=True)
class SteamGenerator:
    KIND: ClassVar[str] = "steam_generator"
    tube_count: int = field(metadata=_stored("tube_count", None))
    tube_inner_diameter_m: float = field(metadata=_stored("tube_inner_diameter", "m"))
    tube_length_m: float = field(metadata=_stored("tube_length", "m"))
    tube_cells: int = field(metadata=_stored("tube_cells", None))
    inlet_plenum_volume_m3: float = field(metadata=_stored("inlet_plenum_volume", "m^3"))
    outlet_plenum_volume_m3: float = field(metadata=_stored("outlet_plenum_volume", "m^3"))
    loss_coefficient: float = field(metadata=_stored("loss_coefficient", "1"))
    conductance_w_k: float = field(metadata=_stored("conductance", "W K^-1"))
    nozzle_elevation_m: float = field(metadata=_stored("nozzle_elevation", "m"))
    tube_sheet_elevation_m: float = field(metadata=_stored("tube_sheet_elevation", "m"))
    tube_top_elevation_m: float = field(metadata=_stored("tube_top_elevation", "m"))
    count: int = field(default=1, metadata=_stored("count", None))
    walls: Mapping[str, Wall] = field(
        default_factory=dict[str, Wall], metadata=_stored(WALLS, None)
    )
    # Of all steam generators of a plant, together with its steam side, or of none.
    shell: Shell | None = field(default=None, metadata=_stored("shell", None))


@dataclass(frozen=True)
class Pump:
    KIND: ClassVar[str] = "pump"
    elevation_m: float = field(metadata=_stored("elevation", "m"))
    volume_m3: float = field(metadata=_stored("volume", "m^3"))
    rated_head_m: float = field(metadata=_stored("rated_head", "m"))
    rated_flow_m3_s: float = field(metadata=_stored("rated_flow", "m^3 s^-1"))
    rated_speed_rad_s: float = field(metadata=_stored("rated_speed", "rad s^-1"))
    rated_torque_n_m: float = field(metadata=_stored("rated_torque", "N m"))
    rated_density_kg_m3: float = field(metadata=_stored("rated_density", "kg m^-3"))
    inertia_kg_m2: float = field(metadata=_stored("inertia", "kg m^2"))
    head_curve: HomologousCurve = field(metadata=_stored("head_curve", "1"))
    torque_curve: HomologousCurve = field(metadata=_stored("torque_curve", "1"))
    count: int = field(default=1, metadata=_stored("count", None))
    walls: Mapping[str, Wall] = field(
        default_factory=dict[str, Wall], metadata=_stored(WALLS, None)
    )
    # 0: no coolant pump, such as one of residual heat removal; at rated speed at the steady state.
    drives_core_flow: int | None = field(default=None, metadata=_stored("drives_core_flow", None))


@dataclass(frozen=True)
class Core:
    """The core of the reactor document. Its inlet loss and flow area come from the plant."""

    KIND: ClassVar[str] = "core"
    inlet_loss_coefficient: float | None = field(
        default=None, metadata=_stored("inlet_loss_coefficient", "1")
    )
    inlet_flow_area_m2: float | None = field(
        default=None, metadata=_stored("inlet_flow_area", "m^2")
    )
    walls: Mapping[str, Wall] = field(
        default_factory=dict[str, Wall], metadata=_stored(WALLS, None)
    )


@dataclass(frozen=True)
class PressureBoundary:
    KIND: ClassVar[str] = "pressure_boundary"
    insurge_enthalpy_j_kg: float = field(metadata=_stored("insurge_enthalpy", "J kg^-1"))
    # Of a circuit without the core, and only of such a one.
    pressure_pa: float | None = field(default=None, metadata=_stored("pressure", "Pa"))


@dataclass(frozen=True)
class Heaters:
    """Heaters of the pressurizer, on as its pressure falls (TM 17.3)."""

    capacity_w: float = field(metadata=_stored("capacity", "W"))
    none_at_pa: float = field(metadata=_stored("none_at", "Pa"))
    full_at_pa: float = field(metadata=_stored("full_at", "Pa"))


@dataclass(frozen=True)
class Valves:
    """Valves of the pressurizer, open as its pressure rises."""

    capacity_kg_s: float = field(metadata=_stored("capacity", "kg s^-1"))
    none_at_pa: float = field(metadata=_stored("none_at", "Pa"))
    full_at_pa: float = field(metadata=_stored("full_at", "Pa"))


@dataclass(frozen=True)
class Spray(Valves):
    """Water of the pipes `from_pipes`, in equal parts, into the pressurizer's steam."""

    from_pipes: tuple[str, ...] = field(metadata=_stored("from", None))


@dataclass(frozen=True)
class ReliefTank:
    """Water and nitrogen that take the steam of the valves."""

    volume_m3: float = field(metadata=_stored("volume", "m^3"))
    water_volume_m3: float = field(metadata=_stored("water_volume", "m^3"))
    temperature_k: float = field(metadata=_stored("temperature", "K"))
    pressure_pa: float = field(metadata=_stored("pressure", "Pa"))
    rupture_pressure_pa: float = field(metadata=_stored("rupture_pressure", "Pa"))


@dataclass(frozen=True)
class Pressurizer:
    """Water below steam, or water alone, in the place of the pressure boundary."""

    KIND: ClassVar[str] = "pressurizer"
    volume_m3: float = field(metadata=_stored("volume", "m^3"))
    water_volume_m3: float = field(metadata=_stored("water_volume", "m^3"))
    proportional_heaters: Heaters | None = field(
        default=None, metadata=_stored("proportional_heaters", None)
    )
    backup_heaters: Heaters | None = field(default=None, metadata=_stored("backup_heaters", None))
    spray: Spray | None = field(default=None, metadata=_stored("spray", None))
    relief_valves: Valves | None = field(default=None, metadata=_stored("relief_valves", None))
    safety_valves: Valves | None = field(default=None, metadata=_stored("safety_valves", None))
    relief_tank: ReliefTank | None = field(default=None, metadata=_stored("relief_tank", None))
    # Of a vessel full of water, and then needed; else water and steam are saturated.
    water_temperature_k: float | None = field(
        default=None, metadata=_stored("water_temperature", "K")
    )


@dataclass(frozen=True)
class Valve:
    """Opening 1 is fully open; the loss grows as 1 / opening^2, and 0 lets nothing through."""

    KIND: ClassVar[str] = "valve"
    elevation_m: float = field(metadata=_stored("elevation", "m"))
    volume_m3: float = field(metadata=_stored("volume", "m^3"))
    flow_area_m2: float = field(metadata=_stored("flow_area", "m^2"))
    loss_coefficient: float = field(metadata=_stored("loss_coefficient", "1"))
    opening: float = field(default=1.0, metadata=_stored("opening", "1"))  # at the steady state
    count: int = field(default=1, metadata=_stored("count", None))
    walls: Mapping[str, Wall] = field(
        default_factory=dict[str, Wall], metadata=_stored(WALLS, None)
    )
    # 1: at the steady state it finds the opening with which the steam generators take no heat.
    holds_temperature: int | None = field(default=None, metadata=_stored("holds_temperature", None))


@dataclass(frozen=True)
class WaterSource:
    """Water of another system into the inlet of a pipe, outside the circuit of the core."""

    KIND: ClassVar[str] = "water_source"
    flow_kg_s: float = field(metadata=_stored("flow", "kg s^-1"))
    temperature_k: float = field(metadata=_stored("temperature", "K"))
    count: int = field(default=1, metadata=_stored("count", None))


type Component = (
    Pipe
    | Plenum
    | SteamGenerator
    | Pump
    | Core
    | PressureBoundary
    | Pressurizer
    | Valve
    | WaterSource
)
# Members that are groups of one record each, by dataset name.
RECORDS: Final[
    Mapping[str, type[Heaters | Valves | ReliefTank | Sectors | DividingWall | Shell]]
] = {
    "shell": Shell,
    SECTORS: Sectors,
    "proportional_heaters": Heaters,
    "backup_heaters": Heaters,
    "spray": Spray,
    "relief_valves": Valves,
    "safety_valves": Valves,
    "relief_tank": ReliefTank,
    "wall": DividingWall,
}
COMPONENT_KINDS: Final[Mapping[str, type[Component]]] = {
    kind.KIND: kind
    for kind in (
        Pipe,
        Plenum,
        SteamGenerator,
        Pump,
        Core,
        PressureBoundary,
        Pressurizer,
        Valve,
        WaterSource,
    )
}


@dataclass(frozen=True)
class Charging:
    """Water that comes into the loop from outside, and the letdown, at the steady state as much
    (TM 17.7)."""

    into: str = field(metadata=_stored("into", None))  # a pipe, into its last cell
    letdown_from: str = field(metadata=_stored("letdown_from", None))  # a pipe, its first cell
    flow_kg_s: float = field(metadata=_stored("flow", "kg s^-1"))
    temperature_k: float = field(metadata=_stored("temperature", "K"))
    # Into every single pump, on top of the flow.
    seal_flow_kg_s: float | None = field(default=None, metadata=_stored("seal_flow", "kg s^-1"))
    seal_temperature_k: float | None = field(
        default=None, metadata=_stored("seal_temperature", "K")
    )
    # Limits of what may be asked for; the second is needed for a letdown that holds something.
    largest_flow_kg_s: float | None = field(
        default=None, metadata=_stored("largest_flow", "kg s^-1")
    )
    largest_letdown_kg_s: float | None = field(
        default=None, metadata=_stored("largest_letdown", "kg s^-1")
    )
    # Of the charging water that is sprayed into the pressurizer, needed for that.
    auxiliary_spray_temperature_k: float | None = field(
        default=None, metadata=_stored("auxiliary_spray_temperature", "K")
    )


@dataclass(frozen=True)
class HeatConnection:
    """Heat between the waters of two pipes with the same number of cells (TM 17.10): through a
    conductance, which may follow the flow of the pipe `from_pipe`, or a wall."""

    from_pipe: str = field(metadata=_stored("from", None))
    to_pipe: str = field(metadata=_stored("to", None))
    arrangement: str = field(metadata=_stored("arrangement", None))  # "counterflow" | "parallel"
    conductance_w_k: float | None = field(default=None, metadata=_stored("conductance", "W K^-1"))
    reference_flow_kg_s: float | None = field(
        default=None, metadata=_stored("reference_flow", "kg s^-1")
    )
    flow_exponent: float | None = field(default=None, metadata=_stored("flow_exponent", "1"))
    wall: DividingWall | None = field(default=None, metadata=_stored("wall", None))


@dataclass(frozen=True)
class Feedwater:
    """The water that replaces the steam, alike for all steam generators (TM 17.11)."""

    steam_demand: tuple[float, ...] = field(metadata=_stored("steam_demand", "1"))  # rising
    temperature_k: tuple[float, ...] = field(metadata=_stored("temperature", "K"))  # at each
    control_time_s: float = field(metadata=_stored("control_time", "s"))
    largest_flow: float = field(metadata=_stored("largest_flow", "1"))  # of the full steam flow


@dataclass(frozen=True)
class SteamValve:
    """Lets steam off at the common line, or at each steam generator of `at`: shut up to one
    pressure, open from the other on, and by hand on request (TM 17.11)."""

    capacity_kg_s: float = field(metadata=_stored("capacity", "kg s^-1"))  # of one, open
    capacity_pressure_pa: float = field(metadata=_stored("capacity_pressure", "Pa"))
    shut_at_pa: float = field(metadata=_stored("shut_at", "Pa"))
    open_at_pa: float = field(metadata=_stored("open_at", "Pa"))
    at: tuple[str, ...] | None = field(default=None, metadata=_stored("at", None))
    count: int = field(default=1, metadata=_stored("count", None))  # at each place


@dataclass(frozen=True)
class SteamSide:
    """What the steam generators with shells have together."""

    feedwater: Feedwater
    valves: Mapping[str, SteamValve] = field(default_factory=dict[str, SteamValve])


@dataclass(frozen=True)
class Plant:
    """Components by name, and connections as (from, to) pairs of ends: `name` for a plenum, a
    pressure boundary or a pressurizer, else `name.inlet`, `name.outlet` or, for a pipe,
    `name.side`."""

    components: Mapping[str, Component]
    connections: tuple[tuple[str, str], ...]
    charging: Charging | None = None
    heat_connections: Mapping[str, HeatConnection] = field(
        default_factory=dict[str, "HeatConnection"]
    )
    steam_side: SteamSide | None = None


def chain(*names: str) -> list[tuple[str, str]]:
    """The connections that join `names` in flow order; a leading '=' marks a volume,
    which has no ends (`"=lower_plenum"`)."""

    def end(name: str, side: str) -> str:
        return name[1:] if name.startswith("=") else f"{name}.{side}"

    return [(end(before, "outlet"), end(after, "inlet")) for before, after in pairwise(names)]
