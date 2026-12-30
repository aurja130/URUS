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

WALLS: Final = "walls"  # dataset names of the two groups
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


type Component = Pipe | Plenum | SteamGenerator | Pump | Core | PressureBoundary
COMPONENT_KINDS: Final[Mapping[str, type[Component]]] = {
    kind.KIND: kind for kind in (Pipe, Plenum, SteamGenerator, Pump, Core, PressureBoundary)
}


@dataclass(frozen=True)
class Plant:
    """Components by name, and connections as (from, to) pairs of ends: `name` for a plenum or a
    pressure boundary, else `name.inlet`, `name.outlet` or, for a pipe, `name.side`."""

    components: Mapping[str, Component]
    connections: tuple[tuple[str, str], ...]


def chain(*names: str) -> list[tuple[str, str]]:
    """The connections that join `names` in flow order; a leading '=' marks a volume,
    which has no ends (`"=lower_plenum"`)."""

    def end(name: str, side: str) -> str:
        return name[1:] if name.startswith("=") else f"{name}.{side}"

    return [(end(before, "outlet"), end(after, "inlet")) for before, after in pairwise(names)]
