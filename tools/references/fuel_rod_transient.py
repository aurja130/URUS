# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Independent reference of the fuel rod's heat capacities (milestone 3.4, TM Section 14.7).

UO2: MATPRO-11 (NUREG/CR-0497) Eq. (A-1.1) with Table A-1.I. Zircaloy: Kolev Section 17.5.1.1,
beside the table of MATPRO-11's subcode CCP (Table B-1.IV). Volumetric heat capacities are
rewritten here and their enthalpy differences from 600 K come from quadrature, not from the closed
forms of the engine. `python3 -m tools.references.fuel_rod_transient` writes
tests/verification/fuel_rod_transient_reference.csv. This module shares no code with the engine.
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Sequence
from pathlib import Path
from typing import Final, cast

from scipy.integrate import (  # pyright: ignore[reportMissingTypeStubs]
    quad,  # pyright: ignore[reportUnknownVariableType]
)

DESCRIPTION: Final = "Independent reference of the fuel rod's heat capacities (milestone 3.4)."
REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "fuel_rod_transient_reference.csv"
CSV_COLUMNS: Final = ("quantity", "temperature_k", "value")

type Row = tuple[str, float, float]

ENTHALPY_START_K: Final = 600.0
UO2_TEMPERATURES_K: Final = (300.0, 450.0, 600.0, 900.0, 1200.0, 1800.0, 2400.0, 3000.0)
ZIRCALOY_TEMPERATURES_K: Final = (300.0, 450.0, 600.0, 900.0, 1090.0)
ZIRCALOY_DENSITY_KG_PER_M3: Final = 6550.0
# MATPRO-11 Table B-1.IV below 1090 K: temperature (K), specific heat (J/(kg K)).
MATPRO_ZIRCALOY: Final = ((300.0, 281.0), (400.0, 302.0), (640.0, 331.0), (1090.0, 375.0))


def uo2_density() -> float:
    """Kolev Eq. (17.2.30) at 293.15 K, kg/m3."""
    t = 293.15
    return 10970.0 * (1.0056 - 1.6324e-5 * t - 8.3281e-9 * t**2 + 2.0176e-13 * t**3)


def uo2(t: float) -> float:
    """Volumetric heat capacity of dense UO2, J/(m3 K)."""
    einstein = math.exp(535.285 / t)
    lattice = 296.7 * 535.285**2 * einstein / (t * (einstein - 1.0)) ** 2
    defects = 8.745e7 * 1.577e5 / (8.3143 * t**2) * math.exp(-1.577e5 / (8.3143 * t))
    return uo2_density() * (lattice + 2.43e-2 * t + defects)


def zircaloy(t: float) -> float:
    """Volumetric heat capacity, J/(m3 K)."""
    return 1.673e6 + 721.6 * t


def rows() -> list[Row]:
    """Every row of the file."""
    result: list[Row] = []
    for name, function, temperatures in (
        ("uo2", uo2, UO2_TEMPERATURES_K),
        ("zircaloy", zircaloy, ZIRCALOY_TEMPERATURES_K),
    ):
        result += [(f"{name}_heat_capacity", t, function(t)) for t in temperatures]
        for t in temperatures:
            integral = cast(
                "tuple[float, float]",
                quad(function, ENTHALPY_START_K, t, epsabs=0.0, epsrel=1.0e-12),
            )
            result.append((f"{name}_enthalpy_from_600", t, integral[0]))
    result += [
        ("matpro_zircaloy_heat_capacity", t, ZIRCALOY_DENSITY_KG_PER_M3 * cp)
        for t, cp in MATPRO_ZIRCALOY
    ]
    return result


def main(argv: Sequence[str] | None = None) -> int:
    """Write the reference; an optional path writes elsewhere."""
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    _ = parser.add_argument("path", nargs="?", type=Path, default=REFERENCE_CSV)
    path = cast("Path", parser.parse_args(argv).path)
    lines = [",".join(CSV_COLUMNS)]
    lines += [f"{name},{x!r},{value!r}" for name, x, value in rows()]
    _ = path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
