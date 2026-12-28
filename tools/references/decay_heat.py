# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Independent reference of the decay heat (milestone 3.4, TM Section 12).

The groups are those of ANSI/ANS-5.1-1979 for thermal fission of U-235 and fast fission of U-238
(Schrock 1979, Table 1), read as data from the data generation's constants. Written are the groups;
the energy each stores one step of 5 s after a steady state at 1 W while the fission power falls
linearly to 0.2 W, by quadrature of the convolution; and the standard's own Table 2, the power
after 1e13 s of operation, which the standard calls infinite.

`python3 -m tools.references.decay_heat` writes tests/verification/decay_heat_reference.csv. This
module shares no code with the engine.
"""

from __future__ import annotations

import argparse
import math
import runpy
from collections.abc import Sequence
from pathlib import Path
from typing import Final, cast

from scipy.integrate import (  # pyright: ignore[reportMissingTypeStubs]
    quad,  # pyright: ignore[reportUnknownVariableType]
)

DESCRIPTION: Final = "Independent reference of the decay heat (milestone 3.4)."
REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "decay_heat_reference.csv"
CONSTANTS: Final = REPO_ROOT / "external" / "BEAVRS_minimal" / "nuclear_constants.py"
CSV_COLUMNS: Final = ("quantity", "x", "value")
STEP_S: Final = 5.0
END_POWER_W: Final = 0.2

type Row = tuple[str, float, float]


def stored_energy(fraction: float, constant: float) -> float:
    """D of TM Eq. (12.1) at the end of the step, J."""

    def integrand(t: float) -> float:
        power = 1.0 + (END_POWER_W - 1.0) * t / STEP_S
        return power * math.exp(-constant * (STEP_S - t))

    # The fastest group decays within 1/22 s: the end of the step is its own interval.
    split = max(0.0, STEP_S - 20.0 / constant)
    parts = [
        cast("tuple[float, float]", quad(integrand, a, b, epsabs=0.0, epsrel=1.0e-13, limit=200))[0]
        for a, b in ((0.0, split), (split, STEP_S))
        if b > a
    ]
    start = fraction / constant
    return start * math.exp(-constant * STEP_S) + fraction * math.fsum(parts)


def rows() -> list[Row]:
    """Every row of the file; x is the group's constant in 1/s, or the cooling time in s."""
    data = runpy.run_path(str(CONSTANTS))
    result: list[Row] = []
    for index, name in enumerate(("U235", "U238")):
        kappa = cast("tuple[float, float]", data["ENERGY_PER_FISSION_MEV"])[index]
        amplitudes = cast("tuple[float, ...]", data[f"ANS_{name}_AMPLITUDE_MEV_PER_S"])
        constants = cast("tuple[float, ...]", data[f"ANS_{name}_DECAY_CONSTANT_PER_S"])
        fractions = [a / (c * kappa) for a, c in zip(amplitudes, constants, strict=True)]
        for fraction, constant in zip(fractions, constants, strict=True):
            result.append((f"fraction_{name}", constant, fraction))
            result.append((f"stored_{name}", constant, stored_energy(fraction, constant)))
        times = cast("tuple[float, ...]", data["ANS_TABLE2_TIMES_S"])
        table = cast("tuple[float, ...]", data[f"ANS_TABLE2_{name}_MEV"])
        result += [(f"after_{name}", t, f / kappa) for t, f in zip(times, table, strict=True)]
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
