# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Reference of one time step of iodine, xenon, promethium and samarium (TM §10.3).

The balance equations (10.1) and (10.2) with constant rates are dN/dt = A N + s. The end of a step
is the exponential of the matrix [[A, s], [0, 0]] times the step, by its power series with scaling
and squaring in decimal arithmetic: no closed form of the solution, and no quotient that a limit
could make 0/0, enters.

`python3 -m tools.references.poison_step` writes tests/verification/poison_step_reference.csv.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from decimal import Decimal, localcontext
from pathlib import Path
from typing import Final

REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "poison_step_reference.csv"

IODINE_DECAY: Final = "2.93e-5"  # s^-1, the constants of the test
XENON_DECAY: Final = "2.11e-5"
PROMETHIUM_DECAY: Final = "3.63e-6"
FULL: Final = ("4.0e12", "2.0e11", "7.0e11")  # sources of I, Xe, Pm at power, cm^-3 s^-1
NONE: Final = ("0", "0", "0")
AT_POWER: Final = ("1.4e17", "2.8e16", "1.9e17", "1.5e17")  # I, Xe, Pm, Sm, cm^-3
EMPTY: Final = ("0", "0", "0", "0")

# name, start, sources, a_Xe, a_Sm, step in s
CASES: Final = (
    ("short_step", AT_POWER, FULL, "1.3e-4", "2.0e-6", "0.01"),
    ("at_power", AT_POWER, FULL, "1.3e-4", "2.0e-6", "3600"),
    ("one_day", AT_POWER, FULL, "1.3e-4", "2.0e-6", "86400"),
    ("from_zero", EMPTY, FULL, "1.3e-4", "2.0e-6", "3600"),
    ("very_long", EMPTY, FULL, "1.3e-4", "2.0e-6", "1e9"),
    ("shutdown", AT_POWER, NONE, "0", "0", "40000"),
    ("equal_xenon_decay", AT_POWER, FULL, "8.2e-6", "2.0e-6", "20000"),
    ("nearly_equal_xenon_decay", AT_POWER, FULL, "8.2000000001e-6", "2.0e-6", "20000"),
    ("equal_samarium_loss", AT_POWER, FULL, "1.3e-4", "3.63e-6", "200000"),
    ("small_samarium_loss", AT_POWER, FULL, "1.3e-4", "1e-14", "200000"),
)

Matrix = list[list[Decimal]]


def _product(left: Matrix, right: Matrix) -> Matrix:
    size = range(len(left))
    return [[sum((left[i][k] * right[k][j] for k in size), Decimal(0)) for j in size] for i in size]


def exponential(matrix: Matrix) -> Matrix:
    """e^matrix by the power series of the matrix over 2^n, squared n times."""
    size = len(matrix)
    identity = [[Decimal(int(i == j)) for j in range(size)] for i in range(size)]
    # The columns differ by twenty orders of magnitude: the norm of the rates alone sets n.
    norm = max(sum(abs(x) for x in row[: size - 1]) for row in matrix)
    halvings = 0
    while norm > Decimal("0.5"):
        norm /= 2
        halvings += 1
    scaled = [[x / (Decimal(2) ** halvings) for x in row] for row in matrix]
    result = identity
    term = identity
    for order in range(1, 60):
        term = [[x / order for x in row] for row in _product(term, scaled)]
        result = [
            [a + b for a, b in zip(r, t, strict=True)] for r, t in zip(result, term, strict=True)
        ]
    for _ in range(halvings):
        result = _product(result, result)
    return result


def step(
    start: Sequence[str], sources: Sequence[str], xenon_loss: str, samarium_loss: str, step_s: str
) -> list[float]:
    """The four densities (I, Xe, Pm, Sm) after the step."""
    with localcontext() as context:
        context.prec = 90
        iodine, xenon, promethium = (
            Decimal(x) for x in (IODINE_DECAY, XENON_DECAY, PROMETHIUM_DECAY)
        )
        zero = Decimal(0)
        source = [Decimal(x) for x in sources]
        rates: Matrix = [
            [-iodine, zero, zero, zero, source[0]],
            [iodine, -(xenon + Decimal(xenon_loss)), zero, zero, source[1]],
            [zero, zero, -promethium, zero, source[2]],
            [zero, zero, promethium, -Decimal(samarium_loss), zero],
            [zero] * 5,
        ]
        time = Decimal(step_s)
        end = exponential([[x * time for x in row] for row in rates])
        vector = [*(Decimal(x) for x in start), Decimal(1)]
        return [float(sum((end[i][j] * vector[j] for j in range(5)), zero)) for i in range(4)]


def rows() -> list[str]:
    lines = [
        "case,step_s,start_i,start_xe,start_pm,start_sm,source_i,source_xe,source_pm,"
        + "loss_xe,loss_sm,end_i,end_xe,end_pm,end_sm"
    ]
    for name, start, sources, xenon_loss, samarium_loss, step_s in CASES:
        end = step(start, sources, xenon_loss, samarium_loss, step_s)
        given = (step_s, *start, *sources, xenon_loss, samarium_loss)
        lines.append(",".join([name, *given, *(repr(x) for x in end)]))
    return lines


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    _ = parser.add_argument("output", nargs="?", type=Path, default=REFERENCE_CSV)
    path: Path = parser.parse_args(argv).output
    _ = path.write_text("\n".join(rows()) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
