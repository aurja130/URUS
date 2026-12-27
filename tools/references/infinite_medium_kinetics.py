# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Reference of the kinetics of an infinite medium (TM §11; milestone 3 plan §3 3.1 and §5).

Transients. A uniform reflective core has no leakage, so the two-group kinetics equations (TM Eqs.
(3.6)-(3.8)) are ten ordinary differential equations. Per unit volume, with the fission source
ψ = λ_0 (νΣ_f1 φ_1 + νΣ_f2 φ_2), λ_0 = 1 / k_∞ of the start:
  dφ_1/dt / v_1 = (1 - β) ψ + Σ_k λ_k C_k - (Σ_a1 + Σ_12) φ_1,
  dφ_2/dt / v_2 = Σ_12 φ_1 - Σ_a2(t) φ_2,
  dC_k/dt = β_k ψ - λ_k C_k.
Σ_a2 follows the boron, Σ_a2(C) = Σ_a2(0) + b C, which changes linearly over the ramp or jumps at
time 0. They start from the steady state and are integrated by scipy's Radau with an analytic
Jacobian at a relative tolerance of 1e-11, piece by piece between the kinks of the ramp. The boron
change is the one that gives the static reactivity 1 - k_∞(0) / k_∞ stated in dollars of β. Rows
`transient`: the fission power at the end over that of the start.

Precursor weights. The integral of a parabola through (t_{n-2}, t_{n-1}, t_n) against the decay of
one group, λ ∫ e^{-λ(t_n - t)} L_i(t) dt with L_i its Lagrange polynomials (TM Eq. (11.4)
defines the weights by it), summed from the series of the exponential in 1000-digit arithmetic.
Rows `weights`.

The constants are those tests/verification/infinite_medium_kinetics_test.cpp builds in memory.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from decimal import Decimal, localcontext
from itertools import pairwise
from pathlib import Path
from typing import Final, cast

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import (  # pyright: ignore[reportMissingTypeStubs]
    solve_ivp,  # pyright: ignore[reportUnknownVariableType]
)

type Array = NDArray[np.float64]

REFERENCE_CSV: Final = (
    Path(__file__).resolve().parents[2]
    / "tests"
    / "verification"
    / "infinite_medium_kinetics_reference.csv"
)
SIGMA_A1: Final = 0.0095
SIGMA_S12: Final = 0.0170
SIGMA_A2_AT_ZERO: Final = 0.0800
SIGMA_A2_SLOPE: Final = 1.0e-5  # cm^-1 per ppm
NU_SIGMA_F1: Final = 0.0070
NU_SIGMA_F2: Final = 0.1100
KAPPA_SIGMA_F1: Final = 9.0e-14
KAPPA_SIGMA_F2: Final = 1.5e-12
INVERSE_VELOCITY: Final = (5.5e-8, 2.4e-6)
START_BORON_PPM: Final = 1000.0
# Six delayed groups of the size and decay of a U-235 core; the engine's groups 7 and 8 are empty.
FRACTION: Final = np.array([2.3e-4, 1.22e-3, 1.19e-3, 2.78e-3, 1.25e-3, 5.2e-4])
DECAY: Final = np.array([0.01336, 0.03259, 0.1211, 0.3062, 0.8630, 2.899])
BETA: Final = float(FRACTION.sum())
RELATIVE_TOLERANCE: Final = 1.0e-11
# name, reactivity in dollars, ramp time (0: a jump at time 0), end time, s
CASES: Final = (
    ("ramp_slow", 0.56, 0.5, 2.0),
    ("ramp_prompt", 1.2, 0.1, 0.12),
    ("jump_up", 0.5, 0.0, 1.0),
    ("jump_down", -3.0, 0.0, 3.0),
)
WEIGHT_EXPONENTS: Final = (1.0e-8, 1.0e-3, 0.1, 0.4999, 0.5, 0.75, 3.0, 40.0, 1.0e3)
WEIGHT_RATIOS: Final = (0.0, 0.1, 1.0, 2.0)
# The series of e^{-x} has terms up to e^x, so x = 1000 needs over 435 digits to spare.
DIGITS: Final = 1000
SERIES_END: Final = Decimal(10) ** -40


def sigma_a2(boron_ppm: float) -> float:
    return SIGMA_A2_AT_ZERO + SIGMA_A2_SLOPE * boron_ppm


def k_infinity(boron_ppm: float) -> float:
    production = NU_SIGMA_F1 + NU_SIGMA_F2 * SIGMA_S12 / sigma_a2(boron_ppm)
    return production / (SIGMA_A1 + SIGMA_S12)


def boron_change(dollars: float) -> float:
    """The boron change with 1 - k_∞(start) / k_∞ = dollars · β, in closed form."""
    k = k_infinity(START_BORON_PPM) / (1.0 - dollars * BETA)
    absorption = NU_SIGMA_F2 * SIGMA_S12 / (k * (SIGMA_A1 + SIGMA_S12) - NU_SIGMA_F1)
    return (absorption - sigma_a2(START_BORON_PPM)) / SIGMA_A2_SLOPE


def power_ratio(change_ppm: float, ramp_s: float, end_s: float) -> float:
    """The fission power at `end_s` over that of the steady start."""
    inverse_k = 1.0 / k_infinity(START_BORON_PPM)
    start_absorption = sigma_a2(START_BORON_PPM)
    flux = np.array([1.0, SIGMA_S12 / start_absorption])
    source = inverse_k * (NU_SIGMA_F1 * flux[0] + NU_SIGMA_F2 * flux[1])
    state = np.concatenate((flux, FRACTION * source / DECAY))

    def matrix(time: float) -> Array:
        done = 1.0 if ramp_s == 0.0 else min(time / ramp_s, 1.0)
        fission = inverse_k * np.array([NU_SIGMA_F1, NU_SIGMA_F2])
        a = np.zeros((2 + DECAY.size, 2 + DECAY.size))
        a[0, :2] = (1.0 - BETA) * fission
        a[0, 0] -= SIGMA_A1 + SIGMA_S12
        a[0, 2:] = DECAY
        a[0] /= INVERSE_VELOCITY[0]
        a[1, 0] = SIGMA_S12
        a[1, 1] = -(start_absorption + SIGMA_A2_SLOPE * change_ppm * done)
        a[1] /= INVERSE_VELOCITY[1]
        a[2:, :2] = np.outer(FRACTION, fission)
        a[2:, 2:] = -np.diag(DECAY)
        return a

    def rate(time: float, y: Array) -> Array:
        return matrix(time) @ y

    def jacobian(time: float, _y: Array) -> Array:
        return matrix(time)

    pieces = [0.0, end_s] if ramp_s == 0.0 else [0.0, ramp_s, end_s]
    start_power = KAPPA_SIGMA_F1 * flux[0] + KAPPA_SIGMA_F2 * flux[1]
    for begin, stop in pairwise(pieces):
        solution = solve_ivp(  # pyright: ignore[reportUnknownVariableType]
            rate,
            (begin, stop),
            state,
            method="Radau",
            jac=jacobian,
            rtol=RELATIVE_TOLERANCE,
            atol=1.0e-13 * np.abs(state),
        )
        assert cast("bool", solution.success)
        state = np.asarray(cast("Array", solution.y)[:, -1], dtype=np.float64)
    return float((KAPPA_SIGMA_F1 * state[0] + KAPPA_SIGMA_F2 * state[1]) / start_power)


def decay_integral(power: int, x: Decimal) -> Decimal:
    """x ∫_0^1 s^power e^{-x (1 - s)} ds, term by term from the series of the exponential."""
    # ∫_0^1 s^p (1 - s)^i ds = p! i! / (p + i + 1)!, so term i is x (-x)^i p! / (p + i + 1)!.
    term = x / (power + 1)
    total = term
    i = 0
    while abs(term) > abs(total) * SERIES_END or i < x:
        i += 1
        term *= -x / (power + i + 1)
        total += term
    return total


def precursor_weights(exponent: float, ratio: float) -> tuple[float, float, float]:
    """The weights of ψ^{n-2}, ψ^{n-1}, ψ^n; `ratio` 0 is the straight line through the last two."""
    with localcontext() as context:
        context.prec = DIGITS
        zero, one, two = (decay_integral(p, Decimal(exponent)) for p in range(3))
        g = Decimal(ratio)
        # The Lagrange polynomials in s, the time in steps from t_{n-1}, on the nodes -1/g, 0, 1:
        # g² s (s - 1) / (1 + g), (1 + g s)(1 - s), s (1 + g s) / (1 + g).
        return (
            float(g * g * (two - one) / (1 + g)),
            float(zero + (g - 1) * one - g * two),
            float((one + g * two) / (1 + g)),
        )


COLUMNS: Final = (
    "table",
    "case",
    "boron_change_ppm",
    "ramp_s",
    "end_s",
    "power_ratio",
    "x",
    "ratio",
    "before_previous",
    "previous",
    "current",
)


def render_csv() -> str:
    lines = [",".join(COLUMNS)]
    for name, dollars, ramp_s, end_s in CASES:
        change = boron_change(dollars)
        values = (change, ramp_s, end_s, power_ratio(change, ramp_s, end_s))
        lines.append(",".join(("transient", name, *(repr(v) for v in values), "", "", "", "", "")))
    for exponent in WEIGHT_EXPONENTS:
        for ratio in WEIGHT_RATIOS:
            values = (exponent, ratio, *precursor_weights(exponent, ratio))
            lines.append(",".join(("weights", "", "", "", "", "", *(repr(v) for v in values))))
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Writes the infinite-medium kinetics reference.")
    parser.add_argument("--print", action="store_true", help="print the table, do not write it")
    args = parser.parse_args(argv)
    text = render_csv()
    if args.print:
        sys.stdout.write(text)
    else:
        REFERENCE_CSV.write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
