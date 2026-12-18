# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Closed-form reference of the xenon and samarium equilibrium (TM §10.2 Eq. (10.3); milestone 2
plan §3 2.7 and §5).

Closed form per node. With absolute fluxes φ_1, φ_2, F = Σ_f1 φ_1 + Σ_f2 φ_2 and
a_X = sigma^X_a1 φ_1 + sigma^X_a2 φ_2 (cm^-3 s^-1 per unit density):
  N_I = gamma_I F / λ_I,  N_Xe = (gamma_I + gamma_Xe) F / (λ_Xe + a_Xe),
  N_Pm = gamma_Pm F / λ_Pm,  N_Sm = gamma_Pm F / a_Sm,
with 0 in all four where the node has no fission, and the prior densities kept where (10.3) is
undefined (TM §10.2): a flux entry or a_Sm not positive and finite. Rows `closed_form`.

Infinite medium. A uniform reflective core is an infinite medium with one fast and one thermal
group, a fast-to-thermal down-scatter Σ12 and the thermal power density P (W/cm^3). With the
ratio r = φ_2 / φ_1, the power P = κΣ_f1 φ_1 + κΣ_f2 φ_2 fixes φ_1, and the equilibrium densities
depend on r only. The thermal balance and the fast balance give
  r · (Σ_a2 + sigma^Xe_a2 N_Xe(r) + sigma^Sm_a2 N_Sm(r)) = Σ_12,
  k_∞ = (νΣ_f1 + νΣ_f2 r) / (Σ_a1 + sigma^Xe_a1 N_Xe(r) + sigma^Sm_a1 N_Sm(r) + Σ_12).
The root in r is found by brentq at 1e-15 absolute; the critical boron of the search is the root in
the boron C of k_∞(C) = k_target, with Σ_a2(C) = Σ_a2(0) + b C (linear, so the tables are exact).
Rows `infinite` (fixed boron), `search` (critical boron) and `input` (input densities held fixed,
no equilibrium; r = Σ_12 / Σ_a2,eff in closed form).

Python fixes the constants that tests/verification/xenon_equilibrium_test.cpp builds in memory; the
tables of the tests and this script must match.
"""

from __future__ import annotations

import argparse
import math
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Final, cast

import numpy as np
from scipy.optimize import (  # pyright: ignore[reportMissingTypeStubs]
    brentq,  # pyright: ignore[reportUnknownVariableType]
)

REFERENCE_CSV: Final = (
    Path(__file__).resolve().parents[2]
    / "tests"
    / "verification"
    / "xenon_equilibrium_reference.csv"
)
POWER_W: Final = 1.0e6
CORE_VOLUME_CM3: Final = 64.0  # the one 4 cm node of the test core
POWER_DENSITY: Final = POWER_W / CORE_VOLUME_CM3  # W/cm^3, κΣ_f φ summed over the groups
BORON_HIGH_PPM: Final = 5000.0
TARGET_EIGENVALUE: Final = 1.0
FIXED_BORON_PPM: Final = 1000.0
INPUT_XE_PER_CM3: Final = 5.0e14
INPUT_SM_PER_CM3: Final = 1.0e15
ROOT_TOLERANCE: Final = 1.0e-15  # absolute, brentq
ROOT_RTOL: Final = np.float64(4.0 * np.finfo(np.float64).eps)  # brentq's smallest rtol
BORON_TOLERANCE: Final = 1.0e-13  # ppm, absolute, brentq
KERNELS: Final = ("finite_difference", "nem", "hybrid")  # ANM excluded (plan §5)


@dataclass(frozen=True)
class Medium:
    """The constants of the uniform medium; the fixed poison data of the fixture."""

    kappa_sigma_f1_j_per_cm: float
    kappa_sigma_f2_j_per_cm: float
    sigma_f1_per_cm: float
    sigma_f2_per_cm: float
    nu_sigma_f1_per_cm: float
    nu_sigma_f2_per_cm: float
    sigma_a1_per_cm: float
    sigma_a2_at_zero_per_cm: float
    sigma_a2_slope_per_cm_ppm: float
    sigma_s12_per_cm: float
    sigma_xe_cm2: tuple[float, float]
    sigma_sm_cm2: tuple[float, float]
    gamma: tuple[float, float, float]  # gamma_I, gamma_Xe, gamma_Pm
    decay_per_s: tuple[float, float, float]  # λ_I, λ_Xe, λ_Pm


MEDIUM: Final = Medium(
    kappa_sigma_f1_j_per_cm=8.5e-14,
    kappa_sigma_f2_j_per_cm=1.6e-12,
    sigma_f1_per_cm=0.0026,
    sigma_f2_per_cm=0.05,
    nu_sigma_f1_per_cm=0.0065,
    nu_sigma_f2_per_cm=0.12,
    sigma_a1_per_cm=0.009,
    sigma_a2_at_zero_per_cm=0.08,
    sigma_a2_slope_per_cm_ppm=8.0e-6,
    sigma_s12_per_cm=0.017,
    sigma_xe_cm2=(1.0e-22, 2.6e-18),
    sigma_sm_cm2=(2.0e-21, 4.0e-20),
    gamma=(0.0639, 0.0025, 0.0113),
    decay_per_s=(2.93e-5, 2.11e-5, 3.63e-6),
)


@dataclass(frozen=True)
class Node:
    """One node of the closed-form table: its fission, poison data, absolute fluxes and priors."""

    name: str
    sigma_f1_per_cm: float
    sigma_f2_per_cm: float
    sigma_xe_cm2: tuple[float, float]
    sigma_sm_cm2: tuple[float, float]
    flux1_per_cm2_s: float
    flux2_per_cm2_s: float
    prior: tuple[float, float, float, float]  # N_I, N_Xe, N_Pm, N_Sm


@dataclass(frozen=True)
class Densities:
    iodine: float
    xenon: float
    promethium: float
    samarium: float


def _positive_and_finite(value: float) -> bool:
    return value > 0.0 and math.isfinite(value)


def equilibrium(node: Node, gamma: Sequence[float], decay: Sequence[float]) -> Densities | None:
    """TM Eq. (10.3) at one node; None where (10.3) is undefined (TM §10.2): a flux entry or a_Sm
    not positive and finite. A node without fission gives zeros, whatever its fluxes."""
    if node.sigma_f1_per_cm == 0.0 and node.sigma_f2_per_cm == 0.0:
        return Densities(0.0, 0.0, 0.0, 0.0)
    if not (
        _positive_and_finite(node.flux1_per_cm2_s) and _positive_and_finite(node.flux2_per_cm2_s)
    ):
        return None
    fission = (
        node.sigma_f1_per_cm * node.flux1_per_cm2_s + node.sigma_f2_per_cm * node.flux2_per_cm2_s
    )
    a_xe = node.sigma_xe_cm2[0] * node.flux1_per_cm2_s + node.sigma_xe_cm2[1] * node.flux2_per_cm2_s
    a_sm = node.sigma_sm_cm2[0] * node.flux1_per_cm2_s + node.sigma_sm_cm2[1] * node.flux2_per_cm2_s
    if not _positive_and_finite(a_sm):
        return None
    gamma_i, gamma_xe, gamma_pm = gamma
    lambda_i, lambda_xe, lambda_pm = decay
    return Densities(
        iodine=gamma_i * fission / lambda_i,
        xenon=(gamma_i + gamma_xe) * fission / (lambda_xe + a_xe),
        promethium=gamma_pm * fission / lambda_pm,
        samarium=gamma_pm * fission / a_sm,
    )


def build_nodes() -> tuple[Node, ...]:
    """The closed-form nodes: a mixed node, a thermal-dominated node, a node without fission
    (all four zero), a node with sigma^Sm = 0 and a node with a zero thermal flux, where (10.3) is
    undefined and the priors stay."""
    xe, sm = MEDIUM.sigma_xe_cm2, MEDIUM.sigma_sm_cm2
    f1, f2 = MEDIUM.sigma_f1_per_cm, MEDIUM.sigma_f2_per_cm
    return (
        Node("mixed", f1, f2, xe, sm, 3.1e14, 1.2e15, (1.0e10, 1.0e10, 1.0e10, 1.0e10)),
        Node("thermal", f1, f2, xe, sm, 1.0e13, 2.0e15, (1.0e10, 1.0e10, 1.0e10, 1.0e10)),
        Node("no_fission", 0.0, 0.0, xe, sm, 3.1e14, 1.2e15, (1.0e15, 1.0e15, 1.0e15, 1.0e15)),
        Node("sm_zero", f1, f2, xe, (0.0, 0.0), 3.1e14, 1.2e15, (2.0e13, 4.0e14, 3.0e13, 7.0e12)),
        Node("thermal_zero", f1, f2, xe, sm, 3.1e14, 0.0, (5.0e13, 6.0e14, 1.0e13, 9.0e12)),
    )


def _uniform_fluxes(ratio: float) -> tuple[float, float]:
    """φ_1 and φ_2 of the uniform medium at the power density, for the ratio r = φ_2 / φ_1."""
    phi1 = POWER_DENSITY / (MEDIUM.kappa_sigma_f1_j_per_cm + MEDIUM.kappa_sigma_f2_j_per_cm * ratio)
    return phi1, ratio * phi1


def _equilibrium_at(ratio: float) -> tuple[float, float, float, float]:
    """(N_I, N_Xe, N_Pm, N_Sm) of the uniform medium at the ratio r, equilibrium."""
    phi1, phi2 = _uniform_fluxes(ratio)
    node = Node(
        "uniform",
        MEDIUM.sigma_f1_per_cm,
        MEDIUM.sigma_f2_per_cm,
        MEDIUM.sigma_xe_cm2,
        MEDIUM.sigma_sm_cm2,
        phi1,
        phi2,
        (0.0, 0.0, 0.0, 0.0),
    )
    d = equilibrium(node, MEDIUM.gamma, MEDIUM.decay_per_s)
    assert d is not None
    return d.iodine, d.xenon, d.promethium, d.samarium


def _sigma_a2_at(boron_ppm: float) -> float:
    return MEDIUM.sigma_a2_at_zero_per_cm + MEDIUM.sigma_a2_slope_per_cm_ppm * boron_ppm


def _equilibrium_ratio(sigma_a2: float) -> float:
    """The root r of r · (Σ_a2 + sigma^Xe_a2 N_Xe(r) + sigma^Sm_a2 N_Sm(r)) = Σ_12."""

    def residual(ratio: float) -> float:
        _, n_xe, _, n_sm = _equilibrium_at(ratio)
        return ratio * (
            sigma_a2 + MEDIUM.sigma_xe_cm2[1] * n_xe + MEDIUM.sigma_sm_cm2[1] * n_sm
        ) - (MEDIUM.sigma_s12_per_cm)

    return cast("float", brentq(residual, 1.0e-6, 1.0e3, xtol=ROOT_TOLERANCE, rtol=ROOT_RTOL))


def _k_infinity(ratio: float, n_xe: float, n_sm: float) -> float:
    fast_removal = (
        MEDIUM.sigma_a1_per_cm
        + MEDIUM.sigma_xe_cm2[0] * n_xe
        + MEDIUM.sigma_sm_cm2[0] * n_sm
        + MEDIUM.sigma_s12_per_cm
    )
    return (MEDIUM.nu_sigma_f1_per_cm + MEDIUM.nu_sigma_f2_per_cm * ratio) / fast_removal


@dataclass(frozen=True)
class Infinite:
    """One infinite-medium row: the k, the fluxes at the power and the densities."""

    k_eff: float
    phi1: float
    phi2: float
    densities: Densities


def infinite_at_boron(boron_ppm: float) -> Infinite:
    """The equilibrium infinite medium at a fixed boron."""
    ratio = _equilibrium_ratio(_sigma_a2_at(boron_ppm))
    n_i, n_xe, n_pm, n_sm = _equilibrium_at(ratio)
    phi1, phi2 = _uniform_fluxes(ratio)
    return Infinite(_k_infinity(ratio, n_xe, n_sm), phi1, phi2, Densities(n_i, n_xe, n_pm, n_sm))


def critical_boron() -> float:
    """The boron C* with k_∞(C*) = k_target, equilibrium poisons at each C."""

    def residual(boron_ppm: float) -> float:
        return infinite_at_boron(boron_ppm).k_eff - TARGET_EIGENVALUE

    return cast(
        "float", brentq(residual, 0.0, BORON_HIGH_PPM, xtol=BORON_TOLERANCE, rtol=ROOT_RTOL)
    )


def infinite_input(xe_per_cm3: float, sm_per_cm3: float) -> Infinite:
    """The uniform medium with the densities held fixed (no equilibrium)."""
    sigma_a2 = _sigma_a2_at(FIXED_BORON_PPM) + (
        MEDIUM.sigma_xe_cm2[1] * xe_per_cm3 + MEDIUM.sigma_sm_cm2[1] * sm_per_cm3
    )
    ratio = MEDIUM.sigma_s12_per_cm / sigma_a2
    phi1, phi2 = _uniform_fluxes(ratio)
    return Infinite(
        _k_infinity(ratio, xe_per_cm3, sm_per_cm3),
        phi1,
        phi2,
        Densities(0.0, xe_per_cm3, 0.0, sm_per_cm3),
    )


COLUMNS: Final = (
    "table",
    "case",
    "kernel",
    "boron_ppm",
    "xe_input_per_cm3",
    "sm_input_per_cm3",
    "sigma_f1_per_cm",
    "sigma_f2_per_cm",
    "sigma_xe1_cm2",
    "sigma_xe2_cm2",
    "sigma_sm1_cm2",
    "sigma_sm2_cm2",
    "flux1_per_cm2_s",
    "flux2_per_cm2_s",
    "prior_N_I",
    "prior_N_Xe",
    "prior_N_Pm",
    "prior_N_Sm",
    "k_eff",
    "N_I",
    "N_Xe",
    "N_Pm",
    "N_Sm",
    "skipped_nodes",
)


def _fmt(value: float | int | str | None) -> str:
    if value is None:
        return ""
    if isinstance(value, str):
        return value
    if isinstance(value, int):
        return str(value)
    return repr(float(value))


def _row(**fields: float | int | str | None) -> list[str]:
    return [_fmt(fields.get(column)) for column in COLUMNS]


def build_rows() -> list[list[str]]:
    rows: list[list[str]] = []
    for node in build_nodes():
        d = equilibrium(node, MEDIUM.gamma, MEDIUM.decay_per_s)
        skipped = 0
        if d is None:
            skipped = 1
            expected = node.prior
        else:
            expected = (d.iodine, d.xenon, d.promethium, d.samarium)
        rows.append(
            _row(
                table="closed_form",
                case=node.name,
                sigma_f1_per_cm=node.sigma_f1_per_cm,
                sigma_f2_per_cm=node.sigma_f2_per_cm,
                sigma_xe1_cm2=node.sigma_xe_cm2[0],
                sigma_xe2_cm2=node.sigma_xe_cm2[1],
                sigma_sm1_cm2=node.sigma_sm_cm2[0],
                sigma_sm2_cm2=node.sigma_sm_cm2[1],
                flux1_per_cm2_s=node.flux1_per_cm2_s,
                flux2_per_cm2_s=node.flux2_per_cm2_s,
                prior_N_I=node.prior[0],
                prior_N_Xe=node.prior[1],
                prior_N_Pm=node.prior[2],
                prior_N_Sm=node.prior[3],
                N_I=expected[0],
                N_Xe=expected[1],
                N_Pm=expected[2],
                N_Sm=expected[3],
                skipped_nodes=skipped,
            )
        )
    for kernel in KERNELS:
        fixed = infinite_at_boron(FIXED_BORON_PPM)
        rows.append(_infinite_row("infinite", "fixed_boron", kernel, FIXED_BORON_PPM, fixed))
    boron = critical_boron()
    for kernel in KERNELS:
        found = infinite_at_boron(boron)
        rows.append(_infinite_row("search", "critical_boron", kernel, boron, found))
    xe_in = INPUT_XE_PER_CM3
    sm_in = INPUT_SM_PER_CM3
    for kernel in KERNELS:
        held = infinite_input(xe_in, sm_in)
        rows.append(
            _row(
                table="input",
                case="fixed_densities",
                kernel=kernel,
                boron_ppm=FIXED_BORON_PPM,
                xe_input_per_cm3=xe_in,
                sm_input_per_cm3=sm_in,
                flux1_per_cm2_s=held.phi1,
                flux2_per_cm2_s=held.phi2,
                k_eff=held.k_eff,
                N_I=held.densities.iodine,
                N_Xe=held.densities.xenon,
                N_Pm=held.densities.promethium,
                N_Sm=held.densities.samarium,
            )
        )
    return rows


def _infinite_row(table: str, case: str, kernel: str, boron: float, found: Infinite) -> list[str]:
    d = found.densities
    return _row(
        table=table,
        case=case,
        kernel=kernel,
        boron_ppm=boron,
        flux1_per_cm2_s=found.phi1,
        flux2_per_cm2_s=found.phi2,
        k_eff=found.k_eff,
        N_I=d.iodine,
        N_Xe=d.xenon,
        N_Pm=d.promethium,
        N_Sm=d.samarium,
    )


def render_csv() -> str:
    lines = [",".join(COLUMNS)]
    lines.extend(",".join(row) for row in build_rows())
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Writes the xenon equilibrium reference table.")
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
