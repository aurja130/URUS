# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Closed-form critical boron of an infinite homogeneous two-group medium (TM section 6.3).

The thermal absorption is linear in the boron concentration C (ppm), Sigma_a2(C) = a0 + a1 C,
and Sigma_r1 = Sigma_a1 + Sigma_12. The infinite-medium eigenvalue (TM Eq. (4.7) at zero
leakage) is

    k_inf(C) = nuSigma_f1 / Sigma_r1 + Sigma_12 nuSigma_f2 / (Sigma_r1 Sigma_a2(C)).

The critical boron C* solves k_inf(C*) = k_target, with

    Sigma_a2* = Sigma_12 nuSigma_f2 / (Sigma_r1 (k_target - nuSigma_f1 / Sigma_r1)),
    C* = (Sigma_a2* - a0) / a1.

The boron worth is -dk_inf/dC = Sigma_12 nuSigma_f2 a1 / (Sigma_r1 Sigma_a2(C)^2) per ppm. A case
with C* < 0 or C* > 200 ppm has no critical boron on its boron axis: it exercises a range-end stop
of the search. At target 1 the worth at a C* above the axis is at most 1 / C* per ppm
(Sigma_a2(0) >= 0), below 1e-2.

The cases are written to tests/verification/critical_boron_reference.csv by
`python3 -m tools.references.critical_boron`; `--print` prints the table instead. The verification
test reads that file. This module shares no code with the engine.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Final

DESCRIPTION: Final = "Closed-form critical boron of the infinite homogeneous two-group medium."
REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "critical_boron_reference.csv"

NU_BAR: Final = 2.43  # neutrons per fission: Sigma_f = nuSigma_f / NU_BAR
ENERGY_PER_FISSION_J: Final = 200.0e6 * 1.602176634e-19  # 200 MeV, in joules
START_PPM: Final = 100.0  # the stated boron of every case
BORON_AXIS_HIGH_PPM: Final = 200.0  # the boron axis is [0, 200] ppm in every case

CSV_COLUMNS: Final = (
    "case",
    "target_eigenvalue",
    "d1_cm",
    "d2_cm",
    "sigma_a1_per_cm",
    "sigma_s12_per_cm",
    "nu_sigma_f1_per_cm",
    "nu_sigma_f2_per_cm",
    "kappa_sigma_f1_j_per_cm",
    "kappa_sigma_f2_j_per_cm",
    "sigma_a2_at_zero_per_cm",
    "sigma_a2_slope_per_cm_ppm",
    "boron_axis_high_ppm",
    "start_ppm",
    "critical_boron_ppm",
)


@dataclass(frozen=True)
class Medium:
    """Two-group constants; the boron enters through Sigma_a2 only."""

    d1_cm: float
    d2_cm: float
    sigma_a1_per_cm: float
    sigma_s12_per_cm: float
    nu_sigma_f1_per_cm: float
    nu_sigma_f2_per_cm: float
    sigma_a2_at_zero_per_cm: float
    sigma_a2_slope_per_cm_ppm: float

    @property
    def removal1_per_cm(self) -> float:
        return self.sigma_a1_per_cm + self.sigma_s12_per_cm

    def sigma_a2(self, boron_ppm: float) -> float:
        return self.sigma_a2_at_zero_per_cm + self.sigma_a2_slope_per_cm_ppm * boron_ppm


@dataclass(frozen=True)
class Case:
    name: str
    target_eigenvalue: float
    medium: Medium
    boron_axis_high_ppm: float = BORON_AXIS_HIGH_PPM
    start_ppm: float = START_PPM


PWR_FUEL: Final = Medium(
    d1_cm=1.4,
    d2_cm=0.4,
    sigma_a1_per_cm=0.010,
    sigma_s12_per_cm=0.017,
    nu_sigma_f1_per_cm=0.006,
    nu_sigma_f2_per_cm=0.11,
    sigma_a2_at_zero_per_cm=0.045,
    sigma_a2_slope_per_cm_ppm=0.0015,
)


def build_cases() -> tuple[Case, ...]:
    low_end = replace(PWR_FUEL, sigma_a2_at_zero_per_cm=0.0445, sigma_a2_slope_per_cm_ppm=0.0089)
    beyond = replace(PWR_FUEL, sigma_a2_at_zero_per_cm=0.10)
    above = replace(PWR_FUEL, sigma_a2_at_zero_per_cm=0.039, sigma_a2_slope_per_cm_ppm=0.0002)
    return (
        Case("pwr_like", 1.0, PWR_FUEL),
        Case("pwr_like_k098", 0.98, PWR_FUEL),
        Case("low_end", 1.0, low_end),
        Case("beyond_range", 1.0, beyond),
        Case("above_range", 1.0, above),
    )


def k_infinity(medium: Medium, boron_ppm: float) -> float:
    """The infinite-medium eigenvalue at boron `boron_ppm`."""
    r1 = medium.removal1_per_cm
    return medium.nu_sigma_f1_per_cm / r1 + (
        medium.sigma_s12_per_cm * medium.nu_sigma_f2_per_cm / (r1 * medium.sigma_a2(boron_ppm))
    )


def boron_worth(medium: Medium, boron_ppm: float) -> float:
    """-dk_inf/dC at boron `boron_ppm`, per ppm."""
    r1 = medium.removal1_per_cm
    sigma_a2 = medium.sigma_a2(boron_ppm)
    return (
        medium.sigma_s12_per_cm
        * medium.nu_sigma_f2_per_cm
        * medium.sigma_a2_slope_per_cm_ppm
        / (r1 * sigma_a2 * sigma_a2)
    )


def critical_boron(case: Case) -> float:
    """The boron C* at which k_inf equals the case's target eigenvalue, in ppm."""
    medium = case.medium
    r1 = medium.removal1_per_cm
    sigma_a2_star = (
        medium.sigma_s12_per_cm
        * medium.nu_sigma_f2_per_cm
        / (r1 * (case.target_eigenvalue - medium.nu_sigma_f1_per_cm / r1))
    )
    return (sigma_a2_star - medium.sigma_a2_at_zero_per_cm) / medium.sigma_a2_slope_per_cm_ppm


def kappa_sigma_f(nu_sigma_f_per_cm: float) -> float:
    """kappa Sigma_f in J/cm, with kappa = 200 MeV per fission."""
    return ENERGY_PER_FISSION_J * nu_sigma_f_per_cm / NU_BAR


def render_csv(cases: Sequence[Case]) -> str:
    """The table as text. Floats use their shortest exact repr."""
    lines = [",".join(CSV_COLUMNS)]
    for case in cases:
        m = case.medium
        fields = [
            case.name,
            repr(case.target_eigenvalue),
            repr(m.d1_cm),
            repr(m.d2_cm),
            repr(m.sigma_a1_per_cm),
            repr(m.sigma_s12_per_cm),
            repr(m.nu_sigma_f1_per_cm),
            repr(m.nu_sigma_f2_per_cm),
            repr(kappa_sigma_f(m.nu_sigma_f1_per_cm)),
            repr(kappa_sigma_f(m.nu_sigma_f2_per_cm)),
            repr(m.sigma_a2_at_zero_per_cm),
            repr(m.sigma_a2_slope_per_cm_ppm),
            repr(case.boron_axis_high_ppm),
            repr(case.start_ppm),
            repr(critical_boron(case)),
        ]
        lines.append(",".join(fields))
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument(
        "--print",
        action="store_true",
        help="print the table instead of writing the reference file",
    )
    args = parser.parse_args(argv)
    text = render_csv(build_cases())
    if args.print:
        sys.stdout.write(text)
    else:
        REFERENCE_CSV.write_text(text, encoding="utf-8")
        print(f"wrote {REFERENCE_CSV}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
