# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Analytic reference of the two-group one-dimensional nodal slab (milestone 1.5).

The slab is fuel 0-120 cm (IAEA material 2 without axial buckling) and reflector 120-150 cm
(IAEA material 4), reflective at x = 0 and Marshak vacuum at x = 150 cm. Each case is solved
without discontinuity factors, with factors on every fuel and every reflector face, and with a
factor matrix on every reflector face, another one on the vacuum face. Node averages are written by
``python3 -m tools.references.nodal_slab <output.csv>``; the verification test reads the committed
table ``tests/verification/nodal_slab_reference.csv``.

Method. Inside a homogeneous region the group fluxes satisfy -D phi'' + A phi = 0 with A of TM
Eq. (5.2) at lambda = 1/k (TM Eq. (3.4)). For the state y = (phi, J), J = -D phi', one has
y' = M y with M = [[0, -D^-1], [-A, 0]]. The fuel has no up-scattering, so its two modes are the
eigenvectors of det(A - s D) = 0: cos(beta x) for s < 0 and cosh(kappa x) for s > 0, the latter
divided by cosh(kappa L) so that the coefficients stay O(1). The reflector has no fission, so its
state is propagated exactly by a matrix exponential. Interface at 120 cm: f_fuel phi_fuel =
f_refl phi_refl and J continuous. Marshak at 150 cm: J = (1/2) f_refl phi. The eigenvalue is the
largest root of det W(k) = 0 found by a bracketed scan and Brent refinement. Node averages are exact
integrals of the modes. The flux is normalised so that sum_n h_n (nuSigma_f1 phi1 + nuSigma_f2 phi2)
= 1; the reflector has no fission so this equals nuSigma_f . integral of the fuel flux.

The module shares no code with the engine.
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Sequence
from dataclasses import dataclass, replace
from itertools import pairwise
from pathlib import Path
from typing import Final, cast

import numpy as np
import numpy.typing as npt
from scipy.linalg import (  # pyright: ignore[reportMissingTypeStubs]
    expm,  # pyright: ignore[reportUnknownVariableType]
)
from scipy.optimize import (  # pyright: ignore[reportMissingTypeStubs]
    brentq,  # pyright: ignore[reportUnknownVariableType]
)

type Array = npt.NDArray[np.float64]

DESCRIPTION: Final = "Analytic two-group nodal slab reference with discontinuity factors."
REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "nodal_slab_reference.csv"
CSV_COLUMNS: Final = ("case", "node_width_cm", "k_eff", "node", "flux_fast", "flux_thermal")

STATE_SIZE: Final = 4  # (phi_1, phi_2, J_1, J_2)
FUEL_WIDTH_CM: Final = 120.0
SLAB_WIDTH_CM: Final = 150.0
REFLECTOR_WIDTH_CM: Final = SLAB_WIDTH_CM - FUEL_WIDTH_CM
MESH_WIDTHS_CM: Final = (30, 15)  # node widths of the two verification meshes

K_SCAN_LOW: Final = 0.5
K_SCAN_HIGH: Final = 2.0
K_SCAN_POINTS: Final = 6000
ROOT_XTOL: Final = 1.0e-15
POSITIVITY_SAMPLES: Final = 2001
MARSHAK_FACTOR: Final = 0.5  # J = (1/2) f phi at the vacuum surface (TM §4.2)


@dataclass(frozen=True)
class Material:
    """Two-group constants of a homogeneous region (cm, cm^-1); no up-scattering."""

    diffusion_cm: tuple[float, float]
    absorption_per_cm: tuple[float, float]
    down_scatter_per_cm: float
    nu_fission_per_cm: tuple[float, float]

    def removal_per_cm(self) -> tuple[float, float]:
        """Sigma_r1 = Sigma_a1 + Sigma_12 and Sigma_r2 = Sigma_a2 (TM Eq. (3.5), Sigma_21 = 0)."""
        return (self.absorption_per_cm[0] + self.down_scatter_per_cm, self.absorption_per_cm[1])


FUEL: Final = Material(
    diffusion_cm=(1.5, 0.4),
    absorption_per_cm=(0.01, 0.085),
    down_scatter_per_cm=0.02,
    nu_fission_per_cm=(0.0, 0.135),
)
REFLECTOR: Final = Material(
    diffusion_cm=(2.0, 0.3),
    absorption_per_cm=(0.0, 0.01),
    down_scatter_per_cm=0.04,
    nu_fission_per_cm=(0.0, 0.0),
)


@dataclass(frozen=True)
class Factors:
    """Discontinuity factors per group on every fuel face and every reflector face."""

    fuel: tuple[float, float]
    reflector: tuple[float, float]
    # F_21 of the reflector's factor matrix (TM Eq. (5.29)): f phi becomes F phi with F_12 = 0.
    reflector_thermal_from_fast: float = 0.0
    # The matrix [[F_11, 0], [F_21, F_22]] of the vacuum face; None: that of the other faces.
    outer: tuple[tuple[float, float], tuple[float, float]] | None = None

    def outer_matrix(self) -> Array:
        """The factor matrix of the reflector's vacuum face."""
        if self.outer is not None:
            return np.asarray(self.outer, dtype=np.float64)
        matrix = np.diag(np.asarray(self.reflector, dtype=np.float64))
        matrix[1, 0] = self.reflector_thermal_from_fast
        return matrix

    def interface_ratio(self) -> Array:
        """F_refl^-1 diag(f_fuel), which takes the fuel's flux at 120 cm to the reflector's."""
        f1, f2 = self.fuel
        r1, r2 = self.reflector
        lower = -self.reflector_thermal_from_fast * f1 / (r1 * r2)
        return np.array([[f1 / r1, 0.0], [lower, f2 / r2]], dtype=np.float64)


NO_FACTORS: Final = Factors(fuel=(1.0, 1.0), reflector=(1.0, 1.0))
FACTORED: Final = Factors(fuel=(1.05, 0.92), reflector=(0.97, 1.15))
# The size of a real radial reflector's matrix (DM1 plan, section 6, DM1.6: 0.97, -0.16, 0.53).
MATRIX: Final = Factors(
    fuel=(1.05, 0.92),
    reflector=(0.97, 0.53),
    reflector_thermal_from_fast=-0.16,
    outer=((0.9, 0.0), (0.1, 0.7)),
)


@dataclass(frozen=True)
class Case:
    name: str
    factors: Factors


CASES: Final = (
    Case("no_factors", NO_FACTORS),
    Case("factors", FACTORED),
    Case("matrix", MATRIX),
)


def _expm(matrix: Array) -> Array:
    return cast("Array", expm(matrix))


def operator(material: Material, k_eff: float) -> Array:
    """A of TM Eq. (5.2) at lambda = 1/k_eff, so that -D phi'' + A phi = 0 (TM Eq. (3.4))."""
    lam = 1.0 / k_eff
    r1, r2 = material.removal_per_cm()
    nf1, nf2 = material.nu_fission_per_cm
    return np.array(
        [[r1 - lam * nf1, -lam * nf2], [-material.down_scatter_per_cm, r2]], dtype=np.float64
    )


def generator(material: Material, k_eff: float) -> Array:
    """M of y' = M y for y = (phi, J), J = -D phi', so that J' = -A phi."""
    inverse_d = np.diag(1.0 / np.asarray(material.diffusion_cm, dtype=np.float64))
    zero = np.zeros((2, 2), dtype=np.float64)
    return np.block([[zero, -inverse_d], [-operator(material, k_eff), zero]])


def _cosh_ratio(kappa: float, x: float) -> float:
    """cosh(kappa x) / cosh(kappa L) for 0 <= x <= L, evaluated without overflow."""
    length = FUEL_WIDTH_CM
    return (
        math.exp(kappa * (x - length))
        * (1.0 + math.exp(-2.0 * kappa * x))
        / (1.0 + math.exp(-2.0 * kappa * length))
    )


def _sinh_ratio(kappa: float, x: float) -> float:
    """sinh(kappa x) / cosh(kappa L) for 0 <= x <= L, evaluated without overflow."""
    length = FUEL_WIDTH_CM
    return (
        math.exp(kappa * (x - length))
        * (1.0 - math.exp(-2.0 * kappa * x))
        / (1.0 + math.exp(-2.0 * kappa * length))
    )


def _mode_value(s: float, x: float) -> tuple[float, float]:
    """g(x), g'(x) of the fuel mode with g'' = s g, normalised to g(L) = 1 for s >= 0."""
    if s < 0.0:
        beta = math.sqrt(-s)
        return math.cos(beta * x), -beta * math.sin(beta * x)
    kappa = math.sqrt(s)
    return _cosh_ratio(kappa, x), kappa * _sinh_ratio(kappa, x)


def _mode_integral(s: float, a: float, b: float) -> float:
    """Integral of the fuel mode g over [a, b]."""
    if s < 0.0:
        beta = math.sqrt(-s)
        return (math.sin(beta * b) - math.sin(beta * a)) / beta
    kappa = math.sqrt(s)
    if kappa == 0.0:
        return b - a
    return (_sinh_ratio(kappa, b) - _sinh_ratio(kappa, a)) / kappa


@dataclass(frozen=True)
class FuelModes:
    """Eigenvalues s = mu^2 of det(A - s D) = 0 (larger first) and eigenvectors (columns)."""

    s: tuple[float, float]
    vectors: Array


def fuel_modes(k_eff: float) -> FuelModes:
    """Fuel modes with first eigenvector component 1 (TM Eqs. (5.17)-(5.19))."""
    d1, d2 = FUEL.diffusion_cm
    a = operator(FUEL, k_eff)
    a11 = float(a[0, 0])
    a22 = float(a[1, 1])
    a12 = float(a[0, 1])
    coupling = a12 * float(a[1, 0])
    b = a11 * d2 + a22 * d1
    root = math.sqrt(b * b - 4.0 * d1 * d2 * (a11 * a22 - coupling))
    s_plus = (b + root) / (2.0 * d1 * d2)
    s_minus = (b - root) / (2.0 * d1 * d2)
    v_plus = -(a11 - s_plus * d1) / a12
    v_minus = -(a11 - s_minus * d1) / a12
    vectors = np.array([[1.0, 1.0], [v_plus, v_minus]], dtype=np.float64)
    return FuelModes(s=(s_plus, s_minus), vectors=vectors)


def _fuel_state(modes: FuelModes, coefficients: Array, x: float) -> Array:
    """Unscaled (phi, J) of the fuel at x in [0, L] (TM Eq. (5.7) with J = -D phi')."""
    values = [_mode_value(s, x) for s in modes.s]
    g = np.array([v[0] for v in values], dtype=np.float64)
    gp = np.array([v[1] for v in values], dtype=np.float64)
    phi = modes.vectors @ (coefficients * g)
    current = -np.asarray(FUEL.diffusion_cm) * (modes.vectors @ (coefficients * gp))
    return np.concatenate((phi, current))


def _reflector_transfer() -> Array:
    """Transfer matrix of the reflector over its full width (k-independent: no fission)."""
    return _expm(generator(REFLECTOR, 1.0) * REFLECTOR_WIDTH_CM)


def _interface_matrix(k_eff: float, factors: Factors, transfer: Array) -> Array:
    """W(k) with W c = 0 when the Marshak and interface conditions hold (TM §4.2, Eqs. (5.1)-(5.2)).

    The condition is Q1 phi_fuel(120) + Q2 J_fuel(120) = 0 with the reflector transfer matrix
    T, the interface ratio P = F_refl^-1 f_fuel and the vacuum face's factor matrix F_outer.
    """
    modes = fuel_modes(k_eff)
    ends = [_mode_value(s, FUEL_WIDTH_CM) for s in modes.s]
    g = np.array([e[0] for e in ends], dtype=np.float64)
    gp = np.array([e[1] for e in ends], dtype=np.float64)
    ratio = factors.interface_ratio()
    refl_f = factors.outer_matrix()
    diffusion = np.diag(np.asarray(FUEL.diffusion_cm, dtype=np.float64))
    t11 = transfer[:2, :2]
    t12 = transfer[:2, 2:]
    t21 = transfer[2:, :2]
    t22 = transfer[2:, 2:]
    q1 = (t21 - MARSHAK_FACTOR * (refl_f @ t11)) @ ratio
    q2 = t22 - MARSHAK_FACTOR * (refl_f @ t12)
    return q1 @ (modes.vectors * g) - q2 @ ((diffusion @ modes.vectors) * gp)


@dataclass(frozen=True)
class SlabSolution:
    """Slab eigenfunction: fuel modes with amplitudes, reflector entry state at 120 cm+."""

    k_eff: float
    modes: FuelModes
    coefficients: Array
    reflector_entry: Array
    scale: float = 1.0

    def fuel_state(self, x: float) -> Array:
        """(phi, J) at x in [0, 120] cm."""
        return self.scale * _fuel_state(self.modes, self.coefficients, x)

    def reflector_state(self, x: float) -> Array:
        """(phi, J) at x in [120, 150] cm."""
        transport = _expm(generator(REFLECTOR, self.k_eff) * (x - FUEL_WIDTH_CM))
        return self.scale * (transport @ self.reflector_entry)

    def flux_at(self, x: float) -> Array:
        state = self.fuel_state(x) if x <= FUEL_WIDTH_CM else self.reflector_state(x)
        return state[:2]

    def current_at(self, x: float) -> Array:
        state = self.fuel_state(x) if x <= FUEL_WIDTH_CM else self.reflector_state(x)
        return state[2:]

    def integral(self, a: float, b: float) -> Array:
        """Integral of the flux over [a, b], the node lying in one region."""
        if b <= FUEL_WIDTH_CM:
            weights = np.array([_mode_integral(s, a, b) for s in self.modes.s], dtype=np.float64)
            return self.scale * (self.modes.vectors @ (self.coefficients * weights))
        if a >= FUEL_WIDTH_CM:
            start = _expm(generator(REFLECTOR, self.k_eff) * (a - FUEL_WIDTH_CM))
            entry = start @ self.reflector_entry
            augmented = np.zeros((2 * STATE_SIZE, 2 * STATE_SIZE), dtype=np.float64)
            augmented[:STATE_SIZE, :STATE_SIZE] = generator(REFLECTOR, self.k_eff)
            augmented[:STATE_SIZE, STATE_SIZE:] = np.eye(STATE_SIZE)
            # top-right block of exp([[M, I], [0, 0]] h) is the integral of exp(M t) over [0, h]
            psi = _expm(augmented * (b - a))[:STATE_SIZE, STATE_SIZE:]
            return self.scale * (psi @ entry)[:2]
        raise ValueError(f"node [{a}, {b}] straddles the fuel/reflector interface")

    def node_average_flux(self, a: float, b: float) -> Array:
        return self.integral(a, b) / (b - a)

    def normalized(self) -> SlabSolution:
        """Scale so that sum_n h_n (nuSigma_f1 phi1 + nuSigma_f2 phi2) = 1 over the slab."""
        fission = float(
            np.dot(
                np.asarray(FUEL.nu_fission_per_cm, dtype=np.float64),
                self.integral(0.0, FUEL_WIDTH_CM),
            )
        )
        return replace(self, scale=self.scale / fission)


def _assert_positive(solution: SlabSolution) -> None:
    fuel_x = np.linspace(0.0, FUEL_WIDTH_CM, POSITIVITY_SAMPLES)
    reflector_x = np.linspace(FUEL_WIDTH_CM, SLAB_WIDTH_CM, POSITIVITY_SAMPLES)
    values = [solution.flux_at(float(x)) for x in np.concatenate((fuel_x, reflector_x))]
    if min(float(v.min()) for v in values) <= 0.0:
        raise RuntimeError("slab flux is not positive: the root is not the fundamental mode")


def solve_slab(factors: Factors) -> SlabSolution:
    """Fundamental eigenpair of the slab with the given discontinuity factors (unnormalised)."""
    transfer = _reflector_transfer()

    def determinant(k_eff: float) -> float:
        return float(np.linalg.det(_interface_matrix(k_eff, factors, transfer)))

    grid = np.linspace(K_SCAN_LOW, K_SCAN_HIGH, K_SCAN_POINTS)
    values = [determinant(float(k)) for k in grid]
    roots: list[float] = []
    for (lo, f_lo), (hi, f_hi) in pairwise(zip(grid, values, strict=True)):
        if f_lo * f_hi < 0.0:
            roots.append(
                cast(
                    "float",
                    brentq(determinant, float(lo), float(hi), xtol=ROOT_XTOL),  # pyright: ignore[reportUnknownArgumentType]
                )
            )
    if not roots:
        raise ValueError("no eigenvalue of the slab in the scan range")
    k_eff = max(roots)

    modes = fuel_modes(k_eff)
    _, _, vt = np.linalg.svd(_interface_matrix(k_eff, factors, transfer))
    coefficients = np.asarray(vt[-1], dtype=np.float64)
    if float(np.sum(_fuel_state(modes, coefficients, 0.0)[:2])) < 0.0:
        coefficients = -coefficients

    fuel_end = _fuel_state(modes, coefficients, FUEL_WIDTH_CM)
    entry = np.concatenate((factors.interface_ratio() @ fuel_end[:2], fuel_end[2:]))
    solution = SlabSolution(k_eff, modes, coefficients, entry)
    _assert_positive(solution)
    return solution


def solve_case(case: Case) -> SlabSolution:
    return solve_slab(case.factors).normalized()


@dataclass(frozen=True)
class Row:
    case: str
    node_width_cm: int
    k_eff: float
    node: int
    flux_fast: float
    flux_thermal: float


def node_edges(width_cm: int) -> list[float]:
    """Node boundaries from x = 0 outward; the fuel/reflector interface is a node edge."""
    count = round(SLAB_WIDTH_CM / width_cm)
    edges = [i * float(width_cm) for i in range(count + 1)]
    if FUEL_WIDTH_CM not in edges:
        raise ValueError(f"mesh {width_cm} cm does not place an edge at {FUEL_WIDTH_CM} cm")
    return edges


def reference_rows() -> list[Row]:
    rows: list[Row] = []
    for case in CASES:
        solution = solve_case(case)
        for width in MESH_WIDTHS_CM:
            edges = node_edges(width)
            for node, (a, b) in enumerate(pairwise(edges)):
                fast, thermal = solution.node_average_flux(a, b)
                rows.append(
                    Row(
                        case=case.name,
                        node_width_cm=width,
                        k_eff=solution.k_eff,
                        node=node,
                        flux_fast=float(fast),
                        flux_thermal=float(thermal),
                    )
                )
    return rows


def render_csv(rows: Sequence[Row]) -> str:
    lines = [",".join(CSV_COLUMNS)]
    for row in rows:
        lines.append(
            f"{row.case},{row.node_width_cm},{row.k_eff:.17g},{row.node},"
            f"{row.flux_fast:.17g},{row.flux_thermal:.17g}"
        )
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument("output", type=Path, help="CSV file to write")
    args = parser.parse_args(argv)
    args.output.write_text(render_csv(reference_rows()), encoding="utf-8")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
