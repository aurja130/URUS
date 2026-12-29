# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Reference for the kinetics of the nodal kernels in space and time (milestone 3 plan §5).

A slab of 200 cm with zero flux at both ends: region 1 (0 to 100 cm) and region 2 (100 to 200 cm),
two energy groups, six groups of delayed neutrons, made critical by λ₀ = 1/k. Both regions hold the
fuel of region 1 of the LMW benchmark (Risø-R-496, Appendix B.7). The thermal absorption of region 2
alone falls linearly over RAMP_S and then stays, so that the power grows and shifts towards region 2
(TM Eqs. (3.6)-(3.8)).

The slab is cut into cells of CELL_CM and CELL_CM / 2, cell-centred finite differences, whose
equations are integrated by Radau at a relative tolerance of 1e-9 without any time step of the
engine's kind; the two are extrapolated at second order to zero cell width. The rows give, at each
of TIMES_S, the total power over that at time 0 and the share of region 2 in it.

CLI: `python3 -m tools.references.slab_kinetics` rewrites the table.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path
from typing import Any, Final

import numpy as np
import scipy.integrate  # pyright: ignore[reportMissingTypeStubs]
import scipy.sparse  # pyright: ignore[reportMissingTypeStubs]
import scipy.sparse.linalg as sparse_linalg  # pyright: ignore[reportMissingTypeStubs]
from numpy.typing import NDArray

# scipy ships no type stubs here; results are narrowed to float where they leave this module.
_integrate: Any = scipy.integrate
_sparse: Any = scipy.sparse
_linalg: Any = sparse_linalg

TABLE: Final = (
    Path(__file__).resolve().parents[2] / "tests/verification/slab_kinetics_reference.csv"
)
COLUMNS: Final = ("time_s", "power_ratio", "region2_share")
REGION_CM: Final = 100.0
CELL_CM: Final = 1.0
RAMP_S: Final = 0.5
TIMES_S: Final = (0.25, 0.5, 1.0, 2.0)

# Per region: twice region 1 of LMW.
D: Final = np.array([[1.423913, 0.356306]] * 2)
SIGMA_A: Final = np.array([[0.01040206, 0.08766217]] * 2)
SIGMA_S12: Final = np.array([0.0175555, 0.0175555])
NU_SIGMA_F: Final = np.array([[0.006477691, 0.1127328]] * 2)
VELOCITY: Final = np.array([1.25e7, 2.5e5])
BETA: Final = np.array([0.000247, 0.0013845, 0.001222, 0.0026455, 0.000832, 0.000169])
DECAY: Final = np.array([0.0127, 0.0317, 0.115, 0.311, 1.40, 3.87])
# Σ_a2 of region 2 falls by this in RAMP_S: 100 ppm at SLOPE_PER_PPM.
SLOPE_PER_PPM: Final = 6.0e-6
RAMP_PPM: Final = -100.0

type Vector = NDArray[np.float64]


def _leakage(diffusion: Vector, cell_cm: float) -> Any:
    """The leakage matrix of one group, cm^-1, with zero flux on both ends."""
    inner = 2.0 * diffusion[:-1] * diffusion[1:] / (diffusion[:-1] + diffusion[1:]) / cell_cm**2
    diagonal = np.zeros_like(diffusion)
    diagonal[:-1] += inner
    diagonal[1:] += inner
    diagonal[0] += 2.0 * diffusion[0] / cell_cm**2
    diagonal[-1] += 2.0 * diffusion[-1] / cell_cm**2
    return _sparse.csc_matrix(_sparse.diags([-inner, diagonal, -inner], [-1, 0, 1]))


def solve(cell_cm: float) -> list[tuple[float, float]]:
    """(power ratio, region-2 share) at each of TIMES_S on cells of `cell_cm`."""
    per_region = round(REGION_CM / cell_cm)
    cells = 2 * per_region
    region = np.repeat([0, 1], per_region)
    loss: list[Any] = [
        _leakage(D[region, g], cell_cm)
        + _sparse.diags(SIGMA_A[region, g] + (SIGMA_S12[region] if g == 0 else 0.0))
        for g in range(2)
    ]
    scatter = _sparse.diags(SIGMA_S12[region])
    fission = [_sparse.diags(NU_SIGMA_F[region, g]) for g in range(2)]
    migration = _sparse.csc_matrix(_sparse.bmat([[loss[0], None], [-scatter, loss[1]]]))
    production = _sparse.csc_matrix(
        _sparse.bmat([[fission[0], fission[1]], [None, _sparse.csc_matrix((cells, cells))]])
    )
    # λ₀ by power iteration, until the flux has settled.
    inverse = _linalg.splu(migration)
    phi: Vector = np.full(2 * cells, 1.0 / np.sqrt(2 * cells))
    for _ in range(20000):
        new: Vector = inverse.solve(production @ phi)
        k = float(np.linalg.norm(new))
        change = float(np.max(np.abs(new / k - phi)))
        phi = new / k
        if change < 1e-15:
            break
    else:
        raise RuntimeError("the power iteration did not converge")
    source = production / k
    total = float(BETA.sum())
    speed = _sparse.diags(np.repeat(VELOCITY, cells))
    keep = _sparse.identity(cells, format="csc")
    psi_row = _sparse.csc_matrix(source[:cells, :])
    empty = _sparse.csc_matrix((cells, cells))
    top = speed @ ((1.0 - total) * source - migration)
    rows: list[list[Any]] = [
        [top, *[speed @ _sparse.bmat([[lam * keep], [empty]]) for lam in DECAY]]
    ]
    for index, (beta, lam) in enumerate(zip(BETA, DECAY, strict=True)):
        decay: list[Any] = [(-lam * keep if other == index else None) for other in range(len(BETA))]
        rows.append([beta * psi_row, *decay])
    base = _sparse.csc_matrix(_sparse.bmat(rows))
    absorption = np.zeros(base.shape[0])
    absorption[cells : 2 * cells] = np.where(
        region == 1, -VELOCITY[1] * SLOPE_PER_PPM * RAMP_PPM, 0.0
    )
    ramp = _sparse.csc_matrix(_sparse.diags(absorption))
    fission_source = psi_row @ phi
    state = np.concatenate(
        [phi, *[beta * fission_source / lam for beta, lam in zip(BETA, DECAY, strict=True)]]
    )
    weight = np.concatenate([NU_SIGMA_F[region, 0], NU_SIGMA_F[region, 1]])
    in_two = np.tile(region == 1, 2)

    def matrix(time: float) -> Any:
        return _sparse.csc_matrix(base + min(time / RAMP_S, 1.0) * ramp)

    def rate(time: float, densities: Vector) -> Any:
        return matrix(time) @ densities

    def jacobian(time: float, _densities: Vector) -> Any:
        return matrix(time)

    power = weight * state[: 2 * cells]
    start = float(power.sum())
    results: list[tuple[float, float]] = []
    time = 0.0
    for end in TIMES_S:  # RAMP_S is one of them, so that no interval holds the kink
        solution = _integrate.solve_ivp(
            rate,
            (time, end),
            state,
            method="Radau",
            jac=jacobian,
            rtol=1e-9,
            atol=1e-13,
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        time, state = end, solution.y[:, -1]
        power = weight * state[: 2 * cells]
        results.append((float(power.sum()) / start, float(power[in_two].sum() / power.sum())))
    return results


def table() -> list[tuple[float, float, float]]:
    """(time, power ratio, region-2 share), extrapolated to zero cell width."""
    coarse, fine = solve(CELL_CM), solve(CELL_CM / 2.0)
    return [
        (time, (4.0 * f[0] - c[0]) / 3.0, (4.0 * f[1] - c[1]) / 3.0)
        for time, c, f in zip(TIMES_S, coarse, fine, strict=True)
    ]


def main() -> int:
    with TABLE.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(COLUMNS)
        for row in table():
            writer.writerow([repr(value) for value in row])
    print(TABLE)
    return 0


if __name__ == "__main__":
    sys.exit(main())
