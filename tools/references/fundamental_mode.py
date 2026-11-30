# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Independent reference of the dominant eigenpairs of the finite-difference CMFD problem of the
milestone 1.9 large grid (the E1 case).

The cross sections are the fixture library values of ``tests/unit/io/library_fixture.cpp``
(``base_values`` and ``make_valid_fixture``), restated here: the table value of a quantity at
state s is base * (1 + 0.01 s), with states row-major over the axes fuel_temperature (600, 900) K
and boron (0, 1000) ppm, so s = 2 i_T + i_B. Interpolation follows TM §7.2, Eqs. (7.1)-(7.2): the
coordinate is sqrt(T_D) for the fuel temperature and the boron concentration is linear. The
transport cross section 1/(3 D_g) is interpolated and D_g recovered from it; Sigma_a, Sigma_12
(the effective down-scatter, TM §19.3 data item L2) and nu Sigma_f are interpolated linearly;
Sigma_21 is not used. The node state is T_D = 750 K and 500 ppm boron. Removal follows TM §7.4
step 4: Sigma_r1 = Sigma_a1 + Sigma_12, Sigma_r2 = Sigma_a2. Discontinuity factors are 1.

Method. The finite-difference balance of TM §4.3, Eq. (4.6), per unit volume: for node m along
direction u with width h_u^m, the leakage L_u^m is the sum of the face terms divided by h_u^m. A
face between nodes m and n has the coupling of TM Eq. (4.2), D~ = 2 D_m D_n / (D_m h_n + D_n h_m),
with h the node width normal to the face. A face on the outside has the albedo coupling of TM
Eq. (4.4), D~^b = 2 alpha D / (2 D + alpha h), evaluated as written; it contributes +D~^b to the
diagonal (TM Eq. (4.5), zero net current from the missing neighbour). Reflective faces have
alpha = 0, vacuum faces alpha = 1/2 (Marshak), and the exterior of excluded positions is vacuum.
With removal and fission (TM Eq. (4.7)) this is M phi = (1/k) F phi. The dominant eigenvalue of
M^-1 F is k_eff. It is computed two ways: ARPACK on x -> M^-1 (F x) with a sparse LU factorisation
of M, and an explicit power iteration with the same LU for mode 0, which refines that value. The
eigenvector of mode 0 must have one sign. The other modes are the real parts of the next
eigenvalues by decreasing value.

Running ``python3 -m tools.references.fundamental_mode <output.csv>`` writes the table with header
``case,mode,k_eff`` (k_eff with 17 significant digits). The module shares no code with the engine
or with ``tools/inputs``.
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Final, Protocol, cast

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp  # pyright: ignore[reportMissingTypeStubs]
from scipy.sparse.linalg import (  # pyright: ignore[reportMissingTypeStubs]
    LinearOperator,  # pyright: ignore[reportUnknownVariableType]
    eigs,  # pyright: ignore[reportUnknownVariableType]
    splu,  # pyright: ignore[reportUnknownVariableType]
)

type Array = npt.NDArray[np.float64]
type IntArray = npt.NDArray[np.int64]
type Sparse = sp.csc_array

DESCRIPTION: Final = "Independent CMFD reference: dominant eigenpairs of the E1 large grid."
CASE_NAME: Final = "large_grid"
REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "fundamental_mode_reference.csv"
CSV_COLUMNS: Final = ("case", "mode", "k_eff")
MODE_COUNT: Final = 6
EIGS_REQUESTED: Final = 10  # ARPACK count, larger than MODE_COUNT so the real-part sort is safe
HARMONIC_K: Final = 1.1148782200  # the higher harmonic the production run converged to
HARMONIC_TOLERANCE: Final = 1.0e-9
POWER_TOLERANCE: Final = 1.0e-14
POWER_MAX_ITERATIONS: Final = 20000
POWER_EIG_AGREEMENT: Final = 1.0e-12

# Fixture library (tests/unit/io/library_fixture.cpp, base_values), indexed by composition:
# 0 fuel, 1 reflector. Quantities not used by the eigenvalue problem are not restated.
BASE_DIFFUSION_CM: Final = ((1.4, 0.4), (1.2, 0.25))  # (D1, D2) fuel, (D1, D2) reflector
BASE_ABSORPTION_PER_CM: Final = ((0.009, 0.08), (0.001, 0.03))  # (Sigma_a1, Sigma_a2)
BASE_DOWN_SCATTER_PER_CM: Final = (0.017, 0.03)  # Sigma_s12
BASE_NU_FISSION_PER_CM: Final = ((0.0065, 0.12), (0.0, 0.0))  # (nu Sigma_f1, nu Sigma_f2)
STATE_STEP: Final = 0.01
TEMPERATURE_AXIS_K: Final = (600.0, 900.0)
BORON_AXIS_PPM: Final = (0.0, 1000.0)
STATE_TEMPERATURE_K: Final = 750.0  # T_D of the node state
STATE_BORON_PPM: Final = 500.0

REFLECTIVE: Final = 0.0
VACUUM: Final = 0.5  # Marshak albedo, TM §4.2
FUEL: Final = 0
REFLECTOR: Final = 1
EXCLUDED: Final = -1


class _Factor(Protocol):
    """The solve of a sparse LU factorisation (scipy is not typed here)."""

    def solve(self, rhs: Array) -> Array: ...


@dataclass(frozen=True, eq=False)
class Material:
    """Two-group constants of a node (cm, cm^-1): diffusion, removal, down-scatter, nu fission."""

    diffusion_cm: tuple[float, float]
    removal_per_cm: tuple[float, float]
    down_scatter_per_cm: float
    nu_fission_per_cm: tuple[float, float]


@dataclass(frozen=True, eq=False)
class Grid:
    """A Cartesian mesh with composition indices [x, y, z] (-1 excluded), per-axis widths in cm,
    boundary albedos ((x-, x+), (y-, y+), (z-, z+)) and the materials indexed by composition.
    Excluded positions see vacuum."""

    widths_cm: tuple[Array, Array, Array]
    composition: IntArray
    albedos: tuple[tuple[float, float], tuple[float, float], tuple[float, float]]
    materials: tuple[Material, ...]


@dataclass(frozen=True, eq=False)
class Modes:
    """The eigen solve: real parts of the dominant modes by decreasing value, and mode 0."""

    k_eff: tuple[float, ...]
    mode0: Array
    mode0_positive: bool
    arpack_mode0: Array
    arpack_mode0_non_positive: int
    power_iterations: int


def interpolation_coordinates(temperature_k: float, boron_ppm: float) -> tuple[float, float]:
    """The coordinates t_T and t_B in [0, 1] of the state on the table (TM Eqs. (7.1)-(7.2))."""
    root_lo, root_hi = (math.sqrt(t) for t in TEMPERATURE_AXIS_K)
    t_temperature = (math.sqrt(temperature_k) - root_lo) / (root_hi - root_lo)
    t_boron = (boron_ppm - BORON_AXIS_PPM[0]) / (BORON_AXIS_PPM[1] - BORON_AXIS_PPM[0])
    return t_temperature, t_boron


def corner_table(base: float) -> Array:
    """Table values of a quantity at the four states, indexed [i_T, i_B]: base (1 + 0.01 s)."""
    return np.array(
        [[base * (1.0 + STATE_STEP * (2 * i_t + i_b)) for i_b in range(2)] for i_t in range(2)]
    )


def bilinear(corners: Array, t_temperature: float, t_boron: float) -> float:
    """Multilinear interpolation over the two axes from the four corner values (TM Eq. (7.2))."""
    weights_t = (1.0 - t_temperature, t_temperature)
    weights_b = (1.0 - t_boron, t_boron)
    return sum(
        weights_t[i_t] * weights_b[i_b] * float(corners[i_t, i_b])
        for i_t in range(2)
        for i_b in range(2)
    )


def interpolated(base: float, temperature_k: float, boron_ppm: float) -> float:
    """A linearly interpolated quantity (TM Eq. (7.2))."""
    t_temperature, t_boron = interpolation_coordinates(temperature_k, boron_ppm)
    return bilinear(corner_table(base), t_temperature, t_boron)


def interpolated_diffusion(base: float, temperature_k: float, boron_ppm: float) -> float:
    """D_g recovered from the interpolated transport cross section 1/(3 D_g) (TM §7.2)."""
    t_temperature, t_boron = interpolation_coordinates(temperature_k, boron_ppm)
    transport = bilinear(1.0 / (3.0 * corner_table(base)), t_temperature, t_boron)
    return 1.0 / (3.0 * transport)


def material_at(composition: int, temperature_k: float, boron_ppm: float) -> Material:
    """The two-group constants of a composition at a state (TM §7.4, step 4 for removal)."""
    diffusion = (
        interpolated_diffusion(BASE_DIFFUSION_CM[composition][0], temperature_k, boron_ppm),
        interpolated_diffusion(BASE_DIFFUSION_CM[composition][1], temperature_k, boron_ppm),
    )
    absorption = (
        interpolated(BASE_ABSORPTION_PER_CM[composition][0], temperature_k, boron_ppm),
        interpolated(BASE_ABSORPTION_PER_CM[composition][1], temperature_k, boron_ppm),
    )
    down_scatter = interpolated(BASE_DOWN_SCATTER_PER_CM[composition], temperature_k, boron_ppm)
    nu_fission = (
        interpolated(BASE_NU_FISSION_PER_CM[composition][0], temperature_k, boron_ppm),
        interpolated(BASE_NU_FISSION_PER_CM[composition][1], temperature_k, boron_ppm),
    )
    return Material(
        diffusion_cm=diffusion,
        removal_per_cm=(absorption[0] + down_scatter, absorption[1]),
        down_scatter_per_cm=down_scatter,
        nu_fission_per_cm=nu_fission,
    )


def large_grid() -> Grid:
    """The E1 large grid of tools/inputs/cases.py: 12 x 12 x 8 positions of 10 x 10 x 15 cm,
    columns (0, 0) and (11, 11) excluded, reflector at x 11, y 0, z 7, reflective x-, y-, z- and
    vacuum on the plus faces. The state is T_D 750 K and 500 ppm boron."""
    composition = np.full((12, 12, 8), FUEL, dtype=np.int64)  # [x, y, z]
    composition[0, 0, :] = EXCLUDED
    composition[11, 11, :] = EXCLUDED
    composition[11, 0, 7] = REFLECTOR
    return Grid(
        widths_cm=(np.full(12, 10.0), np.full(12, 10.0), np.full(8, 15.0)),
        composition=composition,
        albedos=((REFLECTIVE, VACUUM), (REFLECTIVE, VACUUM), (REFLECTIVE, VACUUM)),
        materials=(
            material_at(FUEL, STATE_TEMPERATURE_K, STATE_BORON_PPM),
            material_at(REFLECTOR, STATE_TEMPERATURE_K, STATE_BORON_PPM),
        ),
    )


def assemble(grid: Grid) -> tuple[Sparse, Sparse]:
    """The matrices M and F of M phi = (1/k) F phi (TM Eqs. (4.6), (4.7)).

    Unknowns are ordered (node, group) with the group fastest: unknown 2n + g. A face between two
    fuel-or-reflector nodes gives the coupling of TM Eq. (4.2); a face to the outside, or to an
    excluded position, gives that of TM Eq. (4.4) with the albedo of the face or vacuum. Every face
    term is divided by the node width along its normal (TM Eq. (4.6)).
    """
    shape = grid.composition.shape
    nodes = np.argwhere(grid.composition >= 0)
    index = np.full(shape, -1, dtype=np.int64)
    for n, position in enumerate(nodes):
        index[tuple(position)] = n
    m_rows: list[int] = []
    m_cols: list[int] = []
    m_vals: list[float] = []
    f_rows: list[int] = []
    f_cols: list[int] = []
    f_vals: list[float] = []

    def add_m(row: int, col: int, value: float) -> None:
        m_rows.append(row)
        m_cols.append(col)
        m_vals.append(value)

    for n, position in enumerate(nodes):
        p = tuple(int(c) for c in position)
        mat = grid.materials[int(grid.composition[p])]
        # Removal and down-scatter (TM Eq. (4.7)); the fission production is in F.
        add_m(2 * n, 2 * n, mat.removal_per_cm[0])
        add_m(2 * n + 1, 2 * n + 1, mat.removal_per_cm[1])
        add_m(2 * n + 1, 2 * n, -mat.down_scatter_per_cm)
        f_rows += [2 * n, 2 * n]
        f_cols += [2 * n, 2 * n + 1]
        f_vals += list(mat.nu_fission_per_cm)
        for axis in range(3):
            width = float(grid.widths_cm[axis][p[axis]])
            for side in (0, 1):
                q = list(p)
                q[axis] += -1 if side == 0 else 1
                inside = 0 <= q[axis] < shape[axis]
                neighbour_index = tuple(q)
                if inside and grid.composition[neighbour_index] >= 0:
                    neighbour = grid.materials[int(grid.composition[neighbour_index])]
                    m_index = int(index[neighbour_index])
                    h_n = float(grid.widths_cm[axis][q[axis]])
                    for g in range(2):
                        d_m = mat.diffusion_cm[g]
                        d_n = neighbour.diffusion_cm[g]
                        coupling = 2.0 * d_m * d_n / (d_m * h_n + d_n * width)  # TM Eq. (4.2)
                        add_m(2 * n + g, 2 * n + g, coupling / width)
                        add_m(2 * n + g, 2 * m_index + g, -coupling / width)
                else:
                    alpha = VACUUM if inside else grid.albedos[axis][side]
                    for g in range(2):
                        d = mat.diffusion_cm[g]
                        boundary = 2.0 * alpha * d / (2.0 * d + alpha * width)  # TM Eq. (4.4)
                        add_m(2 * n + g, 2 * n + g, boundary / width)
    size = 2 * len(nodes)
    m = sp.coo_array((m_vals, (m_rows, m_cols)), shape=(size, size)).tocsc()
    f = sp.coo_array((f_vals, (f_rows, f_cols)), shape=(size, size)).tocsc()
    return m, f


def _lu(m: Sparse) -> _Factor:
    return cast(_Factor, splu(m))


def power_iteration(factor: _Factor, f: Sparse, start: Array) -> tuple[float, Array, int]:
    """Mode 0 by power iteration phi <- M^-1 F phi / k with the LU of M.

    The operator is positive, so for phi >= 0 with sum(phi) = 1, k = sum(M^-1 F phi). Stops when k
    and phi are stable to POWER_TOLERANCE (relative). Returns k, the normalised phi and the count.
    """
    phi = start / float(np.sum(start))
    k_old = 0.0
    for iteration in range(1, POWER_MAX_ITERATIONS + 1):
        chi = factor.solve(cast(Array, f @ phi))
        k = float(np.sum(chi))
        new = chi / k
        converged_k = abs(k - k_old) <= POWER_TOLERANCE * k
        converged_phi = float(np.max(np.abs(new - phi))) <= POWER_TOLERANCE * float(np.max(new))
        phi = new
        if iteration > 1 and converged_k and converged_phi:
            return k, phi, iteration
        k_old = k
    raise RuntimeError(f"power iteration not converged in {POWER_MAX_ITERATIONS} iterations")


def _linear_operator(shape: tuple[int, int], matvec: Callable[[Array], Array]) -> object:
    """The scipy LinearOperator of the matvec (scipy is not typed here)."""
    constructor = cast(Callable[..., object], LinearOperator)
    return constructor(shape, matvec=matvec, dtype=np.float64)


def _dominant_arpack(factor: _Factor, f: Sparse, size: int) -> tuple[Array, Array]:
    """The EIGS_REQUESTED largest eigenvalues of M^-1 F in modulus: values and vectors. The start
    vector is fixed, so the result does not depend on the ARPACK random seed."""

    def apply(x: Array) -> Array:
        return factor.solve(cast(Array, f @ np.asarray(x, dtype=np.float64).ravel()))

    operator: object = _linear_operator((size, size), apply)
    values, vectors = cast(
        tuple[Array, Array],
        eigs(operator, k=EIGS_REQUESTED, which="LM", tol=0, v0=np.ones(size)),
    )
    return values, vectors


def solve_modes(grid: Grid) -> Modes:
    """The dominant modes of M phi = (1/k) F phi by decreasing real part."""
    m, f = assemble(grid)
    size = 2 * int(np.count_nonzero(grid.composition >= 0))
    factor = _lu(m)
    values, vectors = _dominant_arpack(factor, f, size)
    order = np.argsort(-values.real)
    real_values = values.real[order][:MODE_COUNT]
    arpack = vectors[:, order[0]].real
    arpack = arpack * math.copysign(1.0, float(np.sum(arpack)))
    # Mode 0 is refined by the power iteration from the uniform start (positive by Perron).
    power_k, phi, iterations = power_iteration(factor, f, np.ones(size))
    if abs(power_k - float(real_values[0])) > POWER_EIG_AGREEMENT:
        raise RuntimeError(
            f"power iteration {power_k!r} and ARPACK {float(real_values[0])!r} disagree"
        )
    return Modes(
        k_eff=(power_k, *(float(k) for k in real_values[1:])),
        mode0=phi,
        mode0_positive=bool(np.all(phi > 0.0)),
        arpack_mode0=arpack,
        arpack_mode0_non_positive=int(np.count_nonzero(arpack <= 0.0)),
        power_iterations=iterations,
    )


def large_grid_modes() -> Modes:
    """The E1 large grid modes; mode 0 is the power-refined value."""
    return solve_modes(large_grid())


def harmonic_mode(modes: Modes) -> int | None:
    """The index of the mode that HARMONIC_K matches to HARMONIC_TOLERANCE, if any."""
    for index, k in enumerate(modes.k_eff):
        if abs(k - HARMONIC_K) <= HARMONIC_TOLERANCE:
            return index
    return None


def render_csv(modes: Modes) -> str:
    """The table with header case,mode,k_eff and k_eff at 17 significant digits."""
    lines = [",".join(CSV_COLUMNS)]
    lines.extend(f"{CASE_NAME},{mode},{k:.17g}" for mode, k in enumerate(modes.k_eff))
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument("output", type=Path, help="CSV file to write")
    args = parser.parse_args(argv)
    modes = large_grid_modes()
    args.output.write_text(render_csv(modes), encoding="utf-8")
    for mode, k in enumerate(modes.k_eff):
        print(f"mode {mode}: k = {k:.17g}")
    print(f"mode 0 eigenvector positive: {modes.mode0_positive}")
    print(f"ARPACK mode 0 non-positive entries: {modes.arpack_mode0_non_positive}")
    print(f"harmonic {HARMONIC_K} matches mode: {harmonic_mode(modes)}")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
