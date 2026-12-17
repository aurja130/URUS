# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Named example problem inputs for the end-to-end tests (`tests/end_to_end/urus_test.cpp`).

Every case is written with `problem_input.py` against the library of the C++ fixture
(`tests/unit/io/library_fixture.cpp`, `make_valid_fixture`): composition set `test_set` with
compositions `fuel` (fissile) and `reflector` (no fission), on the axes fuel_temperature
[600, 900] K and boron [0, 1000] ppm. Every node state lies inside those tables unless a case
says otherwise.

CLI: `python3 -m tools.inputs.cases <case> <output_dir> --library <path>` writes
`<output_dir>/problem.h5` and, for a linked case, its document files next to it. The library
path is written as given: an absolute path, or a relative one resolved against `<output_dir>`
(the directory of the reactor document).
"""

from __future__ import annotations

import argparse
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Final

import numpy as np

from tools.inputs import problem_input as pi

FIXTURE_SET: Final = "test_set"
FUEL: Final = "fuel"
REFLECTOR: Final = "reflector"

PROBLEM_FILE: Final = "problem.h5"
THERMAL_POWER_W: Final = 1.0e8
FUEL_TEMPERATURE_K: Final = 750.0  # inside [600, 900]
BORON_PPM: Final = 500.0  # inside [0, 1000]
MODERATOR_DENSITY_KG_M3: Final = 740.0
MODERATOR_TEMPERATURE_K: Final = 580.0
CLAMPED_TEMPERATURE_K: Final = 950.0  # above 900: one node, clamped
# Below this a Wielandt shift cannot move k in double precision; check_solvable rejects it.
WIELANDT_SHIFT_TOO_SMALL: Final = 1e-16

# The tight tolerances of the verification runs (milestone 1 plan §2.1).
VERIFICATION_EIGENVALUE_TOLERANCE: Final = 1e-12
VERIFICATION_L2_TOLERANCE: Final = 1e-11
VERIFICATION_LINF_TOLERANCE: Final = 1e-10

# Above the outer iterations of the forward solve (13) and below those of the adjoint solve of
# adjoint_not_converged at the production tolerances, with one inner iteration and shift 0.01.
ADJOINT_OUTER_ITERATION_LIMIT: Final = 15
ADJOINT_NOT_CONVERGED_WIELANDT_SHIFT: Final = 0.01
ADJOINT_NOT_CONVERGED_INNER_ITERATION_LIMIT: Final = 1


@dataclass(frozen=True)
class Case:
    """A problem input, and the documents written to files of their own (linked)."""

    problem: pi.ProblemInput
    linked: tuple[pi.DocumentKind, ...] = ()


type CaseBuilder = Callable[[Path], Case]


def _library_binding(library: Path) -> pi.LibraryBinding:
    """The test library's fuel and reflector compositions, both of set `test_set`."""
    return pi.LibraryBinding(
        library_file=library,
        compositions=(
            pi.InputComposition(library_set=FIXTURE_SET, library_composition=FUEL),
            pi.InputComposition(library_set=FIXTURE_SET, library_composition=REFLECTOR),
        ),
    )


def _reactor(library: Path) -> pi.ReactorDocument:
    """A 3 x 3 x 2 core; one reflector node at the top corner, the rest fuel.

    Reflective faces on x_minus, y_minus and z_minus, vacuum on the three plus faces.
    """
    composition_map = np.zeros((2, 3, 3), dtype=np.int64)  # [z][y][x]
    composition_map[1, 2, 2] = 1
    reflective = pi.BoundaryCondition(pi.BoundaryKind.REFLECTIVE)
    vacuum = pi.BoundaryCondition(pi.BoundaryKind.VACUUM)
    return pi.ReactorDocument(
        reactor=pi.ReactorDescription(
            width_x_cm=(10.0, 10.0, 10.0),
            width_y_cm=(10.0, 10.0, 10.0),
            width_z_cm=(15.0, 15.0),
            composition_map=composition_map,
            x_minus=reflective,
            x_plus=vacuum,
            y_minus=reflective,
            y_plus=vacuum,
            z_minus=reflective,
            z_plus=vacuum,
        ),
        library=_library_binding(library),
    )


def _state(
    *, thermal_power_w: float = THERMAL_POWER_W, doppler: pi.NodeValue = FUEL_TEMPERATURE_K
) -> pi.OperatingState:
    return pi.OperatingState(
        thermal_power_w=thermal_power_w,
        doppler_temperature_k=doppler,
        moderator_density_kg_m3=MODERATOR_DENSITY_KG_M3,
        moderator_temperature_k=MODERATOR_TEMPERATURE_K,
        boron_ppm=BORON_PPM,
    )


def _problem(
    reactor: pi.ReactorDocument,
    state: pi.OperatingState,
    settings: pi.SettingsDocument | None,
) -> pi.ProblemInput:
    return pi.ProblemInput(
        reactor=reactor,
        operating_state=pi.OperatingStateDocument(operating_state=state),
        settings=settings,
    )


_FINITE_DIFFERENCE: Final = pi.SolverOptions(kernel=pi.KernelChoice.FINITE_DIFFERENCE)


def _valid(library: Path) -> Case:
    settings = pi.SettingsDocument(solver_options=_FINITE_DIFFERENCE)
    return Case(_problem(_reactor(library), _state(), settings))


def _linked(library: Path) -> Case:
    settings = pi.SettingsDocument(solver_options=_FINITE_DIFFERENCE)
    return Case(
        _problem(_reactor(library), _state(), settings),
        linked=(pi.DocumentKind.OPERATING_STATE, pi.DocumentKind.SETTINGS),
    )


def _nodal_slab(library: Path) -> Case:
    """A five-node line on the nodal verification mesh: 4 fuel nodes and 1 reflector node of 30 cm.

    A one-dimensional line (one position per transverse axis). Reflective at x_minus and on the
    transverse faces, vacuum at x_plus.
    An end-to-end input only: the verification slab of tests/verification/nodal_slab_test.cpp is
    a separate case (tools/references/nodal_slab.py). No settings: the default hybrid kernel runs.
    """
    composition_map = np.zeros((1, 1, 5), dtype=np.int64)  # [z][y][x]
    composition_map[0, 0, 4] = 1
    reflective = pi.BoundaryCondition(pi.BoundaryKind.REFLECTIVE)
    vacuum = pi.BoundaryCondition(pi.BoundaryKind.VACUUM)
    reactor = pi.ReactorDocument(
        reactor=pi.ReactorDescription(
            width_x_cm=(30.0, 30.0, 30.0, 30.0, 30.0),
            width_y_cm=(10.0,),
            width_z_cm=(10.0,),
            composition_map=composition_map,
            x_minus=reflective,
            x_plus=vacuum,
            y_minus=reflective,
            y_plus=reflective,
            z_minus=reflective,
            z_plus=reflective,
        ),
        library=_library_binding(library),
    )
    return Case(_problem(reactor, _state(), None))


def _default_kernel(library: Path) -> Case:
    """The 3 x 3 x 2 core with the default settings: the hybrid kernel and quadratic transverse
    leakage (TM §5.2). More than one axis has more than one position, which the nodal kernels
    accept.
    """
    return Case(_problem(_reactor(library), _state(), None))


def _large_grid_reactor(library: Path) -> pi.ReactorDocument:
    """A 12 x 12 x 8 core: two corner columns excluded (16 positions), leaving 1136 nodes and 2272
    unknowns, so the node and vector loops of the engine run in several blocks.

    Reflective on x_minus, y_minus and z_minus, vacuum on the plus faces and as the exterior of the
    excluded columns. The reflector is the top node of the column x 11, y 0.
    """
    composition_map = np.zeros((8, 12, 12), dtype=np.int64)  # [z][y][x]
    composition_map[:, 0, 0] = -1
    composition_map[:, 11, 11] = -1
    composition_map[7, 0, 11] = 1
    reflective = pi.BoundaryCondition(pi.BoundaryKind.REFLECTIVE)
    vacuum = pi.BoundaryCondition(pi.BoundaryKind.VACUUM)
    return pi.ReactorDocument(
        reactor=pi.ReactorDescription(
            width_x_cm=(10.0,) * 12,
            width_y_cm=(10.0,) * 12,
            width_z_cm=(15.0,) * 8,
            composition_map=composition_map,
            x_minus=reflective,
            x_plus=vacuum,
            y_minus=reflective,
            y_plus=vacuum,
            z_minus=reflective,
            z_plus=vacuum,
            exterior=vacuum,
        ),
        library=_library_binding(library),
    )


def _large_grid(library: Path) -> Case:
    """A 12 x 12 x 8 core with the default settings (the hybrid kernel)."""
    return Case(_problem(_large_grid_reactor(library), _state(), None))


def _adjoint_large_grid(library: Path) -> Case:
    """The large grid with the adjoint on the default kernel: the output has excluded positions."""
    settings = pi.SettingsDocument(solver_options=pi.SolverOptions(adjoint=True))
    return Case(_problem(_large_grid_reactor(library), _state(), settings))


def _adjoint(library: Path) -> Case:
    options = replace(_FINITE_DIFFERENCE, adjoint=True)
    settings = pi.SettingsDocument(solver_options=options)
    return Case(_problem(_reactor(library), _state(), settings))


def _invalid(library: Path) -> Case:
    settings = pi.SettingsDocument(solver_options=_FINITE_DIFFERENCE)
    return Case(_problem(_reactor(library), _state(thermal_power_w=0.0), settings))


def _not_converged(library: Path) -> Case:
    options = replace(
        _FINITE_DIFFERENCE,
        outer_iteration_limit=1,
        eigenvalue_tolerance=VERIFICATION_EIGENVALUE_TOLERANCE,
        fission_source_l2_tolerance=VERIFICATION_L2_TOLERANCE,
        fission_source_linf_tolerance=VERIFICATION_LINF_TOLERANCE,
    )
    return Case(_problem(_reactor(library), _state(), pi.SettingsDocument(options)))


def _adjoint_not_converged(library: Path) -> Case:
    """The large grid on finite difference with the adjoint, at the production tolerances, one inner
    iteration and shift 0.01: only the adjoint reaches the outer iteration limit."""
    options = replace(
        _FINITE_DIFFERENCE,
        adjoint=True,
        outer_iteration_limit=ADJOINT_OUTER_ITERATION_LIMIT,
        wielandt_shift=ADJOINT_NOT_CONVERGED_WIELANDT_SHIFT,
        inner_iteration_limit=ADJOINT_NOT_CONVERGED_INNER_ITERATION_LIMIT,
    )
    settings = pi.SettingsDocument(solver_options=options)
    return Case(_problem(_large_grid_reactor(library), _state(), settings))


def _clamped(library: Path) -> Case:
    # One node (x 0, y 0, z 0) above the last fuel_temperature point; the rest inside.
    doppler = np.full((2, 3, 3), FUEL_TEMPERATURE_K, dtype=np.float64)
    doppler[0, 0, 0] = CLAMPED_TEMPERATURE_K
    settings = pi.SettingsDocument(solver_options=_FINITE_DIFFERENCE, allow_table_clamps=True)
    return Case(_problem(_reactor(library), _state(doppler=doppler), settings))


def _linked_wielandt_shift(library: Path) -> Case:
    # Rejected by check_solvable: the diagnostic names the linked settings file.
    options = replace(_FINITE_DIFFERENCE, wielandt_shift=WIELANDT_SHIFT_TOO_SMALL)
    settings = pi.SettingsDocument(solver_options=options)
    return Case(
        _problem(_reactor(library), _state(), settings),
        linked=(pi.DocumentKind.SETTINGS,),
    )


def _wielandt_shift(library: Path) -> Case:
    options = replace(_FINITE_DIFFERENCE, wielandt_shift=WIELANDT_SHIFT_TOO_SMALL)
    settings = pi.SettingsDocument(solver_options=options)
    return Case(_problem(_reactor(library), _state(), settings))


# The production tolerances (PARCS defaults, problem input contract §8) and the shift of the
# harmonic cases: the PARCS rule with this shift converges to a higher harmonic on the large grid.
HARMONIC_WIELANDT_SHIFT: Final = 0.01
PRODUCTION_EIGENVALUE_TOLERANCE: Final = 5e-6
PRODUCTION_L2_TOLERANCE: Final = 5e-5
PRODUCTION_LINF_TOLERANCE: Final = 5e-4
PRODUCTION_INNER_REDUCTION: Final = 0.01
PRODUCTION_INNER_ITERATION_LIMIT: Final = 5
_HARMONIC_OPTIONS: Final = replace(
    _FINITE_DIFFERENCE,
    wielandt_shift=HARMONIC_WIELANDT_SHIFT,
    eigenvalue_tolerance=PRODUCTION_EIGENVALUE_TOLERANCE,
    fission_source_l2_tolerance=PRODUCTION_L2_TOLERANCE,
    fission_source_linf_tolerance=PRODUCTION_LINF_TOLERANCE,
    inner_reduction=PRODUCTION_INNER_REDUCTION,
    inner_iteration_limit=PRODUCTION_INNER_ITERATION_LIMIT,
)


def _harmonic_parcs(library: Path) -> Case:
    """The large grid on finite difference with the PARCS shift rule and no adjoint: the forward
    solve converges to a higher harmonic (k 1.1148782200), not the fundamental mode."""
    options = replace(_HARMONIC_OPTIONS, wielandt_shift_rule=pi.WielandtShiftRule.PARCS)
    settings = pi.SettingsDocument(solver_options=options)
    return Case(_problem(_large_grid_reactor(library), _state(), settings))


def _harmonic_safeguarded(library: Path) -> Case:
    """The large grid on finite difference with the default (safeguarded) shift rule and the
    adjoint: the fundamental mode, with a proven bracket."""
    settings = pi.SettingsDocument(solver_options=replace(_HARMONIC_OPTIONS, adjoint=True))
    return Case(_problem(_large_grid_reactor(library), _state(), settings))


# Target eigenvalue of the critical boron case. On the boron-sensitive fixture of the urus test
# (Sigma_a2 rising 1e-4 per ppm), k_eff is 0.8784 at 0 ppm and 0.8465 at 500 ppm (finite
# difference, measured 2026-12-17), so k_eff 0.85 lies inside the boron axis, near 450 ppm.
CRITICAL_BORON_TARGET_EIGENVALUE: Final = 0.85
CRITICAL_BORON_TOLERANCE_PPM: Final = 1e-8


def _critical_boron(library: Path) -> Case:
    """The critical boron search on finite difference, no feedback, at the verification tolerances.

    The start boron is BORON_PPM (inside the boron axis [0, 1000] ppm of the library); the search
    finds the boron at which k_eff equals CRITICAL_BORON_TARGET_EIGENVALUE. Requires a library whose
    boron dependence is in Sigma_a2 only (the boron-sensitive fixture); see the urus test.
    """
    options = replace(
        _FINITE_DIFFERENCE,
        eigenvalue_tolerance=VERIFICATION_EIGENVALUE_TOLERANCE,
        fission_source_l2_tolerance=VERIFICATION_L2_TOLERANCE,
        fission_source_linf_tolerance=VERIFICATION_LINF_TOLERANCE,
    )
    settings = pi.SettingsDocument(
        solver_options=options,
        coupling_options=pi.CouplingOptions(feedback=False),
        critical_boron_options=pi.CriticalBoronOptions(
            critical_boron_search=True,
            target_eigenvalue=CRITICAL_BORON_TARGET_EIGENVALUE,
            boron_tolerance=CRITICAL_BORON_TOLERANCE_PPM,
        ),
    )
    return Case(_problem(_reactor(library), _state(), settings))


CASES: Final[dict[str, CaseBuilder]] = {
    "valid": _valid,
    "linked": _linked,
    "default_kernel": _default_kernel,
    "large_grid": _large_grid,
    "adjoint_large_grid": _adjoint_large_grid,
    "nodal_slab": _nodal_slab,
    "adjoint": _adjoint,
    "invalid": _invalid,
    "not_converged": _not_converged,
    "adjoint_not_converged": _adjoint_not_converged,
    "linked_wielandt_shift": _linked_wielandt_shift,
    "wielandt_shift": _wielandt_shift,
    "harmonic_parcs": _harmonic_parcs,
    "harmonic_safeguarded": _harmonic_safeguarded,
    "clamped": _clamped,
    "critical_boron": _critical_boron,
}


def write_case(case_name: str, output_dir: Path, library: Path) -> Path:
    """Write case `case_name` into `output_dir`; return the path of its problem input."""
    if case_name not in CASES:
        known = ", ".join(sorted(CASES))
        raise ValueError(f"unknown case {case_name!r}; known cases: {known}")
    case = CASES[case_name](library)
    output_dir.mkdir(parents=True, exist_ok=True)
    problem_path = output_dir / PROBLEM_FILE
    document_files = {kind: output_dir / f"{kind.value}.h5" for kind in case.linked}
    pi.write_problem_input(case.problem, problem_path, document_files=document_files)
    return problem_path


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.inputs.cases",
        description="Write a named example problem input.",
    )
    parser.add_argument("case", choices=sorted(CASES))
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--library", type=Path, required=True, help="nodal library file")
    args = parser.parse_args(argv)
    write_case(args.case, args.output_dir, args.library)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
