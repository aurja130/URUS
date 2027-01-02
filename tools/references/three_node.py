# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Independent reference of the three-node problem around a rod tip (TM §8.3, Eq. (8.4)).

`fine` solves (8.4) with the closure of PARCS as written: one dense matrix of all mesh fluxes and
face currents, with the two rows of averages in it. `exact` solves the differential equation that
(8.4) approximates: in every material the flux is a quadratic polynomial, which carries the
transverse leakage, and four exponential functions, whose factors follow from the interfaces, the
averages and the ends. Both take discontinuity factors, the second with a factor matrix.

This module shares no code with the engine. `python3 -m tools.references.three_node` writes
tests/verification/three_node_reference.csv.
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Final, cast

import numpy as np
from numpy.typing import NDArray

DESCRIPTION: Final = "Independent reference of the three-node problem (milestone 5.6)."
REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "three_node_reference.csv"
MESHES: Final = 10

type Array = NDArray[np.float64]


@dataclass(frozen=True)
class Material:
    """Two groups, cm and 1/cm; the factors hold on the lower and the upper face."""

    diffusion: tuple[float, float]
    removal: tuple[float, float]
    down_scatter: float
    nu_fission: tuple[float, float]
    factor_below: tuple[float, float, float] = (1.0, 1.0, 0.0)  # fast, thermal, from fast
    factor_above: tuple[float, float, float] = (1.0, 1.0, 0.0)


@dataclass(frozen=True)
class Node:
    height_cm: float
    flux: tuple[float, float]  # the average; not used of the middle node
    leakage: tuple[tuple[float, float], ...]  # average, linear, quadratic
    materials: tuple[tuple[float, Material], ...]  # the top of each, a fraction of the height


@dataclass(frozen=True)
class Case:
    below: Node | None
    tip: Node
    above: Node | None
    albedo_below: tuple[float, float] = (0.0, 0.0)
    albedo_above: tuple[float, float] = (0.0, 0.0)
    eigenvalue: float = 1.05

    def nodes(self) -> list[tuple[int, Node]]:
        every = enumerate((self.below, self.tip, self.above))
        return [(number, node) for number, node in every if node is not None]


@dataclass(frozen=True)
class Solution:
    """Net currents upwards through the faces of the middle node, and mean fluxes there."""

    current_below: Array
    current_above: Array
    materials: list[Array] = field(default_factory=list[Array])


FUEL: Final = Material((1.43, 0.39), (0.0265, 0.092), 0.0172, (0.0058, 0.131))
RODDED: Final = Material((1.41, 0.38), (0.0291, 0.131), 0.0146, (0.0055, 0.125))
STRONG: Final = Material((1.38, 0.37), (0.0312, 0.155), 0.0135, (0.0054, 0.121))
WATER: Final = Material((1.55, 0.27), (0.0410, 0.021), 0.0400, (0.0, 0.0))


def cases() -> dict[str, Case]:
    below = Node(
        20.0, (9.0, 2.1), ((2.0e-3, -4.0e-4), (5.0e-4, 1.0e-4), (-2e-4, 3e-5)), ((1.0, FUEL),)
    )
    tip = Node(
        25.0,
        (0.0, 0.0),
        ((1.0e-3, -9.0e-4), (-7.0e-4, -2.0e-4), (1e-4, 5e-5)),
        ((0.35, FUEL), (1.0, RODDED)),
    )
    above = Node(
        15.0, (6.0, 1.1), ((-1.0e-3, -1.2e-3), (-2.0e-4, 1e-4), (4e-5, -2e-5)), ((1.0, RODDED),)
    )
    faced = Material(
        WATER.diffusion,
        WATER.removal,
        WATER.down_scatter,
        WATER.nu_fission,
        factor_above=(1.08, 0.71, 0.05),
    )
    lowest = Material(
        FUEL.diffusion,
        FUEL.removal,
        FUEL.down_scatter,
        FUEL.nu_fission,
        factor_below=(0.97, 1.12, -0.02),
    )
    return {
        "half_rodded": Case(below, tip, above),
        "three_materials_and_factors": Case(
            Node(18.0, (4.0, 3.0), below.leakage, ((1.0, faced),)),
            Node(30.0, tip.flux, tip.leakage, ((0.05, lowest), (0.6, RODDED), (1.0, STRONG))),
            Node(30.0, (7.0, 1.0), above.leakage, ((0.5, STRONG), (1.0, RODDED))),
        ),
        "bottom_of_the_core": Case(None, tip, above, albedo_below=(0.31, 0.64)),
        "top_of_the_core": Case(below, tip, None, albedo_above=(1.0e30, 1.0e30)),
    }


def solved(matrix: Array, right: Array) -> Array:
    return np.asarray(np.linalg.solve(matrix, right), dtype=np.float64)


def removal_matrix(material: Material, eigenvalue: float) -> Array:
    fast, thermal = (value / eigenvalue for value in material.nu_fission)
    return np.array(
        [[material.removal[0] - fast, -thermal], [-material.down_scatter, material.removal[1]]]
    )


def factor_matrix(factor: tuple[float, float, float]) -> Array:
    return np.array([[factor[0], 0.0], [factor[2], factor[1]]])


@dataclass(frozen=True)
class Piece:
    """One material with its place in the column."""

    node: int
    number: int  # of its node
    low: float  # fractions of the node less a half
    high: float
    height_cm: float  # of the node
    material: Material
    leakage: Array  # [term, group]
    first: bool  # of its node, and last
    last: bool


def pieces(case: Case) -> list[Piece]:
    result: list[Piece] = []
    for number, node in case.nodes():
        low = 0.0
        for m, (high, material) in enumerate(node.materials):
            result.append(
                Piece(
                    number,
                    m,
                    low - 0.5,
                    high - 0.5,
                    node.height_cm,
                    material,
                    np.array(node.leakage),
                    m == 0,
                    m + 1 == len(node.materials),
                )
            )
            low = high
    return result


def fine(case: Case, meshes: int) -> Solution:
    """(8.4) on `meshes` meshes in every material. Unknowns: two fluxes per mesh, two currents per
    face; equations: two balances per mesh, two per inner face, two per end."""
    parts = [(piece, i) for piece in pieces(case) for i in range(meshes)]
    count = len(parts)
    matrix = np.zeros((4 * count + 2, 4 * count + 2))
    right = np.zeros(4 * count + 2)

    def flux(mesh: int) -> slice:
        return slice(2 * mesh, 2 * mesh + 2)

    def current(face: int) -> slice:
        return slice(2 * count + 2 * face, 2 * count + 2 * face + 2)

    def width(piece: Piece) -> float:
        return (piece.high - piece.low) * piece.height_cm / meshes

    def half(piece: Piece) -> Array:
        return np.diag(width(piece) / (2.0 * np.array(piece.material.diffusion)))

    one = np.eye(2)
    for mesh, (piece, i) in enumerate(parts):
        rows = flux(mesh)
        step = (piece.high - piece.low) / meshes
        a = piece.low + i * step
        b = a + step
        mean = piece.leakage[0] + piece.leakage[1] * (a + b) / 2.0
        mean = mean + piece.leakage[2] * ((b**3 - a**3) / (b - a) - 0.25)
        matrix[rows, flux(mesh)] = width(piece) * removal_matrix(piece.material, case.eigenvalue)
        matrix[rows, current(mesh + 1)] = one
        matrix[rows, current(mesh)] = -one
        right[rows] = -width(piece) * mean
    for face in range(1, count):
        (lower, i), (upper, _) = parts[face - 1], parts[face]
        across = i + 1 == meshes and lower.node != upper.node
        below = factor_matrix(lower.material.factor_above) if across else one
        above = factor_matrix(upper.material.factor_below) if across else one
        rows = current(face)
        matrix[rows, flux(face - 1)] = below
        matrix[rows, flux(face)] = -above
        matrix[rows, current(face)] = -(below @ half(lower) + above @ half(upper))
    for face, node, albedo, number in (
        (0, case.below, case.albedo_below, 0),
        (count, case.above, case.albedo_above, 2),
    ):
        rows = current(face)
        mesh = 0 if face == 0 else count - 1
        piece = parts[mesh][0]
        if node is not None:  # its average in the place of the outer current
            own = [m for m in range(count) if parts[m][0].node == number]
            total = sum(width(parts[m][0]) for m in own)
            for m in own:
                matrix[rows, flux(m)] = one * width(parts[m][0]) / total
            right[rows] = node.flux
            continue
        factor = piece.material.factor_below if face == 0 else piece.material.factor_above
        sign = -1.0 if face == 0 else 1.0  # of the outward current; J / alpha = F phi_s
        matrix[rows, flux(mesh)] = factor_matrix(factor)
        matrix[rows, current(face)] = -sign * (
            np.diag(1.0 / np.array(albedo)) + factor_matrix(factor) @ half(piece)
        )
    found = solved(matrix, right)
    inside = [mesh for mesh in range(count) if parts[mesh][0].node == 1]
    means = [
        np.mean([found[flux(mesh)] for mesh in inside if parts[mesh][0].number == m], axis=0)
        for m in range(len(case.tip.materials))
    ]
    return Solution(found[current(inside[0])], found[current(inside[-1] + 1)], means)


@dataclass(frozen=True)
class Wave:
    """The solutions of one material: phi = particular + basis @ (four factors)."""

    piece: Piece
    particular: Array  # [power of z, group], z in cm from the middle of the material
    vectors: Array  # [group, mode]
    squares: NDArray[np.complex128]  # of the modes' inverse lengths

    @property
    def half_cm(self) -> float:
        return 0.5 * (self.piece.high - self.piece.low) * self.piece.height_cm

    def parts(self, z: float) -> tuple[Array, Array, Array, Array]:
        """Flux and its slope at z: particular and basis."""
        powers = np.array([1.0, z, z * z])
        slopes = np.array([0.0, 1.0, 2.0 * z])
        basis = np.zeros((2, 4))
        slope = np.zeros((2, 4))
        for mode in range(2):
            kappa = np.sqrt(self.squares[mode])
            vector = self.vectors[:, mode]
            h = self.half_cm
            # cosh and sinh, scaled; of an imaginary kappa cos and sin.
            even = np.cosh(kappa * z) / np.cosh(kappa * h)
            odd = np.sinh(kappa * z) / np.sinh(kappa * h)
            even_slope = kappa * np.sinh(kappa * z) / np.cosh(kappa * h)
            odd_slope = kappa * np.cosh(kappa * z) / np.sinh(kappa * h)
            basis[:, 2 * mode] = np.real(even * vector)
            basis[:, 2 * mode + 1] = np.real(odd * vector)
            slope[:, 2 * mode] = np.real(even_slope * vector)
            slope[:, 2 * mode + 1] = np.real(odd_slope * vector)
        return powers @ self.particular, slopes @ self.particular, basis, slope

    def mean(self) -> tuple[Array, Array]:
        h = self.half_cm
        basis = np.zeros((2, 4))
        for mode in range(2):
            kappa = np.sqrt(self.squares[mode])
            basis[:, 2 * mode] = np.real(np.tanh(kappa * h) / (kappa * h) * self.vectors[:, mode])
        return np.array([1.0, 0.0, h * h / 3.0]) @ self.particular, basis


def wave(piece: Piece, eigenvalue: float) -> Wave:
    removal = removal_matrix(piece.material, eigenvalue)
    diffusion = np.array(piece.material.diffusion)
    # The leakage as a polynomial in z from the material's middle: xi = middle + z / height.
    middle = 0.5 * (piece.low + piece.high)
    average, linear, quadratic = piece.leakage
    h = piece.height_cm
    source = -np.array(
        [
            average + linear * middle + quadratic * (3.0 * middle**2 - 0.25),
            (linear + 6.0 * quadratic * middle) / h,
            3.0 * quadratic / h**2,
        ]
    )
    # -D phi'' + A phi = source, power by power from the highest.
    second = solved(removal, source[2])
    first = solved(removal, source[1])
    zeroth = solved(removal, source[0] + 2.0 * diffusion * second)
    squares, vectors = np.linalg.eig(removal / diffusion[:, None])
    assert np.allclose(np.imag(squares), 0.0)
    return Wave(
        piece,
        np.array([zeroth, first, second], dtype=np.float64),
        np.real(vectors),
        squares.astype(np.complex128),
    )


def exact(case: Case) -> Solution:
    waves = [wave(piece, case.eigenvalue) for piece in pieces(case)]
    size = 4 * len(waves)
    matrix = np.zeros((size, size))
    right = np.zeros(size)

    def at(w: int) -> slice:
        return slice(4 * w, 4 * w + 4)

    def currents(own: Wave, z: float) -> tuple[Array, Array]:
        _, slope, _, basis_slope = own.parts(z)
        diffusion = np.array(own.piece.material.diffusion)
        return -diffusion * slope, -diffusion[:, None] * basis_slope

    row = 0
    for w in range(len(waves) - 1):
        lower, upper = waves[w], waves[w + 1]
        across = lower.piece.node != upper.piece.node
        below = factor_matrix(lower.piece.material.factor_above) if across else np.eye(2)
        above = factor_matrix(upper.piece.material.factor_below) if across else np.eye(2)
        flux_low, _, basis_low, _ = lower.parts(lower.half_cm)
        flux_up, _, basis_up, _ = upper.parts(-upper.half_cm)
        matrix[row : row + 2, at(w)] = below @ basis_low
        matrix[row : row + 2, at(w + 1)] = -above @ basis_up
        right[row : row + 2] = above @ flux_up - below @ flux_low
        current_low, wave_low = currents(lower, lower.half_cm)
        current_up, wave_up = currents(upper, -upper.half_cm)
        matrix[row + 2 : row + 4, at(w)] = wave_low
        matrix[row + 2 : row + 4, at(w + 1)] = -wave_up
        right[row + 2 : row + 4] = current_up - current_low
        row += 4
    for node, albedo, number in (
        (case.below, case.albedo_below, 0),
        (case.above, case.albedo_above, 2),
    ):
        rows = slice(row, row + 2)
        row += 2
        if node is not None:
            own = [w for w in range(len(waves)) if waves[w].piece.node == number]
            right[rows] = node.flux
            for w in own:
                share = waves[w].piece.high - waves[w].piece.low
                mean, basis = waves[w].mean()
                matrix[rows, at(w)] = share * basis
                right[rows] -= share * mean
            continue
        w = 0 if number == 0 else len(waves) - 1
        material = waves[w].piece.material
        factor = factor_matrix(material.factor_below if number == 0 else material.factor_above)
        sign = -1.0 if number == 0 else 1.0
        flux, _, basis, _ = waves[w].parts(sign * waves[w].half_cm)
        current, current_basis = currents(waves[w], sign * waves[w].half_cm)
        over = np.diag(1.0 / np.array(albedo))
        matrix[rows, at(w)] = factor @ basis - sign * over @ current_basis
        right[rows] = sign * over @ current - factor @ flux
    found = solved(matrix, right)
    inside = [w for w in range(len(waves)) if waves[w].piece.node == 1]

    def current_at(w: int, side: float) -> Array:
        particular, basis = currents(waves[w], side * waves[w].half_cm)
        return particular + basis @ found[at(w)]

    means: list[Array] = []
    for w in inside:
        mean, basis = waves[w].mean()
        means.append(mean + basis @ found[at(w)])
    return Solution(current_at(inside[0], -1.0), current_at(inside[-1], 1.0), means)


def rows() -> list[str]:
    lines = ["case,object,member,index,value"]

    def add(name: str, what: str, member: str, values: Sequence[float]) -> None:
        lines.extend(
            f"{name},{what},{member},{index},{float(value)!r}" for index, value in enumerate(values)
        )

    for name, case in cases().items():
        add(name, "problem", "eigenvalue", [case.eigenvalue])
        add(name, "problem", "albedo_below", case.albedo_below)
        add(name, "problem", "albedo_above", case.albedo_above)
        for number, node in case.nodes():
            place = ("below", "tip", "above")[number]
            add(name, place, "height", [node.height_cm])
            add(name, place, "flux", node.flux)
            add(name, place, "leakage", [value for term in node.leakage for value in term])
            add(name, place, "top", [top for top, _ in node.materials])
            for m, (_, material) in enumerate(node.materials):
                add(
                    name,
                    place,
                    f"material_{m}",
                    [
                        *material.diffusion,
                        *material.removal,
                        material.down_scatter,
                        *material.nu_fission,
                        *material.factor_below,
                        *material.factor_above,
                    ],
                )
        for kind, solution in (("fine", fine(case, MESHES)), ("exact", exact(case))):
            add(name, kind, "current_below", list(solution.current_below))
            add(name, kind, "current_above", list(solution.current_above))
            add(name, kind, "flux", [value for mean in solution.materials for value in mean])
    return lines


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument("output", nargs="?", type=Path, default=REFERENCE_CSV)
    output = cast("Path", parser.parse_args(argv).output)
    output.write_text("\n".join(rows()) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
