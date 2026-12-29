# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The PWR rod ejections of the NEACRP benchmark (NEACRP-L-335, Revision 1): library and input.

`python3 -m tools.inputs.neacrp CASE DIRECTORY [options]` writes `library.h5` and `problem.h5` of
one of the cases A1, A2, B1, B2, C1 and C2 (specification §3.2). Every number below is the
specification's unless marked [OURS]. The whole core is written in every case; where the
specification describes an octant, the ejected assembly is ejected at all its symmetric positions.
"""

from __future__ import annotations

import argparse
import math
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Final

import h5py
import numpy as np
from numpy.typing import NDArray

from tools.inputs import problem_input as pi

# Table 2.6, composition by composition: the cross sections, then their derivatives by boron (ppm),
# moderator temperature (K), density (g/cm3) and root of the Doppler temperature (K^1/2). A block
# holds tr1, 1->2, a1, nu f1, f1, tr2, a2, nu f2, f2 (Table 2.4), all in cm^-1.
_ZERO: Final = (0.0,) * 9
_REFLECTOR_BORON: Final = (0.0, 0.0, 0.0, 0.0, 0.0, 0.776184e-3, 0.844695e-4, 0.0, 0.0)
# fmt: off
_TABLE_2_6: Final[Mapping[int, tuple[tuple[float, ...], ...]]] = {
    1: ((0.532058e-1, 0.264554e-1, 0.373279e-3, 0.0, 0.0, 0.386406, 0.177215e-1, 0.0, 0.0),
        (0.611833e-7, 0.791457e-9, 0.187731e-6, 0.0, 0.0, 0.517535e-5, 0.102635e-4, 0.0, 0.0),
        _ZERO,
        (0.745756e-1, 0.371310e-1, 0.207688e-3, 0.0, 0.0, 0.533634, 0.758421e-2, 0.0, 0.0),
        _ZERO),
    2: ((0.295609, 0.231613e-1, 0.118782e-2, 0.0, 0.0, 0.245931e1, 0.252618, 0.0, 0.0),
        _REFLECTOR_BORON, _ZERO, _ZERO, _ZERO),
    3: ((0.295609, 0.200808e-1, 0.118782e-2, 0.0, 0.0, 0.245931e1, 0.252618, 0.0, 0.0),
        _REFLECTOR_BORON, _ZERO, _ZERO, _ZERO),
    4: ((0.222117, 0.182498e-1, 0.871774e-2, 0.498277e-2, 0.190224e-2,
         0.803140, 0.652550e-1, 0.839026e-1, 0.343581e-1),
        (0.347809e-7, -0.108590e-6, 0.128505e-6, -0.112099e-8, -0.548361e-9,
         -0.976510e-5, 0.708807e-5, -0.243045e-5, -0.995273e-6),
        (-0.203310e-5, 0.809676e-6, 0.212191e-6, 0.124709e-6, 0.445177e-7,
         -0.108674e-3, -0.315597e-4, -0.416439e-4, -0.170531e-4),
        (0.135665, 0.293195e-1, 0.155185e-2, 0.920694e-3, 0.318680e-3,
         0.992628, 0.252662e-1, 0.247746e-1, 0.101452e-1),
        (-0.309197e-4, -0.275536e-4, 0.349709e-4, 0.640134e-6, 0.222662e-6,
         -0.137292e-3, -0.371806e-4, -0.563037e-4, -0.230564e-4)),
    5: ((0.221914, 0.180040e-1, 0.906133e-2, 0.557659e-2, 0.214498e-2,
         0.795538, 0.723354e-1, 0.998629e-1, 0.408938e-1),
        (0.353826e-7, -0.106951e-6, 0.126709e-6, -0.167880e-8, -0.777980e-9,
         -0.850169e-5, 0.682311e-5, -0.272445e-5, -0.111566e-5),
        (-0.198080e-5, 0.858474e-6, 0.226000e-6, 0.135145e-6, 0.488317e-7,
         -0.906150e-4, -0.321435e-4, -0.453102e-4, -0.185545e-4),
        (0.135748, 0.292696e-1, 0.161491e-2, 0.964160e-3, 0.336573e-3,
         0.981985, 0.286667e-1, 0.314993e-1, 0.128990e-1),
        (-0.308607e-4, -0.276766e-4, 0.351798e-4, 0.997431e-6, 0.369389e-6,
         -0.117481e-3, -0.377039e-4, -0.604155e-4, -0.247402e-4)),
    6: ((0.221715, 0.177670e-1, 0.938496e-2, 0.615047e-2, 0.237972e-2,
         0.789253, 0.789203e-1, 0.114667, 0.469561e-1),
        (0.359838e-7, -0.105374e-6, 0.124986e-6, -0.221038e-8, -0.996653e-9,
         -0.746251e-5, 0.659798e-5, -0.295883e-5, -0.121164e-5),
        (-0.192434e-5, 0.903494e-6, 0.239939e-6, 0.149084e-6, 0.545978e-7,
         -0.762786e-4, -0.323776e-4, -0.478475e-4, -0.195937e-4),
        (0.135827, 0.292154e-1, 0.168015e-2, 0.101410e-2, 0.357207e-3,
         0.972267, 0.319571e-1, 0.381097e-1, 0.156060e-1),
        (-0.309165e-4, -0.278390e-4, 0.353841e-4, 0.141847e-5, 0.542384e-6,
         -0.101337e-3, -0.377558e-4, -0.630960e-4, -0.258379e-4)),
    7: ((0.222039, 0.171381e-1, 0.931692e-2, 0.555010e-2, 0.213629e-2,
         0.776230, 0.796328e-1, 0.985576e-1, 0.403596e-1),
        (0.337806e-7, -0.100873e-6, 0.119869e-6, -0.171323e-8, -0.777980e-9,
         -0.673744e-5, 0.629310e-5, -0.255359e-5, -0.104561e-5),
        (-0.269634e-5, 0.701311e-6, 0.248530e-6, 0.140773e-6, 0.488317e-7,
         -0.762435e-4, -0.300119e-4, -0.420202e-4, -0.172074e-4),
        (0.131033, 0.282489e-1, 0.168397e-2, 0.981951e-3, 0.336573e-3,
         0.934697, 0.314240e-1, 0.351588e-1, 0.144016e-1),
        (-0.313746e-4, -0.273550e-4, 0.348699e-4, 0.945431e-6, 0.369389e-6,
         -0.108271e-3, -0.372748e-4, -0.579662e-4, -0.237320e-4)),
    8: ((0.222083, 0.168501e-1, 0.940032e-2, 0.554083e-2, 0.213318e-2,
         0.769969, 0.821087e-1, 0.980059e-1, 0.401338e-1),
        (0.332495e-7, -0.988578e-7, 0.117585e-6, -0.172421e-8, -0.793325e-9,
         -0.619725e-5, 0.611904e-5, -0.248880e-5, -0.101904e-5),
        (-0.307905e-5, 0.617380e-6, 0.261854e-6, 0.143235e-6, 0.522555e-7,
         -0.733397e-4, -0.291929e-4, -0.407701e-4, -0.166956e-4),
        (0.129379, 0.278895e-1, 0.171972e-2, 0.988437e-3, 0.346474e-3,
         0.918171, 0.324715e-1, 0.363251e-1, 0.148808e-1),
        (-0.315503e-4, -0.272381e-4, 0.347274e-4, 0.926078e-6, 0.339044e-6,
         -0.105521e-3, -0.371808e-4, -0.571108e-4, -0.233804e-4)),
    9: ((0.222127, 0.165626e-1, 0.948286e-2, 0.553137e-2, 0.213003e-2,
         0.763813, 0.845912e-1, 0.974109e-1, 0.398902e-1),
        (0.327201e-7, -0.968489e-7, 0.115319e-6, -0.173502e-8, -0.796917e-9,
         -0.568220e-5, 0.594711e-5, -0.242240e-5, -0.991817e-6),
        (-0.353877e-5, 0.516547e-6, 0.274313e-6, 0.146019e-6, 0.534283e-7,
         -0.713711e-4, -0.283041e-4, -0.394319e-4, -0.161475e-4),
        (0.127682, 0.275202e-1, 0.174989e-2, 0.995175e-3, 0.349236e-3,
         0.901293, 0.335945e-1, 0.374499e-1, 0.153431e-1),
        (-0.317281e-4, -0.271169e-4, 0.346026e-4, 0.905802e-6, 0.330425e-6,
         -0.102525e-3, -0.370201e-4, -0.561543e-4, -0.229872e-4)),
    10: ((0.221836, 0.169043e-1, 0.963720e-2, 0.612382e-2, 0.237097e-2,
          0.770705, 0.861187e-1, 0.113241, 0.463724e-1),
         (0.343859e-7, -0.993312e-7, 0.118186e-6, -0.224335e-8, -0.996653e-9,
          -0.586898e-5, 0.608443e-5, -0.277657e-5, -0.113696e-5),
         (-0.263907e-5, 0.744320e-6, 0.264289e-6, 0.155858e-6, 0.545978e-7,
          -0.639554e-4, -0.303509e-4, -0.444431e-4, -0.181997e-4),
         (0.131116, 0.281877e-1, 0.175528e-2, 0.103522e-2, 0.357207e-3,
          0.924925, 0.349853e-1, 0.420693e-1, 0.172298e-1),
         (-0.314192e-4, -0.275049e-4, 0.350637e-4, 0.135642e-5, 0.542384e-6,
          -0.938886e-4, -0.371403e-4, -0.605052e-4, -0.247739e-4)),
    11: ((0.221878, 0.166175e-1, 0.971937e-2, 0.611444e-2, 0.236781e-2,
          0.764704, 0.885488e-1, 0.112635, 0.461246e-1),
         (0.338559e-7, -0.973291e-7, 0.115917e-6, -0.225369e-8, -0.101112e-8,
          -0.538345e-5, 0.591697e-5, -0.270780e-5, -0.110878e-5),
         (-0.302147e-5, 0.659521e-6, 0.279060e-6, 0.158814e-6, 0.586765e-7,
          -0.616984e-4, -0.295626e-4, -0.431588e-4, -0.176738e-4),
         (0.129463, 0.278259e-1, 0.179499e-2, 0.104291e-2, 0.368921e-3,
          0.908456, 0.361032e-1, 0.433215e-1, 0.177435e-1),
         (-0.315908e-4, -0.273835e-4, 0.349119e-4, 0.133336e-5, 0.506596e-6,
          -0.917126e-4, -0.369909e-4, -0.596284e-4, -0.244141e-4)),
}
# Tables 2.5.1 and 2.5.2 (addendum): what the absorber types 1 and 2 and the driver add. In the
# upper reflector, layer 18, the four fission entries are 0.
_ABSORBER: Final[Mapping[str, tuple[float, ...]]] = {
    "CA1": (0.373220e-2, -0.319253e-2, 0.247770e-2, -0.102786e-3, -0.377989e-4,
            -0.219926e-1, 0.255875e-1, -0.282319e-2, -0.115483e-2),
    "CA2": (0.374092e-2, -0.314239e-2, 0.242926e-2, -0.122634e-3, -0.459250e-4,
            -0.167503e-1, 0.256478e-1, -0.328086e-2, -0.134262e-2),
    "driver": (0.697102e-2, -0.119034e-2, 0.879034e-4, 0.0, 0.0, -0.113498e-1, 0.170043e-2, 0.0,
               0.0),
}
# Figures 2.4 and 2.5, the quarter from the centre (row 0, column 0) outwards; 0 is outside.
_BOTTOM_LAYER: Final = (
    (4, 5, 4, 5, 4, 5, 4, 6, 2),
    (5, 4, 5, 4, 5, 4, 6, 6, 2),
    (4, 5, 4, 5, 4, 5, 6, 3, 2),
    (5, 4, 5, 4, 5, 6, 6, 2, 0),
    (4, 5, 4, 5, 4, 6, 3, 2, 0),
    (5, 4, 5, 6, 6, 3, 2, 0, 0),
    (4, 6, 6, 6, 3, 2, 0, 0, 0),
    (6, 6, 3, 2, 2, 0, 0, 0, 0),
    (2, 2, 2, 0, 0, 0, 0, 0, 0),
)
_OTHER_LAYERS: Final = (
    (4, 9, 4, 9, 4, 7, 4, 6, 2),
    (9, 4, 8, 4, 8, 4, 11, 6, 2),
    (4, 8, 4, 8, 4, 8, 6, 3, 2),
    (9, 4, 8, 4, 8, 10, 6, 2, 0),
    (4, 8, 4, 8, 4, 6, 3, 2, 0),
    (7, 4, 8, 10, 6, 3, 2, 0, 0),
    (4, 11, 6, 6, 3, 2, 0, 0, 0),
    (6, 6, 3, 2, 2, 0, 0, 0, 0),
    (2, 2, 2, 0, 0, 0, 0, 0, 0),
)
# fmt: on
_CENTRE: Final = 8

REFERENCE_BORON_PPM: Final = 1200.2
REFERENCE_MODERATOR_K: Final = 306.6 + 273.15
REFERENCE_DENSITY_G_CM3: Final = 0.7125
REFERENCE_DOPPLER_K: Final = 618.3 + 273.15

VELOCITY_CM_S: Final = (0.28e8, 0.44e6)  # Table 2.1
FISSION_ENERGY_J: Final = (0.3213e-10, 0.3206e-10)
DECAY_CONSTANT_S: Final = (0.0128, 0.0318, 0.1190, 0.3181, 1.4027, 3.9286)  # Table 2.2
RELATIVE_FRACTION: Final = (0.034, 0.200, 0.183, 0.404, 0.145, 0.034)
DELAYED_FRACTION: Final = 0.0076

PITCH_CM: Final = 21.606  # §2.1
LAYER_CM: Final = (30.0, 7.7, 11.0, 15.0, *(30.0,) * 10, 12.8, 12.8, 8.0, 30.0)
ABSORBER_LENGTH_CM: Final = 362.159
TIP_INSERTED_CM: Final = 37.7
TIP_WITHDRAWN_CM: Final = 401.183
STEPS: Final = 228.0
DRIVER_LENGTH_CM: Final = 500.0  # [OURS] beyond the top of the reflector at every position

NOMINAL_POWER_W: Final = 2775.0e6  # Table 2.8
ZERO_POWER_FRACTION: Final = 1.0e-6
EJECTION_S: Final = 0.1  # §3.2
FINAL_TIME_S: Final = 5.0
UO2_DENSITY_KG_M3: Final = 10412.0 * (1.0 - 0.01248)  # §2.7, less the dishing

# The table's axes [OURS]. The formula is linear in boron, moderator temperature, density and the
# root of the Doppler temperature, and so is the engine's interpolation; more than two points
# per axis are for D = 1/(3 Sigma_tr) alone.
AXES: Final[Mapping[str, tuple[NDArray[np.float64], str]]] = {
    "fuel_temperature": (np.array([300.0, 1450.0, 3200.0]), "K"),
    "moderator_density": (np.arange(500.0, 801.0, 5.0), "kg m^-3"),
    "moderator_temperature": (np.array([540.0, 585.0, 630.0]), "K"),
    "boron": (np.arange(400.0, 1401.0, 25.0), "ppm"),
}
_COMPOSITION_SET: Final = "neacrp"

# Rod groups by their distance (i, j) from the centre in assemblies, i >= j (Figures 3.1 to 3.6).
_CENTRAL: Final = ((0, 0),)
_GROUPS: Final[Mapping[str, tuple[tuple[int, int], ...]]] = {
    "centre": _CENTRAL,
    "2-0": ((2, 0),),
    "6-0": ((6, 0),),
    "diagonal": ((1, 1), (3, 3)),
    "2-2": ((2, 2),),
    "outer": ((5, 1), (4, 2)),
    "6-2": ((6, 2),),  # absorber type 2
    "4-4": ((4, 4),),
}
_EDGE: Final = "ejected"  # the one ejected assembly of the cases C, (6, 0) towards x_plus


@dataclass(frozen=True)
class Case:
    """A case: hot full or hot zero power, the inserted groups with their step, the ejected bank."""

    full_power: bool
    others_step: float
    inserted: Mapping[str, float]
    ejected: str


def _inserted(step: float, *groups: str) -> dict[str, float]:
    return dict.fromkeys(groups, step)


CASES: Final[Mapping[str, Case]] = {
    "A1": Case(
        False,
        STEPS,
        _inserted(0.0, "centre", "2-0", "6-0", "2-2", "outer", "6-2", "4-4"),
        "centre",
    ),
    "A2": Case(True, 200.0, _inserted(100.0, "centre", "6-0"), "centre"),
    "B1": Case(False, STEPS, _inserted(0.0, "centre", "6-0", "2-2"), "6-0"),
    "B2": Case(True, 200.0, _inserted(150.0, "centre", "6-0"), "6-0"),
    "C1": Case(False, STEPS, _inserted(0.0, "centre", "2-0", "6-0", "2-2", "4-4"), _EDGE),
    "C2": Case(True, 200.0, _inserted(100.0, "centre", "6-0"), _EDGE),
}


@dataclass(frozen=True)
class Numerics:
    """The mesh and the steps of a run [OURS]."""

    nodes_per_assembly: int = 2
    layer_limit_cm: float = 10.0  # the layers are divided into equal parts of at most this height
    step_s: float = 0.005  # up to one second, then ten times as long
    tolerance: float = 1.0e-7
    transient: bool = True


def composition_names() -> tuple[str, ...]:
    """The library's compositions: 1 to 11, then those a rod makes of them."""
    plain = tuple(str(number) for number in _TABLE_2_6)
    return (*plain, "4+CA1", "6+CA2", "1+CA1", "1+CA2", "1+driver")


def cross_sections(
    name: str,
    boron_ppm: NDArray[np.float64] | float,
    moderator_k: NDArray[np.float64] | float,
    density_g_cm3: NDArray[np.float64] | float,
    doppler_k: NDArray[np.float64] | float,
) -> list[NDArray[np.float64]]:
    """The nine cross sections of Table 2.4 of a composition at a state (§2.3), in cm^-1."""
    number, _, rod = name.partition("+")
    base, boron, moderator, density, doppler = _TABLE_2_6[int(number)]
    added = _ABSORBER[rod] if rod else _ZERO
    if number == "1":
        added = tuple(0.0 if index in (3, 4, 7, 8) else x for index, x in enumerate(added))
    return [
        np.asarray(
            base[index]
            + added[index]
            + boron[index] * (np.asarray(boron_ppm) - REFERENCE_BORON_PPM)
            + moderator[index] * (np.asarray(moderator_k) - REFERENCE_MODERATOR_K)
            + density[index] * (np.asarray(density_g_cm3) - REFERENCE_DENSITY_G_CM3)
            + doppler[index] * (np.sqrt(doppler_k) - math.sqrt(REFERENCE_DOPPLER_K))
        )
        for index in range(9)
    ]


def _quantities(
    values: Sequence[NDArray[np.float64]],
) -> dict[str, tuple[NDArray[np.float64], str]]:
    transport1, scatter, absorption1, nu_fission1, fission1 = values[:5]
    transport2, absorption2, nu_fission2, fission2 = values[5:]
    shape = scatter.shape
    delayed = np.zeros((*shape, 8))
    decay = np.zeros((*shape, 8))
    delayed[..., :6] = DELAYED_FRACTION * np.array(RELATIVE_FRACTION)
    decay[..., :6] = DECAY_CONSTANT_S
    return {
        "D1": (1.0 / (3.0 * transport1), "cm"),
        "D2": (1.0 / (3.0 * transport2), "cm"),
        "Sigma_a1": (absorption1, "cm^-1"),
        "Sigma_a2": (absorption2, "cm^-1"),
        "Sigma_s12": (scatter, "cm^-1"),
        "Sigma_s21": (np.zeros(shape), "cm^-1"),
        "nu_Sigma_f1": (nu_fission1, "cm^-1"),
        "nu_Sigma_f2": (nu_fission2, "cm^-1"),
        "kappa_Sigma_f1": (FISSION_ENERGY_J[0] * fission1, "J cm^-1"),
        "kappa_Sigma_f2": (FISSION_ENERGY_J[1] * fission2, "J cm^-1"),
        "inv_v1": (np.full(shape, 1.0 / VELOCITY_CM_S[0]), "s cm^-1"),
        "inv_v2": (np.full(shape, 1.0 / VELOCITY_CM_S[1]), "s cm^-1"),
        "beta": (delayed, "1"),
        "lambda": (decay, "s^-1"),
    }


def write_library(path: Path) -> None:
    """The nodal library of the benchmark (nodal library contract, version 2)."""
    points = [AXES[axis][0] for axis in AXES]
    doppler, density, moderator, boron = np.meshgrid(*points, indexing="ij")
    names = composition_names()
    tables = [
        _quantities(cross_sections(name, boron, moderator, density / 1000.0, doppler))
        for name in names
    ]
    with h5py.File(str(path), "w") as file:
        file.attrs["format_version"] = np.int64(2)
        file.attrs["energy_groups"] = np.int64(2)
        file.attrs["delayed_groups"] = np.int64(8)
        file.attrs["group_boundary_eV"] = 0.625
        file.attrs["generator"] = "tools/inputs/neacrp.py"
        file.attrs["generator_commit"] = "none"
        file.create_group("provenance").attrs["source"] = "NEACRP-L-335 (Rev. 1), Tables 2.1-2.6"
        group = file.create_group(f"composition_sets/{_COMPOSITION_SET}")
        group.create_dataset("names", data=list(names), dtype=h5py.string_dtype())
        group.create_dataset("valid", data=np.ones((len(names), *doppler.shape), dtype=np.uint8))
        for axis, (values, units) in AXES.items():
            group.create_dataset(f"axes/{axis}", data=values).attrs["units"] = units
        for quantity, (_, units) in tables[0].items():
            member = group.create_group(quantity)
            member.attrs["units"] = units
            value = np.stack([table[quantity][0] for table in tables])
            member.create_dataset("value", data=value, compression="gzip", shuffle=True)
            spread = member.create_dataset(
                "std_dev", data=np.zeros_like(value), compression="gzip", shuffle=True
            )
            spread.attrs["method"] = "first-order propagation without correlations"


def _full(quarter: Sequence[Sequence[int]]) -> NDArray[np.int64]:
    """The whole layer [y][x] of a quarter; -1 outside, else the index of the composition."""
    size = 2 * _CENTRE + 1
    return np.array(
        [
            [quarter[abs(j - _CENTRE)][abs(i - _CENTRE)] - 1 for i in range(size)]
            for j in range(size)
        ],
        dtype=np.int64,
    )


def _layers(limit_cm: float) -> tuple[tuple[float, ...], tuple[int, ...]]:
    """The widths of the divided layers, and the layer of the specification each lies in."""
    widths: list[float] = []
    origin: list[int] = []
    for index, width in enumerate(LAYER_CM):
        parts = math.ceil(width / limit_cm - 1.0e-9)
        widths += [width / parts] * parts
        origin += [index] * parts
    return tuple(widths), tuple(origin)


def _positions(distances: Sequence[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
    """Every position (i, j) at one of the distances from the centre, in all eight octants."""
    size = 2 * _CENTRE + 1
    wanted = {tuple(sorted(distance)) for distance in distances}
    return tuple(
        (i, j)
        for j in range(size)
        for i in range(size)
        if tuple(sorted((abs(i - _CENTRE), abs(j - _CENTRE)))) in wanted
    )


def _bank(name: str, positions: tuple[tuple[int, int], ...], kind: str) -> pi.RodBank:
    names = composition_names()
    core = {"CA1": "4", "CA2": "6"}[kind]
    absorber = [-1] * len(names)
    driver = [-1] * len(names)
    absorber[names.index(core)] = names.index(f"{core}+{kind}")
    absorber[names.index("1")] = names.index(f"1+{kind}")
    driver[names.index("1")] = names.index("1+driver")
    return pi.RodBank(
        name=name,
        assembly_positions=positions,
        step_length_cm=(TIP_WITHDRAWN_CM - TIP_INSERTED_CM) / STEPS,
        tip_elevation_at_step_zero_cm=TIP_INSERTED_CM,
        maximum_step=STEPS,
        zone_length_cm=(ABSORBER_LENGTH_CM, DRIVER_LENGTH_CM),
        rodded_composition=(tuple(absorber), tuple(driver)),
    )


def _banks(case: Case) -> tuple[tuple[pi.RodBank, ...], tuple[float, ...]]:
    """The rod banks and their positions in steps at the start."""
    edge = (_CENTRE + 6, _CENTRE)
    banks: list[pi.RodBank] = []
    steps: list[float] = []
    for name, distances in _GROUPS.items():
        positions = _positions(distances)
        if case.ejected == _EDGE:
            positions = tuple(position for position in positions if position != edge)
        banks.append(_bank(name, positions, "CA2" if name == "6-2" else "CA1"))
        steps.append(case.inserted.get(name, case.others_step))
    if case.ejected == _EDGE:
        banks.append(_bank(_EDGE, (edge,), "CA1"))
        steps.append(case.inserted["6-0"])
    return tuple(banks), tuple(steps)


def _reactor(library: str, numerics: Numerics, banks: tuple[pi.RodBank, ...]) -> pi.ReactorDocument:
    widths, origin = _layers(numerics.layer_limit_cm)
    bottom = _full(_BOTTOM_LAYER)
    core = _full(_OTHER_LAYERS)
    reflector = np.where(bottom >= 3, 0, bottom)  # Figure 2.3
    last = len(LAYER_CM) - 1
    maps = {0: reflector, 1: bottom, last: reflector}
    size = 2 * _CENTRE + 1
    zero = pi.BoundaryCondition(pi.BoundaryKind.ZERO_FLUX)
    fuel = bottom >= 3
    channels = np.where(fuel, 0, -1).astype(np.int64)
    channels[fuel] = 0
    return pi.ReactorDocument(
        reactor=pi.ReactorDescription(
            width_x_cm=(PITCH_CM,) * size,
            width_y_cm=(PITCH_CM,) * size,
            width_z_cm=widths,
            composition_map=np.stack([maps.get(layer, core) for layer in origin]),
            x_minus=zero,
            x_plus=zero,
            y_minus=zero,
            y_plus=zero,
            z_minus=zero,
            z_plus=zero,
            exterior=zero,
            nodes_per_assembly=numerics.nodes_per_assembly,
        ),
        library=pi.LibraryBinding(
            library_file=Path(library),
            compositions=tuple(
                pi.InputComposition(library_set=_COMPOSITION_SET, library_composition=name)
                for name in composition_names()
            ),
        ),
        thermal_hydraulics=pi.ThermalHydraulics(
            channel_map=channels,
            first_heated_layer=origin.index(1),
            last_heated_layer=len(origin) - 1 - origin[::-1].index(last - 1),
            bypass_fraction=0.0,
            assembly_types=(
                pi.AssemblyType(
                    fuel_rod_count=264,
                    guide_tube_count=25,
                    guide_tube_outer_radius_m=0.5 * 12.259e-3,
                    pellet_radius_m=0.5 * 8.239e-3,
                    clad_inner_radius_m=0.5 * 9.517e-3 - 0.571e-3,
                    clad_outer_radius_m=0.5 * 9.517e-3,
                    grid_elevation_m=(),
                    grid_loss_coefficient=(),
                    inlet_loss_coefficient=0.0,
                    outlet_loss_coefficient=0.0,
                    fuel_conductivity_model=pi.FuelConductivityModel.NEACRP,
                    fuel_density_kg_m3=UO2_DENSITY_KG_M3,
                    clad_conductivity_model=pi.CladConductivityModel.MATPRO,
                    gap_model=pi.GapModel.CONSTANT,
                    gap_conductance=1.0e4,
                ),
            ),
        ),
        rod_banks=banks,
    )


def _settings(numerics: Numerics) -> pi.SettingsDocument:
    tight = numerics.tolerance
    transient = pi.TransientOptions(
        step_end_time_s=(1.0, FINAL_TIME_S),
        step_size_s=(numerics.step_s, 10.0 * numerics.step_s),
        field_time_s=(FINAL_TIME_S,),
        delayed_fractions=pi.DelayedFractions.PHYSICAL,
    )
    return pi.SettingsDocument(
        solver_options=pi.SolverOptions(
            eigenvalue_tolerance=tight,
            fission_source_l2_tolerance=tight,
            fission_source_linf_tolerance=10.0 * tight,
        ),
        coupling_options=pi.CouplingOptions(
            feedback=True,
            inlet_flow_split=pi.InletFlowSplit.UNIFORM_MASS_FLUX,
            direct_heating_fraction=0.019,
            doppler_weight=0.3,
            power_relaxation=0.5,  # without it the full-power cases alternate between two states
        ),
        critical_boron_options=pi.CriticalBoronOptions(
            critical_boron_search=True, boron_tolerance=0.01
        ),
        transient=transient if numerics.transient else None,
    )


def write_case(name: str, directory: Path, numerics: Numerics) -> Path:
    """Writes `library.h5` and `problem.h5` of the case into `directory`; the problem's path."""
    case = CASES[name]
    directory.mkdir(parents=True, exist_ok=True)
    write_library(directory / "library.h5")
    banks, steps = _banks(case)
    ejected = [bank.name for bank in banks].index(case.ejected)
    schedules = pi.Schedules(
        rod_banks={ejected: pi.KnobTable(time=(0.0, EJECTION_S), value=(steps[ejected], STEPS))}
    )
    problem = pi.ProblemInput(
        reactor=_reactor("library.h5", numerics, banks),
        operating_state=pi.OperatingStateDocument(
            operating_state=pi.OperatingState(
                thermal_power_w=NOMINAL_POWER_W * (1.0 if case.full_power else ZERO_POWER_FRACTION),
                boron_ppm=1000.0,
                system_pressure_pa=155.0e5,
                inlet_temperature_k=286.0 + 273.15,
                core_flow_kg_s=12893.0,
            )
        ),
        control_signals=pi.ControlSignalsDocument(
            rod_bank_position=steps, schedules=schedules if numerics.transient else None
        ),
        settings=_settings(numerics),
    )
    path = directory / "problem.h5"
    pi.write_problem_input(problem, path)
    return path


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m tools.inputs.neacrp", description=__doc__)
    parser.add_argument("case", choices=sorted(CASES))
    parser.add_argument("directory", type=Path)
    parser.add_argument("--nodes-per-assembly", type=int, default=Numerics.nodes_per_assembly)
    parser.add_argument("--layer-limit", type=float, default=Numerics.layer_limit_cm, metavar="CM")
    parser.add_argument("--step", type=float, default=Numerics.step_s, metavar="S")
    parser.add_argument("--steady", action="store_true", help="without the ejection")
    args = parser.parse_args(argv)
    numerics = Numerics(
        nodes_per_assembly=args.nodes_per_assembly,
        layer_limit_cm=args.layer_limit,
        step_s=args.step,
        transient=not args.steady,
    )
    print(write_case(args.case, args.directory, numerics))
    return 0


if __name__ == "__main__":
    sys.exit(main())
