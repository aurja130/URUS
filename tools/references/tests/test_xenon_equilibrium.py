# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the xenon and samarium equilibrium reference table.

The checks are the steady balances of the four nuclides, the thermal and fast balances and the
power identity of the uniform medium, recomputed from the committed rows rather than from the
script's own formulas.
"""

from __future__ import annotations

import csv
import io

import pytest

from tools.references import xenon_equilibrium as xe


def _rows() -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(xe.REFERENCE_CSV.read_text(encoding="utf-8"))))


def _float(row: dict[str, str], column: str) -> float:
    return float(row[column])


def _closed_form_rows() -> list[dict[str, str]]:
    return [row for row in _rows() if row["table"] == "closed_form"]


def _infinite_rows(table: str) -> list[dict[str, str]]:
    return [row for row in _rows() if row["table"] == table]


def test_committed_table_is_what_the_script_writes() -> None:
    assert xe.REFERENCE_CSV.read_text(encoding="utf-8") == xe.render_csv()


@pytest.mark.parametrize("row", _closed_form_rows(), ids=lambda row: row["case"])
def test_closed_form_rows_satisfy_the_steady_balances(row: dict[str, str]) -> None:
    if int(row["skipped_nodes"]) == 1:
        # Eq. (10.3) is undefined at a_Sm = 0: the priors are kept (TM section 10.2).
        assert [_float(row, c) for c in ("N_I", "N_Xe", "N_Pm", "N_Sm")] == [
            _float(row, c) for c in ("prior_N_I", "prior_N_Xe", "prior_N_Pm", "prior_N_Sm")
        ]
        return
    phi1, phi2 = _float(row, "flux1_per_cm2_s"), _float(row, "flux2_per_cm2_s")
    fission = _float(row, "sigma_f1_per_cm") * phi1 + _float(row, "sigma_f2_per_cm") * phi2
    if fission == 0.0:
        assert _float(row, "N_I") == 0.0 and _float(row, "N_Sm") == 0.0
        return
    gamma_i, gamma_xe, gamma_pm = xe.MEDIUM.gamma
    lam_i, lam_xe, lam_pm = xe.MEDIUM.decay_per_s
    a_xe = _float(row, "sigma_xe1_cm2") * phi1 + _float(row, "sigma_xe2_cm2") * phi2
    a_sm = _float(row, "sigma_sm1_cm2") * phi1 + _float(row, "sigma_sm2_cm2") * phi2
    n_i, n_xe = _float(row, "N_I"), _float(row, "N_Xe")
    n_pm, n_sm = _float(row, "N_Pm"), _float(row, "N_Sm")
    assert gamma_i * fission - lam_i * n_i == pytest.approx(0.0, abs=1e-12 * gamma_i * fission)
    assert (gamma_i + gamma_xe) * fission - (lam_xe + a_xe) * n_xe == pytest.approx(
        0.0, abs=1e-12 * (gamma_i + gamma_xe) * fission
    )
    assert gamma_pm * fission - lam_pm * n_pm == pytest.approx(0.0, abs=1e-12 * gamma_pm * fission)
    assert gamma_pm * fission - a_sm * n_sm == pytest.approx(0.0, abs=1e-12 * gamma_pm * fission)


def test_no_fission_node_holds_zero_densities() -> None:
    row = next(r for r in _closed_form_rows() if r["case"] == "no_fission")
    assert [_float(row, c) for c in ("N_I", "N_Xe", "N_Pm", "N_Sm")] == [0.0, 0.0, 0.0, 0.0]
    assert int(row["skipped_nodes"]) == 0


def test_undefined_nodes_are_the_only_skipped_ones() -> None:
    skipped = [row["case"] for row in _closed_form_rows() if int(row["skipped_nodes"]) == 1]
    assert skipped == ["sm_zero", "thermal_zero"]


@pytest.mark.parametrize("row", _infinite_rows("infinite") + _infinite_rows("search"))
def test_equilibrium_infinite_medium_balances(row: dict[str, str]) -> None:
    boron = _float(row, "boron_ppm")
    sigma_a2 = xe.MEDIUM.sigma_a2_at_zero_per_cm + xe.MEDIUM.sigma_a2_slope_per_cm_ppm * boron
    n_xe, n_sm = _float(row, "N_Xe"), _float(row, "N_Sm")
    phi1, phi2 = _float(row, "flux1_per_cm2_s"), _float(row, "flux2_per_cm2_s")
    # Power identity of the core: kappa Sigma_f1 phi_1 + kappa Sigma_f2 phi_2 = P / V.
    power_density = xe.MEDIUM.kappa_sigma_f1_j_per_cm * phi1 + (
        xe.MEDIUM.kappa_sigma_f2_j_per_cm * phi2
    )
    assert power_density == pytest.approx(xe.POWER_DENSITY, rel=1e-12)
    # Thermal balance: Sigma_a2,eff phi_2 = Sigma_12 phi_1.
    sigma_a2_eff = sigma_a2 + xe.MEDIUM.sigma_xe_cm2[1] * n_xe + xe.MEDIUM.sigma_sm_cm2[1] * n_sm
    assert sigma_a2_eff * phi2 == pytest.approx(xe.MEDIUM.sigma_s12_per_cm * phi1, rel=1e-12)
    # Fast balance: k (Sigma_a1,eff + Sigma_12) phi_1 = nu Sigma_f1 phi_1 + nu Sigma_f2 phi_2.
    fast_removal = (
        xe.MEDIUM.sigma_a1_per_cm
        + xe.MEDIUM.sigma_xe_cm2[0] * n_xe
        + xe.MEDIUM.sigma_sm_cm2[0] * n_sm
        + xe.MEDIUM.sigma_s12_per_cm
    )
    k = _float(row, "k_eff")
    assert k * fast_removal * phi1 == pytest.approx(
        xe.MEDIUM.nu_sigma_f1_per_cm * phi1 + xe.MEDIUM.nu_sigma_f2_per_cm * phi2, rel=1e-12
    )


def test_search_rows_are_critical() -> None:
    rows = _infinite_rows("search")
    assert [row["kernel"] for row in rows] == list(xe.KERNELS)
    for row in rows:
        assert _float(row, "k_eff") == pytest.approx(xe.TARGET_EIGENVALUE, abs=0.0)


def test_input_rows_hold_the_input_densities() -> None:
    for row in _infinite_rows("input"):
        assert _float(row, "N_Xe") == _float(row, "xe_input_per_cm3")
        assert _float(row, "N_Sm") == _float(row, "sm_input_per_cm3")
