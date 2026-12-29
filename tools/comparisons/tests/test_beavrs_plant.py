# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The BEAVRS comparison on made-up outputs and a made-up reference file; no engine runs."""

from __future__ import annotations

from itertools import accumulate
from pathlib import Path

import h5py
import numpy as np
import pytest

from tools.comparisons import beavrs_plant as plant
from tools.inputs import beavrs_core as core

PITCH_CM = 21.50364


def _state(name: str, k_eff: float = 1.0, exit_status: int = 0) -> plant.RunState:
    return plant.RunState(name, exit_status, "converged", k_eff, 1, 0.0, 0.0, 0.0, None, 0, 0.0)


def _campaign(tmp_path: Path) -> plant.Campaign:
    return plant.Campaign(Path("urus"), Path("library.h5"), tmp_path, 1, 1)


def _write_boron(campaign: plant.Campaign, name: str, boron: float) -> None:
    campaign.output(name).parent.mkdir(parents=True)
    with h5py.File(str(campaign.output(name)), "w") as file:
        file["critical_boron/boron"] = boron
        # 10 pcm of reactivity per ppm, about 1.0
        file["critical_boron/history/boron"] = np.array([boron + 100.0, boron])
        file["critical_boron/history/k_eff"] = np.array([1.0 / 1.01, 1.0])
    campaign.states[name] = _state(name)


def test_worths_are_taken_at_the_boron_between_the_critical_ones(tmp_path: Path) -> None:
    campaign = _campaign(tmp_path)
    critical = [980.0, 910.0, 800.0, 750.0, 690.0, 640.0, 580.0, 500.0]
    for n, boron in enumerate(critical):
        _write_boron(campaign, f"worth-boron-{n}", boron)
        campaign.states[f"worth-fixed-{n}"] = _state(
            f"worth-fixed-{n}", 1.0 / (1.0 + 500.0 * n / plant.PCM)
        )
    first = plant.worth_cases()
    assert len(first) == 16
    for n in range(8):
        search, fixed = first[f"worth-boron-{n}"], first[f"worth-fixed-{n}"]
        assert search.bank_steps == fixed.bank_steps == dict.fromkeys(plant.SEQUENCE[:n], 0.0)
        assert search.critical_boron
        assert (fixed.critical_boron, fixed.boron_ppm) == (False, 975.0)
    steps = plant.worth_step_cases(campaign)
    assert len(steps) == 14
    for n, bank in enumerate(plant.SEQUENCE):
        out, into = steps[f"worth-{bank}-out"], steps[f"worth-{bank}-in"]
        assert out.boron_ppm == into.boron_ppm == 0.5 * (critical[n] + critical[n + 1])
        assert not out.critical_boron
        assert not into.critical_boron
        assert into.bank_steps == {**out.bank_steps, bank: 0.0}
        # The step's level is its own: only the difference is the worth.
        level = 40.0 * n
        for side, rho in (("out", level), ("in", level - plant.MEASURED_WORTH_PCM[bank])):
            name = f"worth-{bank}-{side}"
            campaign.states[name] = _state(name, 1.0 / (1.0 - rho / plant.PCM))
    rows = plant.worth_rows(campaign)
    judged, listed = rows[:8], rows[8:]
    assert [row.computed for row in judged] == pytest.approx(
        [788.0, 1203.0, 1171.0, 548.0, 461.0, 772.0, 1099.0, 6042.0]
    )
    # 15 % or 100 pcm, the larger; 10 % of the total.
    assert [row.tolerance for row in judged] == pytest.approx(
        [118.2, 180.45, 175.65, 100.0, 100.0, 115.8, 164.85, 604.2]
    )
    assert all(plant.verdict(row, campaign.states) == "pass" for row in judged)
    # The worths at the fixed boron miss and are listed only.
    assert [row.computed for row in listed] == pytest.approx([500.0] * 7)
    assert {plant.verdict(row, campaign.states) for row in listed} == {"reported"}
    # A search that failed takes the verdict from both of its banks and from the total.
    campaign.states["worth-boron-3"] = _state("worth-boron-3", exit_status=4)
    unjudged = [plant.verdict(row, campaign.states) != "pass" for row in judged]
    assert unjudged == [False, False, True, True, False, False, False, True]


def test_temperature_coefficient_has_the_sign_of_the_reactivity_change(tmp_path: Path) -> None:
    campaign = _campaign(tmp_path)
    for n in plant.MEASURED_ITC_PCM_PER_F:
        campaign.states[plant.ITC_BORON_RUN[n]] = _state(plant.ITC_BORON_RUN[n])
        campaign.states[f"itc-{n}-minus"] = _state(f"itc-{n}-minus", 1.0)
        campaign.states[f"itc-{n}-plus"] = _state(f"itc-{n}-plus", 1.0 / (1.0 + 10.0e-5))
    assert [row.computed for row in plant.itc_rows(campaign)] == pytest.approx([-2.0] * 3)


def test_the_burnup_bias_sets_the_target_and_widens_the_tolerance(tmp_path: Path) -> None:
    campaign = _campaign(tmp_path)
    _write_boron(campaign, "boron-0", 975.0)
    _write_boron(campaign, "full-power", 600.0)
    for n in range(5):
        campaign.states[f"defect-{n}"] = _state(f"defect-{n}", 1.0 / (1.0 + 0.001 * n))
    assert plant.full_power_case((0.002, 0.0)).target_eigenvalue == pytest.approx(1.0 / 1.002)
    rows = plant.power_rows(campaign, (0.002, 2.0e-4))
    # Two standard deviations of 20 pcm at 10 pcm/ppm are 4 ppm.
    assert rows[0].tolerance == pytest.approx(54.0)
    assert rows[1].computed == pytest.approx(375.0)
    assert [row.computed for row in rows[2:]] == pytest.approx([100.0] * 4)
    assert plant.power_rows(campaign, None)[0].tolerance == 90.0


def test_a_search_that_never_moved_leaves_sigma_out_of_the_tolerance(tmp_path: Path) -> None:
    campaign = _campaign(tmp_path)
    for name in ("boron-0", "full-power"):
        _write_boron(campaign, name, 598.0)
        with h5py.File(str(campaign.output(name)), "a") as file:
            del file["critical_boron/history/boron"]
            file["critical_boron/history/boron"] = np.array([598.0, 598.0])
    for n in range(5):
        campaign.states[f"defect-{n}"] = _state(f"defect-{n}")
    row = plant.power_rows(campaign, (0.002, 2.0e-4))[0]
    assert row.tolerance == 50.0
    assert "left out" in row.note


def test_a_row_is_judged_only_on_valid_runs() -> None:
    row = plant.Row("boron", "critical boron", "ppm", 1000.0, 975.0, 50.0, ("a", "b"))
    states = {"a": _state("a"), "b": _state("b")}
    assert plant.verdict(row, states) == "pass"
    states["b"] = _state("b", exit_status=4)
    assert plant.verdict(row, states) == "not judged: b exit status 4"
    outside = plant.Row("boron", "critical boron", "ppm", 1100.0, 975.0, 50.0, ("a",))
    assert plant.verdict(outside, states) == "FAIL"


def test_only_passes_on_valid_runs_succeed() -> None:
    passing = plant.Row("boron", "critical boron", "ppm", 1000.0, 975.0, 50.0, ("a",))
    reported = plant.Row("power", "Doppler part", "pcm", 900.0, None, None, ("a",))
    failing = plant.Row("boron", "critical boron", "ppm", 1100.0, 975.0, 50.0, ("a",))
    states = {"a": _state("a")}
    assert plant.succeeded([passing, reported], states)
    assert not plant.succeeded([passing, failing], states)
    for exit_status in (3, 4):
        assert not plant.succeeded([passing], {"a": _state("a", exit_status=exit_status)})
        # A run behind no row counts as well.
        extra = states | {"b": _state("b", exit_status=exit_status)}
        assert not plant.succeeded([passing], extra)


def test_the_command_fails_when_a_run_did_not_converge(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def unconverged(campaign: plant.Campaign, *_: object) -> list[plant.Row]:
        campaign.states["a"] = _state("a", exit_status=3)
        return [plant.Row("boron", "critical boron", "ppm", 975.0, 975.0, 50.0, ("a",))]

    monkeypatch.setattr(plant, "compare", unconverged)
    argv = ["--library", "library.h5", "--urus", "urus", "--output-dir", str(tmp_path / "out")]
    assert plant.main(argv) == 1
    report = (tmp_path / "out" / "report.md").read_text(encoding="utf-8")
    assert "not judged: a exit status 3" in report


def _write_uniform_run(campaign: plant.Campaign, name: str, k_eff: float) -> None:
    """A run whose power density is 1 + the x index of the node, with its problem input."""
    library = campaign.output_dir / "library.h5"
    with h5py.File(str(library), "w") as raw:
        raw.create_group("provenance/lattice").attrs["assembly_pitch_cm"] = PITCH_CM
    core.write_case(campaign.output_dir / name, library, plant.reference_cases()[name])
    fuel = core.fuel_map()
    heights = np.array(core.layer_heights_cm(PITCH_CM))
    density = np.zeros((21, 17, 17))
    density[1:-1] = np.where(fuel, 1.0 + np.arange(17.0), 0.0)
    density[:, 0, 0] = np.nan  # an excluded position
    with h5py.File(str(campaign.output(name)), "w") as file:
        file["fields/power_density"] = density
        file["fields/power"] = density * heights[:, None, None] * PITCH_CM**2
    campaign.states[name] = _state(name, k_eff)


def _write_reference(path: Path, *, boron: float = 975.0) -> None:
    """The powers of `_write_uniform_run`, the assemblies of the east half 1 % higher."""
    fuel = core.fuel_map()
    shape = np.where(fuel, 1.0 + np.arange(17.0), np.nan)
    average = np.nanmean(shape)
    raised = shape / average * np.where(np.arange(17) > 8, 1.01, 1.0)
    edges = list(accumulate(core.layer_heights_cm(PITCH_CM), initial=36.748 - PITCH_CM))
    with h5py.File(str(path), "w") as file:
        file.attrs["smoke"] = 0
        file["mesh/node_z_edges"] = np.array(edges)
        file["mesh/node_xy_edges"] = (np.arange(18) - 8.5) * PITCH_CM
        for name in plant.REFERENCE_CASES:
            group = file.create_group(f"cases/{name}")
            group.attrs["problems"] = "" if name == "core-aro" else "octant symmetry p 0.001"
            for quantity, value in (
                ("fuel_temperature", 600.0),
                ("moderator_temperature", 550.0),
                ("moderator_density", 0.8),
                ("boron", boron),
            ):
                group[f"state/{quantity}"] = value
            group["k_eff"], group["k_eff_std_dev"] = 1.0, 5.0e-5
            for quantity, values in (
                ("assembly_power", raised),
                ("node_power", np.broadcast_to(raised, (19, 17, 17))),
            ):
                group[quantity] = values
                group[f"{quantity}_std_dev"] = 0.001 * values


def test_reference_rows_compare_powers_position_by_position(tmp_path: Path) -> None:
    campaign = _campaign(tmp_path)
    for name in plant.REFERENCE_CASES:
        _write_uniform_run(campaign, name, 1.001)
    _write_reference(tmp_path / "reference.h5")
    rows = plant.reference_rows(campaign, tmp_path / "reference.h5")
    k_eff, rms, largest, node = rows[:4]
    assert plant.verdict(k_eff, campaign.states) == "pass"
    # The second case failed a check of its own, so it judges nothing.
    expected = "not judged: reference checks failed: octant symmetry p 0.001"
    assert {plant.verdict(row, campaign.states) for row in rows[4:]} == {expected}
    assert k_eff.computed == pytest.approx(100.0)
    assert k_eff.tolerance == pytest.approx(160.0)
    east = int(core.fuel_map()[:, 9:].sum())
    assert rms.computed == pytest.approx(100.0 * (1.0 - 1.0 / 1.01) * np.sqrt(east / 193))
    assert rms.tolerance == pytest.approx(2.2)
    assert largest.computed == pytest.approx(100.0 * (1.0 / 1.01 - 1.0))
    assert largest.tolerance == pytest.approx(5.2)
    assert node.computed == pytest.approx(rms.computed)
    assert node.tolerance is None


def test_only_the_named_problem_of_a_reference_is_accepted(tmp_path: Path) -> None:
    campaign = _campaign(tmp_path)
    for name in plant.REFERENCE_CASES:
        _write_uniform_run(campaign, name, 1.0)
    path = tmp_path / "reference.h5"
    _write_reference(path)
    problem = "octant symmetry p 0.001"
    row = plant.reference_rows(campaign, path, [problem])[4]
    assert plant.verdict(row, campaign.states) == "pass"
    assert row.note == f"accepted: {problem}"
    for other in ("octant symmetry p 0.002", "octant symmetry", f"{problem} "):
        row = plant.reference_rows(campaign, path, [other])[4]
        assert plant.verdict(row, campaign.states).endswith(problem)
    with h5py.File(str(path), "a") as file:
        file["cases/core-d-in"].attrs["problems"] = f"{problem}; seeds disagree"
    both = plant.reference_rows(campaign, path, [problem])[4]
    assert plant.verdict(both, campaign.states) == (
        "not judged: reference checks failed: seeds disagree"
    )
    with h5py.File(str(path), "a") as file:
        file.attrs["smoke"] = 1
    smoke = plant.reference_rows(campaign, path, [problem, "seeds disagree"])[4]
    assert plant.verdict(smoke, campaign.states) == "not judged: smoke runs, not data"


def test_a_reference_of_smoke_runs_judges_nothing(tmp_path: Path) -> None:
    campaign = _campaign(tmp_path)
    for name in plant.REFERENCE_CASES:
        _write_uniform_run(campaign, name, 1.0)
    _write_reference(tmp_path / "reference.h5")
    with h5py.File(str(tmp_path / "reference.h5"), "a") as file:
        file.attrs["smoke"] = 1
    rows = plant.reference_rows(campaign, tmp_path / "reference.h5")
    assert {plant.verdict(row, campaign.states) for row in rows} == {
        "not judged: smoke runs, not data"
    }
    assert not plant.succeeded(rows, campaign.states)


def test_a_reference_at_another_state_is_rejected(tmp_path: Path) -> None:
    campaign = _campaign(tmp_path)
    for name in plant.REFERENCE_CASES:
        _write_uniform_run(campaign, name, 1.0)
    _write_reference(tmp_path / "reference.h5", boron=1000.0)
    with pytest.raises(ValueError, match="boron is 1000"):
        plant.reference_rows(campaign, tmp_path / "reference.h5")


def test_every_run_takes_the_nodes_per_assembly_of_the_campaign(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    written: dict[str, int] = {}

    def record(directory: Path, library: Path, case: core.CoreCase) -> None:
        written[directory.name] = case.nodes_per_assembly

    def solved(_campaign: plant.Campaign, name: str) -> plant.RunState:
        return _state(name)

    monkeypatch.setattr(core, "write_case", record)
    monkeypatch.setattr(plant.Campaign, "_solve", solved)
    campaign = plant.Campaign(Path("urus"), Path("library.h5"), tmp_path, 1, 1, 2)
    campaign.run(plant.reference_cases() | plant.boron_cases())
    assert set(written) == set(campaign.states)
    assert set(written.values()) == {2}


def test_the_report_names_an_exercise_and_every_run() -> None:
    row = plant.Row("boron", "critical boron", "ppm", 1000.0, 975.0, 50.0, ("a",))
    states = {"a": _state("a")}
    text = plant.report([row], states, Path("library.h5"), validation=False)
    assert "Code-path exercise, not a validation result" in text
    assert "| critical boron | ppm | 1000.00 | 975.00 | 25.00 | 50.00 | pass |" in text
    assert "| a | 0 (converged) | 1.0000000 |" in text
