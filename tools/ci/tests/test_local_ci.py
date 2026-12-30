# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests for tools.ci.local_ci. No real gate runs here; the pytest gate runs these tests."""

from __future__ import annotations

import ast
import importlib
import json
import os
import re
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

import pytest

from tools.ci import local_ci as lc

EXPECTED_STEPS = [
    "toolchain",
    "license-headers",
    "module-borders",
    "clang-format",
    "ruff check",
    "ruff format",
    "basedpyright",
    "pytest",
    "dbc",
    "preset dev-gcc",
    "preset dev-clang",
    "preset asan-ubsan-clang",
    "preset tsan-clang",
    "preset release-gcc",
    "clang-tidy",
]
SANITIZERS = {"preset asan-ubsan-clang", "preset tsan-clang"}
PRESET_STEPS = [name for name in EXPECTED_STEPS if name.startswith("preset ")]


def _names(steps: list[lc.Step]) -> list[str]:
    return [step.name for step in steps]


def _step(name: str) -> lc.Step:
    return next(step for step in lc.STEPS if step.name == name)


def _record_commands(monkeypatch: pytest.MonkeyPatch) -> list[lc.Command]:
    """Replace ``run_command`` with a recorder that passes every command it is given."""
    calls: list[lc.Command] = []

    def fake_run_command(argv: lc.Command) -> lc.Outcome:
        calls.append(argv)
        return True, ""

    monkeypatch.setattr(lc, "run_command", fake_run_command)
    return calls


def _repo_files(paths: list[str]) -> Callable[[Path], list[str]]:
    """A stand-in for ``repository_files`` that lists ``paths`` whatever the root."""

    def listed(_root: Path) -> list[str]:
        return paths

    return listed


def _write_database(root: Path, entries: list[dict[str, str]]) -> None:
    database = root / "build" / "dev-clang" / "compile_commands.json"
    database.parent.mkdir(parents=True)
    database.write_text(json.dumps(entries), encoding="utf-8")


def _tidy_passes(_source: str) -> lc.Outcome:
    return True, ""


def test_steps_run_cheapest_first_with_clang_tidy_last() -> None:
    assert _names(lc.STEPS) == EXPECTED_STEPS


def test_each_preset_is_configured_built_and_tested() -> None:
    assert lc.preset_commands("dev-gcc") == (
        ("cmake", "--preset", "dev-gcc"),
        ("cmake", "--build", "--preset", "dev-gcc"),
        ("ctest", "--preset", "dev-gcc"),
    )


@pytest.mark.parametrize("preset", lc.PRESETS)
def test_each_preset_step_configures_builds_and_tests_its_preset(
    preset: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    calls = _record_commands(monkeypatch)
    assert lc.run_step(_step(f"preset {preset}")).passed
    assert calls == [
        ("cmake", "--preset", preset),
        ("cmake", "--build", "--preset", preset),
        ("ctest", "--preset", preset),
    ]


def test_jobs_is_passed_to_each_preset_ctest_only(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    calls = _record_commands(monkeypatch)
    assert lc.main(["--jobs", "3", "--only", "presets", "--only", "pytest"]) == lc.EXIT_OK
    capsys.readouterr()
    expected: list[lc.Command] = [("python3", "-m", "pytest")]
    for preset in lc.PRESETS:
        expected += [
            ("cmake", "--preset", preset),
            ("cmake", "--build", "--preset", preset),
            ("ctest", "--preset", preset, "--parallel", "3"),
        ]
    assert calls == expected


@pytest.mark.parametrize("jobs", ["0", "-2", "+3", " 3", "1_6", "\u0663", "many", ""])
def test_jobs_below_one_or_not_a_number_is_a_usage_error(
    jobs: str, capsys: pytest.CaptureFixture[str]
) -> None:
    with pytest.raises(SystemExit) as stopped:
        lc.main(["--jobs", jobs, "--list"])
    assert stopped.value.code == 2
    assert "invalid job count" in capsys.readouterr().err


@pytest.mark.parametrize(
    ("name", "argv"),
    [
        ("toolchain", ("python3", "-m", "tools.toolchain.check_toolchain")),
        ("license-headers", ("python3", "-m", "tools.ci.license_headers")),
        ("module-borders", ("python3", "-m", "tools.ci.module_borders")),
        ("ruff check", ("ruff", "check")),
        ("ruff format", ("ruff", "format", "--check")),
        ("basedpyright", ("basedpyright",)),
        ("pytest", ("python3", "-m", "pytest")),
        ("dbc", ("python3", "Planning/DBC/check_dbc.py")),
    ],
)
def test_command_step_runs_exactly_its_command(
    name: str, argv: lc.Command, monkeypatch: pytest.MonkeyPatch
) -> None:
    calls = _record_commands(monkeypatch)
    assert lc.run_step(_step(name)).passed
    assert calls == [argv]


def test_select_steps_keeps_the_step_order() -> None:
    assert _names(lc.select_steps(["pytest", "toolchain"])) == ["toolchain", "pytest"]


def test_select_steps_expands_presets() -> None:
    assert _names(lc.select_steps(["presets"])) == PRESET_STEPS


def test_select_steps_combines_presets_with_other_names() -> None:
    assert _names(lc.select_steps(["dbc", "presets"])) == ["dbc", *PRESET_STEPS]


def test_select_steps_without_names_selects_every_step() -> None:
    assert _names(lc.select_steps(None)) == EXPECTED_STEPS


def test_unknown_only_name_is_a_usage_error(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as excinfo:
        lc.main(["--only", "nosuch"])
    assert excinfo.value.code == 2
    err = capsys.readouterr().err
    assert "invalid choice" in err
    assert "preset dev-gcc" in err


def test_list_prints_every_step_and_runs_nothing(capsys: pytest.CaptureFixture[str]) -> None:
    assert lc.main(["--list"]) == lc.EXIT_OK
    assert capsys.readouterr().out.splitlines() == EXPECTED_STEPS


def test_only_skips_the_other_steps_and_never_claims_a_full_pass(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    steps = [lc.Step("a", lambda: (True, "a\n")), lc.Step("b", lambda: (True, "b\n"))]
    monkeypatch.setattr(lc, "STEPS", steps)
    assert lc.main(["--only", "a"]) == lc.EXIT_OK
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 3
    assert lines[0] == "SKIP b"
    assert lines[1].startswith("PASS a  (")
    assert lines[2] == "selected steps passed (1 of 2; 1 not run)"


def test_only_naming_every_step_is_still_a_full_run(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    steps = [lc.Step("a", lambda: (True, "a\n")), lc.Step("b", lambda: (True, "b\n"))]
    monkeypatch.setattr(lc, "STEPS", steps)
    assert lc.main(["--only", "a", "--only", "b"]) == lc.EXIT_OK
    last_line = capsys.readouterr().out.splitlines()[-1]
    assert last_line.startswith("local CI passed (2 steps,")


def test_a_failing_command_fails_the_step_and_keeps_its_output() -> None:
    command = (sys.executable, "-c", "print('boom'); raise SystemExit(3)")
    result = lc.run_step(lc.Step("boom", lambda: lc.run_command(command)))
    assert not result.passed
    assert result.output.endswith("boom\n")


def test_a_passing_command_passes_the_step() -> None:
    command = (sys.executable, "-c", "print('ok')")
    result = lc.run_step(lc.Step("ok", lambda: lc.run_command(command)))
    assert result.passed
    assert result.output.endswith("ok\n")


def test_a_missing_executable_fails_the_step_instead_of_crashing() -> None:
    missing = ("sim-no-such-command-xyz",)
    result = lc.run_step(lc.Step("gone", lambda: lc.run_command(missing)))
    assert not result.passed
    assert "sim-no-such-command-xyz" in result.output


def test_run_in_order_stops_at_the_first_failing_command(tmp_path: Path) -> None:
    marker = tmp_path / "ran"
    fail = (sys.executable, "-c", "raise SystemExit(1)")
    touch = (sys.executable, "-c", f"open({marker.as_posix()!r}, 'w').close()")
    passed, _ = lc.run_in_order([fail, touch])
    assert not passed
    assert not marker.exists()


def test_clang_format_checks_the_engine_sources_and_headers_only(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls = _record_commands(monkeypatch)
    monkeypatch.setattr(
        lc, "repository_files", _repo_files(["src/nts/a.cpp", "src/nts/b.hpp", "tools/x.py"])
    )
    assert lc.clang_format_check() == (True, "")
    assert calls == [("clang-format", "--dry-run", "-Werror", "src/nts/a.cpp", "src/nts/b.hpp")]


def test_clang_format_fails_when_clang_format_reports_a_file(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(lc, "repository_files", _repo_files(["src/nts/a.cpp"]))

    def fake_run_command(_argv: lc.Command) -> lc.Outcome:
        return False, "src/nts/a.cpp:3:1: error: code should be clang-formatted\n"

    monkeypatch.setattr(lc, "run_command", fake_run_command)
    passed, output = lc.clang_format_check()
    assert not passed
    assert "clang-formatted" in output


def test_clang_format_fails_when_no_engine_source_exists(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls = _record_commands(monkeypatch)
    monkeypatch.setattr(lc, "repository_files", _repo_files(["tools/x.py", "README.md"]))
    passed, output = lc.clang_format_check()
    assert not passed
    assert "nothing was checked" in output
    assert calls == []


def test_tidy_sources_keeps_engine_sources_once(tmp_path: Path) -> None:
    entries = [
        {"directory": str(tmp_path), "file": "src/nts/a.cpp"},
        {"directory": str(tmp_path), "file": str(tmp_path / "app" / "main.cpp")},
        {"directory": str(tmp_path / "build" / "dev-clang"), "file": "../../src/nts/a.cpp"},
        {"directory": str(tmp_path), "file": "tests/unit/b_test.cpp"},
        {"directory": str(tmp_path), "file": "src/nts/c.hpp"},
        {"directory": str(tmp_path), "file": "build/_deps/gtest/gtest-all.cpp"},
        {"directory": str(tmp_path), "file": "tools/x.cpp"},
        {"directory": str(tmp_path), "file": "/usr/include/foo.cpp"},
    ]
    assert lc.tidy_sources(entries, tmp_path) == [
        "app/main.cpp",
        "src/nts/a.cpp",
        "tests/unit/b_test.cpp",
    ]


def test_clang_tidy_needs_the_dev_clang_database(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(lc, "REPO_ROOT", tmp_path)
    passed, output = lc.clang_tidy_check()
    assert not passed
    assert "dev-clang" in output


def test_clang_tidy_fails_when_no_engine_source_exists(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _write_database(tmp_path, [{"directory": str(tmp_path), "file": "tools/x.cpp"}])
    monkeypatch.setattr(lc, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(lc, "repository_files", _repo_files(["tools/x.cpp"]))
    passed, output = lc.clang_tidy_check()
    assert not passed
    assert "nothing was checked" in output


def test_clang_tidy_fails_when_the_database_lacks_an_engine_source(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _write_database(tmp_path, [{"directory": str(tmp_path), "file": "src/nts/a.cpp"}])
    monkeypatch.setattr(lc, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(lc, "repository_files", _repo_files(["src/nts/a.cpp", "src/nts/b.cpp"]))
    passed, output = lc.clang_tidy_check()
    assert not passed
    assert "src/nts/b.cpp" in output
    assert "src/nts/a.cpp" not in output
    assert "add each to a CMake target" in output
    assert lc.TIDY_HINT in output


def test_clang_tidy_passes_when_every_engine_source_passes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    sources = ["src/nts/a.cpp", "app/main.cpp"]
    _write_database(tmp_path, [{"directory": str(tmp_path), "file": path} for path in sources])
    monkeypatch.setattr(lc, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(lc, "repository_files", _repo_files(sources))
    monkeypatch.setattr(lc, "_tidy_one", _tidy_passes)
    assert lc.clang_tidy_check() == (True, "")


def test_clang_tidy_returns_the_output_of_each_failing_source(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    sources = ["src/nts/a.cpp", "src/nts/b.cpp"]
    _write_database(tmp_path, [{"directory": str(tmp_path), "file": path} for path in sources])
    monkeypatch.setattr(lc, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(lc, "repository_files", _repo_files(sources))

    def fake_tidy_one(source: str) -> lc.Outcome:
        if source == "src/nts/b.cpp":
            return False, "src/nts/b.cpp:4:1: error: boom [clang-diagnostic-error]\n"
        return True, ""

    monkeypatch.setattr(lc, "_tidy_one", fake_tidy_one)
    passed, output = lc.clang_tidy_check()
    assert not passed
    assert output == "src/nts/b.cpp:4:1: error: boom [clang-diagnostic-error]\n"


def test_main_stops_at_the_first_failure_and_prints_its_tail(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    failing_output = "".join(f"line {index}\n" for index in range(70))
    steps = [
        lc.Step("fine", lambda: (True, "fine\n")),
        lc.Step("broken", lambda: (False, failing_output)),
        lc.Step("never", lambda: pytest.fail("the run must stop at 'broken'")),
    ]
    monkeypatch.setattr(lc, "STEPS", steps)
    assert lc.main([]) == lc.EXIT_FAILED
    out = capsys.readouterr().out
    assert out.startswith("PASS fine  (")
    assert "FAIL broken  (" in out
    assert "    line 10\n" in out
    assert "    line 69\n" in out
    assert "    line 9\n" not in out
    assert "    line 0\n" not in out


def test_main_passes_when_every_step_passes(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(lc, "STEPS", [lc.Step("solo", lambda: (True, "ok\n"))])
    assert lc.main([]) == lc.EXIT_OK
    last_line = capsys.readouterr().out.splitlines()[-1]
    assert last_line.startswith("local CI passed (1 steps,")


ALWAYS = {"toolchain", "license-headers", "module-borders", "dbc"}
PYTHON = {"ruff check", "ruff format", "basedpyright", "pytest"}
CPP = {"clang-format", *PRESET_STEPS, "clang-tidy"}
NONE: set[str] = set()


def test_the_change_groups_cover_every_step_once() -> None:
    assert set(EXPECTED_STEPS) == ALWAYS | PYTHON | CPP
    assert set(EXPECTED_STEPS) == lc.EVERY_STEP
    assert len(lc.ALWAYS_STEPS) + len(lc.PYTHON_STEPS) + len(lc.CPP_STEPS) == len(EXPECTED_STEPS)


@pytest.mark.parametrize(
    ("path", "expected"),
    [
        ("Planning/DBC/CONCEPTS.md", NONE),
        ("docs/contracts/nodal_library.md", NONE),
        (".omp/AGENTS.md", NONE),
        ("README.md", NONE),
        ("Planning/DBC/check_dbc.py", PYTHON),
        ("tools/library/one_node_check.py", PYTHON),
        ("tools/inputs/data/template.json", PYTHON | CPP),
        ("tools/inputs/problem_input.py", PYTHON | CPP),
        ("tools/ci/tests/test_local_ci.py", PYTHON),
        ("tools/ci/local_ci.py", set(EXPECTED_STEPS)),
        ("tools/ci/__init__.py", set(EXPECTED_STEPS)),
        ("tools/__init__.py", set(EXPECTED_STEPS)),
        ("pyproject.toml", PYTHON),
        ("src/neutronics/nodal.cpp", CPP),
        ("tests/verification/CMakeLists.txt", PYTHON | CPP),
        ("tests/end_to_end/urus_test.cpp", PYTHON | CPP),
        ("app/main.cpp", CPP),
        ("cmake/write_build_info.cmake", CPP),
        ("CMakeLists.txt", CPP),
        ("CMakePresets.json", CPP),
        (".clang-tidy", CPP),
        ("tests/tools/helper.py", PYTHON | CPP),
        ("tests/verification/fuel_rod_reference.csv", PYTHON | CPP),
        (".gitignore", set(EXPECTED_STEPS)),
        ("manifests/toolchain.txt", set(EXPECTED_STEPS)),
        (".gitmodules", set(EXPECTED_STEPS)),
        ("newdir/anything.txt", set(EXPECTED_STEPS)),
    ],
)
def test_steps_for_path(path: str, expected: set[str]) -> None:
    assert lc.steps_for_path(path) == expected


def _tools_imports(module_file: Path) -> set[Path]:
    """The repository files under tools/ that ``module_file`` imports, directly or not,
    with the ``__init__.py`` of every package on the way."""
    seen: set[Path] = set()
    pending = [module_file]
    while pending:
        current = pending.pop()
        if current in seen:
            continue
        seen.add(current)
        names: list[str] = []
        for node in ast.walk(ast.parse(current.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Import):
                names += [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module is not None:
                names += [node.module, *(f"{node.module}.{alias.name}" for alias in node.names)]
        for name in names:
            parts = name.split(".")
            if parts[0] != "tools":
                continue
            for depth in range(1, len(parts) + 1):
                package = lc.REPO_ROOT.joinpath(*parts[:depth])
                candidates = (package / "__init__.py", package.with_suffix(".py"))
                pending += [candidate for candidate in candidates if candidate.is_file()]
    return seen


def test_every_tool_the_engine_tests_run_selects_the_cpp_steps() -> None:
    pattern = re.compile(r"-m (tools(?:\.\w+)+)")
    sources = list((lc.REPO_ROOT / "tests").rglob("*.cpp"))
    for source in sources:
        assert lc.steps_for_path(source.relative_to(lc.REPO_ROOT).as_posix()) >= PYTHON | CPP
    modules = {
        match for source in sources for match in pattern.findall(source.read_text(encoding="utf-8"))
    }
    assert "tools.inputs.second_core" in modules
    files: set[Path] = set()
    for module in modules:
        module_file = lc.REPO_ROOT.joinpath(*module.split(".")).with_suffix(".py")
        files |= _tools_imports(module_file)
        parts = module.split(".")
        files |= {
            lc.REPO_ROOT.joinpath(*parts[:depth], "__init__.py") for depth in range(1, len(parts))
        }
    for file in files:
        path = file.relative_to(lc.REPO_ROOT).as_posix()
        assert lc.steps_for_path(path) >= CPP, path


def test_every_reference_table_selects_the_python_steps() -> None:
    tables: list[str] = []
    for source in sorted((lc.REPO_ROOT / "tools" / "references").glob("*.py")):
        module = importlib.import_module(f"tools.references.{source.stem}")
        table = getattr(module, "REFERENCE_CSV", None)
        if isinstance(table, Path):
            tables.append(table.relative_to(lc.REPO_ROOT).as_posix())
    assert len(tables) >= 5
    for table in tables:
        assert lc.steps_for_path(table) >= PYTHON | CPP, table


@pytest.fixture
def isolated_git(monkeypatch: pytest.MonkeyPatch) -> None:
    """Keep the user's and the system's git configuration out of the git calls."""
    monkeypatch.setenv("GIT_CONFIG_GLOBAL", os.devnull)
    monkeypatch.setenv("GIT_CONFIG_NOSYSTEM", "1")


@pytest.mark.parametrize(
    ("path", "expected"),
    [
        ("second_core_library.hdf5", PYTHON | CPP),
        ("libraries/pilot.h5", PYTHON | CPP),
        ("beavrs/core.py", PYTHON),
        ("dm1_sizing/campaign.py", NONE),
        ("library_writer.py", NONE),
        ("README.md", NONE),
    ],
)
def test_steps_for_submodule_path(path: str, expected: set[str]) -> None:
    assert lc.steps_for_submodule_path(path) == expected


def test_steps_for_changes_always_includes_the_cheap_steps() -> None:
    assert lc.steps_for_changes([], []) == ALWAYS
    assert lc.steps_for_changes(["Planning/x.md"], [("external/s", "dm1_sizing/a.py")]) == ALWAYS
    assert lc.steps_for_changes(["tools/a.py"], [("external/s", "x.hdf5")]) == (
        ALWAYS | PYTHON | CPP - SANITIZERS
    )


def test_a_change_never_selects_the_sanitizers() -> None:
    for path in ("src/a.cpp", "CMakePresets.json", "tools/ci/local_ci.py", "unforeseen.txt"):
        assert not lc.steps_for_changes([path], []) & SANITIZERS
    assert set(_names(lc.select_steps(None))) >= SANITIZERS  # the full local CI has them


def _git_run(cwd: Path, *args: str) -> str:
    command = (
        "git",
        "-c",
        "user.name=Test",
        "-c",
        "user.email=test@example.invalid",
        "-c",
        "protocol.file.allow=always",
        "-c",
        "init.defaultBranch=main",
        *args,
    )
    return subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=True).stdout


def _write(root: Path, path: str, text: str) -> None:
    (root / path).parent.mkdir(parents=True, exist_ok=True)
    (root / path).write_text(text, encoding="utf-8")


def _repository_with_submodule(tmp_path: Path) -> tuple[Path, str, str]:
    """A repository with a submodule at external/sub; returns it, the commit before the
    submodule was added and the commit after."""
    sub = tmp_path / "sub"
    sub.mkdir()
    _git_run(sub, "init", "-q")
    _write(sub, "lib.hdf5", "library\n")
    _write(sub, "dm1_sizing/a.py", "a = 1\n")
    _git_run(sub, "add", ".")
    _git_run(sub, "commit", "-q", "-m", "sub")
    main = tmp_path / "main"
    main.mkdir()
    _git_run(main, "init", "-q")
    _write(main, "src/a.cpp", "int a;\n")
    _write(main, "src/b.cpp", "int b;\n")
    _write(main, "docs/x.md", "x\n")
    _git_run(main, "add", ".")
    _git_run(main, "commit", "-q", "-m", "base")
    before = _git_run(main, "rev-parse", "HEAD").strip()
    _git_run(main, "submodule", "add", "-q", str(sub), "external/sub")
    _git_run(main, "commit", "-q", "-m", "submodule")
    after = _git_run(main, "rev-parse", "HEAD").strip()
    return main, before, after


@pytest.mark.usefixtures("isolated_git")
def test_changed_files_lists_committed_uncommitted_untracked_and_submodule_files(
    tmp_path: Path,
) -> None:
    main, before, rev = _repository_with_submodule(tmp_path)
    _write(main, "src/a.cpp", "int a = 1;\n")
    (main / "app").mkdir()
    _git_run(main, "mv", "src/b.cpp", "app/b.cpp")
    _git_run(main, "commit", "-q", "-am", "committed change and rename")
    _write(main, "docs/x.md", "y\n")
    _write(main, "tools/new.py", "n = 1\n")
    inner = main / "external" / "sub"
    _write(inner, "lib.hdf5", "library 2\n")
    _git_run(inner, "commit", "-q", "-am", "library changed")
    _git_run(main, "commit", "-q", "-am", "pointer moved")
    _write(inner, "dm1_sizing/a.py", "a = 2\n")
    _write(inner, "beavrs/n.py", "n = 1\n")

    paths, inside = lc.changed_files(rev, main)

    assert paths == ["app/b.cpp", "docs/x.md", "src/a.cpp", "src/b.cpp", "tools/new.py"]
    assert inside == [
        ("external/sub", "beavrs/n.py"),
        ("external/sub", "dm1_sizing/a.py"),
        ("external/sub", "lib.hdf5"),
    ]
    new_paths, new_inside = lc.changed_files(before, main)
    assert ".gitmodules" in new_paths
    assert "external/sub" not in new_paths
    assert new_inside == inside


@pytest.mark.usefixtures("isolated_git")
def test_changed_files_refuses_a_submodule_that_is_not_checked_out(tmp_path: Path) -> None:
    main, _before, rev = _repository_with_submodule(tmp_path)
    _git_run(main, "submodule", "deinit", "-q", "--force", "external/sub")
    with pytest.raises(lc.ChangeListError, match="external/sub is not checked out"):
        lc.changed_files(rev, main)


@pytest.mark.usefixtures("isolated_git")
def test_a_submodule_where_rev_had_a_plain_directory_counts_all_its_files(tmp_path: Path) -> None:
    _repository_with_submodule(tmp_path)  # creates the submodule repository tmp_path/sub
    plain = tmp_path / "plain"
    plain.mkdir()
    _git_run(plain, "init", "-q")
    _write(plain, "external/sub/old.txt", "old\n")
    _git_run(plain, "add", ".")
    _git_run(plain, "commit", "-q", "-m", "plain directory")
    rev = _git_run(plain, "rev-parse", "HEAD").strip()
    _git_run(plain, "rm", "-q", "-r", "external/sub")
    _git_run(plain, "commit", "-q", "-m", "directory removed")
    _git_run(plain, "submodule", "add", "-q", str(tmp_path / "sub"), "external/sub")

    paths, inside = lc.changed_files(rev, plain)

    assert "external/sub/old.txt" in paths
    assert inside == [("external/sub", "dm1_sizing/a.py"), ("external/sub", "lib.hdf5")]


def test_changed_since_an_unknown_commit_is_a_usage_error(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit) as excinfo:
        lc.main(["--changed-since", "no-such-commit-anywhere"])
    assert excinfo.value.code == 2
    assert "cannot list the changes since no-such-commit-anywhere" in capsys.readouterr().err


def test_changed_since_and_only_cannot_be_combined(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as excinfo:
        lc.main(["--changed-since", "HEAD", "--only", "pytest"])
    assert excinfo.value.code == 2
    assert "not allowed with argument" in capsys.readouterr().err


def test_changed_since_runs_only_the_concerned_steps_and_never_claims_a_full_pass(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    names = ["toolchain", "pytest", "clang-format"]
    monkeypatch.setattr(lc, "STEPS", [lc.Step(name, lambda: (True, "")) for name in names])

    def changed(rev: str, _root: Path) -> tuple[list[str], list[tuple[str, str]]]:
        assert rev == "abc123"
        return ["Planning/x.md", "tools/a.py"], [("external/s", "dm1_sizing/b.py")]

    monkeypatch.setattr(lc, "changed_files", changed)
    assert lc.main(["--changed-since", "abc123"]) == lc.EXIT_OK
    lines = capsys.readouterr().out.splitlines()
    assert lines[0] == "3 file(s) changed since abc123"
    assert lines[1] == "SKIP clang-format"
    assert lines[2].startswith("PASS toolchain  (")
    assert lines[3].startswith("PASS pytest  (")
    assert lines[4] == "selected steps passed (2 of 3; 1 not run)"


def test_changed_since_names_each_file_that_selects_every_step(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def changed(_rev: str, _root: Path) -> tuple[list[str], list[tuple[str, str]]]:
        return ["manifests/toolchain.txt", "src/a.cpp"], []

    monkeypatch.setattr(lc, "changed_files", changed)
    assert lc.main(["--changed-since", "abc123", "--list"]) == lc.EXIT_OK
    lines = capsys.readouterr().out.splitlines()
    assert lines[:2] == [
        "2 file(s) changed since abc123",
        "    every step but the sanitizers: manifests/toolchain.txt",
    ]
    assert lines[2:] == [name for name in EXPECTED_STEPS if name not in SANITIZERS]
