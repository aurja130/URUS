# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Run every local gate, cheapest first; the first failed step fails the run.

Usage (from the repository root)::

    python3 -m tools.ci.local_ci                       run every step
    python3 -m tools.ci.local_ci --list                print the step names and run nothing
    python3 -m tools.ci.local_ci --only pytest         run one step (repeatable)
    python3 -m tools.ci.local_ci --only presets        run the five preset steps
    python3 -m tools.ci.local_ci --changed-since REV   run the steps the changes since REV concern
    python3 -m tools.ci.local_ci --jobs 8              run at most 8 test jobs at once per preset

clang-tidy runs last because it needs the dev-clang compile database that the preset steps
create. Each preset's ctest runs its tests in parallel, as many jobs at once as the machine has
hardware threads (the test presets' job count); ``--jobs N`` passes another count to ctest. A
test that starts worker threads counts them against the jobs (its CTest PROCESSORS).

``--changed-since REV`` lists the files that differ between commit REV and the working tree
(committed, uncommitted and untracked; inside each submodule, the files that differ from the
submodule commit REV pins) and runs the steps they concern (``steps_for_path`` and
``steps_for_submodule_path``): the toolchain, license-header, module-border
and DBC steps always, the Python
steps for Python files and everything under ``tests/``, the clang-format, preset and clang-tidy
steps for C++ and CMake files and the input tools the engine tests run, and every step for the
local CI runner itself and for a file no rule names. It prints how many files changed and each
file that selected every step.

Each step prints one verdict line, ``PASS <name>  (<seconds>s)`` or ``FAIL <name>  (<seconds>s)``.
A failed step is followed by the last 60 lines of its output, indented by four spaces, and the
run stops there. A step left out by ``--only`` or ``--changed-since`` prints ``SKIP <name>``
before the run. When every step ran and passed, the last line reads ``local CI passed (<n>
steps, <seconds>s)``. When steps were left out, it reads ``selected steps passed (<k> of <n>;
<m> not run)`` instead, so a partial run never claims a full pass.

Exit codes: 0 every selected step passed; 1 a step failed; 2 usage error (including a REV or
submodule commit git cannot compare).
"""

from __future__ import annotations

import argparse
import json
import os
import shlex
import subprocess
import sys
import time
from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from functools import partial
from pathlib import Path, PurePosixPath
from typing import cast

from tools.ci import REPO_ROOT, repository_files

EXIT_OK = 0
EXIT_FAILED = 1
FAILURE_TAIL_LINES = 60
PRESETS = ("dev-gcc", "dev-clang", "asan-ubsan-clang", "tsan-clang", "release-gcc")
# Left out of the change selection: they run in the full local CI that closes a milestone.
MILESTONE_PRESETS = ("asan-ubsan-clang", "tsan-clang")
PRESETS_SHORTHAND = "presets"
TIDY_BUILD_DIR = "build/dev-clang"
TIDY_HINT = "rerun cmake --preset dev-clang"
TIDY_UNLISTED_HINT = f"add each to a CMake target, or {TIDY_HINT}"
SOURCE_DIRS = ("src", "tests", "app")
CLANG_FORMAT_SUFFIXES = (".cpp", ".hpp", ".h")
TIDY_SUFFIXES = (".cpp",)

type Command = tuple[str, ...]
type Outcome = tuple[bool, str]


@dataclass(frozen=True)
class Step:
    name: str
    run: Callable[[], Outcome]


@dataclass(frozen=True)
class StepResult:
    name: str
    passed: bool
    seconds: float
    output: str


def run_command(argv: Command) -> Outcome:
    proc = subprocess.run(
        argv,
        cwd=REPO_ROOT,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        errors="replace",
        check=False,
    )
    return proc.returncode == 0, f"$ {shlex.join(argv)}\n{proc.stdout}"


def run_in_order(commands: Sequence[Command]) -> Outcome:
    """Run ``commands`` one after another; stop at the first failure."""
    transcript: list[str] = []
    for argv in commands:
        passed, output = run_command(argv)
        transcript.append(output)
        if not passed:
            return False, "".join(transcript)
    return True, "".join(transcript)


def in_order(*commands: Command) -> Callable[[], Outcome]:
    return partial(run_in_order, commands)


def preset_commands(preset: str, jobs: int | None = None) -> tuple[Command, Command, Command]:
    """Configure, build and test ``preset``; ``jobs`` overrides the test preset's job count."""
    test: Command = ("ctest", "--preset", preset)
    if jobs is not None:
        test = (*test, "--parallel", str(jobs))
    return (
        ("cmake", "--preset", preset),
        ("cmake", "--build", "--preset", preset),
        test,
    )


def preset_step_name(preset: str) -> str:
    return f"preset {preset}"


def _in_source_dirs(path: str, suffixes: tuple[str, ...]) -> bool:
    pure = PurePosixPath(path)
    return pure.suffix in suffixes and len(pure.parts) > 1 and pure.parts[0] in SOURCE_DIRS


def _engine_files(suffixes: tuple[str, ...]) -> list[str]:
    """Files of ours under the engine source directories with one of ``suffixes``."""
    return [path for path in repository_files(REPO_ROOT) if _in_source_dirs(path, suffixes)]


def tidy_sources(entries: Sequence[Mapping[str, str]], repo_root: Path) -> list[str]:
    """Engine translation units listed in a compile database, relative to ``repo_root``."""
    root = repo_root.resolve()
    found: set[str] = set()
    for entry in entries:
        source = Path(entry["directory"], entry["file"]).resolve()
        if not source.is_relative_to(root):
            continue
        relative = source.relative_to(root).as_posix()
        if _in_source_dirs(relative, TIDY_SUFFIXES):
            found.add(relative)
    return sorted(found)


def _tidy_one(source: str) -> Outcome:
    return run_command(("clang-tidy", "-p", TIDY_BUILD_DIR, "--quiet", source))


def clang_format_check() -> Outcome:
    """``clang-format --dry-run -Werror`` over every engine source and header of ours."""
    files = _engine_files(CLANG_FORMAT_SUFFIXES)
    if not files:
        return False, "no C++ source or header under src/, tests/ or app/; nothing was checked"
    return run_command(("clang-format", "--dry-run", "-Werror", *files))


def clang_tidy_check() -> Outcome:
    """``clang-tidy`` over every engine ``.cpp`` of ours, against the dev-clang database."""
    database = REPO_ROOT / TIDY_BUILD_DIR / "compile_commands.json"
    if not database.is_file():
        return False, f"{TIDY_BUILD_DIR}/compile_commands.json is missing; {TIDY_HINT}"
    entries = cast(list[dict[str, str]], json.loads(database.read_text(encoding="utf-8")))
    listed = set(tidy_sources(entries, REPO_ROOT))
    expected = _engine_files(TIDY_SUFFIXES)
    if not expected:
        return False, "no engine .cpp source under src/, tests/ or app/; nothing was checked"
    missing = [path for path in expected if path not in listed]
    if missing:
        names = "".join(f"    {path}\n" for path in missing)
        return False, (
            f"{TIDY_BUILD_DIR}/compile_commands.json lacks {len(missing)} engine source(s):\n"
            f"{names}{TIDY_UNLISTED_HINT}"
        )
    with ThreadPoolExecutor(max_workers=os.cpu_count()) as pool:
        results = list(pool.map(_tidy_one, expected))
    failures = [output.rstrip("\n") + "\n" for passed, output in results if not passed]
    return not failures, "".join(failures)


def build_steps(jobs: int | None = None) -> list[Step]:
    """Every step in run order; ``jobs`` is passed to each preset's ctest (see preset_commands)."""
    return [
        Step("toolchain", in_order(("python3", "-m", "tools.toolchain.check_toolchain"))),
        Step("license-headers", in_order(("python3", "-m", "tools.ci.license_headers"))),
        Step("module-borders", in_order(("python3", "-m", "tools.ci.module_borders"))),
        Step("clang-format", clang_format_check),
        Step("ruff check", in_order(("ruff", "check"))),
        Step("ruff format", in_order(("ruff", "format", "--check"))),
        Step("basedpyright", in_order(("basedpyright",))),
        Step("pytest", in_order(("python3", "-m", "pytest"))),
        Step("dbc", in_order(("python3", "Planning/DBC/check_dbc.py"))),
        *(
            Step(preset_step_name(preset), in_order(*preset_commands(preset, jobs)))
            for preset in PRESETS
        ),
        Step("clang-tidy", clang_tidy_check),
    ]


STEPS: list[Step] = build_steps()

ALWAYS_STEPS = frozenset({"toolchain", "license-headers", "module-borders", "dbc"})
PYTHON_STEPS = frozenset({"ruff check", "ruff format", "basedpyright", "pytest"})
CPP_STEPS = frozenset(
    {"clang-format", *(preset_step_name(preset) for preset in PRESETS), "clang-tidy"}
)
EVERY_STEP = ALWAYS_STEPS | PYTHON_STEPS | CPP_STEPS
NO_CODE_PREFIXES = ("Planning/", "docs/", ".omp/")
NO_CODE_FILES = frozenset({"LICENSE", "README.md"})
CPP_PREFIXES = ("src/", "tests/", "app/", "cmake/")
CPP_FILES = frozenset({"CMakePresets.json", ".clang-format", ".clang-tidy"})
# The local CI's own runner: it defines every step's file selection and these rules.
EVERY_STEP_FILES = frozenset({"tools/__init__.py", "tools/ci/__init__.py", "tools/ci/local_ci.py"})
# Input tools that the engine's code tests run as ``python3 -m tools.inputs.<module>``.
ENGINE_RUN_TOOL_PREFIXES = ("tools/inputs/",)
SUBMODULE_LIBRARY_SUFFIXES = (".h5", ".hdf5")
SUBMODULE_PYTHON_PREFIXES = ("beavrs/",)
GITLINK_MODE = "160000"


def steps_for_path(path: str) -> frozenset[str]:
    """The steps beyond ALWAYS_STEPS that a change to the repository file ``path`` concerns.

    The local CI's runner concerns every step. Python files, ``tools/``, ``pyproject.toml`` and
    everything under ``tests/`` (pytest reads its reference tables and scans its C++ sources)
    concern the Python steps; the engine sources, tests, CMake files, clang configuration and
    the input tools the engine tests run concern the C++ steps; planning and documentation
    concern none. Any other path concerns every step, so an unforeseen file never skips a gate.
    """
    if path in EVERY_STEP_FILES:
        return EVERY_STEP
    pure = PurePosixPath(path)
    steps: set[str] = set()
    if pure.suffix == ".py" or path == "pyproject.toml" or path.startswith(("tools/", "tests/")):
        steps |= PYTHON_STEPS
    if (
        path.startswith(CPP_PREFIXES)
        or path in CPP_FILES
        or pure.name == "CMakeLists.txt"
        or path.startswith(ENGINE_RUN_TOOL_PREFIXES)
    ):
        steps |= CPP_STEPS
    if steps or path.startswith(NO_CODE_PREFIXES) or path in NO_CODE_FILES:
        return frozenset(steps)
    return EVERY_STEP


def steps_for_submodule_path(path: str) -> frozenset[str]:
    """The steps a change to ``path``, relative to its submodule, concerns.

    The engine tests and the input tools read the submodule's nodal libraries, and the input
    tools import its ``beavrs`` package. The rest of a submodule (campaigns, library writers and
    their tests) is outside the local CI and is tested in the submodule itself.
    """
    if PurePosixPath(path).suffix in SUBMODULE_LIBRARY_SUFFIXES:
        return PYTHON_STEPS | CPP_STEPS
    if path.startswith(SUBMODULE_PYTHON_PREFIXES):
        return PYTHON_STEPS
    return frozenset()


def _git(root: Path, *args: str) -> list[str]:
    """The NUL-separated output of ``git args`` run in ``root``; ``args`` must request ``-z``."""
    listing = subprocess.run(
        ("git", *args), cwd=root, capture_output=True, text=True, check=True
    ).stdout
    return [name for name in listing.split("\0") if name]


def _submodules(root: Path) -> list[str]:
    """Paths of the submodules (gitlinks) in the index of the repository at ``root``."""
    submodules: list[str] = []
    for entry in _git(root, "ls-files", "--stage", "-z"):
        info, path = entry.split("\t", 1)
        if info.split(" ", 1)[0] == GITLINK_MODE:
            submodules.append(path)
    return submodules


class ChangeListError(RuntimeError):
    """The changed files cannot be listed (for example, a submodule that is not checked out)."""


def _changed_in_submodule(root: Path, rev: str, submodule: str) -> list[str]:
    """Files of ``submodule`` that differ from the commit ``rev`` pins, relative to it.

    A submodule that ``rev`` does not pin (the path absent or not a gitlink there) is new: every
    file it tracks or has untracked counts as changed. A submodule that is not checked out raises
    ChangeListError, because git run in its empty directory would answer for the enclosing
    repository.
    """
    directory = root / submodule
    if not (directory / ".git").exists():
        msg = f"submodule {submodule} is not checked out; run git submodule update --init"
        raise ChangeListError(msg)
    entries = [entry.split("\t", 1) for entry in _git(root, "ls-tree", "-z", rev, "--", submodule)]
    pinned = next((info.split(" ") for info, path in entries if path == submodule), None)
    if pinned is None or pinned[0] != GITLINK_MODE:
        return sorted(
            _git(directory, "ls-files", "--cached", "--others", "--exclude-standard", "-z")
        )
    changed = _git(directory, "diff", "--name-only", "--no-renames", "-z", pinned[2], "--")
    untracked = _git(directory, "ls-files", "--others", "--exclude-standard", "-z")
    return sorted({*changed, *untracked})


def changed_files(rev: str, root: Path) -> tuple[list[str], list[tuple[str, str]]]:
    """Files that differ between commit ``rev`` and the working tree of the repository at ``root``.

    Returns the repository paths (committed, uncommitted and untracked changes; a deleted or
    renamed file under its old path too) and, per submodule, (submodule, path inside it) pairs.
    Raises ``subprocess.CalledProcessError`` when git cannot resolve or compare a commit.
    """
    subprocess.run(
        ("git", "rev-parse", "--verify", f"{rev}^{{commit}}"),
        cwd=root,
        capture_output=True,
        text=True,
        check=True,
    )
    changed = _git(
        root, "diff", "--name-only", "--no-renames", "--ignore-submodules=all", "-z", rev, "--"
    )
    untracked = _git(root, "ls-files", "--others", "--exclude-standard", "-z")
    paths = sorted({*changed, *untracked})
    inside = [
        (submodule, path)
        for submodule in _submodules(root)
        for path in _changed_in_submodule(root, rev, submodule)
    ]
    return paths, inside


def steps_for_changes(
    paths: Sequence[str], submodule_paths: Sequence[tuple[str, str]]
) -> frozenset[str]:
    """ALWAYS_STEPS and the steps each changed repository and submodule file concerns, but for the
    sanitizer presets, whatever changed: they run at the close of a milestone."""
    steps = set(ALWAYS_STEPS)
    for path in paths:
        steps |= steps_for_path(path)
    for _submodule, path in submodule_paths:
        steps |= steps_for_submodule_path(path)
    return frozenset(steps) - {preset_step_name(preset) for preset in MILESTONE_PRESETS}


def run_step(step: Step) -> StepResult:
    started = time.perf_counter()
    try:
        passed, output = step.run()
    except Exception as exc:
        passed, output = False, f"{type(exc).__name__}: {exc}\n"
    return StepResult(step.name, passed, time.perf_counter() - started, output)


def select_steps(names: list[str] | None, steps: Sequence[Step] | None = None) -> list[Step]:
    """The steps of ``steps`` (default STEPS) that ``names`` selects, in run order."""
    available = list(STEPS if steps is None else steps)
    if names is None:
        return available
    wanted: set[str] = set()
    for name in names:
        if name == PRESETS_SHORTHAND:
            wanted.update(preset_step_name(preset) for preset in PRESETS)
        else:
            wanted.add(name)
    return [step for step in available if step.name in wanted]


def _job_count(text: str) -> int:
    """A job count: ASCII digits only (no sign, spaces or underscores), at least 1."""
    jobs = int(text) if text.isascii() and text.isdigit() else 0
    if jobs < 1:
        msg = f"invalid job count {text!r}: expected a whole number of at least 1"
        raise argparse.ArgumentTypeError(msg)
    return jobs


def run_steps(selected: Sequence[Step], skipped: Sequence[Step]) -> int:
    """Run ``selected`` in order, stopping at the first failure, and report the outcome."""
    for step in skipped:
        print(f"SKIP {step.name}", flush=True)
    started = time.perf_counter()
    for step in selected:
        result = run_step(step)
        verdict = "PASS" if result.passed else "FAIL"
        print(f"{verdict} {result.name}  ({result.seconds:.1f}s)", flush=True)
        if not result.passed:
            for line in result.output.splitlines()[-FAILURE_TAIL_LINES:]:
                print(f"    {line}")
            return EXIT_FAILED
    elapsed = time.perf_counter() - started
    if skipped:
        step_count = len(selected) + len(skipped)
        print(f"selected steps passed ({len(selected)} of {step_count}; {len(skipped)} not run)")
    else:
        print(f"local CI passed ({len(selected)} steps, {elapsed:.1f}s)")
    return EXIT_OK


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.ci.local_ci",
        description="Run the local gates cheapest first; the first failed step fails the run.",
        epilog="exit codes: 0 every selected step passed; 1 a step failed; 2 usage error",
    )
    parser.add_argument("--list", action="store_true", help="print the step names and run nothing")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--only",
        action="append",
        choices=[*(step.name for step in STEPS), PRESETS_SHORTHAND],
        metavar="STEP",
        help="run only this step (repeatable); 'presets' selects the five preset steps",
    )
    selection.add_argument(
        "--changed-since",
        metavar="REV",
        help="run only the steps the files changed since commit REV concern, never the sanitizer "
        "presets, which the full local CI at the close of a milestone runs",
    )
    parser.add_argument(
        "--jobs",
        type=_job_count,
        metavar="N",
        help="test jobs each preset's ctest runs at once (default: the machine's hardware threads)",
    )
    args = parser.parse_args(argv)
    names: list[str] | None = args.only
    rev: str | None = args.changed_since
    if rev is not None:
        try:
            paths, submodule_paths = changed_files(rev, REPO_ROOT)
        except subprocess.CalledProcessError as exc:
            detail = str(exc.stderr).strip() or str(exc)
            parser.error(f"cannot list the changes since {rev}: {detail}")
        except ChangeListError as exc:
            parser.error(f"cannot list the changes since {rev}: {exc}")
        names = sorted(steps_for_changes(paths, submodule_paths))
        print(f"{len(paths) + len(submodule_paths)} file(s) changed since {rev}", flush=True)
        for path in paths:
            if steps_for_path(path) == EVERY_STEP:
                print(f"    every step but the sanitizers: {path}", flush=True)
    jobs: int | None = args.jobs
    steps = STEPS if jobs is None else build_steps(jobs)
    selected = select_steps(names, steps)
    if args.list:
        for step in selected:
            print(step.name)
        return EXIT_OK
    chosen = {step.name for step in selected}
    skipped = [step for step in steps if step.name not in chosen]
    return run_steps(selected, skipped)


if __name__ == "__main__":
    sys.exit(main())
