# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Check the module borders: which engine directories may include which.

Usage (from the repository root)::

    python3 -m tools.ci.module_borders

A module is a directory ``src/nts/<module>/``; ``app/`` is the program. The rules:

- ``common`` includes itself alone, ``th`` itself and ``common``, ``plant`` itself, ``th`` and
  ``common`` (``MAY_INCLUDE``);
- ``plant`` is included by itself, ``couple``, ``io`` and the program alone (``INCLUDED_BY``);
- a module that may not include ``plant`` does not name ``plant::`` or ``loop_network`` either: it
  sees the problem input, which holds the loop network;
- every quoted include names its file from ``src/`` as ``"nts/<module>/<file>"``, so that no
  include escapes these rules by a relative path.

The other modules, those of the neutronics, may include each other.

Exit codes: 0 every line is allowed; 1 one is not, or no engine source was found; 2 usage
error.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections.abc import Iterable, Sequence
from pathlib import Path, PurePosixPath

from tools.ci import REPO_ROOT, repository_files

EXIT_OK = 0
EXIT_FAILED = 1
PROGRAM = "app"
CODE_SUFFIXES = (".cpp", ".hpp", ".h")
MAY_INCLUDE = {
    "common": {"common"},
    "th": {"common", "th"},
    "plant": {"common", "th", "plant"},
}
INCLUDED_BY = {"plant": {"plant", "couple", "io", PROGRAM}}
PLANT_NAME = re.compile(r"\b(plant::|loop_network\b)")
INCLUDE = re.compile(r'^\s*#\s*include\s*(["<])([^">]+)[">]')
ENGINE_HEADER = re.compile(r"nts/([a-z_]+)/[a-z0-9_]+\.hpp")


def module_of(path: str) -> str | None:
    """The module of the repository file ``path``; None when it is no engine source."""
    pure = PurePosixPath(path)
    if pure.suffix not in CODE_SUFFIXES:
        return None
    match pure.parts:
        case ("src", "nts", module, _, *_):
            return module
        case ("app", _, *_):
            return PROGRAM
        case _:
            return None


def line_problem(module: str, line: str) -> str | None:
    """Why the source line ``line`` of a file of ``module`` breaks a rule; None when it does not."""
    match = INCLUDE.match(line)
    if match is None:
        named = PLANT_NAME.search(line)
        if named is not None and module not in INCLUDED_BY["plant"]:
            return f"{module} may not use {named.group(1)}"
        return None
    quote, target = match.group(1), match.group(2)
    header = ENGINE_HEADER.fullmatch(target)
    if header is None:
        if quote == '"' or target.startswith("nts/") or ".." in PurePosixPath(target).parts:
            return f'include "{target}" is not of the form "nts/<module>/<file>.hpp"'
        return None
    included = header.group(1)
    allowed = MAY_INCLUDE.get(module)
    if allowed is not None and included not in allowed:
        return f'{module} may not include {included} ("{target}")'
    users = INCLUDED_BY.get(included)
    if users is not None and module not in users:
        return f'{module} may not include {included} ("{target}")'
    return None


def check_files(root: Path, paths: Iterable[str]) -> tuple[int, list[str]]:
    """The number of engine sources among ``paths`` under ``root``, and the broken rules."""
    checked = 0
    problems: list[str] = []
    for path in paths:
        module = module_of(path)
        if module is None:
            continue
        checked += 1
        text = (root / path).read_text(encoding="utf-8")
        for number, line in enumerate(text.splitlines(), start=1):
            problem = line_problem(module, line)
            if problem is not None:
                problems.append(f"{path}:{number}: {problem}")
    return checked, problems


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.ci.module_borders",
        description="Check which engine modules include which.",
        epilog=(
            "exit codes: 0 every include is allowed, 1 one is not or no source was found, "
            "2 usage error"
        ),
    )
    parser.parse_args(argv)
    checked, problems = check_files(REPO_ROOT, repository_files(REPO_ROOT))
    for problem in problems:
        print(problem)
    if problems:
        print(f"module borders FAILED: {len(problems)} lines")
        return EXIT_FAILED
    if checked == 0:
        print("module borders FAILED: no engine source found; nothing was checked")
        return EXIT_FAILED
    print(f"module borders passed ({checked} files)")
    return EXIT_OK


if __name__ == "__main__":
    sys.exit(main())
