# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The module borders step: a wrong include in a tree fails the step and is named."""

from __future__ import annotations

from pathlib import Path

import pytest

from tools.ci import module_borders as mb


def _tree(root: Path, files: dict[str, str]) -> list[str]:
    for path, text in files.items():
        target = root / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text, encoding="utf-8")
    return sorted(files)


ALLOWED = {
    "src/nts/common/units.hpp": "#include <vector>\n",
    "src/nts/th/closures.cpp": '#include "nts/th/closures.hpp"\n#include "nts/common/units.hpp"\n',
    "src/nts/plant/pump.cpp": '#include "nts/th/if97.hpp"\n#include "nts/plant/pump.hpp"\n',
    "src/nts/couple/pass.cpp": '#include "nts/plant/pump.hpp"\n#include "nts/xs/poisons.hpp"\n',
    "src/nts/io/plant.cpp": '#include <H5Cpp.h>\n#include "nts/plant/pump.hpp"\n',
    "src/nts/xs/poisons.cpp": '#include "nts/io/problem.hpp"\n',
    "app/urus.cpp": '#include "nts/plant/pump.hpp"\n',
    "tests/unit/th/closures_test.cpp": '#include "problem_fixture.hpp"\n',
}


def test_a_tree_within_the_borders_passes(tmp_path: Path) -> None:
    assert mb.check_files(tmp_path, _tree(tmp_path, ALLOWED)) == (7, [])


@pytest.mark.parametrize(
    ("path", "line", "message"),
    [
        ("src/nts/common/a.hpp", '#include "nts/th/if97.hpp"', "common may not include th"),
        ("src/nts/th/a.cpp", '#include "nts/io/problem.hpp"', "th may not include io"),
        ("src/nts/th/a.cpp", '#include "nts/plant/pump.hpp"', "th may not include plant"),
        ("src/nts/th/a.cpp", "#include <nts/xs/poisons.hpp>", "th may not include xs"),
        ("src/nts/plant/a.cpp", '#include "nts/couple/pass.hpp"', "plant may not include couple"),
        ("src/nts/plant/a.cpp", '  #  include "nts/io/problem.hpp"', "plant may not include io"),
        ("src/nts/xs/a.cpp", '#include "nts/plant/pump.hpp"', "xs may not include plant"),
        ("src/nts/kinetics/a.cpp", '#include "nts/plant/p.hpp"', "kinetics may not include plant"),
        ("src/nts/kinetics/a.cpp", "    plant::Pump pump;", "kinetics may not use plant::"),
        ("src/nts/xs/a.cpp", "input.loop_network->components", "xs may not use loop_network"),
        ("src/nts/th/a.cpp", '#include "../io/problem.hpp"', "is not of the form"),
        ("src/nts/th/a.cpp", '#include "nts/th/../io/problem.hpp"', "is not of the form"),
        ("src/nts/plant/a.cpp", "#include <../src/nts/io/problem.hpp>", "is not of the form"),
    ],
)
def test_a_wrong_include_is_named_with_its_line(
    tmp_path: Path, path: str, line: str, message: str
) -> None:
    paths = _tree(tmp_path, {**ALLOWED, path: f"// a comment\n{line}\n"})
    _checked, problems = mb.check_files(tmp_path, paths)
    assert len(problems) == 1
    assert problems[0].startswith(f"{path}:2: ")
    assert message in problems[0]


def test_the_step_fails_on_a_wrong_include(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    paths = _tree(tmp_path, {**ALLOWED, "src/nts/th/a.cpp": '#include "nts/io/problem.hpp"\n'})
    monkeypatch.setattr(mb, "REPO_ROOT", tmp_path)

    def listed(_root: Path) -> list[str]:
        return paths

    monkeypatch.setattr(mb, "repository_files", listed)
    assert mb.main([]) == mb.EXIT_FAILED
    out = capsys.readouterr().out
    assert "src/nts/th/a.cpp:1: th may not include io" in out
    assert "module borders FAILED: 1 lines" in out


def test_a_tree_without_engine_sources_fails(monkeypatch: pytest.MonkeyPatch) -> None:
    def nothing(_root: Path) -> list[str]:
        return ["README.md"]

    monkeypatch.setattr(mb, "repository_files", nothing)
    assert mb.main([]) == mb.EXIT_FAILED


def test_the_repository_keeps_its_borders() -> None:
    checked, problems = mb.check_files(mb.REPO_ROOT, mb.repository_files(mb.REPO_ROOT))
    assert problems == []
    assert checked > 0
