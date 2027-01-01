# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The live view of transients on made-up progress files."""

from __future__ import annotations

import json
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path
from urllib.request import urlopen

import h5py
import pytest

from tools.comparisons import live_view as lv


def _progress(folder: Path, levels: int, tail: str = "") -> Path:
    folder.mkdir(parents=True)
    rows = "".join(f"{n}\t{100 - n}\n" for n in range(levels))
    path = folder / lv.PROGRESS_FILE
    path.write_text("time\tpower\n" + rows + tail, encoding="utf-8")
    return path


def test_a_line_still_being_written_is_left_out(tmp_path: Path) -> None:
    table = lv.read_progress(_progress(tmp_path / "run", 3, "3\t9"))
    assert table.steps == 2
    assert table.columns == {"time": [0.0, 1.0, 2.0], "power": [100.0, 99.0, 98.0]}
    assert lv.read_progress(_progress(tmp_path / "new", 0)).columns == {}


@pytest.mark.parametrize("levels", [10, 11, 12, 13])
def test_a_long_run_is_thinned_and_keeps_its_ends(tmp_path: Path, levels: int) -> None:
    table = lv.read_progress(_progress(tmp_path / "run", levels), most=4)
    time = table.columns["time"]
    assert table.steps == levels - 1
    assert (time[0], time[-1]) == (0.0, levels - 1.0)
    assert len(time) <= 5
    assert sorted(set(time)) == time


def test_a_run_is_running_while_its_file_is_open(tmp_path: Path) -> None:
    path = _progress(tmp_path / "run", 2)
    with path.open("a", encoding="utf-8"):
        assert lv.state_of(tmp_path / "run", lv.open_files()) == "running"
    assert lv.state_of(tmp_path / "run", lv.open_files()) == "failed"
    (tmp_path / "run" / lv.OUTPUT_FILE).touch()
    assert lv.state_of(tmp_path / "run", lv.open_files()) == "done"


def test_the_signals_are_the_schedules(tmp_path: Path) -> None:
    path = tmp_path / lv.PROBLEM_FILE
    with h5py.File(str(path), "w") as file:
        root = "control_signals/schedules"
        file[f"{root}/heat_load/time"] = [0.0, 10.0]
        file[f"{root}/heat_load/fraction"] = [1.0, 1.1]
        for index, (name, step) in enumerate((("A", 0.0), ("B", 0.0), ("D", 50.0))):
            file[f"reactor/rod_banks/{index}/name"] = name
            file[f"{root}/rod_banks/{index}/time"] = [0.0, 2.0]
            file[f"{root}/rod_banks/{index}/position"] = [228.0, step]
        file[f"{root}/pumps/pump_1/trip_time"] = 1.0
        file[f"{root}/pumps/pump_2/time"] = [0.0]
        file[f"{root}/pumps/pump_2/speed"] = [1.0]
    load, rods, motors, speed = lv.read_signals(path)
    assert load.series == [("", [(0.0, 100.0), (10.0, pytest.approx(110.0))])]
    assert [name for name, _ in rods.series] == ["A, B", "D"]
    assert motors.series == [("pump_1", [(0.0, 1.0), (1.0, 1.0), (1.0, 0.0)])]
    assert speed.series == [("pump_2", [(0.0, 100.0)])]
    assert lv.read_signals(tmp_path / "none.h5") == []


def test_the_steam_signals_are_the_schedules(tmp_path: Path) -> None:
    path = tmp_path / lv.PROBLEM_FILE
    with h5py.File(str(path), "w") as file:
        root = "control_signals/schedules"
        file[f"{root}/steam_demand/time"] = [1.0]
        file[f"{root}/steam_demand/fraction"] = [0.5]
        file[f"{root}/steam_valves/dump/time"] = [3.0]
        file[f"{root}/steam_valves/dump/opening"] = [0.25]
    demand, valves = lv.read_signals(path)
    assert demand.series == [("", [(1.0, 50.0)])]
    assert valves.series == [("dump", [(3.0, 25.0)])]


def test_the_page_and_its_runs_are_served(tmp_path: Path) -> None:
    _progress(tmp_path / "a" / "load", 2)
    _progress(tmp_path / "b" / "load", 5)
    server = ThreadingHTTPServer(("127.0.0.1", 0), lv.handler([tmp_path]))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        base = f"http://127.0.0.1:{server.server_address[1]}"
        assert b"urus, live" in urlopen(base + "/").read()
        names = {run["name"] for run in json.load(urlopen(base + "/runs.json"))}
        assert names == {"a/load", "b/load"}
        run = json.load(urlopen(base + "/run.json?name=b%2Fload"))
        assert (run["steps"], run["end"], run["state"]) == (4, 4.0, "failed")
    finally:
        server.shutdown()
        server.server_close()
