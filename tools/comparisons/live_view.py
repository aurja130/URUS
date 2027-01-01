# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Transients drawn in a browser while they run.

Every folder below the given ones that holds `progress.tsv`, the progress file of `urus --progress`
(output contract §2a), is one run. The page asks for news every two seconds. A run is `running`
while a program holds its progress file open, else `done` with an `output.h5` beside it, else
`failed`. `marks.json` beside the file, when there, holds points to draw with a column, such as
measured ones: a list of `{"column", "name", "relative", "points": [[time_s, value], ...]}`,
`relative` for values over the column's first.

The page has two groups: *signals*, what the schedules of `problem.h5` beside the file ask for
(problem input contract §9), and *responses*, what the engine answers, from the progress file.

CLI: `python3 -m tools.comparisons.live_view <folder> [<folder> ...] [--port 8123]`; the page is
served to this machine only.
"""

from __future__ import annotations

import argparse
import json
from collections.abc import Sequence
from dataclasses import dataclass, field
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Final, cast
from urllib.parse import parse_qs, urlsplit

import h5py
import numpy as np

PROBLEM_FILE: Final = "problem.h5"
PROGRESS_FILE: Final = "progress.tsv"
MARKS_FILE: Final = "marks.json"
OUTPUT_FILE: Final = "output.h5"
END_FILE: Final = "end_s.txt"
PAGE: Final = Path(__file__).with_name("live_view.html")
MOST_POINTS: Final = 1500


@dataclass(frozen=True)
class Table:
    """The whole lines of a progress file, by column."""

    steps: int
    columns: dict[str, list[float]] = field(default_factory=dict[str, list[float]])


def read_progress(path: Path, most: int = MOST_POINTS) -> Table:
    """The file as far as it is written, thinned to about `most` levels, the last always kept."""
    lines = path.read_text(encoding="utf-8").split("\n")[:-1]  # what follows is not a whole line
    if len(lines) < 2:
        return Table(0)
    rows = lines[1:]
    stride = max(1, -(-len(rows) // most))
    kept = rows[::stride]
    if (len(rows) - 1) % stride:
        kept.append(rows[-1])
    values = zip(*([float(x) for x in row.split("\t")] for row in kept), strict=True)
    names = lines[0].split("\t")
    return Table(len(rows) - 1, dict(zip(names, map(list, values), strict=True)))


type Points = list[tuple[float, float]]  # time in s, value

# Per group of schedules: its title on the page, the dataset of its values, and their factor.
KNOBS: Final = {
    "heat_load": ("Heat load asked for (% of the start)", "fraction", 100.0),
    "steam_demand": ("Steam demand asked for (% of the full steam flow)", "fraction", 100.0),
    "feedwater_temperature": ("Feedwater temperature (K)", "temperature", 1.0),
    "power": ("Power asked for (% of the start)", "fraction", 100.0),
    "flow": ("Core flow asked for (% of the start)", "fraction", 100.0),
    "pressure": ("Pressure change asked for (MPa)", "change", 1.0e-6),
    "boron": ("Boron change asked for (ppm)", "change", 1.0),
    "charging/flow": ("Charging flow (kg/s)", "flow", 1.0),
    "charging/auxiliary_spray": ("Auxiliary spray (% of the charging)", "fraction", 100.0),
    "letdown/flow": ("Letdown asked for, until it is to hold something (kg/s)", "flow", 1.0),
    "letdown/pressure": (
        "Pressure the letdown is to hold, until the next rule (MPa)",
        "pressure",
        1.0e-6,
    ),
    "letdown/water_volume": (
        "Water the letdown is to hold, until the next rule (m³)",
        "water_volume",
        1.0,
    ),
    "charging/boron": ("Boron of the charged water (ppm)", "boron", 1.0),
}
DEVICES: Final = {"heaters": "heaters", "spray": "spray", "relief_valves": "relief valves"}


@dataclass(frozen=True)
class Signal:
    """One plot of what is asked for; between its points a value is linear, after them constant."""

    title: str
    series: list[tuple[str, Points]]


def _knob(group: h5py.Group, values: str, factor: float = 1.0) -> Points:
    def column(name: str) -> list[float]:
        return np.asarray(cast(h5py.Dataset, group[name])[()], dtype=np.float64).tolist()

    return [(t, factor * v) for t, v in zip(column("time"), column(values), strict=True)]


def _together(series: Sequence[tuple[str, Points]]) -> list[tuple[str, Points]]:
    """Equal schedules as one series with all their names."""
    merged: list[tuple[str, Points]] = []
    for points in (points for n, (_, points) in enumerate(series)
                   if points not in [p for _, p in series[:n]]):  # fmt: skip
        merged.append((", ".join(name for name, p in series if p == points), points))
    return merged


def read_signals(problem: Path) -> list[Signal]:
    """The schedules of a problem input; none when it has none or is not there."""
    signals: list[Signal] = []
    if not problem.is_file():
        return signals
    with h5py.File(str(problem), "r") as file:

        def group(path: str) -> h5py.Group | None:
            return cast(h5py.Group, file[path]) if path in file else None

        root = "control_signals/schedules"
        for name, (title, values, factor) in KNOBS.items():
            knob = group(f"{root}/{name}")
            if knob is not None:
                signals.append(Signal(title, [("", _knob(knob, values, factor))]))
        banks = group(f"{root}/rod_banks")
        if banks is not None:
            named: list[tuple[str, Points]] = []
            for index in banks:
                label = cast(h5py.Dataset, file[f"reactor/rod_banks/{index}/name"]).asstr()[()]
                named.append((str(label), _knob(cast(h5py.Group, banks[index]), "position")))
            signals.append(Signal("Rod banks (steps withdrawn)", _together(named)))
        pumps = group(f"{root}/pumps")
        if pumps is not None:
            speeds: list[tuple[str, Points]] = []
            motors: list[tuple[str, Points]] = []
            for name in pumps:
                pump = cast(h5py.Group, pumps[name])
                if "trip_time" in pump:
                    trip = float(np.asarray(cast(h5py.Dataset, pump["trip_time"])[()]))
                    motors.append((name, [(0.0, 1.0), (trip, 1.0), (trip, 0.0)]))
                else:
                    speeds.append((name, _knob(pump, "speed", 100.0)))
            if motors:
                signals.append(Signal("Pump motors (1 on, 0 off)", _together(motors)))
            if speeds:
                signals.append(Signal("Pump speed asked for (% of the start)", _together(speeds)))
        devices = [
            (label, _knob(knob, "fraction", 100.0))
            for name, label in DEVICES.items()
            if (knob := group(f"{root}/pressurizer/{name}")) is not None
        ]
        if devices:
            signals.append(Signal("Pressurizer by hand (% of capacity)", devices))
        valves = group(f"{root}/steam_valves")
        if valves is not None:
            opened = [
                (name, _knob(cast(h5py.Group, valves[name]), "opening", 100.0)) for name in valves
            ]
            signals.append(Signal("Steam valves by hand (% open)", _together(opened)))
    return signals


def open_files() -> set[str]:
    """The files that programs of this user hold open (Linux)."""
    files: set[str] = set()
    for descriptor in Path("/proc").glob("[0-9]*/fd/*"):
        try:
            files.add(str(descriptor.readlink()))
        except OSError:
            continue  # gone meanwhile, or another user's
    return files


def state_of(run: Path, held: set[str]) -> str:
    """`held`: the open files."""
    if str((run / PROGRESS_FILE).resolve()) in held:
        return "running"
    return "done" if (run / OUTPUT_FILE).is_file() else "failed"


def find_runs(folders: Sequence[Path]) -> dict[str, Path]:
    """The runs by name, the one that started last at the end."""
    found = [f.parent for folder in folders for f in folder.glob(f"**/{PROGRESS_FILE}")]
    names = [run.name for run in found]
    named = {
        run.name if names.count(run.name) == 1 else f"{run.parent.name}/{run.name}": run
        for run in found
    }
    started = {name: (run / PROBLEM_FILE) for name, run in named.items()}

    def when(name: str) -> float:
        file = started[name]
        return (file if file.is_file() else named[name] / PROGRESS_FILE).stat().st_mtime

    return {name: named[name] for name in sorted(named, key=when)}


def describe(name: str, run: Path) -> dict[str, Any]:
    """What the page draws of one run."""
    table = read_progress(run / PROGRESS_FILE)
    marks = run / MARKS_FILE
    end = run / END_FILE
    last = table.columns["time"][-1] if table.steps else 0.0
    return {
        "name": name,
        "state": state_of(run, open_files()),
        "steps": table.steps,
        "end": float(end.read_text(encoding="utf-8")) if end.is_file() else last,
        "marks": json.loads(marks.read_text(encoding="utf-8")) if marks.is_file() else [],
        "signals": [vars(signal) for signal in read_signals(run / PROBLEM_FILE)],
        "data": table.columns,
    }


def handler(folders: Sequence[Path]) -> type[BaseHTTPRequestHandler]:
    class Handler(BaseHTTPRequestHandler):
        def _send(self, content: bytes, kind: str, status: int = 200) -> None:
            self.send_response(status)
            self.send_header("Content-Type", f"{kind}; charset=utf-8")
            self.send_header("Content-Length", str(len(content)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(content)

        def do_GET(self) -> None:
            address = urlsplit(self.path)
            runs = find_runs(folders)
            if address.path == "/":
                self._send(PAGE.read_bytes(), "text/html")
            elif address.path == "/runs.json":
                held = open_files()
                listed = [{"name": n, "state": state_of(run, held)} for n, run in runs.items()]
                self._send(json.dumps(listed).encode(), "application/json")
            elif address.path == "/run.json":
                name = parse_qs(address.query).get("name", [""])[0]
                if name in runs:
                    self._send(json.dumps(describe(name, runs[name])).encode(), "application/json")
                else:
                    self._send(b"{}", "application/json", 404)
            else:
                self._send(b"not here", "text/plain", 404)

        def log_message(self, format: str, *args: object) -> None:
            """Quiet: the page asks every two seconds."""

    return Handler


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.comparisons.live_view",
        description="Draw transients in a browser while they run.",
    )
    parser.add_argument("folders", type=Path, nargs="+", help="folders whose runs are drawn")
    parser.add_argument("--port", type=int, default=8123)
    args = parser.parse_args(argv)
    server = ThreadingHTTPServer(("127.0.0.1", args.port), handler(args.folders))
    print(f"http://localhost:{args.port}/", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        server.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
