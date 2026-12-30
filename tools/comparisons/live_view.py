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
from typing import Any, Final
from urllib.parse import parse_qs, urlsplit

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


def is_open(path: Path) -> bool:
    """Whether a program of this user holds `path` open (Linux)."""
    wanted = str(path.resolve())
    for descriptor in Path("/proc").glob("[0-9]*/fd/*"):
        try:
            if str(descriptor.readlink()) == wanted:
                return True
        except OSError:
            continue  # gone meanwhile, or another user's
    return False


def state_of(run: Path) -> str:
    if is_open(run / PROGRESS_FILE):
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
    started = {name: (run / "problem.h5") for name, run in named.items()}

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
        "state": state_of(run),
        "steps": table.steps,
        "end": float(end.read_text(encoding="utf-8")) if end.is_file() else last,
        "marks": json.loads(marks.read_text(encoding="utf-8")) if marks.is_file() else [],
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
                listed = [{"name": name, "state": state_of(run)} for name, run in runs.items()]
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
