"""Imported by a spawned child in `test_relax_pipeline.py`: records its environment at import.

Module level on purpose: a child's imports run before its target function, and #102 was a
setting that arrived only once the target ran.
"""
from __future__ import annotations

import os

AT_IMPORT = os.environ.get("MOFSBU_SPAWN_PROBE")


def record(path: str) -> None:
    with open(path, "w") as fh:
        fh.write(str(AT_IMPORT))
