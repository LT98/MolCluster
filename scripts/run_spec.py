"""Run a build spec.  This is the input interface: edit a spec file, run it.

    python scripts/run_spec.py data/reference/spec_zn_thq.json
    python scripts/run_spec.py my_spec.json --db data/my_run.db --status

The spec is data, so the same file can be run here, queued on the workstation, or
re-run later to reproduce a result.  Nothing about the interface changes when the
execution does — see `mofsbu/runner.py`.

Parallelism is opt-in (ground rule 8).  This machine runs ONE in-process worker unless
you declare it a workstation:

    set MOFSBU_PROFILE=workstation        (windows)
    export MOFSBU_PROFILE=workstation     (linux)
    export MOFSBU_WORKERS=8               (or say exactly how many)

`--execute-run ID` executes a run already planned in `--db` — what a Slurm job submitted
from the builder page runs (D34).  The compute declaration comes from the job's
environment, which the page set from the run's stored snapshot.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mofsbu.config import (                                             # noqa: E402
    data_root, machine_profile, max_workers, quiet_third_party_warnings,
)
from mofsbu.registry import BlobStore, Registry, find                  # noqa: E402
from mofsbu.registry.jobs import iter_tasks                            # noqa: E402
from mofsbu.runner import run                                          # noqa: E402
from mofsbu.spec import BuildSpec                                      # noqa: E402


def main(argv: list[str] | None = None) -> int:
    quiet_third_party_warnings()
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__)
    p.add_argument("spec", type=Path, nargs="?", help="the build spec (JSON)")
    p.add_argument("--db", type=Path, default=data_root() / "runs.db")
    p.add_argument("--store", type=Path, default=data_root() / "store")
    p.add_argument("--workers", type=int, default=None, help="override the worker count")
    p.add_argument("--status", action="store_true", help="list every task and its outcome")
    p.add_argument("--execute-run", type=int, metavar="ID", default=None,
                   help="execute run ID, already planned in --db (a Slurm job from the page)")
    a = p.parse_args(argv)
    if a.execute_run is not None:
        return execute_planned(a.db, a.store, a.execute_run)
    if a.spec is None:
        p.error("give a spec file, or --execute-run ID")

    spec = BuildSpec.load(a.spec)
    print(f"spec {a.spec}  digest {spec.digest[:12]}  degree {spec.degree}")
    print(f"  machine profile: {machine_profile()}  workers: "
          f"{a.workers if a.workers is not None else max_workers()}")

    with Registry(a.db, BlobStore(a.store)) as reg:
        reg.migrate("run_spec")
        summary = run(reg, spec, workers=a.workers)
        print(f"\n  run {summary['run_id']}: {summary['tasks']} tasks -> {summary['counts']}")
        if a.status:
            for task in iter_tasks(reg, summary["run_id"]):
                mark = {"done": "ok  ", "rejected": "no  ", "failed": "FAIL"}.get(
                    task["status"], task["status"])
                first = ((task["error"] or "").strip().splitlines() or [""])[0]
                print(f"    {mark} {task['kind']:8s} #{task['id']:<4d} {first[:90]}")
        print()
        for row in find(reg, limit=200):
            print("   ", row["display_label"])
    return 0 if summary["status"] == "done" else 1


def execute_planned(db: Path, store: Path, run_id: int) -> int:
    """Execute a planned, queued run and close it out.  Exit 0 when it ends `done`."""
    from mofsbu.config import device_note, name_process, usable_cpus
    from mofsbu.registry import relabel_all
    from mofsbu.registry.jobs import CANCELLING, finalise_cancel, finish_run, start_queued
    from mofsbu.runner import execute_run

    with Registry(db, BlobStore(store)) as reg:
        reg.migrate("run_spec --execute-run")
        row = reg.conn.execute("SELECT status, spec_json FROM runs WHERE id=?",
                               (run_id,)).fetchone()
        if row is None:
            print(f"no run {run_id} in {db}")
            return 2
        if not start_queued(reg, run_id):
            if row["status"] == CANCELLING:
                finalise_cancel(reg, run_id)
            print(f"run {run_id} is {row['status']}: nothing to execute")
            return 1
        name_process(f"mofsbu-run:{run_id}")
        cpus, source = usable_cpus()
        print(f"run {run_id}: {device_note()}  workers={max_workers()}  "
              f"cpus={cpus} ({source})", flush=True)
        spec = BuildSpec.from_json(row["spec_json"])
        try:
            execute_run(reg, spec, run_id)
        finally:
            try:
                relabel_all(reg)
                reg.conn.commit()
            except Exception as exc:                               # noqa: BLE001
                reg.conn.rollback()
                print(f"labels not refreshed: {type(exc).__name__}: {exc}")
            status = finish_run(reg, run_id)
            reg.conn.commit()
        print(f"run {run_id}: {status}")
        return 0 if status == "done" else 1


if __name__ == "__main__":
    raise SystemExit(main())
