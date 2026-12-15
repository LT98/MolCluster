"""A run executed as a Slurm job (D34).

The server plans the run; `scripts/run_spec.py --execute-run ID` executes it inside an
`sbatch` allocation, with the run's compute snapshot as its environment, so its workers are
sized from the allocation (`config.usable_cpus`) and the queue sees one job per run,
named `mofsbu-run:ID`.

Every call to the queue goes through `_run`, so tests replace one function, and every one
has a timeout: a queue that does not answer must not hang the page.
"""
from __future__ import annotations

import os
import re
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from mofsbu._types import MofsbuError
from mofsbu.config import COMPUTE_KEYS, REPO_ROOT

TIMEOUT = 10.0
#: The partitions a server may offer, comma-separated; set by whoever starts it. Unset = all.
PARTITIONS_ENV = "MOFSBU_SLURM_PARTITIONS"


class SlurmError(MofsbuError):
    """The queue refused, or could not be asked."""


def _run(argv: list[str], *, env: dict[str, str] | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(argv, capture_output=True, text=True, timeout=TIMEOUT, env=env,
                          check=False)


def available() -> bool:
    """A queue this process can submit to: `sbatch` and `squeue` on PATH."""
    return bool(shutil.which("sbatch") and shutil.which("squeue"))


def inside_job() -> str | None:
    return os.environ.get("SLURM_JOB_ID") or None


def allowed_partitions() -> list[str] | None:
    names = [p.strip() for p in os.environ.get(PARTITIONS_ENV, "").split(",") if p.strip()]
    return names or None


def partitions() -> list[dict[str, Any]]:
    """The partitions this server offers: name, default flag, time limit, state."""
    r = _run(["sinfo", "-h", "-o", "%P|%l|%a|%c|%D"])
    if r.returncode != 0:
        raise SlurmError(f"sinfo failed: {(r.stderr or r.stdout).strip()}")
    allowed = allowed_partitions()
    out, seen = [], set()
    for line in r.stdout.splitlines():
        name, limit, avail, cpus, nodes = (line.split("|") + [""] * 5)[:5]
        default = name.endswith("*")
        name = name.rstrip("*")
        if not name or name in seen or (allowed and name not in allowed):
            continue
        seen.add(name)
        out.append({"name": name, "default": default, "time_limit": limit,
                    "up": avail == "up", "cpus_per_node": cpus, "nodes": nodes})
    return out


def node_state() -> dict[str, Any]:
    """CPUs allocated and total, and whether any node declares GPUs as GRES."""
    r = _run(["scontrol", "show", "node", "-o"])
    if r.returncode != 0:
        raise SlurmError(f"scontrol failed: {(r.stderr or r.stdout).strip()}")
    alloc = total = 0
    gres: list[str] = []
    for line in r.stdout.splitlines():
        fields = dict(re.findall(r"(\w+)=(\S+)", line))
        alloc += int(fields.get("CPUAlloc", 0) or 0)
        total += int(fields.get("CPUEfctv", fields.get("CPUTot", 0)) or 0)
        g = fields.get("Gres", "(null)")
        if g and g != "(null)" and "gpu" in g:
            gres.append(g)
    return {"cpu_alloc": alloc, "cpu_total": total, "gpu_gres": gres}


#: job id -> (monotonic time, answer); the run pages poll, and squeue is a subprocess.
_JOB_CACHE: dict[str, tuple[float, dict[str, Any]]] = {}
JOB_CACHE_SECONDS = 5.0


def job_state(job_id: str | None, *, fresh: bool = False) -> dict[str, Any]:
    """`{"state": PENDING|RUNNING|…, "reason": …}`; state None = not in the queue any more,
    "unknown" = the queue could not be asked (a caller that sweeps treats that as live).
    Cached for a few seconds unless `fresh`."""
    import time

    if not job_id:
        return {"state": None, "reason": "no job"}
    hit = _JOB_CACHE.get(str(job_id))
    if hit and not fresh and time.monotonic() - hit[0] < JOB_CACHE_SECONDS:
        return hit[1]
    answer = _job_state(str(job_id))
    _JOB_CACHE[str(job_id)] = (time.monotonic(), answer)
    return answer


def _job_state(job_id: str) -> dict[str, Any]:
    try:
        r = _run(["squeue", "-h", "-j", str(job_id), "-o", "%T|%r"])
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {"state": "unknown", "reason": f"squeue: {exc}"}
    if r.returncode != 0:
        if "invalid job id" in (r.stderr or "").lower():
            return {"state": None, "reason": "the job has left the queue"}
        return {"state": "unknown", "reason": (r.stderr or r.stdout).strip()}
    line = r.stdout.strip().splitlines()
    if not line:
        return {"state": None, "reason": "the job has left the queue"}
    state, _, reason = line[0].partition("|")
    return {"state": state, "reason": reason}


@dataclass(frozen=True)
class JobRequest:
    partition: str | None = None
    cpus: int = 1
    mem_gb: float | None = None
    time: str | None = None           # Slurm time format; None = the partition's limit
    gpus: int = 0                      # cards the run declares, for GRES or the note


def job_environment(snapshot: dict[str, str], *, gres: bool,
                    base: dict[str, str] | None = None) -> dict[str, str]:
    """The job's environment: this process's, less its compute keys, plus the run's.

    Without GRES the declared cards are exported as `CUDA_VISIBLE_DEVICES` (mapped through
    this server's own mask, so `cuda:0` here is the same card in the job) and renumbered
    from 0; with GRES Slurm sets the mask and the run sees its cards as 0..n-1.
    """
    env = {k: v for k, v in (base if base is not None else os.environ).items()
           if k not in COMPUTE_KEYS}
    env.update(snapshot)
    devices = [d.strip() for d in snapshot.get("MOFSBU_DEVICE", "cpu").split(",")]
    cards = [d for d in devices if re.fullmatch(r"cuda(?::\d+)?", d)]
    if cards:
        if gres:
            env.pop("CUDA_VISIBLE_DEVICES", None)
        else:
            mask = [c.strip() for c in env.get("CUDA_VISIBLE_DEVICES", "").split(",")
                    if c.strip()]
            idx = [c.partition(":")[2] or "0" for c in cards]
            physical = [mask[int(i)] if mask else i for i in idx]
            env["CUDA_VISIBLE_DEVICES"] = ",".join(physical)
        env["MOFSBU_DEVICE"] = ("cuda" if len(cards) == 1
                                else ",".join(f"cuda:{i}" for i in range(len(cards))))
    env["PYTHONUNBUFFERED"] = "1"
    return env


def submit_planned(reg: Any, db: Path, store: Path, run_id: int, snapshot: dict[str, str],
                   req: JobRequest) -> dict[str, Any]:
    """Hand a planned run to Slurm and mark it queued; a refusal closes it as cancelled
    (resumable) and is raised.  Shared by the page and `run_spec.py --slurm`."""
    from mofsbu.registry.jobs import finalise_cancel, queue_run, record_compute

    record_compute(reg, run_id, snapshot)
    try:
        executor = submit(run_id, db, store, snapshot, req, log_dir=db.parent / "slurm")
    except SlurmError:
        finalise_cancel(reg, run_id)
        raise
    queue_run(reg, run_id, executor)
    return executor


def submit(run_id: int, db: Path, store: Path, snapshot: dict[str, str],
           req: JobRequest, *, log_dir: Path) -> dict[str, Any]:
    """Submit the run; return what `runs.executor_json` records."""
    if not available():
        raise SlurmError("Slurm is not available here (no sbatch/squeue on PATH)")
    allowed = allowed_partitions()
    if allowed and req.partition not in allowed:
        raise SlurmError(f"partition {req.partition!r} is not one this server offers "
                         f"({', '.join(allowed)})")
    gres = bool(node_state()["gpu_gres"]) if req.gpus else False
    log_dir.mkdir(parents=True, exist_ok=True)
    out = log_dir / f"run-{run_id}-%j.out"
    cmd = " ".join(shlex.quote(str(x)) for x in [
        sys.executable, REPO_ROOT / "scripts" / "run_spec.py", "--execute-run", run_id,
        "--db", db, "--store", store])
    argv = ["sbatch", "--parsable", "-J", f"mofsbu-run:{run_id}", "-N", "1", "-n", "1",
            "-c", str(max(1, int(req.cpus))), "-o", str(out), "--export=ALL"]
    if req.partition:
        argv += ["-p", req.partition]
    if req.mem_gb:
        argv += [f"--mem={max(1, int(round(req.mem_gb * 1024)))}M"]
    if req.time:
        argv += ["-t", req.time]
    if gres and req.gpus:
        argv += [f"--gres=gpu:{int(req.gpus)}"]
    argv += ["--wrap", cmd]
    env = job_environment(snapshot, gres=gres)
    r = _run(argv, env=env)
    if r.returncode != 0:
        raise SlurmError(f"sbatch refused the run: {(r.stderr or r.stdout).strip()}")
    job_id = r.stdout.strip().split(";")[0]
    if not job_id.isdigit():
        raise SlurmError(f"sbatch answered {r.stdout.strip()!r}, not a job id")
    return {"kind": "slurm", "job_id": job_id, "partition": req.partition,
            "cpus": int(req.cpus), "mem_gb": req.mem_gb, "time": req.time,
            "gpus": int(req.gpus), "gpu_enforced": gres,
            "cuda_visible_devices": None if gres else env.get("CUDA_VISIBLE_DEVICES"),
            "log": str(out)}


def cancel(job_id: str) -> None:
    r = _run(["scancel", str(job_id)])
    if r.returncode != 0:
        raise SlurmError(f"scancel {job_id} failed: {(r.stderr or r.stdout).strip()}")
