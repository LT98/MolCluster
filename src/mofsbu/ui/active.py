"""Which registry the running server is pointed at, and which device it will use.

Both used to be decided once, on the command line, and then baked into the process:
``create_app(db, store)`` closed over a path and ``confirm_compute_settings()`` asked
about CUDA at startup.  That put two ordinary choices behind a shell, which is the one
tool most of the people using this page do not have.

The holder below is the smallest thing that makes them changeable at runtime without
inventing a new process model:

* **One mutable path, read at request time.**  The viewer, the builder and the run
  inspector all ask this object where the registry is, so switching it moves all three
  together.  A page that showed runs from one database and structures from another
  would be worse than no switch at all.
* **Read-only stays read-only.**  This object holds a *path*, never a connection.  The
  viewer keeps opening its own ``mode=ro`` connections from it (`ui/app.py`) and the
  builder keeps opening its own writable ones (`ui/builder.py`).  Switching the path
  does not widen anybody's access.
* **A run keeps the database it was submitted against.**  `submit_run` snapshots
  ``path`` before starting its thread, so switching mid-run cannot redirect a build
  that is already executing into a different file.

The device follows ground rule 9 unchanged: **declared, never detected.**  Listing the
GPUs a machine has and letting a person pick one is still a declaration; defaulting to
CUDA because a card exists is not, and is exactly what the startup prompt was added to
prevent.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import threading
import time
from contextlib import contextmanager
from pathlib import Path

from mofsbu.config import (
    COMPUTE_KEYS,
    compute_devices,
    machine_profile,
    max_workers,
    relax_workers,
    usable_cpus,
    worker_ceiling,
)


class ActiveDatabase:
    """The registry path the whole app currently points at."""

    def __init__(self, path: Path | str) -> None:
        self._path = Path(path)
        self._lock = threading.Lock()

    @property
    def path(self) -> Path:
        # Reading a reference is atomic under the GIL; the lock exists for the swap.
        return self._path

    def switch(self, path: Path | str) -> Path:
        with self._lock:
            self._path = Path(path)
        return self._path

    def __fspath__(self) -> str:                       # so Path(active) just works
        return str(self._path)

    def __str__(self) -> str:
        return str(self._path)


def _validate_name(name: str) -> str:
    """A database name is a path COMPONENT, not a path.

    Same rule `save_spec` applies to spec filenames, for the same reason: the value
    arrives from a browser and is about to be joined onto the data root.
    """
    name = (name or "").strip()
    if not name:
        raise ValueError("give the database a name")
    if "/" in name or "\\" in name or ".." in name or name.startswith("."):
        raise ValueError(f"{name!r} must be a plain file name, not a path")
    if not name.endswith(".db"):
        name += ".db"
    stem = name[:-3]
    if not stem or not all(c.isalnum() or c in "-_." for c in stem):
        raise ValueError(f"{name!r}: use letters, digits, '-', '_' and '.' only")
    return name


def available_devices() -> list[dict[str, object]]:
    """Devices this machine could be told to use — enumerated, never chosen.

    ``cpu`` is always present and always first.  Everything else is reported only if
    torch is installed AND can see it, with the card's own name attached, because
    "cuda:1" on a two-GPU workstation is not a self-explanatory string.  A machine with
    no torch reports cpu alone rather than offering a device that would fail at the
    first structure of an hour-long run.
    """
    devices: list[dict[str, object]] = [
        {"id": "cpu", "label": "CPU", "note": "always available"},
    ]
    try:
        import torch
    except Exception:                                                    # noqa: BLE001
        devices[0]["note"] = "torch is not installed, so the ML rung cannot run at all"
        return devices
    try:
        if torch.cuda.is_available():
            for i in range(torch.cuda.device_count()):
                try:
                    name = torch.cuda.get_device_name(i)
                except Exception:                                        # noqa: BLE001
                    name = "CUDA device"
                devices.append({"id": f"cuda:{i}", "label": f"{name} (cuda:{i})",
                                "note": "NVIDIA GPU"})
            cards = [d["id"] for d in devices if str(d["id"]).startswith("cuda:")]
            if len(cards) > 1:
                devices.append({"id": ",".join(cards), "label": f"All {len(cards)} GPUs",
                                "note": "one relax worker per card"})
    except Exception:                                                    # noqa: BLE001
        pass
    try:
        if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
            devices.append({"id": "mps", "label": "Apple GPU (mps)", "note": "Metal"})
    except Exception:                                                    # noqa: BLE001
        pass
    return devices


def queue_state() -> dict[str, object]:
    """Whether this server runs inside a Slurm job, outside one, or where there is no queue.

    Outside the queue on a machine that has one, the workers take cores Slurm has handed
    to queued jobs and Slurm cannot see them (#103), so the page says so.  Read from the
    environment and PATH only: no call to the queue, so it costs nothing per request.
    """
    job = os.environ.get("SLURM_JOB_ID")
    if job:
        return {"queue": "slurm", "inside": True, "job_id": job,
                "note": f"inside Slurm job {job}: workers are confined to its CPUs"}
    if shutil.which("sbatch"):
        return {"queue": "slurm", "inside": False, "job_id": None,
                "note": ("this server runs outside the Slurm queue on this machine: a run "
                         "it executes itself shares cores with queued jobs, and Slurm "
                         "cannot see it. Choose 'a Slurm job' under where it runs")}
    return {"queue": None, "inside": False, "job_id": None, "note": ""}

# ── the compute declaration, and who owns the environment while a run executes (D34) ──
#
# The page's declaration lives in this process's environment, because `config` reads it
# there.  While a run executes in this server it owns those keys instead: its stored
# snapshot is applied for its length, and a declaration made on the page meanwhile is held
# here and applied when it ends, so it reaches the next run and never one already going.

_KEEP = object()
_OWNER = threading.RLock()
_held: dict[str, str | None] | None = None


def executing() -> bool:
    """Whether a run in this server owns the compute environment right now."""
    return _held is not None


def declared_environ() -> dict[str, str]:
    """This process's environment with the page's declaration as it stands: what the next
    run submitted from this server would execute under."""
    env = dict(os.environ)
    with _OWNER:
        held = dict(_held) if _held is not None else None
    for key, value in (held or {}).items():
        if value is None:
            env.pop(key, None)
        else:
            env[key] = value
    return env


def compute_snapshot(env: dict[str, str] | None = None) -> dict[str, str]:
    """The compute keys a run stores and executes under: only those that are set."""
    env = declared_environ() if env is None else env
    return {k: env[k] for k in COMPUTE_KEYS if env.get(k)}


@contextmanager
def run_owns_environment(snapshot: dict[str, str]):
    """Apply a run's snapshot to this process for the length of the block, then restore
    the page's declaration — including anything declared while the run executed."""
    global _held
    with _OWNER:
        if _held is not None:
            raise RuntimeError("a run already owns this server's compute environment")
        _held = {k: os.environ.get(k) for k in COMPUTE_KEYS}
        for key in COMPUTE_KEYS:
            os.environ.pop(key, None)
        os.environ.update({k: v for k, v in snapshot.items() if k in COMPUTE_KEYS})
    try:
        yield
    finally:
        with _OWNER:
            for key in COMPUTE_KEYS:
                os.environ.pop(key, None)
            for key, value in (_held or {}).items():
                if value is not None:
                    os.environ[key] = value
            _held = None


def _cached(name: str, seconds: float, compute):
    """A small TTL cache for answers that cost a subprocess (nvidia-smi, the queue)."""
    now = time.monotonic()
    hit = _CACHE.get(name)
    if hit and now - hit[0] < seconds:
        return hit[1]
    value = compute()
    _CACHE[name] = (now, value)
    return value


_CACHE: dict[str, tuple[float, object]] = {}


def gpu_usage() -> list[dict[str, object]]:
    """Every card on the machine — memory, load, and what is running on it — read with
    nvidia-smi, so it costs this server no CUDA context.  `device` is the name this server
    uses for the card (`cuda:i` through its own mask), or None where the card is masked.

    Information for a person assigning hardware by hand; nothing here chooses a card.
    """
    def read() -> list[dict[str, object]]:
        smi = shutil.which("nvidia-smi")
        if not smi:
            return []
        try:
            cards = subprocess.run(
                [smi, "--query-gpu=index,uuid,name,memory.used,memory.total,utilization.gpu",
                 "--format=csv,noheader,nounits"],
                capture_output=True, text=True, timeout=5, check=False).stdout
            apps = subprocess.run(
                [smi, "--query-compute-apps=gpu_uuid,pid,used_memory",
                 "--format=csv,noheader,nounits"],
                capture_output=True, text=True, timeout=5, check=False).stdout
        except (OSError, subprocess.TimeoutExpired):
            return []
        mask = [c.strip() for c in os.environ.get("CUDA_VISIBLE_DEVICES", "").split(",")
                if c.strip()] if "CUDA_VISIBLE_DEVICES" in os.environ else None
        procs: dict[str, list[dict[str, object]]] = {}
        for line in apps.splitlines():
            parts = [p.strip() for p in line.split(",")]
            if len(parts) < 3 or not parts[1].isdigit():
                continue
            try:
                with open(f"/proc/{parts[1]}/comm") as f:
                    name = f.read().strip()
            except OSError:
                name = "?"
            mem = float(parts[2]) / 1024 if parts[2].replace(".", "").isdigit() else None
            procs.setdefault(parts[0], []).append({"pid": int(parts[1]), "name": name,
                                                   "mem_gib": mem})
        out = []
        for line in cards.splitlines():
            parts = [p.strip() for p in line.split(",")]
            if len(parts) < 6:
                continue
            index, uuid, name, used, total, util = parts[:6]
            if mask is None:
                device = f"cuda:{index}"
            else:
                device = next((f"cuda:{i}" for i, m in enumerate(mask)
                               if m in (index, uuid)), None)
            out.append({"index": int(index), "device": device, "name": name,
                        "mem_used_gib": round(float(used) / 1024, 1),
                        "mem_total_gib": round(float(total) / 1024, 1),
                        "util": int(util) if util.isdigit() else None,
                        "processes": procs.get(uuid, [])})
        return out

    return _cached("gpus", 5.0, read)


def slurm_state() -> dict[str, object]:
    """What the Slurm queue offers this server: partitions, CPU load, GPU scheduling."""
    from mofsbu import slurm

    def read() -> dict[str, object]:
        if not slurm.available():
            return {"available": False}
        out: dict[str, object] = {"available": True, "inside": slurm.inside_job(),
                                  "recommended": not slurm.inside_job()}
        try:
            out["partitions"] = slurm.partitions()
            out.update(slurm.node_state())
        except (slurm.SlurmError, OSError, subprocess.TimeoutExpired) as exc:
            out["error"] = str(exc)
        out["gpu_note"] = ("Slurm schedules the cards (GRES): a job gets the number it asks "
                           "for" if out.get("gpu_gres") else
                           "Slurm does not schedule cards here: the card you choose is "
                           "exported to the job and not enforced, so check it is free")
        return out

    return _cached("slurm", 10.0, read)


def compute_state() -> dict[str, object]:
    """The declaration the next run will execute under, and what could be declared instead.

    `build_workers`/`relax_workers` are how the declared total will actually be divided
    (`runner.plan_workers`).  The page shows it because the division is not something a
    worker count on its own tells you: on a GPU, one of those workers feeds the card and
    the rest build, and a person who sees only "8 workers" cannot tell whether the two
    halves of a run are running at the same time.

    `cpus`/`cpu_source` are the CPUs this process may use (`config.usable_cpus`), and
    `max_workers` the ceiling its launcher set, if any.  `executing` says a run in this
    server owns the environment; what is shown is then what the NEXT run gets (D34).
    """
    from mofsbu.runner import plan_workers

    env = declared_environ()
    cpus, cpu_source = usable_cpus()
    auto_env = {k: v for k, v in env.items() if k != "MOFSBU_RELAX_WORKERS"}
    hardware = {"cpu_count": os.cpu_count() or 1, "cpus": cpus, "cpu_source": cpu_source,
                "max_workers": worker_ceiling(env), **queue_state(),
                "executing": executing(),
                "running_compute": compute_snapshot(dict(os.environ)) if executing() else None,
                "relax_workers_declared": env.get("MOFSBU_RELAX_WORKERS") or None,
                "min_free_ram_gib": env.get("MOFSBU_MIN_FREE_RAM_GIB") or None,
                "min_free_vram_gib": env.get("MOFSBU_MIN_FREE_VRAM_GIB") or None,
                "relax_max_tasks": env.get("MOFSBU_RELAX_MAX_TASKS") or None,
                "cards": gpu_usage(), "slurm": slurm_state()}
    try:
        declared = ",".join(compute_devices(env))
    except ValueError as exc:
        # A bad MOFSBU_DEVICE must not take the page down with it; say so instead.
        return {"devices": available_devices(), "device": None, "device_error": str(exc),
                "profile": machine_profile(env), "workers": max_workers(env),
                "build_workers": max_workers(env), "relax_workers": 0,
                "relax_workers_auto": 0, "worker_note": "device declaration is malformed",
                "oversubscribed": max_workers(env) > cpus, **hardware}
    pool = plan_workers(env=env)
    return {
        "devices": available_devices(),
        "device": declared,
        "device_error": None,
        "profile": machine_profile(env),
        "workers": max_workers(env),
        "build_workers": pool.build,
        "relax_workers": pool.relax,
        "relax_workers_auto": relax_workers(auto_env),
        "worker_note": pool.describe(),
        "oversubscribed": pool.total > cpus,
        **hardware,
    }


def _blank(value: object) -> bool:
    return value is None or (isinstance(value, str) and not value.strip())


def declare_compute(device: str | None = None, workers: int | None = None, *,
                    relax_workers: object = _KEEP, min_free_ram_gib: object = _KEEP,
                    min_free_vram_gib: object = _KEEP,
                    relax_max_tasks: object = _KEEP) -> dict[str, object]:
    """Record a compute declaration for the next run from this server.

    Writes the same environment variables the command line writes, because `config` reads
    them there.  The four keyword fields take None or "" for "unset" (automatic / no
    floor / never restart) and are left alone when not passed.  The whole declaration is
    checked before any of it is applied, so a refused value changes nothing.  While a run
    owns the environment, the declaration is held and applied when it ends (D34).
    """
    changes: dict[str, str | None] = {}
    if device is not None:
        changes["MOFSBU_DEVICE"] = str(device).strip().lower()
    if workers is not None:
        n = max(1, int(workers))
        ceiling = worker_ceiling()
        if ceiling is not None and n > ceiling:
            raise ValueError(f"this server allows at most {ceiling} worker(s) "
                             f"(MOFSBU_MAX_WORKERS, set where it was started); "
                             f"asked for {n}")
        changes["MOFSBU_WORKERS"] = str(n)
        # Asking for more than one worker IS declaring a workstation; the profile is what
        # `parallel_enabled()` and the CLI report, so the two must not disagree.
        changes["MOFSBU_PROFILE"] = "workstation" if n > 1 else "laptop"
    if relax_workers is not _KEEP:
        changes["MOFSBU_RELAX_WORKERS"] = (None if _blank(relax_workers)
                                           else str(int(relax_workers)))
    if min_free_ram_gib is not _KEEP:
        changes["MOFSBU_MIN_FREE_RAM_GIB"] = (None if _blank(min_free_ram_gib)
                                              else str(float(min_free_ram_gib)))
    if min_free_vram_gib is not _KEEP:
        changes["MOFSBU_MIN_FREE_VRAM_GIB"] = (None if _blank(min_free_vram_gib)
                                               else str(float(min_free_vram_gib)))
    if relax_max_tasks is not _KEEP:
        changes["MOFSBU_RELAX_MAX_TASKS"] = (None if _blank(relax_max_tasks)
                                             or int(relax_max_tasks) == 0
                                             else str(int(relax_max_tasks)))

    candidate = declared_environ()
    for key, value in changes.items():
        if value is None:
            candidate.pop(key, None)
        else:
            candidate[key] = value
    from mofsbu import config

    config.compute_devices(candidate)              # shape checks, same as the CLI path
    if int(candidate.get("MOFSBU_RELAX_WORKERS") or 0) < 0:
        raise ValueError("relax workers must be 0 (no split) or more")
    config.min_free_ram_gib(candidate)
    config.min_free_vram_gib(candidate)
    if (config.relax_max_tasks(candidate) or 0) < 0:
        raise ValueError("a relax worker's task limit must be 0 (never restart) or more")

    with _OWNER:
        target: dict = _held if _held is not None else os.environ   # type: ignore[assignment]
        for key, value in changes.items():
            if _held is not None:
                target[key] = value
            elif value is None:
                target.pop(key, None)
            else:
                target[key] = value
    return compute_state()
