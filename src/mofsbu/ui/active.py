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
import threading
from pathlib import Path

from mofsbu.config import (
    compute_devices, machine_profile, max_workers, usable_cpus, worker_ceiling,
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
                "note": ("this server runs outside the Slurm queue on this machine: its "
                         "workers share cores with queued jobs, and Slurm cannot see them. "
                         "Start it as a Slurm job, or keep the worker count low")}
    return {"queue": None, "inside": False, "job_id": None, "note": ""}


def compute_state() -> dict[str, object]:
    """What is declared right now, and what could be declared instead.

    `build_workers`/`relax_workers` are how the declared total will actually be divided
    (`runner.plan_workers`).  The page shows it because the division is not something a
    worker count on its own tells you: on a GPU, one of those workers feeds the card and
    the rest build, and a person who sees only "8 workers" cannot tell whether the two
    halves of a run are running at the same time.

    `cpus`/`cpu_source` are the CPUs this process may use (`config.usable_cpus`), and
    `max_workers` the ceiling its launcher set, if any.
    """
    from mofsbu.runner import plan_workers

    cpus, cpu_source = usable_cpus()
    hardware = {"cpu_count": os.cpu_count() or 1, "cpus": cpus, "cpu_source": cpu_source,
                "max_workers": worker_ceiling(), **queue_state()}
    try:
        declared = ",".join(compute_devices())
    except ValueError as exc:
        # A bad MOFSBU_DEVICE must not take the page down with it; say so instead.
        return {"devices": available_devices(), "device": None, "device_error": str(exc),
                "profile": machine_profile(), "workers": max_workers(),
                "build_workers": max_workers(), "relax_workers": 0,
                "worker_note": "device declaration is malformed",
                "oversubscribed": max_workers() > cpus, **hardware}
    pool = plan_workers()
    return {
        "devices": available_devices(),
        "device": declared,
        "device_error": None,
        "profile": machine_profile(),
        "workers": max_workers(),
        "build_workers": pool.build,
        "relax_workers": pool.relax,
        "worker_note": pool.describe(),
        "oversubscribed": pool.total > cpus,
        **hardware,
    }


def declare_compute(device: str | None = None, workers: int | None = None) -> dict[str, object]:
    """Record a device / worker choice for this process.

    Writes the same environment variables the command line and the startup prompt
    write, because `compute_devices()` and `max_workers()` read the environment at
    EXECUTION time and `submit_run` executes on a thread in this very process.  That is
    what makes a page control possible here without a new process model — and also why
    it is process-wide: two runs going at once share one device declaration.  The run
    row records the device each was submitted under, so a stored result never loses it.
    """
    if device is not None:
        device = str(device).strip().lower()
        previous = os.environ.get("MOFSBU_DEVICE")
        os.environ["MOFSBU_DEVICE"] = device
        try:
            compute_devices()                    # shape check, same as the CLI path
        except ValueError:
            if previous is None:
                os.environ.pop("MOFSBU_DEVICE", None)
            else:
                os.environ["MOFSBU_DEVICE"] = previous
            raise
    if workers is not None:
        n = max(1, int(workers))
        ceiling = worker_ceiling()
        if ceiling is not None and n > ceiling:
            raise ValueError(f"this server allows at most {ceiling} worker(s) "
                             f"(MOFSBU_MAX_WORKERS, set where it was started); "
                             f"asked for {n}")
        os.environ["MOFSBU_WORKERS"] = str(n)
        # The profile is what `parallel_enabled()` and the CLI report, so keep the two
        # from disagreeing: asking for more than one worker IS declaring a workstation.
        os.environ["MOFSBU_PROFILE"] = "workstation" if n > 1 else "laptop"
    return compute_state()
