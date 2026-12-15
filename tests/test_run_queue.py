"""Who executes a run, and on what (D34).

A run stores its compute declaration and executes under it; this server executes one run
at a time, first come first served; a run can instead be handed to Slurm as a job.
Planning and execution are stubbed: what is tested is who runs what, when, under which
settings — not the chemistry.
"""
from __future__ import annotations

import json
import os
import socket
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from mofsbu import slurm  # noqa: E402
from mofsbu.registry import BlobStore, Registry  # noqa: E402
from mofsbu.registry.jobs import (  # noqa: E402
    add_task,
    create_run,
    queue_run,
    run_compute,
    run_executor,
    run_liveness,
    sweep_interrupted,
)
from mofsbu.spec import BuildSpec, MetalSpec, MoleculeSpec  # noqa: E402
from mofsbu.ui.active import ActiveDatabase  # noqa: E402
from mofsbu.ui.app import create_app  # noqa: E402

THQ = "OC1=C(O)C(=O)C(O)=C(O)C1=O"
SPEC = {"spec_version": 7,
        "molecules": [{"name": "THQ", "smiles": THQ, "max_deprotonations": 1}],
        "metals": [{"symbol": "Ni", "oxidation_state": 2, "spin_class": "hs"}],
        "coordination": "6", "ligands_per_metal": "1", "binding": ["chelate"],
        "run_mode": "construct"}


@pytest.fixture
def db(tmp_path, monkeypatch):
    monkeypatch.setenv("MOFSBU_DATA", str(tmp_path))
    for name in ("MOFSBU_DEVICE", "MOFSBU_RELAX_WORKERS", "MOFSBU_MIN_FREE_RAM_GIB",
                 "MOFSBU_MIN_FREE_VRAM_GIB", "MOFSBU_RELAX_MAX_TASKS",
                 "CUDA_VISIBLE_DEVICES", "SLURM_JOB_ID", "MOFSBU_SLURM_PARTITIONS"):
        monkeypatch.setenv(name, "x")
        monkeypatch.delenv(name)
    path, store = tmp_path / "q.db", tmp_path / "store"
    with Registry(path, BlobStore(store)) as reg:
        reg.migrate("test")
    return path, store


@pytest.fixture
def stub_plan(monkeypatch):
    """`plan` makes a run with one task, quickly."""
    def plan(reg, spec):
        run_id = create_run(reg, spec)
        add_task(reg, run_id, "place", {"i": 0})
        reg.conn.commit()
        return run_id, 1
    monkeypatch.setattr("mofsbu.runner.plan", plan)


@pytest.fixture
def executions(monkeypatch):
    """A fake `execute_run` that records what each run saw, and can be held open."""
    seen: list[dict] = []
    gates: dict[int, threading.Event] = {}
    started: dict[int, threading.Event] = {}

    def execute_run(reg, spec, run_id, **kw):
        from mofsbu.config import compute_device, max_workers

        started.setdefault(run_id, threading.Event()).set()
        if run_id in gates:
            assert gates[run_id].wait(30)
        seen.append({"run": run_id, "workers": max_workers(), "device": compute_device(),
                     "env_workers": os.environ.get("MOFSBU_WORKERS"),
                     "relax_max": os.environ.get("MOFSBU_RELAX_MAX_TASKS")})
        reg.conn.execute("UPDATE tasks SET status='done' WHERE run_id=?", (run_id,))
        reg.conn.commit()

    monkeypatch.setattr("mofsbu.runner.execute_run", execute_run)
    return seen, gates, started


def _client(db):
    return TestClient(create_app(db[0], db[1], ActiveDatabase(db[0])))


def _status(db, run_id, *, leaving, seconds=20.0):
    end = time.time() + seconds
    while True:
        with Registry(db[0], BlobStore(db[1])) as reg:
            status = reg.conn.execute("SELECT status FROM runs WHERE id=?",
                                      (run_id,)).fetchone()["status"]
        if status not in leaving or time.time() > end:
            return status
        time.sleep(0.1)


# ── one at a time, each with its own settings ────────────────────────────────

def test_runs_execute_in_order_each_with_the_settings_it_was_submitted_with(
        db, stub_plan, executions):
    seen, gates, started = executions
    client = _client(db)
    gates[1] = threading.Event()

    first = client.post("/api/runs", json={"spec": SPEC, "workers": 2,
                                           "relax_max_tasks": 50}).json()
    assert first["run_id"] == 1 and first["queue_ahead"] == 0
    assert started.setdefault(1, threading.Event()).wait(20)

    # Changed while run 1 executes: held for the next run, never applied to run 1.
    during = client.post("/api/compute", json={"workers": 3, "relax_max_tasks": ""}).json()
    assert during["executing"] and during["workers"] == 3
    assert during["running_compute"]["MOFSBU_WORKERS"] == "2"
    assert os.environ["MOFSBU_WORKERS"] == "2"

    second = client.post("/api/runs", json={"spec": SPEC}).json()
    assert second["queue_ahead"] == 1 and second["compute"]["MOFSBU_WORKERS"] == "3"
    listing = client.get("/api/runs").json()
    assert listing["queue"] == {"executing": 1, "waiting": [2]}
    assert {r["id"]: r["queue_position"] for r in listing["runs"]}[2] == 1
    assert _status(db, 2, leaving=()) == "queued"

    gates[1].set()
    assert _status(db, 2, leaving=("queued", "running", "pending")) == "done"
    assert [(s["run"], s["env_workers"], s["relax_max"]) for s in seen] == [
        (1, "2", "50"), (2, "3", None)]
    # The page's declaration is what is left in the process afterwards.
    assert os.environ["MOFSBU_WORKERS"] == "3"
    assert "MOFSBU_RELAX_MAX_TASKS" not in os.environ
    with Registry(db[0], BlobStore(db[1])) as reg:
        assert run_compute(reg, 1)["MOFSBU_RELAX_MAX_TASKS"] == "50"
        assert run_executor(reg, 2)["kind"] == "server"


def test_a_queued_run_is_cancelled_without_executing(db, stub_plan, executions):
    seen, gates, started = executions
    client = _client(db)
    gates[1] = threading.Event()
    client.post("/api/runs", json={"spec": SPEC})
    assert started.setdefault(1, threading.Event()).wait(20)
    client.post("/api/runs", json={"spec": SPEC})

    r = client.post("/api/runs/2/cancel").json()
    assert r["was"] == "queued" and "removed from this server's queue" in r["note"]
    assert client.get("/api/runs").json()["queue"]["waiting"] == []
    gates[1].set()
    assert _status(db, 1, leaving=("queued", "running")) == "done"
    assert _status(db, 2, leaving=()) == "cancelled"
    assert [s["run"] for s in seen] == [1]


def test_the_extra_worker_settings_are_checked_before_any_is_applied(db):
    client = _client(db)
    assert client.post("/api/compute", json={"relax_workers": -1}).status_code == 400
    assert client.post("/api/compute", json={"min_free_ram_gib": "lots"}).status_code == 400
    assert "MOFSBU_RELAX_WORKERS" not in os.environ
    ok = client.post("/api/compute", json={"relax_workers": 2, "min_free_vram_gib": 4,
                                           "relax_max_tasks": 0}).json()
    assert ok["relax_workers_declared"] == "2" and ok["min_free_vram_gib"] == "4.0"
    assert ok["relax_max_tasks"] is None                     # 0 = never restart = unset
    cleared = client.post("/api/compute", json={"relax_workers": ""}).json()
    assert cleared["relax_workers_declared"] is None


# ── a queued run is as live as its owner ─────────────────────────────────────

def _queued(db, executor):
    spec = BuildSpec(molecules=(MoleculeSpec("THQ", THQ, 1),),
                     metals=(MetalSpec("Ni", 2, "hs"),), coordination=(6,),
                     ligands_per_metal=(1,), binding=("chelate",))
    with Registry(db[0], BlobStore(db[1])) as reg:
        run_id = create_run(reg, spec)
        add_task(reg, run_id, "place", {"i": 0})
        queue_run(reg, run_id, executor)
        # An old heartbeat: a queued run must not be swept for waiting a long time.
        reg.conn.execute("UPDATE runs SET heartbeat_at='2000-01-01T00:00:00+00:00' "
                         "WHERE id=?", (run_id,))
        reg.conn.commit()
    return run_id


def test_a_run_queued_in_a_live_server_is_not_swept_however_long_it_waits(db):
    run_id = _queued(db, {"kind": "server", "owner": f"{socket.gethostname()}:{os.getpid()}"})
    with Registry(db[0], BlobStore(db[1])) as reg:
        assert run_liveness(reg, run_id)["verdict"] == "live"
        assert sweep_interrupted(reg) == []


def test_a_run_queued_in_a_stopped_server_becomes_interrupted(db):
    gone = subprocess.Popen([sys.executable, "-c", ""])
    gone.wait()
    run_id = _queued(db, {"kind": "server", "owner": f"{socket.gethostname()}:{gone.pid}"})
    with Registry(db[0], BlobStore(db[1])) as reg:
        assert [s["now"] for s in sweep_interrupted(reg)] == ["interrupted"]
        assert reg.conn.execute("SELECT status FROM runs WHERE id=?",
                                (run_id,)).fetchone()["status"] == "interrupted"


# ── Slurm ────────────────────────────────────────────────────────────────────

class FakeSlurm:
    """Records what would be sent to the queue and answers like it."""

    def __init__(self, gres: bool = False):
        self.calls: list[tuple[list[str], dict | None]] = []
        self.jobs: dict[str, str] = {}
        self.gres = gres
        self.refuse = False

    def __call__(self, argv, *, env=None):
        self.calls.append((argv, env))
        out, err, code = "", "", 0
        if argv[0] == "sbatch":
            if self.refuse:
                code, err = 1, "sbatch: error: invalid partition specified"
            else:
                job = str(1000 + len(self.jobs))
                self.jobs[job] = "PENDING"
                out = job
        elif argv[0] == "squeue":
            job = argv[argv.index("-j") + 1]
            if job in self.jobs:
                out = f"{self.jobs[job]}|Resources"
            else:
                code, err = 1, "slurm_load_jobs error: Invalid job id specified"
        elif argv[0] == "scancel":
            self.jobs.pop(argv[1], None)
        elif argv[0] == "sinfo":
            out = "qe*|infinite|up|128|1\ngui|infinite|up|128|1\n"
        elif argv[0] == "scontrol":
            out = (f"NodeName=acl CPUAlloc=64 CPUTot=128 CPUEfctv=120 "
                   f"Gres={'gpu:2' if self.gres else '(null)'}\n")
        return subprocess.CompletedProcess(argv, code, out, err)


@pytest.fixture
def fake_slurm(monkeypatch):
    fake = FakeSlurm()
    monkeypatch.setattr(slurm, "_run", fake)
    monkeypatch.setattr(slurm, "available", lambda: True)
    slurm._JOB_CACHE.clear()
    return fake


def _sbatch(fake):
    return next((argv, env) for argv, env in fake.calls if argv[0] == "sbatch")


def test_a_run_submitted_to_slurm_waits_as_a_named_job_with_its_settings(
        db, stub_plan, fake_slurm, monkeypatch):
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "1")       # this server sees card 1 only
    client = _client(db)
    r = client.post("/api/runs", json={
        "spec": SPEC, "device": "cuda", "workers": 8, "executor": "slurm",
        "slurm": {"partition": "gui", "cpus": 16, "mem_gb": 32, "time": "1-00:00:00"}})
    assert r.status_code == 202, r.text
    body = r.json()
    assert body["executor"]["job_id"] == "1000" and body["queue_ahead"] is None

    argv, env = _sbatch(fake_slurm)
    assert argv[argv.index("-J") + 1] == f"mofsbu-run:{body['run_id']}"
    assert argv[argv.index("-c") + 1] == "16" and argv[argv.index("-p") + 1] == "gui"
    assert "--mem=32768M" in argv and argv[argv.index("-t") + 1] == "1-00:00:00"
    assert not any(a.startswith("--gres") for a in argv)
    assert f"--execute-run {body['run_id']}" in argv[-1]
    assert env["MOFSBU_WORKERS"] == "8" and env["MOFSBU_DEVICE"] == "cuda"
    assert env["CUDA_VISIBLE_DEVICES"] == "1"             # the same physical card

    with Registry(db[0], BlobStore(db[1])) as reg:
        ex = run_executor(reg, body["run_id"])
        assert ex["kind"] == "slurm" and ex["gpu_enforced"] is False
        assert run_liveness(reg, body["run_id"])["verdict"] == "live"
        assert sweep_interrupted(reg) == []
    page = client.get(f"/api/runs/{body['run_id']}").json()["run"]
    assert page["executor"]["job_id"] == "1000" and page["compute"]["MOFSBU_WORKERS"] == "8"


def test_with_gres_slurm_assigns_the_cards(db, stub_plan, fake_slurm):
    fake_slurm.gres = True
    client = _client(db)
    client.post("/api/runs", json={"spec": SPEC, "device": "cuda:0,cuda:1", "workers": 4,
                                   "executor": "slurm", "slurm": {"cpus": 4}})
    argv, env = _sbatch(fake_slurm)
    assert "--gres=gpu:2" in argv and "CUDA_VISIBLE_DEVICES" not in env
    assert env["MOFSBU_DEVICE"] == "cuda:0,cuda:1"


def test_slurm_requests_are_checked_before_anything_is_planned(
        db, stub_plan, fake_slurm, monkeypatch):
    client = _client(db)
    monkeypatch.setenv("MOFSBU_MAX_WORKERS", "8")
    r = client.post("/api/runs", json={"spec": SPEC, "executor": "slurm",
                                       "slurm": {"cpus": 32}})
    assert r.status_code == 400 and "at most 8" in r.text
    r = client.post("/api/runs", json={"spec": SPEC, "workers": 6, "executor": "slurm",
                                       "slurm": {"cpus": 4}})
    assert r.status_code == 400 and "6 workers would share 4" in r.text
    assert client.get("/api/runs").json()["runs"] == []
    assert not any(argv[0] == "sbatch" for argv, _ in fake_slurm.calls)


def test_a_refused_submission_leaves_a_cancelled_resumable_run(db, stub_plan, fake_slurm):
    fake_slurm.refuse = True
    client = _client(db)
    r = client.post("/api/runs", json={"spec": SPEC, "executor": "slurm",
                                       "slurm": {"partition": "nope"}})
    assert r.status_code == 400 and "invalid partition" in r.text
    assert client.get("/api/runs").json()["runs"][0]["status"] == "cancelled"


def test_cancelling_a_pending_slurm_run_cancels_the_job(db, stub_plan, fake_slurm):
    client = _client(db)
    run_id = client.post("/api/runs", json={"spec": SPEC, "executor": "slurm"}).json()["run_id"]
    r = client.post(f"/api/runs/{run_id}/cancel").json()
    assert "Slurm job 1000 cancelled" in r["note"]
    assert ["scancel", "1000"] in [argv for argv, _ in fake_slurm.calls]
    assert _status(db, run_id, leaving=()) == "cancelled"


def test_a_job_that_left_the_queue_unstarted_is_interrupted_and_resumes_into_slurm(
        db, stub_plan, fake_slurm):
    client = _client(db)
    run_id = client.post("/api/runs", json={
        "spec": SPEC, "executor": "slurm",
        "slurm": {"partition": "gui", "cpus": 2}}).json()["run_id"]
    fake_slurm.jobs.clear()                      # the job vanished (scancel from a shell)
    slurm._JOB_CACHE.clear()
    with Registry(db[0], BlobStore(db[1])) as reg:
        assert [s["now"] for s in sweep_interrupted(reg)] == ["interrupted"]
    fake_slurm.calls.clear()
    r = client.post(f"/api/runs/{run_id}/resume").json()
    assert r["started"] and r["executor"]["kind"] == "slurm"
    argv, _ = _sbatch(fake_slurm)
    assert argv[argv.index("-p") + 1] == "gui" and argv[argv.index("-c") + 1] == "2"


def test_the_job_executes_the_planned_run_and_closes_it(db, stub_plan, fake_slurm,
                                                        executions):
    from run_spec import execute_planned

    seen, _, _ = executions
    client = _client(db)
    run_id = client.post("/api/runs", json={"spec": SPEC, "workers": 1,
                                            "executor": "slurm"}).json()["run_id"]
    assert execute_planned(db[0], db[1], run_id) == 0
    assert [s["run"] for s in seen] == [run_id]
    assert _status(db, run_id, leaving=()) == "done"
    assert execute_planned(db[0], db[1], run_id) == 1          # nothing left to execute


def test_the_partitions_a_server_offers_can_be_limited(fake_slurm, monkeypatch):
    monkeypatch.setenv("MOFSBU_SLURM_PARTITIONS", "gui")
    assert [p["name"] for p in slurm.partitions()] == ["gui"]
    with pytest.raises(slurm.SlurmError, match="not one this server offers"):
        slurm.submit(1, Path("x.db"), Path("store"), {}, slurm.JobRequest(partition="qe"),
                     log_dir=Path(os.environ.get("TMPDIR", "/tmp")))


def test_the_job_environment_keeps_the_card_and_drops_the_servers_declaration():
    base = {"PATH": "/bin", "MOFSBU_WORKERS": "99", "MOFSBU_RELAX_MAX_TASKS": "7",
            "CUDA_VISIBLE_DEVICES": "1,0"}
    env = slurm.job_environment({"MOFSBU_DEVICE": "cuda:1", "MOFSBU_WORKERS": "4"},
                                gres=False, base=base)
    assert env["CUDA_VISIBLE_DEVICES"] == "0" and env["MOFSBU_DEVICE"] == "cuda"
    assert env["MOFSBU_WORKERS"] == "4" and "MOFSBU_RELAX_MAX_TASKS" not in env
    assert json.loads(json.dumps(env))["PATH"] == "/bin"


def test_the_command_line_plans_here_and_queues_the_run_on_slurm(
        db, stub_plan, fake_slurm, monkeypatch, tmp_path, capsys):
    """`run_spec.py --slurm`: planned in --db, submitted with this shell's settings, and
    waiting as `queued` under its job id, as from the page."""
    import json

    import run_spec

    monkeypatch.setenv("MOFSBU_DEVICE", "cuda:0,cuda:1")
    spec = tmp_path / "s.json"
    spec.write_text(json.dumps(SPEC))
    path, store = db
    assert run_spec.main([str(spec), "--db", str(path), "--store", str(store), "--slurm",
                          "--cpus", "8", "--workers", "4", "--partition", "gui"]) == 0
    argv, env = _sbatch(fake_slurm)
    assert "-c" in argv and argv[argv.index("-c") + 1] == "8"
    assert argv[argv.index("-p") + 1] == "gui"
    assert env["MOFSBU_WORKERS"] == "4"
    with Registry(path, BlobStore(store)) as reg:
        row = reg.conn.execute("SELECT status, executor_json FROM runs").fetchone()
    assert row["status"] == "queued" and json.loads(row["executor_json"])["gpus"] == 2
    assert "queued as Slurm job 1000" in capsys.readouterr().out


def test_the_command_line_refuses_more_workers_than_cpus(db, stub_plan, fake_slurm, tmp_path):
    import json

    import run_spec

    spec = tmp_path / "s.json"
    spec.write_text(json.dumps(SPEC))
    path, store = db
    assert run_spec.main([str(spec), "--db", str(path), "--store", str(store), "--slurm",
                          "--cpus", "2", "--workers", "4"]) == 2
    assert not [c for c in fake_slurm.calls if c[0][0] == "sbatch"]
