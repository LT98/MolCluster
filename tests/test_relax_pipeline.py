"""M7b: the runner actually relaxes, and the ladder it builds is inspectable.

The regression this file exists for: rev 16 shipped the planner's pre-flight without the
executor.  `plan()` validated `run_mode`, `execute()` ignored it, and a 500-structure
`ml_go` run produced 281 RAW geometries, no ML row and no `mace` entry in `methods` while
reporting `done`.  Nothing failed; the option simply was not connected to anything.

Every test here runs against the Null backend, so the gate is the same on a laptop with
no quantum chemistry stack as on the workstation.
"""
from __future__ import annotations

import os

import pytest

from mofsbu._types import Fidelity
from mofsbu.config import compute_device
from mofsbu.energy import backends as backends_mod
from mofsbu.energy import relax as relax_mod
from mofsbu.energy.backends import NullBackend
from mofsbu.registry import Registry
from mofsbu.runner import queue_relax, read_xyz, run
from mofsbu.spec import BuildSpec, MetalSpec, MoleculeSpec


@pytest.fixture()
def reg(tmp_path):
    with Registry(tmp_path / "r.db") as r:
        r.migrate()
        yield r


@pytest.fixture()
def null_ml(monkeypatch):
    """Serve every rung from the test double, so the wiring is what is under test."""
    monkeypatch.setattr(relax_mod, "backend_for",
                        lambda fidelity, **kw: NullBackend(fidelity=fidelity))
    return NullBackend(fidelity=Fidelity.ML)


def acetate_spec(**kw) -> BuildSpec:
    return BuildSpec(
        molecules=(MoleculeSpec(name="AcOH", smiles="CC(=O)O", max_deprotonations=1),),
        metals=(MetalSpec(symbol="Zn", oxidation_state=2),),
        coordination=(4,), ligands_per_metal=(1,), binding=("mono",), co_ligand="O",
        **kw)


# ── the gate ─────────────────────────────────────────────────────────────────

def test_ml_go_actually_produces_relaxed_geometries(reg, null_ml):
    result = run(reg, acetate_spec(run_mode="ml_go"))
    assert result["status"] in {"done", "partial"}

    kinds = dict(reg.conn.execute(
        "SELECT kind, COUNT(*) n FROM tasks WHERE run_id=? GROUP BY kind",
        (result["run_id"],)).fetchall())
    assert kinds.get("relax", 0) > 0, (
        "no relax tasks were queued — this is exactly the rev 16 failure: the mode was "
        "accepted and nothing downstream acted on it")

    by_fidelity = dict(reg.conn.execute(
        "SELECT fidelity, COUNT(*) n FROM geometries GROUP BY fidelity").fetchall())
    assert by_fidelity.get(int(Fidelity.ML), 0) > 0, (
        f"every geometry is still a construct: {by_fidelity}")


def test_the_relaxed_row_is_chained_to_the_construct_it_came_from(reg, null_ml):
    run(reg, acetate_spec(run_mode="ml_go"))
    rows = reg.conn.execute(
        "SELECT id, structure_id, fidelity, relaxed_from, energy FROM geometries "
        "WHERE fidelity=?", (int(Fidelity.ML),)).fetchall()
    assert rows
    for row in rows:
        assert row["relaxed_from"] is not None, "a relaxed geometry with no parent"
        parent = reg.conn.execute("SELECT structure_id, fidelity FROM geometries WHERE id=?",
                                  (row["relaxed_from"],)).fetchone()
        assert parent["structure_id"] == row["structure_id"]
        assert parent["fidelity"] < row["fidelity"], "the ladder must go upwards"
        assert row["energy"] is not None


def test_the_construct_is_never_replaced(reg, null_ml):
    """One identity, several realisations (§6.2) — the cheap one is kept."""
    run(reg, acetate_spec(run_mode="ml_go"))
    structure_id = reg.conn.execute(
        "SELECT structure_id FROM geometries WHERE fidelity=? LIMIT 1",
        (int(Fidelity.ML),)).fetchone()["structure_id"]
    rungs = [r["fidelity"] for r in reg.conn.execute(
        "SELECT fidelity FROM geometries WHERE structure_id=? ORDER BY fidelity",
        (structure_id,))]
    assert len(rungs) >= 2 and rungs[0] < int(Fidelity.ML)


def test_best_geometry_moves_up_to_the_relaxed_one(reg, null_ml):
    run(reg, acetate_spec(run_mode="ml_go"))
    row = reg.conn.execute(
        "SELECT best_fidelity FROM structures WHERE best_fidelity=? LIMIT 1",
        (int(Fidelity.ML),)).fetchone()
    assert row is not None, "best_geometry_id never followed the ladder up"


def test_every_relaxed_energy_carries_its_method(reg, null_ml):
    """Ground rule 3, at the point a number is first produced."""
    run(reg, acetate_spec(run_mode="ml_go"))
    orphans = reg.conn.execute(
        "SELECT COUNT(*) c FROM geometries WHERE energy IS NOT NULL AND method_id IS NULL"
    ).fetchone()["c"]
    assert orphans == 0
    codes = {r["code"] for r in reg.conn.execute("SELECT code FROM methods")}
    assert "null" in codes, f"the backend that ran left no method row: {codes}"


# ── failure isolation ────────────────────────────────────────────────────────

def test_a_failed_relax_costs_nothing_already_built(reg, monkeypatch):
    """The reason relaxation is its own task and not a step inside the build."""
    class Exploding(NullBackend):
        def relax(self, *a, **kw):
            raise RuntimeError("SCF did not converge")

    monkeypatch.setattr(relax_mod, "backend_for",
                        lambda fidelity, **kw: Exploding(fidelity=fidelity))
    result = run(reg, acetate_spec(run_mode="ml_go"))

    constructs = reg.conn.execute(
        "SELECT COUNT(*) c FROM geometries WHERE fidelity < ?", (int(Fidelity.ML),)
    ).fetchone()["c"]
    assert constructs > 0, "a failed relaxation destroyed the structures already built"
    failed = reg.conn.execute(
        "SELECT COUNT(*) c FROM tasks WHERE run_id=? AND kind='relax' AND status='failed'",
        (result["run_id"],)).fetchone()["c"]
    assert failed > 0
    assert reg.conn.execute(
        "SELECT COUNT(*) c FROM geometries WHERE fidelity=?", (int(Fidelity.ML),)
    ).fetchone()["c"] == 0


# ── construct mode stays untouched ───────────────────────────────────────────

def test_construct_mode_queues_no_relaxation(reg, null_ml):
    result = run(reg, acetate_spec(run_mode="construct"))
    assert reg.conn.execute(
        "SELECT COUNT(*) c FROM tasks WHERE run_id=? AND kind='relax'",
        (result["run_id"],)).fetchone()["c"] == 0


def test_queue_relax_refuses_to_chain_off_a_relax(reg):
    """Otherwise one relax queues another and the run never terminates."""
    class T:
        kind, run_id, payload = "relax", 1, {}

    class Out:
        structure_id, geometry_id = 1, 1

    assert queue_relax(reg, acetate_spec(run_mode="ml_go"), T(), Out()) is None


# ── plumbing ─────────────────────────────────────────────────────────────────

def test_xyz_round_trips_through_the_store():
    text = "2\nname\nO  0.00000000 0.0 0.0\nH  0.96000000 0.0 0.0\n"
    symbols, coords = read_xyz(text)
    assert symbols == ["O", "H"]
    assert coords[1][0] == pytest.approx(0.96)


def test_device_is_declared_not_detected(monkeypatch):
    monkeypatch.delenv("MOFSBU_DEVICE", raising=False)
    assert compute_device() == "cpu"
    monkeypatch.setenv("MOFSBU_DEVICE", "cuda")
    assert compute_device() == "cuda"
    monkeypatch.setenv("MOFSBU_DEVICE", "gpu0")
    with pytest.raises(ValueError, match="not a device torch would recognise"):
        compute_device()


def test_the_device_reaches_the_stored_method(monkeypatch):
    """Two runs of one model on different hardware can differ; that must be visible."""
    monkeypatch.setenv("MOFSBU_DEVICE", "cuda")
    spec = backends_mod.MACEBackend().method_spec(charge=0, multiplicity=1)
    assert spec.extras["device"] == "cuda"


def test_relaxation_is_marked_as_wired(monkeypatch):
    """If this flag is ever flipped back, the modes must go unavailable with it."""
    monkeypatch.setenv("MOFSBU_DEVICE", "cpu")
    assert relax_mod.RELAXATION_IS_EXECUTED is True
    assert relax_mod.mode_status()["dft_go"]["available"] is False


# ── the finalise stage runs as tasks (#89) ───────────────────────────────────

@pytest.fixture()
def fake_solvation(monkeypatch):
    """A correction for every geometry without running xTB: the wiring is under test."""
    from mofsbu.energy import solvation as solvation_mod
    from mofsbu.registry import MethodSpec
    from mofsbu.registry.api import put_solvation_correction

    calls = []

    def correct(reg, geometry_id, medium="alpb:water"):
        calls.append(geometry_id)
        row = reg.conn.execute("SELECT s.net_charge, s.multiplicity FROM geometries g JOIN "
                               "structures s ON s.id = g.structure_id WHERE g.id=?",
                               (geometry_id,)).fetchone()
        xtb = MethodSpec(code="xtb", code_version="test", method="GFN2-xTB", solvent=medium,
                         charge=int(row[0]), multiplicity=int(row[1]))
        return put_solvation_correction(reg, geometry_id, method=xtb, e_gas=-1.0, e_solv=-1.1)

    class Available:
        def available(self):
            return True

    real = backends_mod.get_backend
    monkeypatch.setattr(solvation_mod, "correct", correct)
    monkeypatch.setattr(backends_mod, "get_backend",
                        lambda name, *a, **kw: Available() if name == "xtb" else real(name, *a,
                                                                                      **kw))
    return calls


def test_the_water_corrections_are_tasks_the_run_counts(reg, null_ml, fake_solvation):
    import json

    result = run(reg, acetate_spec(run_mode="ml_go", pathways=True))
    rid = result["run_id"]
    tasks = reg.conn.execute("SELECT status, payload_json FROM tasks WHERE run_id=? AND "
                             "kind='solvate'", (rid,)).fetchall()
    need = reg.conn.execute(
        "SELECT COUNT(*) FROM geometries g JOIN methods m ON m.id = g.method_id "
        "WHERE g.energy IS NOT NULL AND g.converged = 1 AND m.solvent IS NULL "
        "AND g.fidelity >= ?", (int(Fidelity.ML),)).fetchone()[0]
    assert need and len(tasks) == need
    assert all(t["status"] == "done" for t in tasks)
    assert sorted(json.loads(t["payload_json"])["geometry_id"] for t in tasks) == \
        sorted(fake_solvation)
    assert result["counts"].get("done") == sum(result["counts"].values())  # tasks settle
    diagnostics = json.loads(reg.conn.execute("SELECT diagnostics_json FROM runs WHERE id=?",
                                              (rid,)).fetchone()[0])
    solvate = [d for d in diagnostics if d.get("stage") == "solvate"]
    assert solvate and solvate[0]["count"] == need


def test_a_rerun_queues_no_correction_twice(reg, null_ml, fake_solvation):
    run(reg, acetate_spec(run_mode="ml_go", pathways=True))
    first = len(fake_solvation)
    again = run(reg, acetate_spec(run_mode="ml_go", pathways=True))
    assert len(fake_solvation) == first
    assert not reg.conn.execute("SELECT COUNT(*) FROM tasks WHERE run_id=? AND kind='solvate'",
                                (again["run_id"],)).fetchone()[0]


def test_finalise_workers_share_the_cores_and_see_no_card(monkeypatch):
    import os

    from mofsbu.runner import finalise_env

    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: set(range(128)))
    assert finalise_env(16) == {"CUDA_VISIBLE_DEVICES": "", "OMP_NUM_THREADS": "8",
                                "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    assert finalise_env(500)["OMP_NUM_THREADS"] == "1"


def test_the_run_summary_names_its_phases(reg, null_ml, fake_solvation):
    """#34: generating, optimising and finalising, each settled out of its own total."""
    from mofsbu.registry.jobs import TASK_PHASES, outcome_summary
    from mofsbu.runner import BUILD_KINDS, FINALISE_KINDS, RELAX_KINDS

    assert TASK_PHASES == {"generating": BUILD_KINDS, "optimising": RELAX_KINDS,
                           "finalising": FINALISE_KINDS}
    rid = run(reg, acetate_spec(run_mode="ml_go", pathways=True))["run_id"]
    phases = {p["phase"]: p for p in outcome_summary(reg, rid)["phases"]}
    assert list(phases) == ["generating", "optimising", "finalising"]
    assert all(p["total"] and p["settled"] == p["total"] and not p["waiting"]
               for p in phases.values())
    n_tasks = reg.conn.execute("SELECT COUNT(*) FROM tasks WHERE run_id=?", (rid,)).fetchone()[0]
    assert sum(p["total"] for p in phases.values()) == n_tasks


def test_each_named_medium_gets_its_own_corrections(reg, null_ml, fake_solvation):
    """`solvation_media` decides the continua; each is one set of `solvate` tasks."""
    rid = run(reg, acetate_spec(run_mode="ml_go", pathways=True,
                                solvation_media=("alpb:water", "alpb:dmf")))["run_id"]
    per = dict(reg.conn.execute(
        "SELECT json_extract(payload_json, '$.medium'), COUNT(*) FROM tasks WHERE run_id=? "
        "AND kind='solvate' AND status='done' GROUP BY 1", (rid,)).fetchall())
    assert set(per) == {"alpb:water", "alpb:dmf"} and per["alpb:water"] == per["alpb:dmf"]


def test_a_spec_with_no_media_corrects_nothing_and_says_so(reg, null_ml, fake_solvation):
    import json

    rid = run(reg, acetate_spec(run_mode="ml_go", pathways=True, solvation_media=()))["run_id"]
    assert not fake_solvation
    diagnostics = json.loads(reg.conn.execute("SELECT diagnostics_json FROM runs WHERE id=?",
                                              (rid,)).fetchone()[0])
    assert any("no solvation_media" in d["reason"] for d in diagnostics
               if d.get("stage") == "solvate")


# ── out of device memory is a resource state, not a task failure (#104) ──────

class OutOfMemoryError(RuntimeError):
    """Stands in for torch.cuda.OutOfMemoryError, which the worker recognises by name."""


def test_an_out_of_memory_relaxation_goes_back_to_the_queue(reg, monkeypatch):
    calls = {"n": 0}

    class FullOnce(NullBackend):
        def relax(self, *a, **kw):
            calls["n"] += 1
            if calls["n"] == 1:
                raise OutOfMemoryError("CUDA out of memory. Tried to allocate 20.00 MiB")
            return super().relax(*a, **kw)

    monkeypatch.setattr(relax_mod, "backend_for",
                        lambda fidelity, **kw: FullOnce(fidelity=fidelity))
    result = run(reg, acetate_spec(run_mode="ml_go"))
    statuses = dict(reg.conn.execute(
        "SELECT status, COUNT(*) FROM tasks WHERE run_id=? GROUP BY status",
        (result["run_id"],)).fetchall())
    assert "failed" not in statuses, statuses
    assert reg.conn.execute("SELECT MAX(attempts) FROM tasks WHERE run_id=? AND kind='relax'",
                            (result["run_id"],)).fetchone()[0] == 2


def test_a_task_that_never_fits_is_recorded_after_its_attempts(reg, monkeypatch):
    from mofsbu.runner import OOM_MAX_ATTEMPTS

    class AlwaysFull(NullBackend):
        def relax(self, *a, **kw):
            raise OutOfMemoryError("CUDA out of memory.")

    monkeypatch.setattr(relax_mod, "backend_for",
                        lambda fidelity, **kw: AlwaysFull(fidelity=fidelity))
    rid = run(reg, acetate_spec(run_mode="ml_go"))["run_id"]
    rows = reg.conn.execute("SELECT status, attempts, error_code FROM tasks WHERE run_id=? "
                            "AND kind='relax'", (rid,)).fetchall()
    assert rows and all((r[0], r[1], r[2]) == ("failed", OOM_MAX_ATTEMPTS, "OutOfMemoryError")
                        for r in rows)


def test_the_supervisor_restarts_a_relax_worker_that_left_while_work_remains(monkeypatch):
    import mofsbu.runner as runner_mod

    class Proc:
        started = []

        def __init__(self, *a, **kw):
            self.exitcode = 0
            self.name = kw.get("name", "proc")

        def start(self):
            Proc.started.append(self.name)

        def is_alive(self):
            return False

        def join(self):
            pass

    class Ctx:
        Process = Proc

    pending = iter([True, True, False])
    monkeypatch.setattr(runner_mod, "has_pending", lambda *a, **kw: next(pending))
    monkeypatch.setattr(runner_mod.time, "sleep", lambda s: None)

    class Reg:
        class conn:
            @staticmethod
            def commit():
                pass

    every, restarts = runner_mod._supervise_relaxers(Reg(), 1, [], [Proc(name="relax-0")],
                                                     None, Ctx(), ())
    assert restarts == 2 and len(every) == 3 and len(Proc.started) == 2


def test_the_relax_task_limit_is_declared(monkeypatch):
    from mofsbu.config import relax_max_tasks

    monkeypatch.delenv("MOFSBU_RELAX_MAX_TASKS", raising=False)
    assert relax_max_tasks() is None
    monkeypatch.setenv("MOFSBU_RELAX_MAX_TASKS", "2000")
    assert relax_max_tasks() == 2000
    monkeypatch.setenv("MOFSBU_RELAX_MAX_TASKS", "0")
    assert relax_max_tasks() is None
    monkeypatch.setenv("MOFSBU_RELAX_MAX_TASKS", "lots")
    with pytest.raises(ValueError):
        relax_max_tasks()


# ── single-precision relaxation is opt-in and filed apart ────────────────────

def _relaxed_dtypes(reg):
    import json

    return [json.loads(r[0]).get("relax_dtype") for r in reg.conn.execute(
        "SELECT m.extras_json FROM geometries g JOIN methods m ON m.id = g.method_id "
        "WHERE g.relaxed_from IS NOT NULL")]


def test_single_precision_relaxations_are_filed_and_reused_apart(reg, null_ml):
    first = run(reg, acetate_spec(run_mode="ml_go", relax_dtype="float32"))
    dtypes = _relaxed_dtypes(reg)
    assert dtypes and set(dtypes) == {"float32"}

    again = run(reg, acetate_spec(run_mode="ml_go", relax_dtype="float32"))
    assert not reg.conn.execute("SELECT COUNT(*) FROM tasks WHERE run_id=? AND kind='relax'",
                                (again["run_id"],)).fetchone()[0]      # all reused
    double = run(reg, acetate_spec(run_mode="ml_go"))
    assert reg.conn.execute("SELECT COUNT(*) FROM tasks WHERE run_id=? AND kind='relax' AND "
                            "status='done'", (double["run_id"],)).fetchone()[0]  # recomputed
    assert set(_relaxed_dtypes(reg)) == {"float32", None}
    assert first["status"] == "done"


def test_the_proton_couple_is_relaxed_the_runs_way(reg, null_ml, fake_solvation):
    import json

    run(reg, acetate_spec(run_mode="ml_go", pathways=True, relax_dtype="float32"))
    rows = reg.conn.execute(
        "SELECT m.extras_json FROM geometries g JOIN methods m ON m.id = g.method_id "
        "JOIN structure_tags t ON t.structure_id = g.structure_id "
        "WHERE t.tag = 'reference' AND g.energy IS NOT NULL").fetchall()
    assert rows and all(json.loads(r[0]).get("relax_dtype") == "float32" for r in rows)


def test_a_version_11_spec_relaxes_in_double():
    from dataclasses import replace

    from mofsbu.spec import BuildSpec

    old = BuildSpec.from_dict({"spec_version": 11, "molecules": [
        {"name": "w", "smiles": "O", "multiplicity": 1}]})
    assert old.relax_dtype == "float64"
    with pytest.raises(ValueError, match="relax_dtype"):
        replace(old, relax_dtype="float16")
def test_a_spawned_child_starts_with_the_settings_it_was_given(tmp_path):
    """#102: a worker's thread limits must be in its environment before it imports anything."""
    import multiprocessing as mp
    import os

    import spawn_probe
    from mofsbu.runner import spawn_env

    out = tmp_path / "seen"
    with spawn_env({"MOFSBU_SPAWN_PROBE": "7"}):
        child = mp.get_context("spawn").Process(target=spawn_probe.record, args=(str(out),))
        child.start()
    child.join(timeout=120)
    assert child.exitcode == 0 and out.read_text() == "7"
    assert "MOFSBU_SPAWN_PROBE" not in os.environ          # the parent is left as it was


# ── corrections are queued as each relaxation completes ──────────────────────

def test_each_relaxation_queues_its_own_corrections(reg, null_ml, fake_solvation, monkeypatch):
    """With the finalise stage's own queueing switched off, every relaxed energy still gets
    its correction: they were queued as each relaxation finished, for CPU workers to take
    while the cards relax the rest."""
    import mofsbu.runner as runner_mod

    monkeypatch.setattr(runner_mod, "_queue_solvate", lambda *a, **kw: (0, []))
    monkeypatch.setattr(runner_mod, "_XTB_AVAILABLE", True)
    rid = run(reg, acetate_spec(run_mode="ml_go", pathways=True,
                                solvation_media=("alpb:water", "alpb:dmf")))["run_id"]
    relaxed = reg.conn.execute(
        "SELECT COUNT(*) FROM geometries g JOIN methods m ON m.id = g.method_id WHERE "
        "g.energy IS NOT NULL AND g.converged = 1 AND m.solvent IS NULL AND g.fidelity >= ? "
        "AND g.relaxed_from IS NOT NULL", (int(Fidelity.ML),)).fetchone()[0]
    rows = reg.conn.execute("SELECT status, priority FROM tasks WHERE run_id=? AND "
                            "kind='solvate'", (rid,)).fetchall()
    assert relaxed and len(rows) == 2 * relaxed
    assert all(r["status"] == "done" and r["priority"] == runner_mod.SOLVATE_PRIORITY
               for r in rows)


def test_a_run_without_corrections_queues_none_during_relaxation(reg, null_ml, fake_solvation):
    rid = run(reg, acetate_spec(run_mode="ml_go", pathways=False))["run_id"]
    assert not reg.conn.execute("SELECT COUNT(*) FROM tasks WHERE run_id=? AND kind='solvate'",
                                (rid,)).fetchone()[0]


def test_relaxation_is_live_while_any_relax_task_is_open(reg):
    from mofsbu.registry.jobs import add_task, create_run
    from mofsbu.runner import _relax_live

    rid = create_run(reg, acetate_spec())
    assert not _relax_live(reg, rid)
    tid = add_task(reg, rid, "relax", {"structure_id": 1, "geometry_id": 1, "target": 2})
    assert _relax_live(reg, rid)
    reg.conn.execute("UPDATE tasks SET status='done' WHERE id=?", (tid,))
    assert not _relax_live(reg, rid)


def test_only_the_known_third_party_warnings_are_silenced():
    """#94: the TorchScript deprecation is filtered by its text; any other warning shows."""
    import warnings

    from mofsbu.config import quiet_third_party_warnings

    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        quiet_third_party_warnings()
        warnings.warn("`torch.jit.load` is deprecated. Please switch to `torch.export`.",
                      DeprecationWarning, stacklevel=1)
        warnings.warn("`torch.jit.script` is deprecated. Please switch to `torch.compile`.",
                      DeprecationWarning, stacklevel=1)
        warnings.warn("something this project has not seen before", DeprecationWarning,
                      stacklevel=1)
    assert [str(w.message) for w in seen] == ["something this project has not seen before"]


def test_a_mace_checkpoint_load_is_the_only_unsafe_load(tmp_path, monkeypatch):
    """#96: the build gets `weights_only=False`; MACE's process-wide variable is removed,
    so a later `torch.load` of a pickled object is refused again by torch's safe default."""
    import pickle
    import warnings
    from collections import OrderedDict

    torch = pytest.importorskip("torch")
    from mofsbu.energy.backends import _load_mace_checkpoint

    path = tmp_path / "pickled.pt"
    torch.save(_Pickled(3), path)
    monkeypatch.setenv("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", "1")      # what `import mace` does
    real = torch.load
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        loaded = _load_mace_checkpoint(lambda: torch.load(path, map_location="cpu"))
    assert loaded.n == 3 and not seen
    assert "TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD" not in os.environ and torch.load is real
    with pytest.raises(pickle.UnpicklingError):
        torch.load(path, map_location="cpu")
    torch.save(OrderedDict(w=torch.zeros(2)), path)                   # plain weights still load
    assert torch.load(path, map_location="cpu")["w"].shape == (2,)


class _Pickled:
    """Stands in for a pickled `nn.Module`: a class `weights_only=True` will not unpickle."""

    def __init__(self, n: int) -> None:
        self.n = n


def test_the_filter_wins_again_after_a_library_installs_a_catch_all():
    """`cuequivariance_ops_torch` calls `warnings.simplefilter("once")` on import, ahead of
    every filter set before it; re-applying the known filters puts them back in front."""
    import warnings

    from mofsbu.config import quiet_third_party_warnings

    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        quiet_third_party_warnings()
        warnings.simplefilter("once")                     # what the library does
        quiet_third_party_warnings()                      # what the MACE backend does next
        warnings.warn("`torch.jit.load` is deprecated. Please switch to `torch.export`.",
                      DeprecationWarning, stacklevel=1)
        n_filters = len(warnings.filters)
        quiet_third_party_warnings()                      # idempotent: moved, not duplicated
        assert len(warnings.filters) == n_filters
    assert not seen
