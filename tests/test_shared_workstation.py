"""A server one of several users runs on a shared workstation.

Worker sizing from the CPUs this process may use (#103), the launcher's worker ceiling,
the per-user molecule library, the access token, and the builder naming what a loaded
spec would lose on resubmit.
"""
from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from mofsbu import config, library  # noqa: E402
from mofsbu.registry import BlobStore, Registry  # noqa: E402
from mofsbu.ui.access import load_or_create_token  # noqa: E402
from mofsbu.ui.active import ActiveDatabase, compute_state, declare_compute  # noqa: E402
from mofsbu.ui.app import create_app  # noqa: E402
from seed_demo_registry import seed  # noqa: E402

REFERENCE = ROOT / "data" / "reference"


@pytest.fixture
def registry(tmp_path, monkeypatch):
    monkeypatch.setenv("MOFSBU_DATA", str(tmp_path))
    db, store = tmp_path / "demo.db", tmp_path / "store"
    seed(db, store, n=4)
    with Registry(db, BlobStore(store)) as reg:
        reg.migrate("test")
    return db, store


@pytest.fixture
def client(registry):
    return TestClient(create_app(registry[0], registry[1], ActiveDatabase(registry[0])))


@pytest.fixture
def sixteen_cpus(monkeypatch):
    """A process confined to 16 of 128 logical CPUs, as `taskset` or a cpuset leaves it."""
    monkeypatch.setattr(os, "cpu_count", lambda: 128)
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: set(range(16)))
    monkeypatch.delenv("SLURM_JOB_ID", raising=False)


# ── how many CPUs, and who said so (#103) ────────────────────────────────────

def test_workers_are_sized_from_the_cpu_mask_not_the_machine(sixteen_cpus, monkeypatch):
    from mofsbu.runner import finalise_env

    assert config.usable_cpus() == (16, "affinity")
    monkeypatch.setenv("MOFSBU_PROFILE", "workstation")
    assert config.max_workers() == 15
    assert finalise_env(4)["OMP_NUM_THREADS"] == "4"


def test_a_slurm_allocation_is_used_whole(sixteen_cpus, monkeypatch):
    monkeypatch.setenv("SLURM_JOB_ID", "123")
    monkeypatch.setenv("MOFSBU_PROFILE", "workstation")
    assert config.usable_cpus() == (16, "slurm-allocation")
    assert config.max_workers() == 16
    state = compute_state()
    assert state["inside"] and state["job_id"] == "123" and "Slurm job 123" in state["note"]


def test_outside_the_queue_on_a_machine_that_has_one_the_page_says_so(sixteen_cpus,
                                                                      monkeypatch):
    import shutil

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/" + name)
    state = compute_state()
    assert state["queue"] == "slurm" and not state["inside"]
    assert "outside the Slurm queue" in state["note"]
    monkeypatch.setattr(shutil, "which", lambda name: None)
    assert compute_state()["note"] == ""


def test_the_launchers_ceiling_bounds_every_declaration(sixteen_cpus, monkeypatch):
    monkeypatch.setenv("MOFSBU_MAX_WORKERS", "8")
    monkeypatch.setenv("MOFSBU_PROFILE", "workstation")
    assert config.max_workers() == 8                        # the profile alone
    monkeypatch.setenv("MOFSBU_WORKERS", "40")
    assert config.max_workers() == 8                        # an exported count
    with pytest.raises(ValueError, match="at most 8"):
        declare_compute(workers=9)
    assert declare_compute(workers=8)["workers"] == 8


def test_the_page_cannot_raise_workers_past_the_ceiling(client, sixteen_cpus, monkeypatch):
    monkeypatch.setenv("MOFSBU_MAX_WORKERS", "4")
    r = client.post("/api/compute", json={"workers": 12})
    assert r.status_code == 400 and "at most 4" in r.text
    body = client.get("/api/compute").json()
    assert body["max_workers"] == 4 and body["cpus"] == 16 and body["cpu_source"] == "affinity"


def test_more_workers_than_cpus_is_flagged(client, sixteen_cpus):
    assert client.post("/api/compute", json={"workers": 20}).json()["oversubscribed"]
    assert not client.post("/api/compute", json={"workers": 8}).json()["oversubscribed"]


# ── the library: shared reference, personal saves ────────────────────────────

def test_saving_from_the_page_never_touches_the_reference_library(client, registry):
    before = library.LIBRARY_PATH.read_bytes()
    r = client.post("/api/library", json={"name": "my-water", "smiles": "O"})
    assert r.status_code == 200
    assert Path(r.json()["path"]) == registry[0].parent / "molecule_library.json"
    assert library.LIBRARY_PATH.read_bytes() == before

    listed = {m["name"]: m["source"] for m in client.get("/api/library").json()["molecules"]}
    assert listed["my-water"] == "personal"
    shared = [e.name for e in library.load()]
    assert shared and all(listed[name] in ("reference", "personal") for name in shared)

    assert client.delete("/api/library/my-water").json() == {"removed": True}
    assert library.LIBRARY_PATH.read_bytes() == before


def test_a_reference_entry_cannot_be_deleted_from_the_page(client):
    shared = library.load()
    if not shared:
        pytest.skip("the reference library is empty")
    before = library.LIBRARY_PATH.read_bytes()
    r = client.delete(f"/api/library/{shared[0].name}")
    assert r.status_code == 409 and "reference library" in r.text
    assert library.LIBRARY_PATH.read_bytes() == before


def test_a_personal_entry_shadows_the_reference_one(tmp_path):
    ref, mine = tmp_path / "ref.json", tmp_path / "mine.json"
    library.save([library.Entry("water", "O", note="shared")], ref)
    library.add("water", "[OH2]", note="mine", path=mine)
    merged = library.load_all(personal=mine, reference=ref)
    assert [(e.note, src) for e, src in merged] == [("mine", "personal")]


# ── the access token ─────────────────────────────────────────────────────────

@pytest.fixture
def gated(registry):
    app = create_app(registry[0], registry[1], ActiveDatabase(registry[0]),
                     token="s3cret", cookie="mofsbu_token_8010")
    return TestClient(app)


def test_without_the_token_nothing_is_served(gated):
    assert gated.get("/api/meta").status_code == 403
    page = gated.get("/builder", headers={"accept": "text/html"})
    assert page.status_code == 403 and "access token" in page.text
    assert gated.post("/api/compute", json={"workers": 4}).status_code == 403
    assert gated.get("/api/meta", headers={"X-Mofsbu-Token": "wrong"}).status_code == 403


def test_the_printed_url_sets_a_cookie_and_drops_the_token(gated):
    r = gated.get("/builder?token=s3cret&x=1", follow_redirects=False)
    assert r.status_code == 303 and r.headers["location"] == "/builder?x=1"
    assert "mofsbu_token_8010=s3cret" in r.headers["set-cookie"]
    assert "httponly" in r.headers["set-cookie"].lower()
    assert gated.get("/api/meta").status_code == 200          # the cookie now carries it


def test_a_script_can_send_the_header(gated):
    assert gated.get("/api/meta", headers={"X-Mofsbu-Token": "s3cret"}).status_code == 200


def test_the_token_file_is_private_and_reused(tmp_path, monkeypatch):
    monkeypatch.delenv("MOFSBU_UI_TOKEN", raising=False)
    path = tmp_path / "cfg" / "ui-token"
    first = load_or_create_token(path)
    assert len(first) >= 24 and load_or_create_token(path) == first
    assert stat.S_IMODE(path.stat().st_mode) == 0o600
    monkeypatch.setenv("MOFSBU_UI_TOKEN", "from-env")
    assert load_or_create_token(path) == "from-env"


# ── what a loaded spec would lose if resubmitted from the page ───────────────

PAGE_FIELDS = ("molecules", "metals", "degree", "coordination", "ligands_per_metal",
               "co_ligand", "binding", "pocket", "allow_unsaturated",
               "max_distinct_ligands", "pathways", "co_ligand_counts", "co_ligand_window",
               "run_mode", "ml_model", "note")


def _as_page_sends(spec: dict) -> dict:
    """What `buildSpec()` in builder.html posts after `applySpec(spec)`."""
    return {**{k: spec.get(k) for k in PAGE_FIELDS},
            "spec_version": 1, "geometries": None, "seed": 0}


def _loaded(client, name: str) -> dict:
    return client.get(f"/api/specs/reference/{name}").json()["spec"]


@pytest.mark.parametrize("name, lost", [
    ("spec_m6_s5_enumerate.json", {"routes"}),
    ("spec_salt_nicl2_thq.json", {"geometries"}),
    ("spec_ni_thq_cl_slice_v8.json", set()),
])
def test_the_page_names_what_it_cannot_send(client, name, lost):
    if not (REFERENCE / name).exists():
        pytest.skip(f"{name} is not in data/reference")
    spec = _loaded(client, name)
    r = client.post("/api/spec/unsent", json={"loaded": spec, "page": _as_page_sends(spec)})
    assert r.json()["ok"]
    assert {f["field"] for f in r.json()["fields"]} == lost


def test_an_unfinished_spec_is_an_answer_not_an_error(client):
    r = client.post("/api/spec/unsent", json={"loaded": {}, "page": {}})
    assert r.status_code == 200 and r.json()["ok"] is False


def test_the_degree_note_no_longer_says_join_is_missing(client):
    note = client.get("/api/capabilities").json()["degree_note"]
    assert "needs M5" not in note and "route spec" in note

