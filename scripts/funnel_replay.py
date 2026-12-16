"""Replay funnel trajectories under dedup policies (funnel F1): what a streaming funnel saves, and
what it loses.

    python scripts/funnel_replay.py --db cu-atf.db --store data/store --trajectories TRAJ \\
        --small mace_omol:float32 --large mace_omol:float64 --out replay.json

Reads the `.npz` trajectories `funnel_eval.py --trajectories` wrote (F0) and the registry
read-only, and writes nothing to it.  Per structure, starts are replayed one after another in a
fixed order, as one relax worker would meet them.  Every `n` small-model steps a live start is
compared, by rigid-core RMSD (`identity.conformers.core_rmsd`), with the small-model minima of
the starts that finished before it.  Once its own largest force is below `f_d`, a start within
`theta` of one is stopped as its duplicate: no more small steps, no large finish.  Survivors
keep their large finish (the `refine-<small>` trajectory).

Reported per policy (n, theta, f_d):
  saved_small   share of small-model steps not taken
  finishes      large finishes avoided
  false_merges  stopped starts whose own final minimum is not within theta of the one they
                were merged into
  lost_best     structures whose lowest large-model minimum came only from stopped starts
  regret        kcal/mol, the survivors' lowest large energy minus every start's (>= 0), and
                minus the all-large baseline's

and, measured only (D31 keeps filing bonding changes), how an early stop on a connectivity
change would have fired: steps it would save, and how often the final graph was intact.
"""
from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

KCAL = 23.060548                                   # kcal/mol per eV


@dataclass
class Start:
    """One start's small-model trajectory, and its large-model finishes."""

    sid: int
    gid: int
    fmax: np.ndarray                               # per optimiser point
    frames: list[tuple[int, np.ndarray]]           # (point index, coordinates)
    e_large: float | None                          # the large finish from the small minimum
    e_base: float | None                           # the large model from the raw start
    finish_steps: int = 0                          # large steps of that finish
    #: The small minimum's bonding differs from the identity's: D31 files it as another
    #: species, so it is never this identity's minimum, merge target or lost best.
    final_changed: bool = False
    graph: object = None
    symbols: list[str] = field(default_factory=list)

    @property
    def steps(self) -> int:
        return len(self.fmax) - 1

    @property
    def final(self) -> np.ndarray:
        return self.frames[-1][1]


Rmsd = Callable[[Start, np.ndarray, Start, np.ndarray], "float | None"]


def replay(starts: list[Start], *, every: int, theta: float, f_d: float,
           rmsd: Rmsd) -> dict:
    """One structure under one policy.  `starts` in the order a worker meets them."""
    kept: list[Start] = []
    stopped: list[dict] = []
    used = total = finish_saved = 0
    for s in starts:
        total += s.steps
        hit = None
        pool = [k for k in kept if not k.final_changed]          # this identity's minima
        if pool and theta > 0:
            for step, xyz in s.frames:
                if step == 0 or step % every or step >= s.steps:
                    continue
                if not s.fmax[step] < f_d:
                    continue
                d = [(rmsd(s, xyz, k, k.final), k) for k in pool]
                d = [(r, k) for r, k in d if r is not None and r <= theta]
                if d:
                    r, k = min(d, key=lambda t: t[0])
                    hit = {"gid": s.gid, "step": step, "into": k.gid, "rmsd": r}
                    break
        if hit is None:
            used += s.steps
            kept.append(s)
            continue
        used += hit["step"]
        finish_saved += s.finish_steps
        own = rmsd(s, s.final, next(k for k in kept if k.gid == hit["into"]),
                   next(k for k in kept if k.gid == hit["into"]).final)
        hit["false_merge"] = own is None or own > theta
        stopped.append(hit)

    same = [s for s in starts if not s.final_changed]
    large_all = [s.e_large for s in same if s.e_large is not None]
    large_kept = [s.e_large for s in kept if s.e_large is not None and not s.final_changed]
    base = [s.e_base for s in same if s.e_base is not None]
    best_all = min(large_all) if large_all else None
    best_kept = min(large_kept) if large_kept else None
    regret = (None if best_all is None or best_kept is None
              else (best_kept - best_all) * KCAL)
    return {"sid": starts[0].sid if starts else None, "starts": len(starts),
            "kept": len(kept), "stopped": stopped,
            "small_steps": total, "small_steps_used": used, "finish_steps_saved": finish_saved,
            "regret": regret, "lost_best": regret is not None and regret > 1e-3,
            "vs_base": (None if best_kept is None or not base
                        else (best_kept - min(base)) * KCAL)}


def score(per_structure: Iterable[dict]) -> dict:
    """One policy's totals over structures."""
    rows = list(per_structure)
    total = sum(r["small_steps"] for r in rows) or 1
    used = sum(r["small_steps_used"] for r in rows)
    starts = sum(r["starts"] for r in rows) or 1
    stops = [h for r in rows for h in r["stopped"]]
    regrets = [r["regret"] for r in rows if r["regret"] is not None]
    vs_base = [r["vs_base"] for r in rows if r["vs_base"] is not None]
    return {"structures": len(rows), "saved_small": 1 - used / total,
            "finishes_avoided": len(stops) / starts,
            "finish_steps_saved": sum(r["finish_steps_saved"] for r in rows),
            "stops": len(stops), "false_merges": sum(h["false_merge"] for h in stops),
            "lost_best": sum(r["lost_best"] for r in rows),
            "regret_max": max(regrets, default=None),
            "vs_base_max": max(vs_base, default=None)}


def bond_stops(starts: Iterable[Start], changed: Callable[[Start, np.ndarray], bool]) -> dict:
    """How an early stop on a connectivity change would have fired, measured only."""
    fired = true_stops = false_stops = saved = 0
    for s in starts:
        first = next((step for step, xyz in s.frames if step and changed(s, xyz)), None)
        if first is None:
            continue
        fired += 1
        if changed(s, s.final):
            true_stops += 1
            saved += s.steps - first
        else:
            false_stops += 1
    return {"fired": fired, "final_changed": true_stops, "false_stops": false_stops,
            "steps_saved_on_true_stops": saved}


def load(directory: Path, small: str, large: str) -> dict[int, list[Start]]:
    """Starts per structure from F0's files; a start without its small trajectory is skipped."""
    files: dict[tuple[int, int, str], dict] = {}
    for f in sorted(directory.glob("*.npz")):
        d = np.load(f, allow_pickle=False)
        meta = json.loads(str(d["meta"]))
        files[(meta["sid"], meta["start_geometry"], meta["stage"])] = {
            "meta": meta, "energy": d["energy"], "fmax": d["fmax"],
            "index": d["frame_index"], "coords": d["coords"]}
    out: dict[int, list[Start]] = {}
    for (sid, gid, stage), f in sorted(files.items()):
        if stage != "small" or f["meta"]["model"] != small:
            continue
        fin = files.get((sid, gid, f"refine-{small}"))
        base = files.get((sid, gid, "base"))
        ok = lambda t: t is not None and t["meta"].get("error") is None and len(t["energy"])  # noqa: E731
        out.setdefault(sid, []).append(Start(
            sid=sid, gid=gid, fmax=f["fmax"],
            frames=[(int(i), np.asarray(x)) for i, x in zip(f["index"], f["coords"], strict=True)],
            e_large=float(fin["energy"][-1]) if ok(fin) else None,
            e_base=float(base["energy"][-1]) if ok(base) else None,
            finish_steps=len(fin["energy"]) - 1 if ok(fin) else 0,
            symbols=list(f["meta"]["symbols"])))
    return out


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__)
    p.add_argument("--db", type=Path, required=True)
    p.add_argument("--store", type=Path, default=None)
    p.add_argument("--trajectories", type=Path, required=True)
    p.add_argument("--small", default="mace_omol:float32")
    p.add_argument("--large", default="mace_omol:float64")
    p.add_argument("--every", type=int, nargs="+", default=[5, 10, 20])
    p.add_argument("--theta", type=float, nargs="+", default=[0.10, 0.15, 0.25])
    p.add_argument("--fd", type=float, nargs="+", default=[float("inf"), 1.0, 0.5, 0.2])
    p.add_argument("--match", choices=["core", "all"], default="core",
                   help="atoms compared: the rigid core (identity.conformers.core_rmsd) or "
                        "every atom, H included, by canonical index")
    p.add_argument("--out", type=Path, default=None)
    a = p.parse_args(argv)

    from mofsbu.geometry._linalg import kabsch
    from mofsbu.geometry.connectivity import connectivity_check
    from mofsbu.graph.canon import canonical_index_map
    from mofsbu.identity.conformers import core_atoms
    from mofsbu.registry import BlobStore
    from mofsbu.registry.api import geometry_graph
    from mofsbu.registry.db import ReadOnlyRegistry

    con = sqlite3.connect(f"file:{a.db.resolve()}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    reg = ReadOnlyRegistry(conn=con, store=BlobStore(a.store or a.db.parent / "store"))
    by_sid = load(a.trajectories, a.small, a.large)
    core: dict[int, tuple[list[int], list[int]]] = {}     # gid -> (canonical keys, rows)
    for starts in by_sid.values():
        for s in starts:
            s.graph = geometry_graph(reg, s.gid)        # rows of this start, read through its link
            canon = canonical_index_map(s.graph)
            atoms = core_atoms(s.graph) if a.match == "core" else range(len(s.graph))
            rows = sorted(atoms, key=lambda i: canon[i])
            core[s.gid] = ([canon[i] for i in rows], rows)

    cache: dict[tuple, float | None] = {}

    def rmsd(sa: Start, xa, sb: Start, xb):
        """`identity.conformers.core_rmsd`, with each start's canonical core computed once."""
        key = (sa.gid, id(xa), sb.gid, id(xb))
        if key not in cache:
            (ka, ra), (kb, rb) = core[sa.gid], core[sb.gid]
            if ka != kb or len(ka) < 3:
                cache[key] = None
            else:
                pa, pb = np.asarray(xa)[ra], np.asarray(xb)[rb]
                rot, trans = kabsch(pa, pb)
                moved = (rot @ pa.T).T + trans
                cache[key] = float(np.sqrt(np.mean(np.sum((moved - pb) ** 2, axis=1))))
        return cache[key]

    def changed(s: Start, xyz) -> bool:
        return connectivity_check(s.symbols, xyz, s.graph).changed

    for starts in by_sid.values():
        for s in starts:
            s.final_changed = changed(s, s.final)

    policies = []
    for n in a.every:
        for theta in a.theta:
            for f_d in a.fd:
                rows = [replay(st, every=n, theta=theta, f_d=f_d, rmsd=rmsd)
                        for st in by_sid.values()]
                policies.append({"every": n, "theta": theta, "f_d": f_d} | score(rows))
    bonds = bond_stops((s for st in by_sid.values() for s in st), changed)
    n_changed = sum(s.final_changed for st in by_sid.values() for s in st)
    print(f"{len(by_sid)} structures, {sum(map(len, by_sid.values()))} starts, "
          f"{n_changed} ending as another species (excluded from minima)\n")
    print(f"{'every':>5} {'theta':>5} {'f_d':>5} {'saved':>6} {'finish':>6} {'stops':>5} "
          f"{'false':>5} {'lost':>4} {'regret':>7} {'vs base':>7}")
    for r in sorted(policies, key=lambda r: (r["lost_best"], -r["saved_small"])):
        fmt = lambda v: "   -  " if v is None else f"{v:7.2f}"  # noqa: E731
        print(f"{r['every']:>5} {r['theta']:>5.2f} {r['f_d']:>5} {r['saved_small']:>6.1%} "
              f"{r['finishes_avoided']:>6.1%} {r['stops']:>5} {r['false_merges']:>5} "
              f"{r['lost_best']:>4} {fmt(r['regret_max'])} {fmt(r['vs_base_max'])}")
    print("\nbonding-stop (measured only):", json.dumps(bonds))
    if a.out:
        a.out.write_text(json.dumps({"policies": policies, "bond_stops": bonds}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
