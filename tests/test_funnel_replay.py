"""The funnel replay (F1) scores dedup policies correctly, on synthetic trajectories."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

from funnel_replay import Start, bond_stops, replay, score  # noqa: E402


def _rmsd(sa, xa, sb, xb):
    return float(np.sqrt(np.mean(np.sum((np.asarray(xa) - np.asarray(xb)) ** 2, axis=1))))


def _start(gid, path, *, e_large, fmax=None, finish=10):
    """A start whose frames walk `path` (a list of x offsets), every 5 points."""
    frames = [(5 * i, np.array([[x, 0.0, 0.0], [x + 1.0, 0.0, 0.0], [x, 1.0, 0.0]]))
              for i, x in enumerate(path)]
    steps = 5 * (len(path) - 1)
    f = np.linspace(2.0, 0.04, steps + 1) if fmax is None else fmax
    return Start(sid=1, gid=gid, fmax=f, frames=frames, e_large=e_large, e_base=e_large,
                 finish_steps=finish)


def test_a_start_heading_into_a_known_minimum_is_stopped_as_its_duplicate():
    a = _start(1, [3.0, 1.0, 0.0, 0.0], e_large=-10.0)
    b = _start(2, [2.0, 0.05, 0.02, 0.0], e_large=-10.0)        # reaches A's minimum early
    c = _start(3, [-3.0, -4.0, -5.0, -5.0], e_large=-9.0)       # a minimum of its own
    r = replay([a, b, c], every=5, theta=0.15, f_d=float("inf"), rmsd=_rmsd)
    assert [h["gid"] for h in r["stopped"]] == [2]
    assert r["stopped"][0]["into"] == 1 and not r["stopped"][0]["false_merge"]
    assert r["kept"] == 2 and r["small_steps_used"] < r["small_steps"]
    assert r["finish_steps_saved"] == 10 and not r["lost_best"] and r["regret"] == 0


def test_a_lone_best_lost_to_an_aggressive_theta_is_reported():
    a = _start(1, [0.0, 0.0, 0.0, 0.0], e_large=-10.0)
    # passes near A's minimum, then falls into a lower one of its own
    b = _start(2, [3.0, 0.2, 1.5, 3.0], e_large=-12.0)
    r = replay([a, b], every=5, theta=0.5, f_d=float("inf"), rmsd=_rmsd)
    assert r["stopped"] and r["stopped"][0]["false_merge"]
    assert r["lost_best"] and abs(r["regret"] - 2.0 * 23.060548) < 1e-6
    safe = replay([a, b], every=5, theta=0.1, f_d=float("inf"), rmsd=_rmsd)
    assert not safe["stopped"] and not safe["lost_best"]


def test_the_force_gate_holds_a_merge_until_the_start_has_settled():
    a = _start(1, [0.0, 0.0, 0.0, 0.0], e_large=-10.0)
    b = _start(2, [2.0, 0.05, 0.0, 0.0], e_large=-10.0, fmax=np.full(16, 0.8))
    assert not replay([a, b], every=5, theta=0.15, f_d=0.5, rmsd=_rmsd)["stopped"]
    assert replay([a, b], every=5, theta=0.15, f_d=1.0, rmsd=_rmsd)["stopped"]


def test_nothing_is_merged_at_theta_zero_and_the_score_says_so():
    starts = [_start(i, [1.0, 0.0, 0.0, 0.0], e_large=-10.0) for i in (1, 2, 3)]
    s = score([replay(starts, every=5, theta=0.0, f_d=float("inf"), rmsd=_rmsd)])
    assert s["saved_small"] == 0 and s["stops"] == 0 and s["lost_best"] == 0


def test_a_passing_bond_change_counts_as_a_false_bonding_stop():
    s = _start(1, [0.0, 1.0, 2.0, 3.0], e_large=-10.0)
    passing = lambda st, xyz: 0.5 < xyz[0, 0] < 1.5                 # noqa: E731  only mid-path
    lasting = lambda st, xyz: xyz[0, 0] > 1.5                       # noqa: E731  from then on
    assert bond_stops([s], passing) == {"fired": 1, "final_changed": 0, "false_stops": 1,
                                        "steps_saved_on_true_stops": 0}
    assert bond_stops([s], lasting) == {"fired": 1, "final_changed": 1, "false_stops": 0,
                                        "steps_saved_on_true_stops": 5}


def test_a_start_that_becomes_another_species_is_neither_a_minimum_nor_a_lost_best():
    """D31 files a bonding change as another species: its energy is not this identity's
    minimum, and no start is merged into it."""
    a = _start(1, [0.0, 0.0, 0.0, 0.0], e_large=-10.0)
    gone = _start(2, [4.0, 3.0, 2.0, 2.0], e_large=-20.0)       # far lower, but a ligand left
    gone.final_changed = True
    late = _start(3, [3.0, 2.05, 2.0, 2.0], e_large=-10.0)      # heads for `gone`'s minimum
    r = replay([a, gone, late], every=5, theta=0.15, f_d=float("inf"), rmsd=_rmsd)
    assert not r["stopped"]                                     # nothing merges into `gone`
    assert not r["lost_best"] and r["regret"] == 0
