"""Give chosen species a vibrational spectrum, so reactions among them can be priced as ΔG(T).

    gpujob -g 1 -- python scripts/thermo.py --db data/campaigns/x/x.db \\
        --structures 166 5113 --media alpb:water alpb:dmf

Per structure (D38, recipe measured in phase-3 Step 0):
  1. its lowest-energy intact ML geometry from `--ml-model`;
  2. tightened to `--fmax` (0.01 eV/Å) in double precision with `--optimizer`, preconditioned
     LBFGS by default (D39: it reached the identity's lowest minimum in 6 of 8 Cu–anthrarufin
     identities against 1 of 8 for plain LBFGS, at the same cost), and stored as a relaxation
     of it, so it gets the usual connectivity and arrangement verdicts; a changed one is
     reported and goes no further;
  3. the analytic Hessian in float64 (cuEquivariance when MOFSBU_MACE_CUEQ is set, D36);
  4. a mode beyond 50i cm⁻¹ gets a push along it (0.1 Å, then 0.3 Å) and another
     tightening, kept only if it finds lower ground; failing that, or with the mode still
     there, the geometry is reported `not_a_minimum` and gets no spectrum;
  5. the spectrum (with σ from the graph's automorphisms that are rotations of the
     geometry) is stored with `registry.put_vibrations`, and the new geometry is corrected
     into each `--media` continuum, so its E, dG_solv and G_corr are one geometry's.

Then `reaction_balanced_energy(..., temperature=T)` prices ΔG at any T.  A structure whose
best geometry already has a spectrum is skipped.  Expensive (~1–2 min per 50-atom species on
one card): pick the species an equation needs, not a whole campaign.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mofsbu._types import CanonicalisationError, Fidelity  # noqa: E402
from mofsbu.config import data_root, store_root  # noqa: E402
from mofsbu.energy.backends import backend_for, ml_backend_key  # noqa: E402
from mofsbu.energy.solvation import correct  # noqa: E402
from mofsbu.energy.thermo import (  # noqa: E402
    KCAL_PER_EV,
    NOT_A_MINIMUM_CM1,
    TEMPERATURE_PRESETS,
    Spectrum,
    free_energy,
    is_linear,
    normal_modes,
    principal_moments,
    symmetry_number,
)
from mofsbu.graph.canon import automorphism_group  # noqa: E402
from mofsbu.registry import (  # noqa: E402
    BlobStore,
    Registry,
    geometry_xyz,
    get_vibrations,
    put_geometry,
    put_vibrations,
)
from mofsbu.registry.api import geometry_graph  # noqa: E402
from mofsbu.runner import read_xyz  # noqa: E402

#: Largest atom displacement (Å) of the pushes off an imaginary mode, tried in order.  0.1 Å
#: alone can fall back onto a symmetric saddle: LBFGS has no line search, and on linear
#: water its second step overshot back to 180° and converged on the zero-force saddle.
PUSHES = (0.1, 0.3)
#: A push counts only if the re-tightened geometry is this much lower (eV).
PUSH_GAIN = 1e-3


def best_geometry(reg, structure_id: int, model: str) -> int | None:
    row = reg.conn.execute(
        "SELECT g.id FROM geometries g JOIN methods m ON m.id = g.method_id "
        "WHERE g.structure_id=? AND g.fidelity=? AND m.method=? AND g.energy IS NOT NULL "
        "AND m.solvent IS NULL AND g.connectivity_changed IS NOT 1 "
        "AND g.arrangement_changed IS NOT 1 "
        "ORDER BY (g.converged IS 1) DESC, g.energy ASC LIMIT 1",
        (structure_id, int(Fidelity.ML), model)).fetchone()
    return None if row is None else int(row["id"])


def sigma(reg, geometry_id: int, positions) -> tuple[int, str]:
    try:
        perms = automorphism_group(geometry_graph(reg, geometry_id))
    except CanonicalisationError as exc:
        return 1, f"sigma 1: automorphism group not enumerated ({exc})"
    s = symmetry_number(perms, positions)
    return s, f"{s} of {len(perms)} graph automorphisms are rotations within 0.1 A"


def relax(backend, symbols, coords, graph, a):
    """Tighten in double precision with `a.optimizer` (D39)."""
    return backend.relax(list(symbols), np.asarray(coords, dtype=float),
                         charge=int(graph.charge), multiplicity=int(graph.multiplicity),
                         fmax=a.fmax, steps=a.steps, optimizer=a.optimizer)


def store(reg, structure_id, source_gid, graph, r):
    """File relaxation `r` as one of `source_gid`; (geometry id, bonding/arrangement changed)."""
    put = put_geometry(reg, structure_id, r.to_xyz(graph.name or ""), fidelity=r.fidelity,
                       method=r.method, energy=r.energy, converged=r.converged,
                       relaxed_from=source_gid)
    verdict = reg.conn.execute("SELECT connectivity_changed c, arrangement_changed a "
                               "FROM geometries WHERE id=?", (put.id,)).fetchone()
    return put.id, bool(verdict["c"] or verdict["a"])


def spectrum_of(hess_backend, reg, gid, r, graph):
    from ase.data import atomic_masses, atomic_numbers

    masses = [float(atomic_masses[atomic_numbers[s]]) for s in r.symbols]
    x = np.asarray(r.positions, dtype=float)
    h = hess_backend.hessian(r.symbols, x, charge=int(graph.charge),
                             multiplicity=int(graph.multiplicity))
    freqs, modes = normal_modes(masses, x, h)
    s, note = sigma(reg, gid, x)
    return Spectrum(frequencies=freqs, moments=principal_moments(masses, x),
                    mass=sum(masses), linear=is_linear(x), symmetry_number=s), note, modes


def one(reg, structure_id: int, a, hess_backend) -> dict:
    from mofsbu.registry import get_graph

    model = hess_backend.method
    src = best_geometry(reg, structure_id, model)
    if src is None:
        return {"structure": structure_id, "status": f"no intact {model} geometry"}
    if get_vibrations(reg, src) is not None:
        return {"structure": structure_id, "status": "has a spectrum", "geometry": src}
    graph = get_graph(reg, structure_id)
    e0 = reg.conn.execute("SELECT energy FROM geometries WHERE id=?", (src,)).fetchone()[0]
    t = time.perf_counter()
    r = relax(hess_backend, *read_xyz(geometry_xyz(reg, src)), graph, a)
    gid, changed = store(reg, structure_id, src, graph, r)
    if changed:
        return {"structure": structure_id, "status": "bonding or arrangement changed on "
                "tightening; filed by the usual verdicts, no spectrum", "geometry": gid}
    spec, note, modes = spectrum_of(hess_backend, reg, gid, r, graph)
    pushed = False
    if spec.frequencies and spec.lowest < -NOT_A_MINIMUM_CM1:
        # Pushed and re-tightened in memory; only a push that finds lower ground is stored.
        saddle, lowest = r, spec.lowest
        for amplitude in PUSHES:
            trial = relax(hess_backend, r.symbols,
                          np.asarray(saddle.positions) + amplitude * modes[0], graph, a)
            if trial.energy < saddle.energy - PUSH_GAIN:
                pushed = amplitude
                break
        else:
            return {"structure": structure_id, "geometry": gid, "status":
                    f"not_a_minimum: {lowest:.0f}i cm-1; pushes of {PUSHES} A found no "
                    f"lower geometry"}
        gid, changed = store(reg, structure_id, gid, graph, trial)
        r = trial
        if changed:
            return {"structure": structure_id, "status": "bonding changed after the push",
                    "geometry": gid}
        spec, note, _ = spectrum_of(hess_backend, reg, gid, r, graph)
        if spec.lowest < -NOT_A_MINIMUM_CM1:
            return {"structure": structure_id, "geometry": gid, "status":
                    f"not_a_minimum: {spec.lowest:.0f}i cm-1 after a push of {pushed} A"}
    put_vibrations(reg, gid, method=r.method, spectrum=spec, symmetry_note=note)
    for medium in a.media:
        correct(reg, gid, medium)
    mult = int(graph.multiplicity)
    return {"structure": structure_id, "status": "ok", "geometry": gid, "pushed": pushed,
            "dE_tighten_kcal": round((r.energy - e0) * KCAL_PER_EV, 2),
            "n_imag": spec.n_imag, "lowest_cm1": round(spec.lowest, 1),
            "sigma": spec.symmetry_number, "seconds": round(time.perf_counter() - t, 1),
            **{f"G_corr_{T:g}K_kcal": round(free_energy(spec, T, mult).g_corr * KCAL_PER_EV, 2)
               for T in TEMPERATURE_PRESETS}}


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__)
    p.add_argument("--db", type=Path, default=data_root() / "registry.db")
    p.add_argument("--store", type=Path, default=None)
    p.add_argument("--structures", type=int, nargs="+", required=True)
    p.add_argument("--ml-model", default="mace-omol-0")
    p.add_argument("--optimizer", default="precon_lbfgs", choices=("precon_lbfgs", "lbfgs"),
                   help="tightening optimiser, double precision either way (D39)")
    p.add_argument("--fmax", type=float, default=0.01, help="eV/Å (Step 0: 0.01)")
    p.add_argument("--steps", type=int, default=3000)
    p.add_argument("--media", nargs="*", default=["alpb:water"],
                   help="continua to correct the tightened geometry into")
    a = p.parse_args(argv)

    import json

    hess = backend_for(Fidelity.ML, ml_model=a.ml_model, default_dtype="float64")
    if not hasattr(hess, "hessian"):
        raise SystemExit(f"{ml_backend_key(a.ml_model)}: no analytic Hessian")
    store = BlobStore(a.store or store_root())
    with Registry(a.db, store) as reg:
        reg.migrate()
        for sid in a.structures:
            out = one(reg, sid, a, hess)
            reg.conn.commit()
            print(json.dumps(out), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
