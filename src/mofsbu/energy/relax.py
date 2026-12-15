"""Geometry optimisation — the caller-facing half of the energy layer (M7).

The signature was settled in M3 and is unchanged: the runner, the spec and the UI were
all written against it while the body raised.  What arrives now is the body, plus one
thing the stub could not have: `available_modes` reports what this MACHINE can run,
asked of the backends themselves, so the UI's disabled options track the environment
instead of a hard-coded dict that was true when it was typed.
"""
from __future__ import annotations

import os
from collections.abc import Sequence
from contextlib import contextmanager
from dataclasses import replace
from typing import Any

from mofsbu._types import (
    DEFAULT_RELAX_FMAX,
    DEFAULT_RELAX_STEPS,
    EnergyBackendUnavailable,
    Fidelity,
)
from mofsbu.energy.backends import RelaxResult, backend_for

#: How an ML relaxation may run (spec `relax_dtype`).  `float32` relaxes in single precision,
#: then finishes in double from that geometry, so the stored energy, forces and convergence
#: are double-precision; measured on 40 Cu–anthrarufin complexes: 4.4× faster, the double
#: stage taking 0 steps on all 40, energies within 0.002 meV (median) of a double relaxation.
RELAX_DTYPES = ("float64", "float32")

#: cuBLAS needs a fixed workspace to be deterministic, and reads it when CUDA starts in the
#: process; relax workers set it at start-up (`runner._worker_process`), this is the fallback.
CUBLAS_DETERMINISTIC = ":4096:8"


@contextmanager
def _deterministic_torch():
    """Repeatable PyTorch for the duration; the previous settings restored after.

    Two sources of run-to-run difference, both measured on MACE-OMOL in single precision:
    * GPU sums in a varying order: repeated force evaluations on one 65-atom complex differed
      by up to 1.7e-5 eV/Å (4.3e-14 in double), enough for a relaxation on a flat surface to
      end in a neighbouring minimum.  Deterministic algorithms remove it.
    * TorchScript fusion: e3nn's compiled code runs unfused for its first calls in a process
      and fused after, so a worker's first relaxation differed (1.3e-7 Å) from its later
      ones.  Fusion off makes a result independent of what the process ran before.
    Together: 40 of 40 relaxations bit-identical across two processes, at 4.3× over double
    (fusion off is no slower).  The fuser switches are private `torch._C` functions.
    """
    import torch

    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", CUBLAS_DETERMINISTIC)
    before = (torch.are_deterministic_algorithms_enabled(),
              torch._C._jit_texpr_fuser_enabled(), torch._C._jit_can_fuse_on_gpu())
    torch.use_deterministic_algorithms(True)
    torch._C._jit_set_texpr_fuser_enabled(False)
    torch._C._jit_override_can_fuse_on_gpu(False)
    try:
        yield
    finally:
        torch.use_deterministic_algorithms(before[0])
        torch._C._jit_set_texpr_fuser_enabled(before[1])
        torch._C._jit_override_can_fuse_on_gpu(before[2])


def with_relax_dtype(method: Any, relax_dtype: str) -> Any:
    """The method row of a relaxation run at `relax_dtype`: double leaves it as it always was."""
    if relax_dtype == "float64":
        return method
    return replace(method, extras={**method.extras, "relax_dtype": relax_dtype})

# Which fidelity each run mode is asking for.  One place, because the spec, the planner
# and the capability read-out all need the same answer.
# Whether the RUNNER actually performs a relaxation.  It now does: a completed build task
# emits a `relax` follow-up task, and `runner._execute_relax` stores the result as a
# second geometry row chained by `relaxed_from`.
#
# The flag stays because the question it answers is a real one and was answered wrongly
# for a whole milestone: rev 16 shipped the planner's pre-flight WITHOUT the executor, so
# a 500-structure `ml_go` run passed every check, left the GPU idle, and wrote 281 raw
# constructs under a label saying they had been optimised.  `mode_status()` reports
# `backend_available` and `wired` separately for the same reason — "MACE imports" and
# "MACE will run" are different claims.
RELAXATION_IS_EXECUTED = True

MODE_FIDELITY: dict[str, Fidelity] = {
    "construct": Fidelity.RAW,
    "ml_go": Fidelity.ML,
    "xtb_go": Fidelity.XTB,
    "dft_go": Fidelity.DFT,
}


def relax_geometry(coords: Any, symbols: Sequence[str], *, charge: int, multiplicity: int,
                   target: Fidelity, solvent: str | None = None,
                   max_steps: int = DEFAULT_RELAX_STEPS, fmax: float = DEFAULT_RELAX_FMAX,
                   ml_model: str | None = None, relax_dtype: str = "float64") -> RelaxResult:
    """Optimise a geometry to the requested fidelity, returning coords + energy.

    Raises `NotBuiltYet` if no backend serves that rung (DFT), and
    `EnergyBackendUnavailable` if one does but is not installed here — the laptop and
    the workstation give different answers to the second question and the same answer
    to the first, which is why they are different exceptions.
    """
    if relax_dtype not in RELAX_DTYPES:
        raise ValueError(f"relax_dtype must be one of {RELAX_DTYPES}, got {relax_dtype!r}")
    backend = backend_for(target, ml_model=ml_model)
    if not backend.available():
        raise EnergyBackendUnavailable(
            f"{target.name} relaxation needs the {backend.name} backend: "
            f"{backend.install_hint()}")
    if relax_dtype == "float64" or target is not Fidelity.ML:
        return backend.relax(list(symbols), coords, charge=charge, multiplicity=multiplicity,
                             solvent=solvent, fmax=fmax, steps=max_steps)
    fast = backend_for(target, ml_model=ml_model, default_dtype=relax_dtype)
    with _deterministic_torch():                  # repeatable: same start, same result
        first = fast.relax(list(symbols), coords, charge=charge, multiplicity=multiplicity,
                           solvent=solvent, fmax=fmax, steps=max_steps)
        final = backend.relax(list(symbols), first.positions, charge=charge,
                              multiplicity=multiplicity, solvent=solvent, fmax=fmax,
                              steps=max_steps)
    return replace(final, method=with_relax_dtype(final.method, relax_dtype),
                   n_steps=first.n_steps + final.n_steps, initial_energy=first.initial_energy)


def single_point(coords: Any, symbols: Sequence[str], *, charge: int, multiplicity: int,
                 target: Fidelity, solvent: str | None = None,
                 ml_model: str | None = None):
    """One energy, no relaxation.  The other half of what the reference scheme needs."""
    backend = backend_for(target, ml_model=ml_model)
    if not backend.available():
        raise EnergyBackendUnavailable(
            f"{target.name} single point needs the {backend.name} backend: "
            f"{backend.install_hint()}")
    return backend.single_point(list(symbols), coords, charge=charge,
                                multiplicity=multiplicity, solvent=solvent)


def available_modes(ml_model: str | None = None) -> dict[str, bool]:
    """Which run modes can actually execute, asked of the backends, not asserted.

    `construct` is always true — it is the placer, not a backend.  Everything else is
    true only if the stack behind it imports on this machine, so the same build shows
    `xtb_go` enabled on the workstation and disabled on a laptop without xTB, with no
    code change and no stale string in the markup.
    """
    return {mode: entry["available"] for mode, entry in mode_status(ml_model).items()}


def mode_status(ml_model: str | None = None) -> dict[str, dict[str, Any]]:
    """`available_modes` plus the reason, for a UI that has to explain a disabled option.

    `ml_model` is the model a SPEC asks for.  It matters here and not only at run time:
    a machine with mace-torch 0.3.6 can run `ml_go` with MACE-MP-0 and cannot run it
    with MACE-OMOL-0, and a planner that answered "ml_go is available" without being
    told which model would queue 500 tasks that all fail at the first import.
    """
    out: dict[str, dict[str, Any]] = {
        "construct": {"available": True, "backend": "placer", "backend_available": True,
                      "wired": True, "note": "", "method": "raw-construct",
                      "charge_aware": True}}
    for mode, fidelity in MODE_FIDELITY.items():
        if mode == "construct":
            continue
        try:
            backend = backend_for(fidelity, ml_model=ml_model)
        except Exception as exc:                                        # noqa: BLE001
            out[mode] = {"available": False, "backend": None, "backend_available": False,
                         "wired": RELAXATION_IS_EXECUTED, "note": str(exc),
                         "method": None, "charge_aware": None}
            continue
        # Two independent questions, kept apart on purpose: is the stack installed on
        # this machine, and does the pipeline call it?  Collapsing them is how "MACE is
        # importable" got reported to the user as "MACE will run".
        installed = backend.available()
        note = ""
        if not RELAXATION_IS_EXECUTED:
            note = ("the runner does not execute relaxations yet: `runner.execute` stores "
                    "the raw construct and never calls the backend, so this mode would "
                    "silently return unoptimised geometries")
        elif not installed:
            note = f"not installed here — {backend.install_hint()}"
        out[mode] = {"available": installed and RELAXATION_IS_EXECUTED,
                     "backend": backend.name, "backend_available": installed,
                     "wired": RELAXATION_IS_EXECUTED, "note": note,
                     # Which THEORY, not just which rung.  Two ML models sit on the same
                     # rung and produce numbers that must never be subtracted from one
                     # another, so the name travels with the capability read-out.
                     "method": getattr(backend, "method", None),
                     "charge_aware": bool(getattr(backend, "charge_aware", True))}
    return out


def ml_model_status() -> dict[str, dict[str, Any]]:
    """Both ML foundation models, side by side, for the UI's model picker.

    Not folded into `mode_status()`: that answers "can this run mode execute", and this
    answers "which theory would it be", which is the question the archived MP-0 numbers
    could not answer about themselves.
    """
    from mofsbu.config import ml_backend
    from mofsbu.energy.backends import ML_BACKENDS, get_backend

    declared = ml_backend()
    out: dict[str, dict[str, Any]] = {}
    for key in ML_BACKENDS:
        backend = get_backend(key)
        out[key] = {"method": backend.method, "available": backend.available(),
                    "declared": key == declared,
                    "charge_aware": backend.charge_aware,
                    "spin_aware": backend.spin_aware,
                    "training_set": getattr(backend, "training_set", ""),
                    "note": "" if backend.available() else backend.install_hint()}
    return out
