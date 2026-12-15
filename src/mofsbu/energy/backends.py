"""Which backend serves which request: the registry, and the names callers import.

The backends live in `energy.base` (shared types), `null`, `xtb`, `mace` and `dft`; this
module maps a key or a fidelity rung to one, and re-exports the names scripts and tests use.
"""
from __future__ import annotations

from typing import Any

from mofsbu._types import Fidelity
from mofsbu.energy.base import EnergyBackend, EnergyResult, OnStep, RelaxResult
from mofsbu.energy.dft import DFTBackend
from mofsbu.energy.mace import (
    MACEBackend,
    MACEMHBackend,
    MACEOmolBackend,
    MACEPolarBackend,
)
from mofsbu.energy.null import NullBackend
from mofsbu.energy.xtb import XTBBackend

__all__ = [
    "DFTBackend", "EnergyBackend", "EnergyResult", "MACEBackend", "MACEMHBackend",
    "MACEOmolBackend", "MACEPolarBackend", "ML_BACKENDS", "NullBackend", "OnStep",
    "RelaxResult", "XTBBackend", "available_backends", "backend_for", "get_backend",
    "ml_backend_key",
]


def _polar(size: str):
    def make(**kwargs: Any) -> MACEPolarBackend:
        return MACEPolarBackend(model=f"polar-1-{size}", **kwargs)
    return make


_BACKENDS: dict[str, Any] = {"xtb": XTBBackend, "mace": MACEBackend,
                             "mace_omol": MACEOmolBackend, "mace_mh": MACEMHBackend,
                             "mace_polar_s": _polar("s"), "mace_polar_m": _polar("m"),
                             "mace_polar_l": _polar("l"),
                             "dft": DFTBackend, "null": NullBackend}

#: Backend keys that serve the ML rung.  More than one, which is the whole point: the
#: ladder says how good a number is, not which theory produced it.
ML_BACKENDS = ("mace", "mace_omol", "mace_mh", "mace_polar_s", "mace_polar_m", "mace_polar_l")

# Which backend serves each rung of the ladder.  FF is RDKit's MMFF, which lives in
# `geometry.embed` and is not an EnergyBackend — it produces geometries, not comparable
# energies.  DFT is GPU4PySCF (`energy.dft`).
#
# ML is deliberately absent from this table.  It has two backends and picking between
# them is a DECLARED choice (`MOFSBU_ML_MODEL`, or `BuildSpec.ml_model`), not a lookup —
# see `ml_backend_key` below.
_BY_FIDELITY = {Fidelity.XTB: "xtb", Fidelity.DFT: "dft"}


def ml_backend_key(ml_model: str | None = None) -> str:
    """Which ML backend a request means: the one named, else the one declared.

    `None` is not "whichever" — it is "whatever this machine declares", which
    `config.ml_backend()` answers and which lands in the `methods` row either way, so a
    number never loses the name of the model that made it.
    """
    from mofsbu.config import resolve_ml_backend

    return resolve_ml_backend(ml_model)


def get_backend(name: str, **kwargs: Any) -> EnergyBackend:
    """A backend by its registry key (`xtb`, `mace_omol`, `dft`, ...); unknown keys raise."""
    try:
        cls = _BACKENDS[name]
    except KeyError:
        raise ValueError(f"unknown backend {name!r}; have {sorted(_BACKENDS)}") from None
    return cls(**kwargs)


def backend_for(fidelity: Fidelity, *, ml_model: str | None = None,
                **kwargs: Any) -> EnergyBackend:
    """The backend that produces geometries at this rung, or a reason why not."""
    if fidelity is Fidelity.ML:
        return get_backend(ml_backend_key(ml_model), **kwargs)
    if fidelity not in _BY_FIDELITY:
        from mofsbu._types import NotBuiltYet

        raise NotBuiltYet(
            f"no energy backend serves {fidelity.name}. "
            f"{fidelity.name} geometries come from the constructor, not from a backend.")
    return get_backend(_BY_FIDELITY[fidelity], **kwargs)


def available_backends() -> dict[str, bool]:
    """What this machine can actually run.  The UI reads this rather than guessing."""
    return {name: get_backend(name).available() for name in _BACKENDS}
