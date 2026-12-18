"""What every energy backend shares: result types, the protocol, the base class, the optimiser.

Three things the backends are careful about:

* **Charge and spin are inputs.**  The multiplicity is part of the `MethodSpec` stored with
  every number, so two energies can be checked for comparability instead of assumed so.
* **A backend that cannot see charge says so.**  `charge_aware` is a property of the
  backend, and `energy.reference` refuses a charge-blind one on a charged equation.
* **A missing stack is not a missing feature.**  `EnergyBackendUnavailable` means "install
  it"; `NotBuiltYet` means "it is not written".
"""
from __future__ import annotations

import importlib.metadata
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any, Protocol, runtime_checkable

from mofsbu._types import (
    DEFAULT_RELAX_FMAX,
    DEFAULT_RELAX_STEPS,
    EnergyBackendUnavailable,
    Fidelity,
    MethodSpec,
)
from mofsbu.versions import ALGO_VERSIONS


def _installed_version(*distributions: str) -> str:
    """The version of whichever distribution is actually installed.

    Ground rule 6 says a stored number carries the version of the recipe that made it,
    and `tblite` exposes no `__version__` attribute at all — asking for one yields
    "unknown", which then becomes a `methods` row that two different builds of the code
    share.  The package metadata is the thing that is always there.
    """
    for name in distributions:
        try:
            return importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            continue
    return "unknown"


# ── results ──────────────────────────────────────────────────────────────────


@dataclass(frozen=True)
class EnergyResult:
    """One energy, with the thing that produced it attached.  Ground rule 3."""

    energy: float                       # eV
    method: MethodSpec
    fidelity: Fidelity
    converged: bool = True
    extras: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class RelaxResult:
    """A relaxation: the moved coordinates AND the energy they belong to."""

    symbols: tuple[str, ...]
    positions: Any                      # (n, 3) float array
    energy: float
    method: MethodSpec
    fidelity: Fidelity
    converged: bool
    n_steps: int
    fmax: float
    initial_energy: float | None = None

    @property
    def relaxation_energy(self) -> float | None:
        """How far the geometry fell.  A large drop means the construct was poor."""
        if self.initial_energy is None:
            return None
        return self.energy - self.initial_energy

    def to_xyz(self, comment: str = "") -> str:
        lines = [str(len(self.symbols)), comment]
        for sym, (x, y, z) in zip(self.symbols, self.positions, strict=True):
            lines.append(f"{sym:<2s} {float(x):15.8f} {float(y):15.8f} {float(z):15.8f}")
        return "\n".join(lines) + "\n"


# ── the protocol ─────────────────────────────────────────────────────────────


@runtime_checkable
class EnergyBackend(Protocol):
    """One interface for xTB, an MLIP, and the test double.

    `symbols` + `positions` rather than an ASE `Atoms` object on purpose: ASE is an
    implementation detail of two of the three backends, and the registry stores .xyz.
    """

    name: str
    fidelity: Fidelity
    charge_aware: bool
    spin_aware: bool

    def available(self) -> bool: ...

    def method_spec(self, *, charge: int, multiplicity: int,
                    solvent: str | None = None) -> MethodSpec: ...

    def single_point(self, symbols: Sequence[str], positions: Any, *,
                     charge: int, multiplicity: int,
                     solvent: str | None = None) -> EnergyResult: ...

    def relax(self, symbols: Sequence[str], positions: Any, *,
              charge: int, multiplicity: int, solvent: str | None = None,
              fmax: float = DEFAULT_RELAX_FMAX, steps: int = DEFAULT_RELAX_STEPS,
              on_step: OnStep | None = None) -> RelaxResult: ...


#: Called once per optimiser point, the start first, with the energy (eV), the largest atomic
#: force (eV/Å) and the coordinates (Å, an (n, 3) copy) at that point.  For trajectory capture
#: (`scripts/funnel_eval.py --trajectories`); a relaxation without it is unchanged.
OnStep = Callable[[float, float, Any], None]


class _Base:
    name = "base"
    fidelity = Fidelity.RAW
    charge_aware = True
    spin_aware = True
    code = "base"
    method = "base"

    def available(self) -> bool:
        return True

    def code_version(self) -> str:
        return "0"

    def method_spec(self, *, charge: int, multiplicity: int,
                    solvent: str | None = None) -> MethodSpec:
        extras: dict[str, Any] = {"algo": ALGO_VERSIONS["energy_backends"]}
        if not self.charge_aware:
            # Recorded in the method row, so a stored number carries the caveat with it
            # rather than relying on whoever reads it later remembering.
            extras["charge_blind"] = True
        return MethodSpec(code=self.code, code_version=self.code_version(),
                          method=self.method, solvent=solvent,
                          charge=charge, multiplicity=multiplicity, extras=extras)

    def _require(self) -> None:
        if not self.available():
            raise EnergyBackendUnavailable(
                f"{self.name} backend: {self.install_hint()}")

    def install_hint(self) -> str:
        return "not installed"

    @staticmethod
    def _ase_atoms(symbols: Sequence[str], positions: Any) -> Any:
        """An isolated molecule as ASE `Atoms` (no periodic boundaries)."""
        from ase import Atoms

        atoms = Atoms(symbols=list(symbols), positions=positions)
        atoms.pbc = False
        return atoms


def _max_force(forces: Any) -> float:
    return float(max(math.sqrt(float(f @ f)) for f in forces))


#: The optimisers `optimise` runs, by name.  `precon_lbfgs` is ASE's PreconLBFGS with an
#: exponential preconditioner and an Armijo line search (D39): double precision only, since
#: its line search and curvature update cannot resolve energies near convergence in float32.
OPTIMIZERS = ("lbfgs", "precon_lbfgs")
#: `Exp` preconditioner parameters (Å).  Fixed, because ASE's own estimate of the
#: nearest-neighbour distance fails on a molecule with an isolated atom; untuned (D39).
PRECON_A, PRECON_R_NN, PRECON_R_CUT = 3.0, 1.1, 3.0


def optimise(backend: _Base, atoms: Any, symbols: Sequence[str], charge: int,
             multiplicity: int, solvent: str | None, fmax: float, steps: int,
             on_step: OnStep | None, *, optimizer: str = "lbfgs") -> RelaxResult:
    """Relax `atoms` (calculator attached) with a named optimiser; shared by every ASE backend."""
    if optimizer not in OPTIMIZERS:
        raise ValueError(f"unknown optimizer {optimizer!r}; have {OPTIMIZERS}")
    if optimizer == "precon_lbfgs" and getattr(backend, "default_dtype", "float64") != "float64":
        raise ValueError(f"precon_lbfgs needs double precision; this backend runs "
                         f"{backend.default_dtype} (D39)")
    e0 = float(atoms.get_potential_energy())
    if optimizer == "precon_lbfgs":
        from ase.optimize.precon import Exp, PreconLBFGS

        opt = PreconLBFGS(atoms, precon=Exp(A=PRECON_A, r_NN=PRECON_R_NN, r_cut=PRECON_R_CUT),
                          use_armijo=True, logfile=None)
    else:
        from ase.optimize import LBFGS

        opt = LBFGS(atoms, logfile=None)
    if on_step is not None:
        # ASE calls observers at the start and after each step; energy and forces are
        # cached by then, so observing costs no extra evaluation.
        opt.attach(lambda: on_step(float(atoms.get_potential_energy()),
                                   _max_force(atoms.get_forces()),
                                   atoms.get_positions().copy()))
    converged = bool(opt.run(fmax=fmax, steps=steps))
    return RelaxResult(
        symbols=tuple(symbols), positions=atoms.get_positions(),
        energy=float(atoms.get_potential_energy()),
        method=backend.method_spec(charge=charge, multiplicity=multiplicity, solvent=solvent),
        fidelity=backend.fidelity, converged=converged,
        n_steps=int(opt.get_number_of_steps()), fmax=_max_force(atoms.get_forces()),
        initial_energy=e0)
