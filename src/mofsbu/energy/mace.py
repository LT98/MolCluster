"""The MACE family: MP-0, OMOL-0, MH-1 and POLAR-1, one shared calculator per process."""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace
from typing import Any

from mofsbu._types import (
    DEFAULT_RELAX_FMAX,
    DEFAULT_RELAX_STEPS,
    EnergyBackendUnavailable,
    Fidelity,
    MethodSpec,
)
from mofsbu.electrons import check_spin
from mofsbu.energy.base import EnergyResult, RelaxResult, _Base, _installed_version, optimise

#: One MACE calculator per (loader, model, device, dtype, loader options) per process (#104):
#: backends are built per call, and the calculator holds the model on the GPU.
_CALCULATORS: dict[tuple, Any] = {}


def _shared_calculator(key: tuple, build: Callable[[], Any]) -> Any:
    calc = _CALCULATORS.get(key)
    if calc is None:
        calc = _CALCULATORS[key] = _load_mace_checkpoint(build)
    return calc


#: Set by `mace` on import so its checkpoints load under torch >= 2.6, and process-wide:
#: every later `torch.load` would then unpickle arbitrary code, with a warning each time.
_UNSAFE_LOAD_VAR = "TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD"


def _load_mace_checkpoint(build: Callable[[], Any]) -> Any:
    """Run `build` with `weights_only=False` given to exactly its `torch.load` calls (#96).

    A MACE checkpoint is a pickled `nn.Module`, so it cannot load with `weights_only=True`.
    The checkpoint is MACE's own foundation model.  The variable MACE set is removed, so
    every other `torch.load` in the process keeps torch's safe default.
    """
    import os

    import torch

    os.environ.pop(_UNSAFE_LOAD_VAR, None)
    real_load = torch.load

    def load(*args: Any, **kwargs: Any) -> Any:
        kwargs.setdefault("weights_only", False)
        return real_load(*args, **kwargs)

    torch.load = load
    try:
        return build()
    finally:
        torch.load = real_load


class MACEBackend(_Base):
    """MACE-MP-0, a universal MLIP — fast, and blind to charge and spin.

    `charge_aware = False` is the whole point of the flag.  MACE-MP-0 sees elements and
    positions; the formal charges this project tracks are invisible to it.  That makes
    it useful for polishing a construct and for ranking species of the SAME charge, and
    unusable for the reference scheme, which is exactly what `energy.reference` enforces
    rather than leaving to a docstring nobody reads at 2 a.m.

    `MACEOmolBackend` below is the same code path with a different foundation model and
    the flags flipped.  Everything the two share lives here; everything that differs is
    a class attribute, so "does this model see charge?" is answered in one place and
    travels into the `methods` row with every number.
    """

    name = "mace"
    fidelity = Fidelity.ML
    charge_aware = False
    spin_aware = False
    code = "mace"
    method = "MACE-MP-0"

    #: the factory in `mace.calculators` that loads this foundation model
    loader = "mace_mp"
    #: default checkpoint size for that factory
    default_model = "medium"
    #: what the model was trained on — recorded in the method row, because two MLIPs on
    #: the same rung of the ladder are still two different theories
    training_set = "Materials Project (MPtrj)"
    min_mace_version = "0.3.6"
    #: the largest multiplicity the training set holds; None = not limited, or not given one
    max_multiplicity: int | None = None

    def __init__(self, *, model: str | None = None, device: str | None = None,
                 default_dtype: str = "float64") -> None:
        from mofsbu.config import compute_device, device_label

        # The device is declared (`MOFSBU_DEVICE`), never detected; the method row records it
        # as declared (`device_label`), not as a pinned worker sees it.
        self.device_label = device_label() if device is None else device
        device = compute_device() if device is None else device
        self.model = self.default_model if model is None else model
        self.device = device
        self.default_dtype = default_dtype
        self._calc_cache: Any = None

    # -- availability ---------------------------------------------------

    def available(self) -> bool:
        try:
            import ase  # noqa: F401
            import torch  # noqa: F401
            from mace import calculators
        except Exception:
            return False
        # An installed mace-torch that predates this foundation model is NOT the same
        # failure as no mace-torch at all, and collapsing the two is how "MACE is
        # installed" becomes "MACE-OMOL-0 will run".  The loader either exists or it
        # does not, and `install_hint` says which upgrade fixes it.
        return hasattr(calculators, self.loader)

    def install_hint(self) -> str:
        return ("pip install torch --index-url https://download.pytorch.org/whl/cpu "
                f"&& pip install 'mace-torch>={self.min_mace_version}' ase")

    def code_version(self) -> str:
        return f"{_installed_version('mace-torch', 'mace')}/{self.model}"

    # -- the method row -------------------------------------------------

    def method_spec(self, *, charge, multiplicity, solvent=None) -> MethodSpec:
        if solvent is not None:
            raise ValueError(
                f"{self.method} has no solvation model; use xtb for a continuum")
        spec = super().method_spec(charge=charge, multiplicity=multiplicity, solvent=None)
        extras = {**spec.extras, "model": self.model, "device": self.device_label,
                  "training_set": self.training_set}
        if not self.spin_aware:
            # Same reasoning as `charge_blind`: the caveat is stored WITH the number.
            # Without it, an MP-0 energy for a sextet and one for a singlet are the same
            # float and nothing in the database says why.
            extras["spin_blind"] = True
        return replace(spec, extras=extras)

    # -- running it -----------------------------------------------------

    def _loader_kwargs(self) -> dict[str, Any]:
        """Options this backend passes to its `mace.calculators` loader beyond the model,
        device and dtype.  The one place a loader option is added."""
        from mofsbu.config import mace_cueq

        if not mace_cueq():
            return {}
        from mace.calculators.mace import CUEQQ_AVAILABLE

        if not CUEQQ_AVAILABLE:
            raise EnergyBackendUnavailable(
                "MOFSBU_MACE_CUEQ is set but cuEquivariance is not installed: pip install "
                "cuequivariance-torch cuequivariance-ops-torch-cu12, or unset it")
        return {"enable_cueq": True}

    def _calculator(self):
        if self._calc_cache is None:
            from mace import calculators
            factory = getattr(calculators, self.loader, None)
            if factory is None:                     # pragma: no cover - guarded by available()
                raise EnergyBackendUnavailable(
                    f"{self.name} backend: {self.install_hint()}")
            options = self._loader_kwargs()
            self._calc_cache = _shared_calculator(
                (self.loader, self.model, self.device, self.default_dtype,
                 tuple(sorted(options.items()))),
                lambda: factory(model=self.model, device=self.device,
                                default_dtype=self.default_dtype, **options))
        return self._calc_cache

    #: The `atoms.info` side of `MACECalculator.info_keys`, which maps internal name ->
    #: info key.  `spin` is the MULTIPLICITY (2S+1), not the unpaired count.
    charge_key = "charge"
    spin_key = "spin"

    def _atoms(self, symbols, positions, *, charge: int, multiplicity: int):
        """Build the ASE object, handing the model the electronic state IF it takes one.

        Setting these on a charge-blind model would be worse than useless: the keys are
        ignored, and the run would look configured.
        """
        atoms = self._ase_atoms(symbols, positions)
        if self.charge_aware:
            atoms.info[self.charge_key] = int(charge)
        if self.spin_aware:
            atoms.info[self.spin_key] = int(multiplicity)
        return atoms

    def _prepare(self, symbols, positions, charge: int, multiplicity: int, solvent):
        # The REQUEST is validated before the machine is: "you asked for a multiplicity
        # this electron count cannot reach" is true on the laptop and on the workstation,
        # and hiding it behind "mace-torch is not installed here" turns a permanent bug
        # into an environment problem.
        if solvent is not None:
            raise ValueError(
                f"{self.method} has no solvation model; use xtb for a continuum")
        if self.spin_aware:
            # A model that is GIVEN the multiplicity has to be given a reachable one.
            # MP-0 is not asked, so there is nothing to check and pretending otherwise
            # would reject perfectly good MP-0 work on a number the model never sees.
            check_spin(list(symbols), charge, multiplicity)
            if self.max_multiplicity is not None and multiplicity > self.max_multiplicity:
                raise ValueError(
                    f"{self.method} was trained on multiplicities up to {self.max_multiplicity}; "
                    f"at {multiplicity} its energies are meaningless. Coupled centres have lower "
                    f"total spins too: state one of those (D24, D43)")
        self._require()
        atoms = self._atoms(symbols, positions, charge=charge, multiplicity=multiplicity)
        calc = self._calculator()
        # The calculator is shared (#104), and ASE's state check ignores `atoms.info`, where
        # charge and spin live: a cached result must never answer for a new structure.
        calc.reset()
        atoms.calc = calc
        return atoms

    def single_point(self, symbols, positions, *, charge, multiplicity,
                     solvent=None) -> EnergyResult:
        atoms = self._prepare(symbols, positions, charge, multiplicity, solvent)
        return EnergyResult(
            energy=float(atoms.get_potential_energy()),
            method=self.method_spec(charge=charge, multiplicity=multiplicity, solvent=solvent),
            fidelity=self.fidelity, converged=True)

    def relax(self, symbols, positions, *, charge, multiplicity, solvent=None,
              fmax=DEFAULT_RELAX_FMAX, steps=DEFAULT_RELAX_STEPS,
              on_step=None, optimizer: str = "lbfgs") -> RelaxResult:
        atoms = self._prepare(symbols, positions, charge, multiplicity, solvent)
        return optimise(self, atoms, symbols, charge, multiplicity, solvent, fmax, steps,
                        on_step, optimizer=optimizer)

    def hessian(self, symbols, positions, *, charge, multiplicity) -> Any:
        """The analytic Hessian (eV/Å², 3N × 3N, symmetrised) at these coordinates.

        In the backend's own precision; `energy.thermo` reads it.  Measured against central
        finite differences of the forces to ≤ 1.2 cm⁻¹ on 20 Cu complexes (D38).
        """
        import numpy as np

        atoms = self._prepare(symbols, positions, charge, multiplicity, None)
        n = len(atoms)
        h = np.asarray(atoms.calc.get_hessian(atoms), dtype=float).reshape(3 * n, 3 * n)
        return 0.5 * (h + h.T)


class MACEOmolBackend(MACEBackend):
    """MACE-OMOL-0 — the same architecture, trained on OMol25, and NOT charge-blind.

    Why this class exists at all, given `MACEBackend` already runs MACE: OMol25 labels
    carry total charge and spin multiplicity, and the model takes both as inputs.  That
    single difference moves the model across the line `energy.reference` draws.  MP-0
    cannot be used on the charged species this project is made of — a bare Ni(2+), a
    carboxylate anion — and OMOL-0 can, at ML cost instead of xTB cost.

    Three things it is NOT:

    * **not a drop-in replacement for MP-0 in stored data.**  Different training set,
      different reference (wB97M-V/def2-TZVPD total energies, eV), different absolute
      scale.  An MP-0 energy and an OMOL-0 energy share a rung on the fidelity ladder
      and nothing else; `MethodSpec.same_theory` already refuses to mix them, and the
      registry's best-geometry rule no longer compares them by magnitude.
    * **not solvated.**  Gas phase, like MP-0.  A solvent request still raises.
    * **not exempt from the spin convention.**  It is handed a multiplicity, so it is
      handed a REACHABLE one: `check_spin` runs here and does not for MP-0.
    """

    name = "mace_omol"
    charge_aware = True
    spin_aware = True
    method = "MACE-OMOL-0"

    loader = "mace_omol"
    default_model = "extra_large"
    training_set = "OMol25 (wB97M-V/def2-TZVPD)"
    #: OMol25's range.  Three aligned high-spin Fe(III) (16) come out at ~1e26 eV (D43).
    max_multiplicity = 11
    #: `mace_omol` landed in mace-torch 0.3.14; an older install imports fine and has no
    #: OMOL loader, which `available()` reports as "not installed" rather than crashing
    #: halfway through a 500-structure run.
    min_mace_version = "0.3.14"


class MACEMHBackend(MACEBackend):
    """MACE-MH-1, a multi-head foundation model; one head per level of theory.

    **Charge- and spin-blind in every head**, the `omol` head included: total charge and
    multiplicity leave its energy unchanged (measured, `docs/WORKPLAN_energy.md` E-MH step 0).
    So it carries MP-0's flags, and `energy.reference` refuses its energies on a charged
    equation exactly as it refuses MP-0's.

    The head is a constructor argument and travels into the `MethodSpec` (`extras["head"]`
    and `code_version`), so two heads never share a `methods` row.
    """

    name = "mace_mh"
    charge_aware = False
    spin_aware = False
    method = "MACE-MH-1"

    loader = "mace_mp"
    default_model = "mh-1"
    min_mace_version = "0.3.16"

    #: head -> its training data and level.  `mace_mp` falls back to the LAST head with
    #: only a log line when asked for one it lacks, so an unknown head is refused here.
    HEADS = {
        "omol": "OMol25 (wB97M-V/def2-TZVPD)",
        "spice_wB97M": "SPICE (wB97M-D3(BJ)/def2-TZVPPD)",
        "matpes_r2scan": "MatPES (r2SCAN)",
        "omat_pbe": "OMat24 (PBE)",
        "mp_pbe_refit_add": "Materials Project (PBE, refit)",
        "oc20_usemppbe": "OC20 (PBE)",
    }
    default_head = "omol"

    def __init__(self, *, head: str | None = None, **kwargs: Any) -> None:
        head = self.default_head if head is None else head
        if head not in self.HEADS:
            raise ValueError(f"unknown MACE-MH head {head!r}; have {sorted(self.HEADS)}")
        super().__init__(**kwargs)
        self.head = head
        self.training_set = self.HEADS[head]

    def available(self) -> bool:
        if not super().available():
            return False
        from mace.calculators import foundations_models

        return self.model in getattr(foundations_models, "mace_mp_urls", {})

    def code_version(self) -> str:
        return f"{super().code_version()}/{self.head}"

    def method_spec(self, *, charge, multiplicity, solvent=None) -> MethodSpec:
        spec = super().method_spec(charge=charge, multiplicity=multiplicity, solvent=solvent)
        return replace(spec, extras={**spec.extras, "head": self.head})

    def _loader_kwargs(self) -> dict[str, Any]:
        return {**super()._loader_kwargs(), "head": self.head}


class MACEPolarBackend(MACEBackend):
    """MACE-POLAR-1: explicit long-range electrostatics, given total charge and spin.

    Three sizes (`polar-1-s/m/l`); the size is in `method` and `code_version`, so two sizes
    never share a `methods` row.  Needs `graph-longrange` at the version mace-torch calls
    (0.4.0 for mace-torch 0.3.16).  Its total energies sit on OMOL-0's scale — water agrees
    to 0.1 meV — which is an observation, not a licence to mix the two in one equation.
    """

    name = "mace_polar"
    charge_aware = True
    spin_aware = True
    loader = "mace_polar"
    default_model = "polar-1-l"
    training_set = "OMol25-scale (wB97M-V/def2-TZVPD) total energies, inferred"
    min_mace_version = "0.3.16"
    SIZES = ("polar-1-s", "polar-1-m", "polar-1-l")

    def __init__(self, *, model: str | None = None, **kwargs: Any) -> None:
        super().__init__(model=model, **kwargs)
        if self.model not in self.SIZES:
            raise ValueError(f"unknown MACE-POLAR-1 size {self.model!r}; have {self.SIZES}")
        self.method = f"MACE-POLAR-1-{self.model.rsplit('-', 1)[-1].upper()}"

    def available(self) -> bool:
        if not super().available():
            return False
        try:
            import graph_longrange  # noqa: F401
        except ImportError:
            return False
        return True

    def install_hint(self) -> str:
        return (f"pip install 'mace-torch>={self.min_mace_version}' graph-longrange==0.4.0 "
                "(the graph-longrange version must match what mace-torch calls)")
