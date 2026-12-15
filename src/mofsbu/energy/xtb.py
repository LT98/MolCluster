"""GFN2-xTB through tblite, with ALPB solvation."""
from __future__ import annotations

from dataclasses import replace
from typing import Any

from mofsbu._types import DEFAULT_RELAX_FMAX, DEFAULT_RELAX_STEPS, Fidelity, MethodSpec
from mofsbu.electrons import check_spin
from mofsbu.energy.base import EnergyResult, RelaxResult, _Base, _installed_version, optimise


class XTBBackend(_Base):
    """GFN2-xTB through tblite's ASE calculator, gas phase or ALPB.

    Charge, spin and solvent are arguments; reaction arithmetic lives in `energy.reference`.
    """

    name = "xtb"
    fidelity = Fidelity.XTB
    charge_aware = True
    spin_aware = True
    code = "tblite"
    method = "GFN2-xTB"

    #  ALPB solvent keys tblite accepts, mapped from the names this project uses.
    SOLVENTS = {"water": "water", "ethanol": "ethanol", "dmf": "dmf",
                "methanol": "methanol", "acetonitrile": "acetonitrile",
                "thf": "thf", "dmso": "dmso", "chloroform": "chcl3",
                "toluene": "toluene", "hexane": "hexane"}

    def __init__(self, *, accuracy: float = 1.0, max_iterations: int = 400) -> None:
        self.accuracy = accuracy
        self.max_iterations = max_iterations

    def available(self) -> bool:
        try:
            import ase  # noqa: F401
            import tblite.ase  # noqa: F401
        except Exception:
            return False
        return True

    def install_hint(self) -> str:
        return "conda install -c conda-forge tblite-python ase"

    def code_version(self) -> str:
        return _installed_version("tblite")

    def method_spec(self, *, charge, multiplicity, solvent=None) -> MethodSpec:
        spec = super().method_spec(charge=charge, multiplicity=multiplicity,
                                   solvent=self._solvent_key(solvent))
        return replace(spec, extras={**spec.extras, "accuracy": self.accuracy,
                                     "max_iterations": self.max_iterations})

    def _solvent_key(self, solvent: str | None) -> str | None:
        if solvent is None:
            return None
        key = solvent.strip().lower()
        if key not in self.SOLVENTS:
            raise ValueError(
                f"unknown solvent {solvent!r}; ALPB knows {sorted(self.SOLVENTS)}")
        return key

    def _calc(self, charge: int, multiplicity: int, solvent: str | None):
        from tblite.ase import TBLite

        kwargs: dict[str, Any] = dict(method="GFN2-xTB", charge=charge,
                                      multiplicity=multiplicity, verbosity=0,
                                      accuracy=self.accuracy,
                                      max_iterations=self.max_iterations)
        key = self._solvent_key(solvent)
        if key is not None:
            kwargs["solvation"] = ("alpb", self.SOLVENTS[key])
        return TBLite(**kwargs)

    def single_point(self, symbols, positions, *, charge, multiplicity,
                     solvent=None) -> EnergyResult:
        self._require()
        check_spin(list(symbols), charge, multiplicity)
        atoms = self._ase_atoms(symbols, positions)
        atoms.calc = self._calc(charge, multiplicity, solvent)
        energy = float(atoms.get_potential_energy())
        return EnergyResult(energy=energy,
                            method=self.method_spec(charge=charge, multiplicity=multiplicity,
                                                    solvent=solvent),
                            fidelity=self.fidelity, converged=True)

    def relax(self, symbols, positions, *, charge, multiplicity, solvent=None,
              fmax=DEFAULT_RELAX_FMAX, steps=DEFAULT_RELAX_STEPS,
              on_step=None) -> RelaxResult:
        self._require()
        check_spin(list(symbols), charge, multiplicity)
        atoms = self._ase_atoms(symbols, positions)
        atoms.calc = self._calc(charge, multiplicity, solvent)
        return optimise(self, atoms, symbols, charge, multiplicity, solvent, fmax, steps,
                        on_step)
