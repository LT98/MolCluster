"""The null backend: deterministic and deliberately non-physical, for tests."""
from __future__ import annotations

from mofsbu._types import DEFAULT_RELAX_FMAX, DEFAULT_RELAX_STEPS, Fidelity
from mofsbu.electrons import check_spin, electron_count
from mofsbu.energy.base import EnergyResult, RelaxResult, _Base


class NullBackend(_Base):
    """A deterministic, deliberately non-physical backend for tests.

    Ground rule 8 says a stub must never return a plausible value.  This returns a
    number, so it is fenced instead: `code='null'` lands in the `methods` table, the
    energies are absurd on their face (whole eV per electron), and `energy.reference`
    refuses to score a reaction with it unless the caller passes `allow_null=True`.
    Nothing that reaches the registry from a real run can quietly be one of these.
    """

    name = "null"
    fidelity = Fidelity.RAW
    charge_aware = True
    spin_aware = True
    code = "null"
    method = "null-not-physical"

    def __init__(self, *, fidelity: Fidelity = Fidelity.RAW) -> None:
        # A test that exercises the fidelity LADDER needs a double that can sit on a rung
        # above RAW.  Safe to allow because `code` stays "null": the reference scheme
        # refuses these energies by code, not by rung, so a masquerading fidelity cannot
        # smuggle a non-physical number into a reaction energy.
        self.fidelity = fidelity

    def code_version(self) -> str:
        return "1"

    def single_point(self, symbols, positions, *, charge, multiplicity,
                     solvent=None) -> EnergyResult:
        check_spin(list(symbols), charge, multiplicity)
        energy = -1.0 * electron_count(list(symbols), charge) - 0.5 * (multiplicity - 1)
        return EnergyResult(energy=energy,
                            method=self.method_spec(charge=charge, multiplicity=multiplicity,
                                                    solvent=solvent),
                            fidelity=self.fidelity, converged=True)

    def relax(self, symbols, positions, *, charge, multiplicity, solvent=None,
              fmax=DEFAULT_RELAX_FMAX, steps=DEFAULT_RELAX_STEPS,
              on_step=None) -> RelaxResult:
        sp = self.single_point(symbols, positions, charge=charge,
                               multiplicity=multiplicity, solvent=solvent)
        if on_step is not None:
            import numpy as np

            on_step(sp.energy, 0.0, np.array(positions, dtype=float))
        return RelaxResult(symbols=tuple(symbols), positions=positions,
                           energy=sp.energy, method=sp.method, fidelity=self.fidelity,
                           converged=True, n_steps=0, fmax=0.0,
                           initial_energy=sp.energy)
