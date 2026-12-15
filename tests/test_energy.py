"""M7: the backend protocol, the spin convention, and what a MethodSpec must carry.

Nothing here needs xTB or MACE installed — that is the point of the protocol.  The two
tests that do need them are marked and skip cleanly, so this file is the same gate on
the laptop and on the workstation.
"""
from __future__ import annotations

import numpy as np
import pytest

from mofsbu._types import EnergyBackendUnavailable, Fidelity, MethodSpec
from mofsbu.assembly.join import NotBuiltYet
from mofsbu.electrons import (
    check_spin, combined_multiplicity, d_electrons, electron_count, high_spin_multiplicity,
    minimal_multiplicity, spin_class_multiplicity,
)
from mofsbu.energy.backends import (
    ML_BACKENDS, MACEBackend, MACEMHBackend, MACEOmolBackend, MACEPolarBackend, NullBackend,
    XTBBackend,
    available_backends,
    backend_for, ml_backend_key,
)
from mofsbu.energy.dft import (
    DFTBackend, OxidationStateMismatch, check_oxidation_state, expected_unpaired,
)
from mofsbu.energy.relax import (
    MODE_FIDELITY, available_modes, ml_model_status, mode_status, relax_geometry,
)

WATER = (["O", "H", "H"], [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]])


# ── spin ─────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("symbol,charge,d,mult", [
    ("Fe", 3, 5, 6),        # the Fe(III) sextet the archived run used, as a rule not an env var
    ("Fe", 2, 6, 5),        # high-spin d6 quintet
    ("Ni", 2, 8, 3),        # d8 triplet — NOT the minimal-spin singlet the Ni run assumed
    ("Cu", 2, 9, 2),
    ("Zn", 2, 10, 1),       # d10 closed shell: high spin and low spin coincide
    ("Mn", 2, 5, 6),
    ("Cr", 3, 3, 4),
])
def test_high_spin_multiplicity(symbol, charge, d, mult):
    assert d_electrons(symbol, charge) == d
    assert high_spin_multiplicity(symbol, charge) == mult


def test_high_spin_and_minimal_spin_disagree_for_nickel():
    """The two conventions are different answers, and the code says which one it used.

    The archived Ni(II) numbers are minimal-spin (singlet); the Fe(III) ones are high-spin
    (sextet).  That is a real difference in what was computed, and it now lives in the
    MethodSpec stored with each energy instead of in an environment variable that was set
    in a shell six months ago.
    """
    symbols = ["Ni"]
    assert minimal_multiplicity(symbols, 2) == 1
    assert high_spin_multiplicity("Ni", 2) == 3


def test_impossible_ion_is_refused():
    with pytest.raises(ValueError, match="not a real ion"):
        d_electrons("Ni", 12)
    with pytest.raises(ValueError, match="not a transition metal"):
        d_electrons("C", 0)


def test_multiplicity_must_match_the_electron_count():
    """An even electron count cannot be a doublet, and xTB will not tell you so."""
    assert electron_count(["O", "H", "H"], 0) == 10
    check_spin(["O", "H", "H"], 0, 1)
    with pytest.raises(ValueError, match="cannot give multiplicity"):
        check_spin(["O", "H", "H"], 0, 2)
    check_spin(["O", "H", "H"], 1, 2)          # 9 electrons: doublet is right


def test_spin_class_multiplicity_routes_to_the_stated_convention():
    assert spin_class_multiplicity("Zn", 2, "ls") == 1          # d10: closed shell either way
    assert spin_class_multiplicity("Ni", 2, "hs") == 3          # matches high_spin_multiplicity
    # Cu(II) is d9 — ONE unpaired electron no matter the convention.  This was the
    # combination `MetalSpec.multiplicity` defaulted past as a bare singlet: a
    # complex built from it asked MACE-OMOL-0 for a multiplicity no electron count
    # of that parity can reach.
    assert spin_class_multiplicity("Cu", 2, "ls") == 2
    with pytest.raises(ValueError, match="no wired multiplicity convention"):
        spin_class_multiplicity("Fe", 2, "is")


def test_combined_multiplicity_adds_unpaired_not_multiplicities():
    assert combined_multiplicity(1, 1) == 1                     # two closed shells: singlet
    assert combined_multiplicity(2, 1) == 2                     # doublet metal + singlet ligand
    assert combined_multiplicity(3, 3) == 5                     # two triplets: quintet, not 9


def test_a_copper_ii_complex_reaches_a_multiplicity_check_spin_accepts():
    """The bug: a Cu(II) mononuclear complex built at multiplicity=1 (odd electron
    count, even multiplicity required) used to reach `check_spin` and fail for
    roughly half of every run once MACE-OMOL-0 made the check matter."""
    symbols = ["Cu"] + ["O", "H"] * 4                            # Cu(H2O)4-shaped stand-in
    charge = 2
    metal_mult = spin_class_multiplicity("Cu", 2, "ls")
    mult = combined_multiplicity(metal_mult, 1)                 # closed-shell ligands
    check_spin(symbols, charge, mult)                            # must not raise


# ── the protocol ─────────────────────────────────────────────────────────────

def test_null_backend_is_deterministic_and_declares_itself():
    b = NullBackend()
    a = b.single_point(*WATER, charge=0, multiplicity=1)
    again = b.single_point(*WATER, charge=0, multiplicity=1)
    assert a.energy == again.energy
    # It must be impossible to mistake one of these for a real number in the registry.
    assert a.method.code == "null"
    assert "not-physical" in a.method.method


def test_every_backend_reports_a_method_spec_with_charge_and_spin():
    for backend in (NullBackend(), XTBBackend(), MACEBackend()):
        spec = backend.method_spec(charge=-2, multiplicity=3)
        assert isinstance(spec, MethodSpec)
        assert spec.charge == -2 and spec.multiplicity == 3
        assert spec.code_version, f"{backend.name} must pin a code version (ground rule 6)"


def test_charge_blind_backends_say_so_in_the_stored_method():
    """MACE-MP-0 cannot see formal charge; the method row carries that, not a docstring."""
    assert MACEBackend().method_spec(charge=-3, multiplicity=1).extras["charge_blind"] is True
    assert MACEBackend().method_spec(charge=-3, multiplicity=1).extras["spin_blind"] is True
    assert "charge_blind" not in XTBBackend().method_spec(charge=-3, multiplicity=1).extras


def test_mace_refuses_a_solvent_rather_than_ignoring_it():
    with pytest.raises(ValueError, match="no solvation model"):
        MACEBackend().method_spec(charge=0, multiplicity=1, solvent="water")
    with pytest.raises(ValueError, match="no solvation model"):
        MACEOmolBackend().method_spec(charge=0, multiplicity=1, solvent="water")


# ── two MACE models on one rung ──────────────────────────────────────────────
# MACE-OMOL-0 is not "a newer MACE".  It is trained on OMol25 and takes total charge and
# spin multiplicity as inputs, which moves it across the line the reference scheme draws.
# These tests exist because the thing that would hurt is not the model failing to load —
# it is the two models being treated as one theory by anything downstream.

def test_omol_is_not_charge_blind_and_mp_is():
    """The flag is the whole point: same package, same rung, different theory."""
    assert MACEBackend().charge_aware is False
    assert MACEOmolBackend().charge_aware is True
    assert MACEOmolBackend().spin_aware is True
    omol = MACEOmolBackend().method_spec(charge=-3, multiplicity=6)
    assert "charge_blind" not in omol.extras
    assert "spin_blind" not in omol.extras


def test_the_two_mace_models_are_never_the_same_theory():
    """`same_theory` gates every subtraction; it must separate these two."""
    mp = MACEBackend().method_spec(charge=0, multiplicity=1)
    omol = MACEOmolBackend().method_spec(charge=0, multiplicity=1)
    assert mp.code == omol.code == "mace"          # same package ...
    assert mp.method != omol.method                # ... different theory
    assert not mp.same_theory(omol)


def test_a_stored_method_names_the_training_set():
    """`code='mace'` alone cannot say which reference the number is against."""
    assert "Materials Project" in MACEBackend().method_spec(
        charge=0, multiplicity=1).extras["training_set"]
    assert "OMol25" in MACEOmolBackend().method_spec(
        charge=0, multiplicity=1).extras["training_set"]


def test_omol_checks_the_multiplicity_it_is_handed():
    """A model that is GIVEN a spin state must be given a reachable one."""
    with pytest.raises(ValueError, match="cannot give multiplicity"):
        MACEOmolBackend().single_point(*WATER, charge=0, multiplicity=2)


def test_the_ml_rung_is_a_declared_choice_not_a_lookup(monkeypatch):
    monkeypatch.delenv("MOFSBU_ML_MODEL", raising=False)
    assert backend_for(Fidelity.ML).method == "MACE-MP-0"
    assert backend_for(Fidelity.ML, ml_model="mace-omol-0").method == "MACE-OMOL-0"
    monkeypatch.setenv("MOFSBU_ML_MODEL", "mace-omol-0")
    assert backend_for(Fidelity.ML).method == "MACE-OMOL-0"
    # the spec still wins over the machine
    assert backend_for(Fidelity.ML, ml_model="mace-mp-0").method == "MACE-MP-0"


def test_an_unknown_ml_model_refuses_rather_than_defaulting():
    """A typo that silently selected the charge-blind model would be invisible."""
    with pytest.raises(ValueError, match="unknown ML model"):
        ml_backend_key("mace-omol-1")        # close, and not a model that exists
    with pytest.raises(ValueError, match="unknown ML model"):
        backend_for(Fidelity.ML, ml_model="omol25")


def test_omol_reports_an_old_mace_as_not_installed_not_as_a_crash(monkeypatch):
    """mace-torch 0.3.6 imports fine and has no `mace_omol`; that is a missing INSTALL.

    Guarded on `mace.calculators`, NOT on `mace`.  The top-level package imports without
    torch and the calculators subpackage does not, so a machine with a half-installed ML
    stack (mace present, torch absent) passed `importorskip("mace")` and then died on the
    next line — a collection error where a skip was meant.  Which is the same mistake the
    code under test exists to prevent, made in the test that tests it: "importable" and
    "usable" are different claims.
    """
    pytest.importorskip("torch", reason="the ML stack is not installed on this machine")
    calculators = pytest.importorskip(
        "mace.calculators", reason="mace-torch not installed on this machine")

    monkeypatch.delattr(calculators, "mace_omol", raising=False)
    assert MACEOmolBackend().available() is False
    assert "0.3.14" in MACEOmolBackend().install_hint()


def test_ml_model_status_names_both_models(monkeypatch):
    monkeypatch.delenv("MOFSBU_ML_MODEL", raising=False)
    status = ml_model_status()
    assert set(status) == set(ML_BACKENDS)
    assert status["mace"]["declared"] is True and status["mace_omol"]["declared"] is False
    assert status["mace_omol"]["charge_aware"] is True
    for entry in status.values():
        if not entry["available"]:
            assert entry["note"], "an unavailable model must say what would fix it"


def test_xtb_refuses_an_unknown_solvent():
    with pytest.raises(ValueError, match="unknown solvent"):
        XTBBackend().method_spec(charge=0, multiplicity=1, solvent="unobtanium")


def test_same_theory_ignores_charge_and_spin_but_not_the_medium():
    """Two species in one equation differ in charge; that must not block the comparison."""
    gas_a = XTBBackend().method_spec(charge=0, multiplicity=1)
    gas_b = XTBBackend().method_spec(charge=-3, multiplicity=6)
    water = XTBBackend().method_spec(charge=0, multiplicity=1, solvent="water")
    assert gas_a.same_theory(gas_b)
    assert not gas_a.same_theory(water)


# ── availability is a property of the machine, not of the code ───────────────

def test_dft_on_a_cpu_declared_machine_is_a_missing_install_not_a_fallback(monkeypatch):
    """GPU4PySCF serves the DFT rung; declared cpu makes it unavailable, never a CPU run."""
    monkeypatch.setenv("MOFSBU_DEVICE", "cpu")
    backend = backend_for(Fidelity.DFT)
    assert isinstance(backend, DFTBackend)
    assert backend.available() is False
    assert "MOFSBU_DEVICE" in backend.install_hint()
    with pytest.raises(EnergyBackendUnavailable, match="MOFSBU_DEVICE"):
        backend.single_point(*WATER, charge=0, multiplicity=1)


def test_raw_and_ff_have_no_backend_because_they_are_not_energies():
    for rung in (Fidelity.RAW, Fidelity.FF):
        with pytest.raises(NotBuiltYet):
            backend_for(rung)


def test_available_modes_covers_every_declared_run_mode(monkeypatch):
    monkeypatch.setenv("MOFSBU_DEVICE", "cpu")
    modes = available_modes()
    assert set(modes) == set(MODE_FIDELITY)
    assert modes["construct"] is True
    assert modes["dft_go"] is False            # GPU4PySCF needs a declared CUDA device


def test_mode_status_explains_a_disabled_mode():
    """A disabled option must carry its reason, so the UI cannot invent one."""
    for mode, entry in mode_status().items():
        if not entry["available"]:
            assert entry["note"], f"{mode} is disabled with no reason given"


def test_relax_refuses_an_unavailable_backend_with_an_install_hint():
    if XTBBackend().available():
        pytest.skip("xtb is installed here; the refusal path needs it absent")
    with pytest.raises(EnergyBackendUnavailable, match="conda install"):
        relax_geometry(WATER[1], WATER[0], charge=0, multiplicity=1, target=Fidelity.XTB)


def test_available_backends_answers_for_every_backend():
    got = available_backends()
    assert set(got) == {"xtb", "mace", "mace_omol", "mace_mh", "mace_polar_s", "mace_polar_m",
                        "mace_polar_l", "dft", "null"}
    assert got["null"] is True


# ── the real thing, when the stack is there ──────────────────────────────────

def test_xtb_relaxes_water():
    pytest.importorskip("tblite.ase", reason="tblite not installed on this machine")
    result = XTBBackend().relax(*WATER, charge=0, multiplicity=1, fmax=0.05, steps=100)
    assert result.converged
    assert result.energy <= (result.initial_energy or 0.0) + 1e-9
    assert result.method.method == "GFN2-xTB"
    assert result.to_xyz("water").splitlines()[0] == "3"


def test_xtb_pins_a_real_version_not_the_word_unknown():
    """A methods row saying `tblite-unknown` cannot distinguish two builds (ground rule 6)."""
    pytest.importorskip("tblite.ase", reason="tblite not installed on this machine")
    assert XTBBackend().code_version() != "unknown"


def test_xtb_sees_the_solvent():
    pytest.importorskip("tblite.ase", reason="tblite not installed on this machine")
    b = XTBBackend()
    gas = b.single_point(*WATER, charge=0, multiplicity=1)
    aq = b.single_point(*WATER, charge=0, multiplicity=1, solvent="water")
    assert gas.energy != aq.energy
    assert aq.method.solvent == "water"


# ── the electronic state actually reaching the model ─────────────────────────
#
# `charge_aware = True` is a claim about the NUMBER, not about the MethodSpec.  Every
# other test here checks the label; these two check that the model was told.

def test_omol_writes_the_info_keys_mace_reads():
    """Cheap half: the `atoms.info` keys, without loading a 1 GB model."""
    pytest.importorskip("ase", reason="ase not installed on this machine")
    atoms = MACEOmolBackend()._atoms(*WATER, charge=-2, multiplicity=3)
    assert atoms.info["charge"] == -2
    assert atoms.info["spin"] == 3
    # MP-0 is asked nothing, so it is told nothing; a key it ignores would look configured.
    blind = MACEBackend()._atoms(*WATER, charge=-2, multiplicity=3)
    assert "charge" not in blind.info and "spin" not in blind.info


def test_omol_reads_the_charge_it_is_given():
    """The keys must be the ones `MACECalculator.info_keys` maps onto.

    A wrong key is not an error anywhere: ASE carries it, MACE ignores it, and the
    energy comes back as the neutral one with a charged `MethodSpec` attached to it.
    Only a difference between two charges can tell the two apart.
    """
    pytest.importorskip("torch", reason="the ML stack is not installed on this machine")
    pytest.importorskip("mace", reason="the ML stack is not installed on this machine")
    b = MACEOmolBackend()
    if not b.available():
        pytest.skip("MACE-OMOL-0 is not loadable on this machine")
    # Acetate: 31 electrons, so q=-1 is a singlet and q=0 a doublet. Same geometry.
    sym = ["C", "C", "O", "O", "H", "H", "H"]
    pos = [[0.0, 0.0, 0.0], [1.52, 0.0, 0.0], [2.15, 1.07, 0.0], [2.15, -1.07, 0.0],
           [-0.38, 0.52, 0.89], [-0.38, 0.52, -0.89], [-0.38, -1.04, 0.0]]
    anion = b.single_point(sym, pos, charge=-1, multiplicity=1).energy
    neutral = b.single_point(sym, pos, charge=0, multiplicity=2).energy
    assert anion != neutral
    # Not merely different: a key the model ignores makes these two bit-identical, so
    # the tolerance is what separates "told the model" from "wrote a dict nobody read".
    assert abs(anion - neutral) > 0.1

    calc = b._calculator()
    assert calc.info_keys["total_charge"] == b.charge_key
    assert calc.info_keys["total_spin"] == b.spin_key


# ── MACE-MH: multi-head, and blind to the electronic state ───────────────────

def test_mace_mh_is_selected_by_its_alias_and_carries_both_caveats():
    b = backend_for(Fidelity.ML, ml_model="mace-mh-1")
    assert isinstance(b, MACEMHBackend) and b.method == "MACE-MH-1"
    assert b.charge_aware is False and b.spin_aware is False
    extras = b.method_spec(charge=0, multiplicity=1).extras
    assert extras["charge_blind"] is True and extras["spin_blind"] is True


def test_mace_mh_head_is_part_of_the_method_row():
    """Two heads are two theories; they must never share a `methods` row."""
    omol = MACEMHBackend(head="omol").method_spec(charge=0, multiplicity=1)
    spice = MACEMHBackend(head="spice_wB97M").method_spec(charge=0, multiplicity=1)
    assert omol.extras["head"] == "omol" and omol.code_version.endswith("/omol")
    assert "OMol25" in omol.extras["training_set"]
    assert not omol.same_theory(spice)


def test_mace_mh_refuses_an_unknown_head():
    """`mace_mp` would fall back to its last head with a log line; refused here instead."""
    with pytest.raises(ValueError, match="unknown MACE-MH head"):
        MACEMHBackend(head="omol25")


def test_mace_mh_omol_head_ignores_charge_and_spin():
    """Why `charge_aware` is False: the head's energy does not move with the state."""
    pytest.importorskip("torch", reason="the ML stack is not installed on this machine")
    pytest.importorskip("mace.calculators", reason="mace-torch not installed on this machine")
    from pathlib import Path

    if not (Path.home() / ".cache" / "mace" / "macemh1model").is_file():
        pytest.skip("MACE-MH-1 checkpoint is not cached on this machine")
    b = MACEMHBackend(device="cpu")
    calc = b._calculator()
    energies = set()
    for q, mult in ((0, 1), (1, 2), (0, 3)):
        atoms = b._atoms(*WATER, charge=q, multiplicity=mult)
        atoms.info.update({"charge": q, "spin": mult})
        atoms.calc = calc
        energies.add(round(float(atoms.get_potential_energy()), 8))
    assert len(energies) == 1


# ── MACE-POLAR-1: three sizes, given the electronic state ───────────────────

@pytest.mark.parametrize("alias,size", [("mace-polar-1-s", "S"), ("polar-1-m", "M"),
                                        ("mace_polar_l", "L")])
def test_polar_sizes_are_selected_by_alias_and_named_in_the_method_row(alias, size):
    b = backend_for(Fidelity.ML, ml_model=alias)
    assert isinstance(b, MACEPolarBackend)
    assert b.method == f"MACE-POLAR-1-{size}"
    assert b.charge_aware and b.spin_aware
    spec = b.method_spec(charge=1, multiplicity=3)
    assert spec.code_version.endswith(f"polar-1-{size.lower()}")
    assert "charge_blind" not in spec.extras and "spin_blind" not in spec.extras


def test_polar_sizes_are_different_theories():
    s = backend_for(Fidelity.ML, ml_model="mace-polar-1-s").method_spec(charge=0, multiplicity=1)
    big = backend_for(Fidelity.ML, ml_model="mace-polar-1-l").method_spec(charge=0, multiplicity=1)
    assert not s.same_theory(big)


def test_polar_refuses_an_unknown_size():
    with pytest.raises(ValueError, match="unknown MACE-POLAR-1 size"):
        MACEPolarBackend(model="polar-1-xl")


def test_polar_energy_responds_to_charge():
    """Ionising water costs ~12.6 eV; a model that is told the charge must show it."""
    pytest.importorskip("torch", reason="the ML stack is not installed on this machine")
    pytest.importorskip("mace.calculators", reason="mace-torch not installed on this machine")
    from pathlib import Path

    if not (Path.home() / ".cache" / "mace" / "MACEPOLAR1Smodel").is_file():
        pytest.skip("MACE-POLAR-1-S checkpoint is not cached on this machine")
    b = MACEPolarBackend(model="polar-1-s", device="cpu")
    if not b.available():
        pytest.skip(f"MACE-POLAR-1 is not loadable here: {b.install_hint()}")
    neutral = b.single_point(*WATER, charge=0, multiplicity=1).energy
    cation = b.single_point(*WATER, charge=1, multiplicity=2).energy
    assert 10.0 < cation - neutral < 15.0


# ── DFT: the method row, the medium, and the oxidation-state refusal ────────

def test_dft_method_names_functional_basis_and_reference():
    b = DFTBackend(device="cpu")
    singlet = b.method_spec(charge=0, multiplicity=1)
    triplet = b.method_spec(charge=2, multiplicity=3, solvent="smd:water")
    assert singlet.method == "wb97m-v/def2-tzvpd" and singlet.code == "gpu4pyscf"
    assert singlet.extras["reference"] == "RKS" and triplet.extras["reference"] == "UKS"
    assert triplet.solvent == "smd:water"
    other = DFTBackend(device="cpu", basis="def2-svp").method_spec(charge=0, multiplicity=1)
    assert not singlet.same_theory(other)


@pytest.mark.parametrize("medium,match", [
    ("water", "model:solvent"),            # a solvent alone does not name the continuum
    ("cosmo:water", "not wired"),
    ("smd:unobtanium", "unknown solvent"),
])
def test_dft_refuses_a_medium_it_cannot_compute(medium, match):
    with pytest.raises(ValueError, match=match):
        DFTBackend(device="cpu").method_spec(charge=0, multiplicity=1, solvent=medium)


def test_dft_checks_the_request_before_the_machine():
    """An unreachable multiplicity is wrong on every machine, so it is not reported as cpu."""
    with pytest.raises(ValueError, match="cannot give multiplicity"):
        DFTBackend(device="cpu").single_point(*WATER, charge=0, multiplicity=2)


class _Result:
    def __init__(self, pops):
        self.extras = {} if pops is None else {"spin_populations": pops}


def test_oxidation_state_check_passes_a_ni2_triplet_and_refuses_a_ligand_radical():
    expected = expected_unpaired("Ni", 2, "hs")
    assert expected == 2
    assert check_oxidation_state(_Result([1.68, 0.1, 0.1]), 0, expected) == 1.68
    with pytest.raises(OxidationStateMismatch, match="oxidation_state_mismatch"):
        check_oxidation_state(_Result([0.95, 0.9, 0.1]), 0, expected)
    # closed shell: no spin density at all, which is right only for zero unpaired
    assert check_oxidation_state(_Result(None), 0, 0) == 0.0
    with pytest.raises(OxidationStateMismatch):
        check_oxidation_state(_Result(None), 0, expected)


def _gpu_dft():
    b = DFTBackend(xc="pbe", basis="def2-svp", device="cuda")
    if not b.available():
        pytest.skip(f"GPU4PySCF is not usable here: {b.install_hint()}")
    return b


def test_dft_single_point_on_the_gpu():
    b = _gpu_dft()
    r = b.single_point(*WATER, charge=0, multiplicity=1)
    assert r.converged and r.fidelity is Fidelity.DFT
    assert -2080 < r.energy < -2060                     # PBE/def2-SVP water, eV
    assert abs(sum(r.extras["mulliken_charges"])) < 1e-6


def test_dft_open_shell_reports_spin_populations():
    b = _gpu_dft()
    o2 = (["O", "O"], [[0.0, 0.0, 0.0], [0.0, 0.0, 1.21]])
    r = b.single_point(*o2, charge=0, multiplicity=3)
    assert r.method.extras["reference"] == "UKS"
    assert abs(sum(r.extras["spin_populations"]) - 2.0) < 1e-6
    assert abs(r.extras["s2"] - r.extras["s2_ideal"]) < 0.05


def test_dft_continuum_lowers_a_polar_molecule():
    b = _gpu_dft()
    gas = b.single_point(*WATER, charge=0, multiplicity=1)
    smd = b.single_point(*WATER, charge=0, multiplicity=1, solvent="smd:water")
    assert smd.method.solvent == "smd:water"
    assert smd.energy < gas.energy


def test_dft_relaxes_water():
    b = _gpu_dft()
    seen = []
    r = b.relax(*WATER, charge=0, multiplicity=1, fmax=0.05, steps=50,
                on_step=lambda e, f, x: seen.append((e, f, x)))
    assert r.converged and r.n_steps >= 1
    assert r.energy <= (r.initial_energy or 0.0) + 1e-6
    assert r.fmax <= 0.05 + 1e-9
    # one call per optimiser point, the start first, with coordinates in Å
    assert len(seen) == r.n_steps and seen[0][0] == pytest.approx(r.initial_energy)
    assert all(x.shape == (3, 3) for _, _, x in seen)
    assert seen[0][2] == pytest.approx(np.asarray(WATER[1]), abs=1e-6)
    assert seen[-1][1] == pytest.approx(r.fmax)


def test_backends_share_one_calculator_and_never_reuse_a_result():
    """#104: one MACE calculator per process, and a fresh answer for every structure.

    A new backend per call used to build a new ~400 MiB calculator per relaxation.  Sharing
    one is only safe because the state is reset per structure: ASE's check ignores
    `atoms.info`, so the same positions at another charge would otherwise get the cached
    energy of the first.
    """
    pytest.importorskip("torch", reason="the ML stack is not installed on this machine")
    pytest.importorskip("mace", reason="the ML stack is not installed on this machine")
    first, second = MACEOmolBackend(), MACEOmolBackend()
    if not first.available():
        pytest.skip("MACE-OMOL-0 is not loadable on this machine")
    assert first._calculator() is second._calculator()
    acetate = (["C", "C", "O", "O", "H", "H", "H"],
               [[0.0, 0.0, 0.0], [1.52, 0.0, 0.0], [2.15, 1.07, 0.0], [2.15, -1.07, 0.0],
                [-0.38, 0.52, 0.89], [-0.38, 0.52, -0.89], [-0.38, -1.04, 0.0]])
    water = (["O", "H", "H"], [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]])
    order = [(acetate, -1, 1), (water, 0, 1), (acetate, 0, 2), (acetate, -1, 1)]
    got = [(first if k % 2 else second).single_point(*mol, charge=q, multiplicity=m).energy
           for k, (mol, q, m) in enumerate(order)]
    assert got[0] == pytest.approx(got[3])           # the same structure, the same answer
    assert abs(got[0] - got[2]) > 0.1                # same positions, other charge: recomputed


def test_a_single_precision_relaxation_finishes_in_double_and_says_so():
    """`relax_dtype='float32'`: single-precision steps, a double-precision finish (energy,
    forces, convergence), and a method row that records it."""
    pytest.importorskip("torch", reason="the ML stack is not installed on this machine")
    pytest.importorskip("mace", reason="the ML stack is not installed on this machine")
    from mofsbu.energy.backends import MACEOmolBackend as Omol
    from mofsbu.energy.relax import relax_geometry

    if not Omol().available():
        pytest.skip("MACE-OMOL-0 is not loadable on this machine")
    sym = ["C", "C", "O", "O", "H", "H", "H"]
    pos = [[0.0, 0.0, 0.0], [1.55, 0.05, 0.0], [2.10, 1.10, 0.05], [2.20, -1.05, 0.0],
           [-0.40, 0.55, 0.90], [-0.35, 0.50, -0.85], [-0.40, -1.00, 0.05]]
    single = relax_geometry(pos, sym, charge=-1, multiplicity=1, target=Fidelity.ML,
                            ml_model="mace-omol-0", relax_dtype="float32")
    double = relax_geometry(pos, sym, charge=-1, multiplicity=1, target=Fidelity.ML,
                            ml_model="mace-omol-0")
    assert single.converged and single.method.extras["relax_dtype"] == "float32"
    assert "relax_dtype" not in double.method.extras
    assert single.energy == pytest.approx(double.energy, abs=5e-3)
    # Repeatable: deterministic kernels, so the same start gives the same answer, bit for bit,
    # and the process's own setting is left as it was.
    import numpy as np
    import torch

    settings = (torch.are_deterministic_algorithms_enabled(),
                torch._C._jit_texpr_fuser_enabled(), torch._C._jit_can_fuse_on_gpu())
    again = relax_geometry(pos, sym, charge=-1, multiplicity=1, target=Fidelity.ML,
                           ml_model="mace-omol-0", relax_dtype="float32")
    assert again.energy == single.energy      # the first relaxation of the process included
    assert np.array_equal(np.asarray(again.positions), np.asarray(single.positions))
    assert settings == (torch.are_deterministic_algorithms_enabled(),
                        torch._C._jit_texpr_fuser_enabled(), torch._C._jit_can_fuse_on_gpu())
    with pytest.raises(ValueError, match="relax_dtype"):
        relax_geometry(pos, sym, charge=-1, multiplicity=1, target=Fidelity.ML,
                       relax_dtype="float16")


# ── cuEquivariance kernels (D36) ─────────────────────────────────────────────

@pytest.mark.parametrize("raw, on", [("", False), ("0", False), ("off", False),
                                     ("1", True), ("yes", True), ("ON", True)])
def test_the_cueq_switch_reads_its_declaration(raw, on):
    from mofsbu.config import mace_cueq

    assert mace_cueq({"MOFSBU_MACE_CUEQ": raw}) is on


def test_a_garbled_cueq_switch_is_refused():
    from mofsbu.config import mace_cueq

    with pytest.raises(ValueError, match="MOFSBU_MACE_CUEQ"):
        mace_cueq({"MOFSBU_MACE_CUEQ": "maybe"})


def test_cueq_is_a_loader_option_and_not_part_of_the_method(monkeypatch):
    """The same model and theory on other kernels: the loader gets `enable_cueq`, MACE-MH
    keeps its head beside it, and the method row is unchanged, so relaxations are reused
    across the two (D36)."""
    pytest.importorskip("mace.calculators", reason="mace-torch not installed on this machine")
    monkeypatch.delenv("MOFSBU_MACE_CUEQ", raising=False)
    plain = MACEOmolBackend().method_spec(charge=0, multiplicity=1)
    assert MACEOmolBackend()._loader_kwargs() == {}
    monkeypatch.setenv("MOFSBU_MACE_CUEQ", "1")
    monkeypatch.setattr("mace.calculators.mace.CUEQQ_AVAILABLE", True)
    assert MACEOmolBackend()._loader_kwargs() == {"enable_cueq": True}
    assert MACEMHBackend()._loader_kwargs() == {"enable_cueq": True, "head": "omol"}
    assert MACEOmolBackend().method_spec(charge=0, multiplicity=1) == plain


def test_cueq_asked_for_without_the_library_says_how_to_install_it(monkeypatch):
    pytest.importorskip("mace.calculators", reason="mace-torch not installed on this machine")
    monkeypatch.setenv("MOFSBU_MACE_CUEQ", "1")
    monkeypatch.setattr("mace.calculators.mace.CUEQQ_AVAILABLE", False)
    with pytest.raises(EnergyBackendUnavailable, match="cuequivariance"):
        MACEOmolBackend()._loader_kwargs()


def test_cueq_and_e3nn_give_the_same_energy(monkeypatch):
    """One water molecule, both kernels, float64: the same number to rounding."""
    torch = pytest.importorskip("torch")
    pytest.importorskip("mace.calculators", reason="mace-torch not installed on this machine")
    from mace.calculators.mace import CUEQQ_AVAILABLE

    if not (torch.cuda.is_available() and CUEQQ_AVAILABLE):
        pytest.skip("needs a GPU and cuEquivariance")
    monkeypatch.delenv("MOFSBU_MACE_CUEQ", raising=False)
    e3nn = MACEOmolBackend().single_point(*WATER, charge=0, multiplicity=1).energy
    monkeypatch.setenv("MOFSBU_MACE_CUEQ", "1")
    cueq = MACEOmolBackend().single_point(*WATER, charge=0, multiplicity=1).energy
    assert cueq == pytest.approx(e3nn, abs=1e-6)
