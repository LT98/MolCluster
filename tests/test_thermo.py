"""Thermochemistry (D38): frequencies stored once, free energy at any temperature."""
from __future__ import annotations

import itertools
import math

import numpy as np
import pytest

from mofsbu._types import Fidelity, MethodSpec, ReferenceSchemeError
from mofsbu.energy.reference import reaction_balanced_energy, store_reaction_energy
from mofsbu.energy.thermo import (
    TEMPERATURE_PRESETS,
    Spectrum,
    free_energy,
    frequencies,
    principal_moments,
    symmetry_number,
)
from mofsbu.registry import Registry, RegistryError, get_vibrations, put_vibrations
from test_reference import XTB, _store, aqua_ion, hydronium, hydroxo_complex, water

WATER_XYZ = np.array([[0.0, 0.0, 0.0], [0.7570, 0.5859, 0.0], [-0.7570, 0.5859, 0.0]])
WATER_MASSES = [15.999, 1.008, 1.008]
WATER_CM1 = (1595.0, 3657.0, 3756.0)


def _water_spectrum(freqs=WATER_CM1, sigma=2) -> Spectrum:
    return Spectrum(frequencies=tuple(freqs), moments=principal_moments(WATER_MASSES, WATER_XYZ),
                    mass=sum(WATER_MASSES), linear=False, symmetry_number=sigma)


@pytest.fixture()
def reg(tmp_path):
    with Registry(tmp_path / "r.db") as r:
        r.migrate()
        yield r


# ── the free energy itself ───────────────────────────────────────────────────

@pytest.mark.parametrize("temperature", TEMPERATURE_PRESETS)
def test_water_matches_an_independent_rrho_at_the_1M_standard_state(temperature):
    """ASE's IdealGasThermo is a separate RRHO; at 1 M its pressure is c·R·T. Water's modes
    are far above ω₀, so quasi-RRHO and RRHO agree."""
    from ase import Atoms
    from ase.thermochemistry import IdealGasThermo

    atoms = Atoms("OH2", positions=WATER_XYZ, masses=WATER_MASSES)
    hc = 1.239841984e-4                                     # eV per cm⁻¹
    ase = IdealGasThermo(vib_energies=[f * hc for f in WATER_CM1], geometry="nonlinear",
                         potentialenergy=0.0, atoms=atoms, symmetrynumber=2, spin=0)
    pressure = 1000.0 * 8.314462618 * temperature           # 1 mol/L as an ideal gas
    expected = ase.get_gibbs_energy(temperature, pressure, verbose=False)
    got = free_energy(_water_spectrum(), temperature, multiplicity=1)
    assert got.g_corr == pytest.approx(expected, abs=2e-4)
    assert got.zpe == pytest.approx(0.5 * hc * sum(WATER_CM1), rel=1e-6)


def test_free_energy_falls_with_temperature_and_says_what_it_skipped():
    s = _water_spectrum(freqs=(-120.0, *WATER_CM1))
    room, warm = (free_energy(s, t, 1) for t in TEMPERATURE_PRESETS)
    assert warm.g_corr < room.g_corr
    assert room.n_imag_skipped == 1
    assert free_energy(s, 298.15, 1).g_corr == pytest.approx(
        free_energy(_water_spectrum(), 298.15, 1).g_corr)      # an imaginary mode adds nothing


def test_symmetry_and_spin_enter_the_entropy_by_their_logarithms():
    t = 298.15
    kt = 8.617333262e-5 * t
    base = free_energy(_water_spectrum(sigma=1), t, 1).g_corr
    assert free_energy(_water_spectrum(sigma=2), t, 1).g_corr - base == pytest.approx(
        kt * math.log(2), rel=1e-6)
    assert base - free_energy(_water_spectrum(sigma=1), t, 2).g_corr == pytest.approx(
        kt * math.log(2), rel=1e-6)


def test_a_soft_mode_is_damped_below_its_harmonic_entropy():
    """A 5 cm⁻¹ mode: harmonic entropy treats it as a near-free oscillator and inflates T·S;
    quasi-RRHO blends it towards a rotor and gives it less."""
    t, w = 298.15, 5.0
    k, h, c = 1.380649e-23, 6.62607015e-34, 2.99792458e10
    x = h * c * w / (k * t)
    ts_harmonic = t * k * (x / math.expm1(x) - math.log(-math.expm1(-x))) / 1.602176634e-19
    ts_q = (free_energy(_water_spectrum(freqs=(w, *WATER_CM1)), t, 1).ts
            - free_energy(_water_spectrum(), t, 1).ts)
    assert 0 < ts_q < ts_harmonic


# ── frequencies from a Hessian ───────────────────────────────────────────────

def test_a_diatomic_spring_gives_its_analytic_frequency_in_any_orientation():
    k, m1, m2 = 30.0, 12.0, 16.0                            # eV/Å², amu
    u = np.array([1.0, 2.0, -0.5])
    u /= np.linalg.norm(u)
    x = np.array([[0.1, -0.2, 0.3], [0.1, -0.2, 0.3]]) + np.outer([0.0, 1.13], u)
    block = k * np.outer(u, u)
    h = np.block([[block, -block], [-block, block]])
    mu = m1 * m2 / (m1 + m2) * 1.66053906660e-27
    expected = math.sqrt(k * 1.602176634e-19 / 1e-20 / mu) / (2 * math.pi * 2.99792458e10)
    freqs = frequencies([m1, m2], x, h)
    assert len(freqs) == 1 and freqs[0] == pytest.approx(expected, rel=1e-6)


def test_projection_leaves_three_vibrations_for_a_bent_triatomic():
    """Two O–H springs and an H···H spring: 3N − 6 = 3 modes, none of them rigid."""
    h = np.zeros((9, 9))
    for i, j, k in ((0, 1, 40.0), (0, 2, 40.0), (1, 2, 5.0)):
        d = WATER_XYZ[j] - WATER_XYZ[i]
        b = k * np.outer(d, d) / (d @ d)
        for a, c, sign in ((i, i, 1), (j, j, 1), (i, j, -1), (j, i, -1)):
            h[3 * a:3 * a + 3, 3 * c:3 * c + 3] += sign * b
    freqs = frequencies(WATER_MASSES, WATER_XYZ, h)
    assert len(freqs) == 3 and min(freqs) > 100


# ── symmetry number ──────────────────────────────────────────────────────────

def _all_perms(fixed, movable):
    for p in itertools.permutations(movable):
        yield {**{a: a for a in fixed}, **dict(zip(movable, p, strict=True))}


def test_symmetry_number_counts_proper_rotations_only():
    assert symmetry_number(list(_all_perms([0], [1, 2])), WATER_XYZ) == 2
    nh3 = np.array([[0.0, 0.0, 0.38], [0.94, 0.0, 0.0], [-0.47, 0.814, 0.0],
                    [-0.47, -0.814, 0.0]])
    # S3 on the three H has six members; three are reflections, not rotations.
    assert symmetry_number(list(_all_perms([0], [1, 2, 3])), nh3) == 3
    bent = WATER_XYZ.copy()
    bent[1] *= 1.2
    assert symmetry_number(list(_all_perms([0], [1, 2])), bent) == 1


# ── storage and pricing ──────────────────────────────────────────────────────

def _spectrum_for(reg, sid, sigma=1):
    gid = reg.conn.execute("SELECT id FROM geometries WHERE structure_id=?", (sid,)).fetchone()[0]
    return gid, Spectrum(frequencies=WATER_CM1, moments=(0.6, 1.2, 1.8), mass=18.0,
                         linear=False, symmetry_number=sigma)


def test_a_spectrum_must_be_the_theory_of_the_energy_it_corrects(reg):
    sid = _store(reg, water(), energy=-15.0)
    gid, spec = _spectrum_for(reg, sid)
    other = MethodSpec(code="mace", code_version="0.3.14/extra_large", method="MACE-OMOL-0")
    with pytest.raises(RegistryError, match="two theories"):
        put_vibrations(reg, gid, method=other, spectrum=spec)
    first = put_vibrations(reg, gid, method=XTB, spectrum=spec)
    assert first.created and not put_vibrations(reg, gid, method=XTB, spectrum=spec).created
    assert get_vibrations(reg, gid) == spec
    moved = Spectrum(frequencies=(1600.0, *WATER_CM1[1:]), moments=spec.moments,
                     mass=spec.mass, linear=False, symmetry_number=1)
    with pytest.raises(RegistryError, match="disagrees"):
        put_vibrations(reg, gid, method=XTB, spectrum=moved)


@pytest.fixture()
def priced(reg):
    from mofsbu.energy.reference import put_balanced_reaction

    ids = {"product": _store(reg, hydroxo_complex(), energy=-100.0),
           "aqua": _store(reg, aqua_ion(2), energy=-60.0),
           "water": _store(reg, water(), energy=-15.0),
           "h3o": _store(reg, hydronium(), energy=-14.0)}
    rid = put_balanced_reaction(reg, ids["product"], reagents=[(ids["aqua"], 1),
                                                               (ids["water"], 1)],
                                leaving=[(ids["h3o"], 1)])
    return rid, ids


def test_a_species_without_a_spectrum_is_refused_by_name_at_a_temperature(reg, priced):
    rid, ids = priced
    for name in ("product", "aqua", "water"):
        put_vibrations(reg, _spectrum_for(reg, ids[name])[0], method=XTB,
                       spectrum=_spectrum_for(reg, ids[name])[1])
    with pytest.raises(ReferenceSchemeError, match=rf"no_thermo: structure {ids['h3o']}"):
        reaction_balanced_energy(reg, rid, strict=False, temperature=298.15)
    assert reaction_balanced_energy(reg, rid, strict=False).temperature is None


def test_dG_is_dE_plus_each_species_correction_and_is_never_stored(reg, priced):
    rid, ids = priced
    corr = {}
    for name, sigma in (("product", 1), ("aqua", 2), ("water", 2), ("h3o", 3)):
        gid, spec = _spectrum_for(reg, ids[name], sigma)
        put_vibrations(reg, gid, method=XTB, spectrum=spec)
        mult = reg.conn.execute("SELECT multiplicity FROM structures WHERE id=?",
                                (ids[name],)).fetchone()[0]
        corr[name] = free_energy(spec, 333.15, mult).g_corr
    dE = reaction_balanced_energy(reg, rid, strict=False)
    dG = reaction_balanced_energy(reg, rid, strict=False, temperature=333.15)
    assert dG.dE == pytest.approx(dE.dE + corr["product"] + corr["h3o"]
                                  - corr["aqua"] - corr["water"])
    assert dG.quantity == "dG(333.15 K)" and dG.describe().startswith("dG(333.15 K) =")
    with pytest.raises(ReferenceSchemeError, match="never stored"):
        store_reaction_energy(reg, rid, dG, force=True)


@pytest.mark.parametrize("optimizer, push", [("precon_lbfgs", 0.1), ("lbfgs", 0.3)])
def test_the_script_gives_water_its_spectrum_end_to_end(reg, optimizer, push):
    """scripts/thermo.py on one species: tighten, push off a saddle, analytic MACE Hessian,
    σ, stored row."""
    import argparse
    import sys
    from pathlib import Path

    torch = pytest.importorskip("torch")
    pytest.importorskip("mace.calculators", reason="mace-torch not installed on this machine")
    from mofsbu.energy.backends import MACEOmolBackend, backend_for

    if not (torch.cuda.is_available() and MACEOmolBackend().available()):
        pytest.skip("needs a GPU and MACE-OMOL-0")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import thermo as script
    from test_reference import OMOL

    sid = _store(reg, water(), energy=0.0, method=OMOL, fidelity=Fidelity.ML)
    args = argparse.Namespace(ml_model="mace-omol-0", optimizer=optimizer, fmax=0.01,
                              steps=3000, media=[])
    hess = backend_for(Fidelity.ML, ml_model="mace-omol-0", default_dtype="float64")
    out = script.one(reg, sid, args, hess)
    assert out["status"] == "ok" and out["sigma"] == 2 and out["n_imag"] == 0
    # The fixture's water is built linear, a saddle any optimiser keeps by symmetry.  Off a
    # 0.1 Å push, plain LBFGS (no line search) steps back uphill onto it and needs the 0.3 Å
    # push; the preconditioned optimiser's line search forbids that step (D39).
    assert out["pushed"] == push
    spec = get_vibrations(reg, out["geometry"])
    assert len(spec.frequencies) == 3
    assert 1400 < spec.frequencies[0] < 1800 and 3500 < spec.frequencies[2] < 4100
    assert out["G_corr_298.15K_kcal"] > out["G_corr_333.15K_kcal"]
    again = script.one(reg, sid, args, hess)              # its best geometry now has one
    assert again["status"] == "has a spectrum" and again["geometry"] == out["geometry"]


def test_preconditioned_tightening_runs_in_double_and_refuses_single():
    """D39: PreconLBFGS's line search cannot resolve float32 energies, so it is refused there."""
    torch = pytest.importorskip("torch")
    pytest.importorskip("mace.calculators", reason="mace-torch not installed on this machine")
    from mofsbu.energy.backends import MACEOmolBackend

    if not (torch.cuda.is_available() and MACEOmolBackend().available()):
        pytest.skip("needs a GPU and MACE-OMOL-0")
    bent = [[0.0, 0.0, 0.0], [0.80, 0.62, 0.05], [-0.74, 0.55, -0.03]]
    r = MACEOmolBackend().relax(["O", "H", "H"], bent, charge=0, multiplicity=1, fmax=0.01,
                                optimizer="precon_lbfgs")
    assert r.converged and r.fmax <= 0.01 and r.energy < r.initial_energy
    with pytest.raises(ValueError, match="double precision"):
        MACEOmolBackend(default_dtype="float32").relax(
            ["O", "H", "H"], bent, charge=0, multiplicity=1, optimizer="precon_lbfgs")
    with pytest.raises(ValueError, match="unknown optimizer"):
        MACEOmolBackend().relax(["O", "H", "H"], bent, charge=0, multiplicity=1,
                                optimizer="fire")
