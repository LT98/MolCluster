"""Thermochemistry from a Hessian: harmonic frequencies once, free energy at any temperature.

The stored quantity is the vibrational spectrum (`registry.put_vibrations`), never a free
energy: G(T) is computed on request from it, so every temperature costs nothing and a
change of convention re-prices every species without re-running a Hessian (D38).

Convention, one place:
  * translation: ideal gas at the **1 M** standard state (solution chemistry, C22);
  * rotation: rigid rotor, with the rotational symmetry number σ (`symmetry_number`);
  * vibration: harmonic ZPE and thermal enthalpy; entropy by Grimme's quasi-RRHO
    (Chem. Eur. J. 2012, 18, 9955): below ω₀ = 100 cm⁻¹ a mode's entropy is blended
    towards a free rotor's with weight 1/(1 + (ω₀/ω)⁴), B_av = 1e-44 kg m²;
    imaginary modes contribute nothing and are counted, never silently dropped;
  * electronic: S = R ln(2S+1), no excited states.
Energies in eV per molecule, as every energy in the registry.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

# CODATA 2018, SI
_H = 6.62607015e-34            # J s
_KB = 1.380649e-23             # J/K
_C = 2.99792458e10             # cm/s
_NA = 6.02214076e23            # 1/mol
_AMU = 1.66053906660e-27       # kg
_EV = 1.602176634e-19          # J
_R = _KB * _NA                 # J/(mol K)

#: Standard state of translation: 1 mol/L, as number density (1/m³).
STANDARD_STATE_1M = 1000.0 * _NA
#: Grimme's quasi-RRHO parameters.
QRRHO_W0 = 100.0               # cm⁻¹
QRRHO_ALPHA = 4
QRRHO_BAV = 1.0e-44            # kg m²
#: Temperatures offered by default: room temperature and 60 °C (Joule heating, sonication).
TEMPERATURE_PRESETS = (298.15, 333.15)
#: Imaginary modes beyond this (cm⁻¹, magnitude) mean the geometry is not a minimum.
NOT_A_MINIMUM_CM1 = 50.0

KCAL_PER_EV = 23.060547830619026


@dataclass(frozen=True)
class Spectrum:
    """What a Hessian says about one geometry, as stored in `vibrations`."""

    frequencies: tuple[float, ...]          # cm⁻¹, vibrations only; imaginary as negative
    moments: tuple[float, float, float]     # principal moments, amu Å², ascending
    mass: float                             # amu
    linear: bool
    symmetry_number: int

    @property
    def n_imag(self) -> int:
        return sum(f < 0 for f in self.frequencies)

    @property
    def lowest(self) -> float:
        return min(self.frequencies) if self.frequencies else 0.0


@dataclass(frozen=True)
class FreeEnergy:
    """G − E at one temperature, by term (eV per molecule)."""

    temperature: float
    zpe: float
    h_thermal: float                        # vib + rot + trans + pV, beyond the ZPE
    ts: float                               # T·S, all four contributions
    n_imag_skipped: int

    @property
    def g_corr(self) -> float:
        return self.zpe + self.h_thermal - self.ts


def _rigid_basis(masses: np.ndarray, positions: np.ndarray, linear: bool) -> np.ndarray:
    """Orthonormal translation + rotation vectors in mass-weighted Cartesians (3N × 5|6)."""
    n = len(masses)
    sq = np.sqrt(masses)
    com = (masses[:, None] * positions).sum(0) / masses.sum()
    r = positions - com
    vecs = []
    for k in range(3):
        t = np.zeros((n, 3))
        t[:, k] = sq
        vecs.append(t.ravel())
    for k in range(3):
        axis = np.zeros(3)
        axis[k] = 1.0
        vecs.append((np.cross(axis, r) * sq[:, None]).ravel())
    basis = np.array(vecs).T
    q, s, _ = np.linalg.svd(basis, full_matrices=False)
    keep = 5 if linear else 6
    return q[:, :keep] if s[keep - 1] > 1e-8 else q[:, :int((s > 1e-8).sum())]


def is_linear(positions: np.ndarray, tol: float = 1e-3) -> bool:
    """Collinear atoms: two vanishing spreads (Å²).  A planar molecule has one, not two."""
    x = np.asarray(positions, dtype=float)
    if len(x) < 3:
        return True
    r = x - x.mean(0)
    return bool(np.linalg.eigvalsh(r.T @ r)[1] < tol)


def principal_moments(masses: Sequence[float], positions: np.ndarray) -> tuple[float, ...]:
    m = np.asarray(masses, dtype=float)
    x = np.asarray(positions, dtype=float)
    r = x - (m[:, None] * x).sum(0) / m.sum()
    inertia = np.einsum("i,ij,ik->jk", m, r, r)
    inertia = np.eye(3) * np.trace(inertia) - inertia
    return tuple(float(v) for v in np.sort(np.linalg.eigvalsh(inertia)))


def normal_modes(masses: Sequence[float], positions: np.ndarray,
                 hessian: np.ndarray) -> tuple[tuple[float, ...], np.ndarray]:
    """Frequencies (cm⁻¹, ascending, imaginary negative) and their Cartesian displacements.

    The Hessian is in eV/Å².  Translations and rotations are projected out (Eckart), not
    dropped by size: at a geometry short of a perfect minimum the six smallest eigenvalues
    are not the rigid-body ones, and dropping them by rank discards a real soft mode.
    Each displacement (n_atoms × 3) is scaled so its largest atom moves 1 Å.
    """
    m = np.asarray(masses, dtype=float)
    x = np.asarray(positions, dtype=float)
    n = len(m)
    if n == 1:
        return (), np.zeros((0, 1, 3))
    h = np.asarray(hessian, dtype=float).reshape(3 * n, 3 * n)
    h = 0.5 * (h + h.T)
    inv = np.repeat(1.0 / np.sqrt(m), 3)
    hm = h * inv[:, None] * inv[None, :]                  # eV/(Å² amu)
    rigid = _rigid_basis(m, x, is_linear(x))
    # Diagonalise in the vibrational complement only, so no rigid mode leaks in.
    u, sv, _ = np.linalg.svd(np.eye(3 * n) - rigid @ rigid.T)
    comp = u[:, sv > 0.5]
    w2, vec = np.linalg.eigh(comp.T @ hm @ comp)
    w2 = w2 * _EV / (1e-20 * _AMU)                        # 1/s²
    cm = np.sign(w2) * np.sqrt(np.abs(w2)) / (2 * math.pi * _C)
    cart = ((comp @ vec) * inv[:, None]).T.reshape(-1, n, 3)
    cart /= np.linalg.norm(cart, axis=2).max(axis=1)[:, None, None]
    return tuple(float(v) for v in cm), cart


def frequencies(masses: Sequence[float], positions: np.ndarray,
                hessian: np.ndarray) -> tuple[float, ...]:
    """`normal_modes`' frequencies alone."""
    return normal_modes(masses, positions, hessian)[0]


def symmetry_number(perms: Sequence[dict[int, int]], positions: np.ndarray, *,
                    tol: float = 0.1) -> int:
    """σ: how many of the graph's automorphisms are also proper rotations of the geometry.

    `perms` are atom permutations (`graph.canon.automorphism_group`, atoms numbered like
    `positions`' rows).  A permutation counts when the best proper rotation maps the
    geometry onto its permuted self with no atom moving more than `tol` Å.  The identity
    always counts, so σ ≥ 1.
    """
    from mofsbu.geometry._linalg import kabsch

    x = np.asarray(positions, dtype=float)
    count = 0
    for perm in perms:
        order = [perm[i] for i in range(len(x))]
        target = x[order]
        rot, trans = kabsch(x, target)
        moved = (rot @ x.T).T + trans
        if np.max(np.linalg.norm(moved - target, axis=1)) <= tol:
            count += 1
    return max(count, 1)


def free_energy(spectrum: Spectrum, temperature: float, multiplicity: int) -> FreeEnergy:
    """G − E (eV per molecule) at `temperature`, by the module's convention."""
    if not temperature > 0:
        raise ValueError(f"temperature must be > 0 K, got {temperature!r}")
    t = float(temperature)
    kt = _KB * t
    beta = 1.0 / kt

    # translation, 1 M
    mass = spectrum.mass * _AMU
    lam3 = (_H ** 2 / (2 * math.pi * mass * kt)) ** 1.5
    s_trans = _KB * (math.log(1.0 / (STANDARD_STATE_1M * lam3)) + 2.5)
    h_trans = 2.5 * kt                                     # 3/2 kT + pV (= kT)

    # rotation
    moments = [mo * _AMU * 1e-20 for mo in spectrum.moments]
    sigma = spectrum.symmetry_number
    if max(spectrum.moments) < 1e-8:
        s_rot = h_rot = 0.0                                # an atom
    elif spectrum.linear:
        i_lin = max(moments)
        theta = _H ** 2 / (8 * math.pi ** 2 * i_lin * _KB)
        s_rot = _KB * (math.log(t / (sigma * theta)) + 1.0)
        h_rot = kt
    else:
        thetas = [_H ** 2 / (8 * math.pi ** 2 * i * _KB) for i in moments]
        q_rot = math.sqrt(math.pi) / sigma * math.sqrt(t ** 3 / math.prod(thetas))
        s_rot = _KB * (math.log(q_rot) + 1.5)
        h_rot = 1.5 * kt

    # vibration, quasi-RRHO entropy
    zpe = h_vib = s_vib = 0.0
    skipped = 0
    for f in spectrum.frequencies:
        if f <= 0:
            skipped += f < 0
            continue
        e = _H * _C * f                                    # J
        x = e * beta
        zpe += 0.5 * e
        h_vib += e / math.expm1(x)
        s_h = _KB * (x / math.expm1(x) - math.log(-math.expm1(-x)))
        mu = _H / (8 * math.pi ** 2 * _C * f)
        mu_eff = mu * QRRHO_BAV / (mu + QRRHO_BAV)
        s_r = _KB * (0.5 + math.log(math.sqrt(8 * math.pi ** 3 * mu_eff * kt / _H ** 2)))
        w = 1.0 / (1.0 + (QRRHO_W0 / f) ** QRRHO_ALPHA)
        s_vib += w * s_h + (1 - w) * s_r

    s_el = _KB * math.log(multiplicity)
    to_ev = 1.0 / _EV
    return FreeEnergy(temperature=t, zpe=zpe * to_ev,
                      h_thermal=(h_trans + h_rot + h_vib) * to_ev,
                      ts=t * (s_trans + s_rot + s_vib + s_el) * to_ev,
                      n_imag_skipped=skipped)
