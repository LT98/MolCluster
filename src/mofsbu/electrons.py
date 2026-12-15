"""Electron counts and spin multiplicities: what a charge and a spin state allow.

Shared by assembly (a structure's stated multiplicity) and every energy backend (the
request it validates), so it depends on nothing but the element table below.
"""
from __future__ import annotations

from collections.abc import Sequence

# d-electron counts are derived, not tabulated: group number minus oxidation state.
# The first-row transition metals plus the ones this project actually meets.
_GROUP = {
    "Sc": 3, "Ti": 4, "V": 5, "Cr": 6, "Mn": 7, "Fe": 8, "Co": 9, "Ni": 10,
    "Cu": 11, "Zn": 12,
    "Y": 3, "Zr": 4, "Nb": 5, "Mo": 6, "Tc": 7, "Ru": 8, "Rh": 9, "Pd": 10,
    "Ag": 11, "Cd": 12,
    "Hf": 4, "Ta": 5, "W": 6, "Re": 7, "Os": 8, "Ir": 9, "Pt": 10, "Au": 11, "Hg": 12,
}


def d_electrons(symbol: str, charge: int) -> int:
    """d-count for a transition-metal ion.  Raises for anything else."""
    if symbol not in _GROUP:
        raise ValueError(f"{symbol} is not a transition metal this table covers")
    n = _GROUP[symbol] - charge
    if not 0 <= n <= 10:
        raise ValueError(f"{symbol}({charge:+d}) implies d{n}, which is not a real ion")
    return n


def high_spin_multiplicity(symbol: str, charge: int) -> int:
    """Maximum-multiplicity ground state for a d-block ion: 2S+1 with S = unpaired/2.

    Hund's rule on five d orbitals — d0-d5 fill singly, d6-d10 pair up.  Ground rule 5:
    the caller chooses high or low spin; nothing here guesses which one the chemistry
    wants.
    """
    n = d_electrons(symbol, charge)
    unpaired = n if n <= 5 else 10 - n
    return unpaired + 1


def minimal_multiplicity(symbols: Sequence[str], charge: int) -> int:
    """Singlet if the electron count is even, doublet if odd.

    The convention the archived Ni(II) numbers used, which the M7 regression reproduces;
    not a good convention for an open-shell metal.
    """
    electrons = sum(_atomic_number(s) for s in symbols) - charge
    return 1 if electrons % 2 == 0 else 2


def spin_class_multiplicity(symbol: str, charge: int, spin_class: str) -> int:
    """Route a stated `spin_class` to the ion's own multiplicity.

    The one place "ls means minimal, hs means Hund's-rule maximal" is decided, checked
    against the oxidation state (a d9 Cu(II) has no singlet).
    """
    if spin_class == "hs":
        return high_spin_multiplicity(symbol, charge)
    if spin_class == "ls":
        return minimal_multiplicity([symbol], charge)
    raise ValueError(
        f"spin_class {spin_class!r} has no wired multiplicity convention (only 'ls' and "
        "'hs' are); state the ion's multiplicity through one of those, not a guess")


def combined_multiplicity(*multiplicities: int) -> int:
    """Total multiplicity of independent centres: unpaired electrons add, multiplicities don't.

    A doublet metal centre (one unpaired electron) next to a closed-shell singlet
    ligand is a doublet complex, not `1 * 2`.
    """
    return sum(m - 1 for m in multiplicities) + 1


_Z = {
    "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Ne": 10,
    "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Ar": 18,
    "K": 19, "Ca": 20, "Sc": 21, "Ti": 22, "V": 23, "Cr": 24, "Mn": 25, "Fe": 26,
    "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30, "Ga": 31, "Ge": 32, "As": 33, "Se": 34,
    "Br": 35, "Kr": 36, "Rb": 37, "Sr": 38, "Y": 39, "Zr": 40, "Nb": 41, "Mo": 42,
    "Tc": 43, "Ru": 44, "Rh": 45, "Pd": 46, "Ag": 47, "Cd": 48, "In": 49, "Sn": 50,
    "Sb": 51, "Te": 52, "I": 53, "Xe": 54, "Cs": 55, "Ba": 56, "La": 57, "Hf": 72,
    "Ta": 73, "W": 74, "Re": 75, "Os": 76, "Ir": 77, "Pt": 78, "Au": 79, "Hg": 80,
    "Tl": 81, "Pb": 82, "Bi": 83,
}


def _atomic_number(symbol: str) -> int:
    try:
        return _Z[symbol]
    except KeyError:
        raise ValueError(f"unknown element symbol {symbol!r}") from None


def electron_count(symbols: Sequence[str], charge: int) -> int:
    """Total electrons: the sum of atomic numbers minus the net charge."""
    return sum(_atomic_number(s) for s in symbols) - charge


def check_spin(symbols: Sequence[str], charge: int, multiplicity: int) -> None:
    """A multiplicity has to be reachable from the electron count.

    An even electron count cannot be a doublet.  xTB accepts such a request and returns a
    number, so the check is made here, before any backend runs.
    """
    if multiplicity < 1:
        raise ValueError(f"multiplicity {multiplicity} is not physical")
    electrons = electron_count(symbols, charge)
    unpaired = multiplicity - 1
    if (electrons - unpaired) % 2 != 0:
        raise ValueError(
            f"{electrons} electrons at charge {charge:+d} cannot give multiplicity "
            f"{multiplicity} ({unpaired} unpaired leaves an odd number to pair)")
