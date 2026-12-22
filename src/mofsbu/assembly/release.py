"""Take one piece off a block — the step `join` runs backwards.

Bridging chemistry displaces co-ligands: a carboxylate cannot take a vertex a water still
holds.  `release` removes one ligand, whether it holds one vertex, chelates or bridges;
`release_metal` removes one metal that hangs on by a single bond, with the ligands only it
holds.  Each vertex that was bound becomes an open vacancy pointing where the partner was,
so the next join can use it.  The removed piece comes back as its own block, so it can be
stored and named on the edge: complex → complex′ + piece, balanced by construction.

Rigid, like every assembly step: nothing else moves.
"""
from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, replace
from typing import Any

import numpy as np

from mofsbu._types import MofsbuError
from mofsbu.assembly.join import BuildingBlock
from mofsbu.electrons import combined_multiplicity, spin_class_multiplicity
from mofsbu.graph._types import EdgeType, TypedGraph

__all__ = ["ReleaseRefused", "Released", "fragment_charge", "release", "release_metal",
           "single_bond_metals"]


class ReleaseRefused(MofsbuError):
    """A release the bonding does not permit.  The message says which and why."""


@dataclass(frozen=True)
class Released:
    block: BuildingBlock               # what remains, with the freed vertices open
    ligand: BuildingBlock              # the released piece (a ligand or a metal), on its own
    atom_map: dict[int, int]           # parent atom -> remaining-block atom
    ligand_map: dict[int, int]         # parent atom -> released-block atom
    choice_vector: dict[str, Any]


#: Bonds each element makes when it carries no charge.
_VALENCE = {"H": 1, "C": 4, "N": 3, "O": 2, "S": 2, "F": 1, "Cl": 1, "Br": 1, "I": 1}


def fragment_charge(g: TypedGraph, frag: Iterable[int]) -> int:
    """A ligand's own charge: its atoms' labels, plus the charge its graph holds delocalised.

    A delocalised anion's atoms are labelled 0 (D15), so a carboxylate's -1 is read off its
    bond orders: an oxygen one bond short, a nitrogen with one too many.  Refused where the orders do not say.
    """
    frag = set(frag)
    total = sum(g.label(a).formal_charge for a in frag)
    for a in frag:
        label = g.label(a)
        if label.formal_charge:
            continue
        orders = [g.bond_order(a, b) for b in g.neighbors(a, EdgeType.COVALENT)]
        want = _VALENCE.get(label.element)
        short = None if want is None else want - sum(orders)
        if short == 0:
            continue
        if short == 1 and label.element in ("O", "S"):
            total -= 1
            continue
        if short == -1 and label.element == "N":
            total += 1                           # a nitrate's or nitro group's nitrogen
            continue
        raise ReleaseRefused(
            f"the charge of the piece holding {label.element}{a} cannot be read from its bonds "
            f"({sum(orders):g} of them); pass charge=")
    return total


def release(block: BuildingBlock, atoms: Sequence[int], *, multiplicity: int = 1,
            charge: int | None = None) -> Released:
    """Remove the ligand containing `atoms` from `block`; open every vertex it held.

    `atoms` may name the whole ligand or any atom of it.  `multiplicity` is the released
    ligand's own (1 for water); the remaining block keeps the parent's, which is right when
    the ligand leaves closed-shell and is the caller's to state otherwise.  `charge` is the
    ligand's, read off its bonds when not given.
    """
    g = block.graph
    frag = next((tuple(f) for f in g.ligand_fragments() if set(atoms) & set(f)), None)
    if frag is None:
        raise ReleaseRefused(f"atoms {sorted(atoms)} are not in any ligand; a metal is "
                             f"released by `release_metal`")
    bonds = _bonds_across(g, frag)
    if not bonds:
        raise ReleaseRefused(f"fragment {sorted(frag)} is not bound to a metal; there is "
                             f"nothing to release it from")
    donor, metal = bonds[0]
    cv = {"op": "release", "metal": g.label(metal).element,
          "donor_element": g.label(donor).element, "n_atoms_released": len(frag)}
    if len(bonds) > 1:
        cv["n_contacts"] = len(bonds)
    q = fragment_charge(g, frag) if charge is None else int(charge)
    return _split(block, frag, bonds, charge=q, piece_mult=multiplicity,
                  rest_mult=g.multiplicity, cv=cv)


def release_metal(block: BuildingBlock, metal: int) -> Released:
    """Remove one metal, and the ligands only it holds, when one bond ties them to the rest.

    The inverse of adding that metal by a join.  The spins are combined as `join` combines
    them, centre by centre, so a parent whose multiplicity is a stated coupling is refused.
    """
    g = block.graph
    if not g.is_metal(metal):
        raise ReleaseRefused(f"atom {metal} is {g.label(metal).element}, not a metal")
    piece = _metal_piece(g, metal)
    bonds = _bonds_across(g, piece)
    if len(bonds) != 1:
        raise ReleaseRefused(f"{g.label(metal).element}{metal} is held by {len(bonds)} bonds; "
                             f"only a metal on one bond comes off in one step")
    if g.multiplicity != _spin(g, g.nodes()):
        raise ReleaseRefused(f"multiplicity {g.multiplicity} is not its centres' spins added, "
                             f"so neither piece's spin follows from it")
    ox = g.label(metal).oxidation_state
    if ox is None:
        raise ReleaseRefused(f"{g.label(metal).element}{metal} has no oxidation state, so the "
                             f"piece's charge is unknown")
    q = ox + sum(fragment_charge(g, f) for f in g.ligand_fragments() if set(f) <= set(piece))
    rest = [n for n in g.nodes() if n not in piece]
    return _split(block, piece, bonds, charge=q, piece_mult=_spin(g, piece),
                  rest_mult=_spin(g, rest),
                  cv={"op": "release_metal", "metal": g.label(metal).element,
                      "n_atoms_released": len(piece)})


def single_bond_metals(g: TypedGraph) -> list[int]:
    """The metals `release_metal` can take off, in index order."""
    return [m for m in g.metals()
            if len(_bonds_across(g, _metal_piece(g, m))) == 1]


def _metal_piece(g: TypedGraph, metal: int) -> tuple[int, ...]:
    """A metal and every ligand bound to it alone."""
    out = [metal]
    for frag in g.ligand_fragments():
        if {m for _, m in _bonds_across(g, frag)} == {metal}:
            out += frag
    return tuple(sorted(out))


def _bonds_across(g: TypedGraph, piece: Iterable[int]) -> list[tuple[int, int]]:
    """Every bond between `piece` and the rest, the piece's atom first."""
    piece = set(piece)
    return sorted((a, b) for a in piece for b in g.neighbors(a) if b not in piece)


def _in_one_piece(g: TypedGraph, atoms: Sequence[int]) -> bool:
    inside, seen, stack = set(atoms), {atoms[0]}, [atoms[0]]
    while stack:
        for n in g.neighbors(stack.pop()):
            if n in inside and n not in seen:
                seen.add(n)
                stack.append(n)
    return len(seen) == len(inside)


def _spin(g: TypedGraph, atoms: Iterable[int]) -> int:
    """The multiplicity of these atoms' metals, spins added; ligands are closed-shell."""
    labels = [g.label(a) for a in atoms if g.is_metal(a)]
    if any(lab.oxidation_state is None or lab.spin_class is None for lab in labels):
        raise ReleaseRefused("a metal has no oxidation state or spin class, so its spin is "
                             "unknown")
    return combined_multiplicity(*(spin_class_multiplicity(
        lab.element, lab.oxidation_state, lab.spin_class) for lab in labels))


def _split(block: BuildingBlock, piece: Sequence[int], bonds: Sequence[tuple[int, int]], *,
           charge: int, piece_mult: int, rest_mult: int | None, cv: dict[str, Any]) -> Released:
    """Cut `bonds` and return both sides, each with its coordinates, sites and open vertices."""
    if block.geometry is None:
        raise ReleaseRefused("release needs coordinates: a freed vertex points where its "
                             "partner was, and a graph-only block has no 'where'")
    g = block.graph
    row = {n: k for k, n in enumerate(g.nodes())}
    xyz = np.asarray(block.geometry, dtype=float)
    gone = sorted(piece)
    keep = [n for n in g.nodes() if n not in set(gone)]
    if keep and not _in_one_piece(g, keep):
        raise ReleaseRefused(f"the piece holding {g.label(gone[0]).element}{gone[0]} is what "
                             f"holds the rest together; taking it off is not one step")
    # A metal on either end of a cut bond gets the vertex back.
    opened: dict[int, list[np.ndarray]] = {}
    for a, b in bonds:
        for end, partner in ((a, b), (b, a)):
            if g.is_metal(end):
                opened.setdefault(end, []).append(xyz[row[partner]] - xyz[row[end]])
    rest, keep_map, slots = _side(block, sorted(keep), xyz, row, opened,
                                  charge=g.net_charge() - charge, multiplicity=rest_mult)
    part, gone_map, _ = _side(block, gone, xyz, row, opened, charge=charge,
                              multiplicity=piece_mult)
    cv = {**cv, "vertex_slot": slots[0] if slots else None, "from_structure": block.structure_id}
    return Released(rest, part, keep_map, gone_map, cv)


def _side(block: BuildingBlock, atoms: list[int], xyz: np.ndarray, row: dict[int, int],
          opened: dict[int, list[np.ndarray]], *, charge: int, multiplicity: int | None,
          ) -> tuple[BuildingBlock, dict[int, int], list[int]]:
    from mofsbu.sites.model import vacancy_sites
    from mofsbu.sites.state import refresh_state

    remap = {old: new for new, old in enumerate(atoms)}
    graph = block.graph.subgraph(atoms).with_charge(charge)
    if multiplicity is not None:
        graph = graph.with_multiplicity(multiplicity)
    graph.name = block.graph.name
    sites = [replace(s, atom_idx=remap[s.atom_idx]) for s in block.sites if s.atom_idx in remap]
    slots: list[int] = []
    for metal in sorted(set(opened) & set(remap)):
        used = [s.slot for s in block.sites if s.is_vacancy and s.atom_idx == metal]
        first = max(used) + 1 if used else 0
        for k, vac in enumerate(vacancy_sites(remap[metal], xyz[row[metal]], opened[metal])):
            sites.append(replace(vac, slot=first + k))
            slots.append(first + k)
    coords = xyz[[row[n] for n in atoms]]
    states = refresh_state(sites, coords, graph=graph,
                           symbols=[graph.label(n).element for n in graph.nodes()])
    return (BuildingBlock(graph=graph, sites=tuple(sites), geometry=coords,
                          state={(s.atom_idx, getattr(s, "slot", 0)): s for s in states}),
            remap, slots)
