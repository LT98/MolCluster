"""Trace a built node back to its reagents: every order its pieces could have gone on (D41).

A node built in one go says nothing about how it could form.  `trace_back` takes it apart one
join at a time — a ligand, or a metal held by one bond — and keeps every distinct species on
the way down, so the result is the set of stepwise routes `grow` would have had to find.
`store_trace` writes them as reactions marked `traceback`: derived from the bonding, not
performed, and never a claim that a step is favourable.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from mofsbu.assembly.join import BuildingBlock
from mofsbu.assembly.release import ReleaseRefused, release, release_metal, single_bond_metals
from mofsbu.identity.keys import l0_composition, l1_graph_hash

__all__ = ["Trace", "TraceStep", "store_trace", "trace_back"]

TRACEBACK = "traceback"


@dataclass(frozen=True)
class TraceStep:
    """`parent + piece -> product`, as keys into `Trace.species`."""

    product: str
    parent: str
    piece: str
    choice_vector: dict[str, Any]
    #: The reaction's kind when stored: `traceback` for a step read off by taking the product
    #: apart, `assembly` for one that was built.
    kind: str = TRACEBACK


@dataclass(frozen=True)
class Trace:
    target: str
    species: dict[str, BuildingBlock]
    steps: tuple[TraceStep, ...]
    #: Set when `max_species` stopped the walk, so some routes are missing.
    capped: bool = False
    #: `{reason: count}` for pieces that could not be taken off.
    refusals: dict[str, int] | None = None


def species_key(block: BuildingBlock) -> str:
    return f"{l0_composition(block.graph)}/{l1_graph_hash(block.graph)}"


def trace_back(block: BuildingBlock, *, max_species: int = 500) -> Trace:
    """Every species one join apart, from `block` down to its free metals and ligands."""
    target = species_key(block)
    species, steps, refusals = {target: block}, {}, {}
    queue, capped = [target], False
    while queue:
        key = queue.pop(0)
        here = species[key]
        g = here.graph
        ways = [(release, (here, list(f))) for f in g.ligand_fragments() if g.metals()]
        ways += [(release_metal, (here, m)) for m in single_bond_metals(g)]
        for take, args in ways:
            try:
                out = take(*args)
            except ReleaseRefused as exc:
                refusals[str(exc)] = refusals.get(str(exc), 0) + 1
                continue
            parent, piece = species_key(out.block), species_key(out.ligand)
            if (key, parent, piece) in steps:
                continue                         # the same step on an equivalent piece
            new = [(k, b) for k, b in ((parent, out.block), (piece, out.ligand))
                   if k not in species]
            if len(species) + len(new) > max_species:
                capped = True
                continue
            for k, b in new:
                species[k] = b
                queue.append(k)
            steps[key, parent, piece] = TraceStep(key, parent, piece, out.choice_vector)
    return Trace(target, species, tuple(steps.values()), capped, refusals)


def store_trace(reg: Any, trace: Trace, *, target_id: int | None = None) -> dict[str, int]:
    """Store every species and step; return `{species key: structure id}`.

    `target_id` names the stored node when it is already there.  Species already stored are
    reused by identity, so a route `grow` or a relaxation stored meets the traced one on the
    same entries; a step already traced is not written twice.
    """
    from mofsbu.assembly.persist import store_block
    from mofsbu.registry.api import Provenance, put_reaction

    ids: dict[str, int] = {}
    if target_id is not None:
        ids[trace.target] = target_id
    for key, block in sorted(trace.species.items(), key=lambda kv: (len(kv[1].graph), kv[0])):
        if key not in ids:
            ids[key] = store_block(reg, block, kind=TRACEBACK,
                                   choice_vector={"op": TRACEBACK, "species": key},
                                   tags=[TRACEBACK]).structure_id
    have = {(int(r[0]), r[1]) for r in reg.conn.execute(
        "SELECT r.product_structure_id, group_concat(x.structure_id || ':' || x.stoich) FROM "
        "(SELECT * FROM reaction_reagents ORDER BY structure_id) x JOIN reactions r "
        "ON r.id = x.reaction_id WHERE r.kind IN (?, 'assembly') GROUP BY r.id", (TRACEBACK,))}
    for step in trace.steps:
        a, b = sorted((ids[step.parent], ids[step.piece]))
        sides = f"{a}:2" if a == b else f"{a}:1,{b}:1"
        if (ids[step.product], sides) in have:
            continue
        have.add((ids[step.product], sides))
        put_reaction(reg, ids[step.product], Provenance(
            kind=step.kind, reagent_ids=(ids[step.parent], ids[step.piece]),
            note="derived by taking the product apart; not a step that was run"
            if step.kind == TRACEBACK else ""))
    reg.conn.commit()
    return ids
