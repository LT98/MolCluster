"""The first coordination shells a complex could have in a solvent (D44).

In solution a weakly bound ligand comes and goes, so one construct is one of several species.
`first_shells` lists them: from a complex, take off up to `losses` ligands, and put solvent on
the open vertices.  Every move is one ligand, so every step is a balanced reaction between two
stored species.  It says which shells are possible, never which is favoured: that is an energy.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, replace
from itertools import permutations

import numpy as np

from mofsbu.assembly.construct import _clashes, _shape, enumerate_constructions
from mofsbu.assembly.join import BuildingBlock
from mofsbu.assembly.release import ReleaseRefused, release
from mofsbu.assembly.trace import Trace, TraceStep, species_key
from mofsbu.geometry.placer import site_vectors
from mofsbu.identity.keys import l2_isomer_tag
from mofsbu.sites.model import vacancy_sites
from mofsbu.sites.state import refresh_state

__all__ = ["Shells", "first_shells", "open_to_octahedral"]

#: How far, on average, a metal's bonds may sit from octahedral directions and still be read as
#: an octahedron with vertices missing (degrees).  A tetrahedron is 29 away at best.
OCTAHEDRAL_FIT_DEG = 20.0


@dataclass(frozen=True)
class Shells:
    """Every species reached, the steps between them, and each one's distinct arrangements."""

    trace: Trace
    arrangements: dict[str, tuple[BuildingBlock, ...]]


def open_to_octahedral(block: BuildingBlock) -> BuildingBlock:
    """`block` with every unfilled octahedral vertex of each metal open.

    A metal built three-, four- or five-coordinate has no vertex for a further ligand.  Where
    its bonds already lie along octahedral directions the missing ones are added; a metal whose
    bonds do not (a tetrahedral one) is left as it is.
    """
    g, xyz = block.graph, np.asarray(block.geometry, dtype=float)
    row = {n: k for k, n in enumerate(g.nodes())}
    sites = list(block.sites)
    for metal in g.metals():
        bonds = [xyz[row[n]] - xyz[row[metal]] for n in sorted(g.neighbors(metal))]
        missing = _missing_vertices(bonds)
        if missing is None:
            continue
        sites = [s for s in sites if not (s.is_vacancy and s.atom_idx == metal)]
        sites += vacancy_sites(metal, xyz[row[metal]], missing)
    states = refresh_state(sites, xyz, graph=g, symbols=[g.label(n).element for n in g.nodes()])
    return replace(block, sites=tuple(sites), state={(s.atom_idx, s.slot): s for s in states})


def _missing_vertices(bonds: Sequence[np.ndarray]) -> list[np.ndarray] | None:
    """The octahedral directions `bonds` leave free, or None if they are not octahedral."""
    ideal = np.asarray(site_vectors("octahedral", 6, 1.0))
    if not 1 <= len(bonds) <= 6:
        return None
    have = np.array([b / np.linalg.norm(b) for b in bonds])
    best = None
    for pick in permutations(range(6), len(bonds)):
        u, _, vt = np.linalg.svd(ideal[list(pick)].T @ have)
        turn = np.diag([1.0, 1.0, float(np.sign(np.linalg.det(vt.T @ u.T)) or 1.0)])
        rot = vt.T @ turn @ u.T
        cos = np.clip(((rot @ ideal[list(pick)].T).T * have).sum(axis=1), -1.0, 1.0)
        off = float(np.degrees(np.arccos(cos)).mean())
        if best is None or off < best[0] - 1e-9:
            best = (off, [rot @ ideal[v] for v in range(6) if v not in pick])
    return best[1] if best[0] <= OCTAHEDRAL_FIT_DEG else None


def _forms(block: BuildingBlock) -> Counter[tuple[str, ...]]:
    """How many of each ligand a block holds, a ligand named by its atoms."""
    g = block.graph
    return Counter(tuple(sorted(str(g.label(a)) for a in f)) for f in g.ligand_fragments())


def first_shells(block: BuildingBlock, solvents: Sequence[BuildingBlock], *, losses: int = 1,
                 additions: int = 6, per_isomer: int = 2,
                 max_arrangements: int = 2000) -> Shells:
    """The species one ligand apart from each other, from `losses` fewer to `additions` more.

    `solvents` may hold any ligand, an anion included.  Ligands go on by one donor or by two;
    products with a clash are dropped.  A ligand that came off can go back, so one held by one
    donor is also listed held by two; solvent that went on is not taken off again.

    `per_isomer` is how many geometries of one isomer (the L2 tag: cis or trans, not how a
    ligand is turned) are kept and built on.
    """
    start = open_to_octahedral(block)
    target = species_key(start)
    pieces = {species_key(s): s for s in solvents}
    species: dict[str, BuildingBlock] = {target: start, **pieces}
    arrangements: dict[str, list[BuildingBlock]] = {target: [start]}
    steps: dict[tuple[str, str, str], TraceStep] = {}
    seen = {_shape(start)}
    isomers = Counter({(target, l2_isomer_tag(start.graph, start.geometry)): 1})
    refusals: dict[str, int] = {}
    capped = False

    def keep(new: BuildingBlock) -> str | None:
        """File a product under its species; None if it adds no new isomer or geometry."""
        key = species_key(new)
        shape = _shape(new)
        species.setdefault(key, new)
        isomer = (key, l2_isomer_tag(new.graph, new.geometry))
        if shape in seen or isomers[isomer] >= per_isomer:
            return None
        seen.add(shape)
        isomers[isomer] += 1
        arrangements.setdefault(key, []).append(new)
        return key

    def full() -> bool:
        return len(seen) >= max_arrangements

    held = _forms(start)
    freed: dict[tuple[str, ...], BuildingBlock] = {}
    stripped = [start]
    front = [start]
    for _ in range(losses):
        after: list[BuildingBlock] = []
        for here in front:
            for frag in here.graph.ligand_fragments():
                if full():
                    capped = True
                    break
                try:
                    out = release(here, list(frag))
                except ReleaseRefused as exc:
                    refusals[str(exc)] = refusals.get(str(exc), 0) + 1
                    continue
                piece, product = species_key(out.ligand), species_key(here)
                species.setdefault(piece, out.ligand)
                if piece not in pieces:
                    freed.setdefault(next(iter(_forms(out.ligand))), out.ligand)
                if keep(out.block) is not None:
                    after.append(out.block)
                parent = species_key(out.block)
                steps.setdefault((product, parent, piece),
                                 TraceStep(product, parent, piece, out.choice_vector))
        front = after
        stripped += after

    front = stripped
    for _ in range(additions):
        after = []
        for here in front:
            if full():
                capped = True
                break
            partners = [*solvents, *(p for form, p in freed.items()
                                     if _forms(here)[form] < held[form])]
            tree = enumerate_constructions(here, partners, degree=1, modes=("mono", "chelate"),
                                           unique=True)
            for leaf in tree:
                new = leaf.block
                if _clashes(new):
                    refusals["clash"] = refusals.get("clash", 0) + 1
                    continue
                step = leaf.steps[0]
                product, parent = species_key(new), species_key(here)
                piece = species_key(partners[int(step["partner"])])
                if keep(new) is not None:
                    after.append(new)
                steps.setdefault((product, parent, piece),
                                 TraceStep(product, parent, piece, step, kind="assembly"))
        front = after
    return Shells(Trace(target, species, tuple(steps.values()), capped, refusals),
                  {k: tuple(v) for k, v in arrangements.items()})
