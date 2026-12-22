"""Construction as an explicit decision tree (§6.7), and its deterministic replay.

A structure is not "built"; it is *chosen*.  §6.7 names the three kinds of choice and this
module is where they stop being prose:

* **Kind B — discrete, enumerable** (which donor, which vertex, which torsion well).  These
  are branches to walk, and `enumerate_constructions` walks them.  Each leaf carries the
  path that reached it, which is D11's conformer label: L3 identity is provenance-primary.
* **Kind C — inference** (CN, coordination geometry, protonation, spin).  When ambiguous
  these branch explicitly or raise — never default.  `resolve_geometry` is the one with
  teeth here: **CN 4 does not determine a polyhedron.**  Tetrahedral and square planar are
  both CN 4 and they are different structures with different chemistry, so a builder that
  quietly picks one has invented a result.  CN 6 *is* determined, and says so.
* **Kind A — stochastic** (the embedding, the azimuth search) is deliberately absent from
  this module.  It is noise to be deduplicated, it lives behind `seed`, and collapsing it
  is geometric clustering's job in S6, not the enumerator's.

**What this module refuses to do, and why that is not a gap.**  Enumerating the six
vertices of an octahedron produces six leaves for the first ligand, and they are the same
structure — one L1 with six routes.  It would be easy to collapse them here by hashing the
product, and it would be wrong: near-degenerate cis and trans *also* share an L1 and are
exactly what D10 insists must stay distinct.  Telling a symmetry duplicate from a real
branch needs L2 and the θ_geom clustering that S5/S6 deliver; until then the honest output
is every branch, a cap, and a `capped` flag that says the cap was reached.  A silently
truncated tree is worse than a big one.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from itertools import combinations, permutations, product
from typing import Any, Iterator, Sequence

import networkx as nx
import numpy as np

from mofsbu._types import AmbiguousSpecError
from mofsbu.assembly.choice import ChoiceVector, digest_of
from mofsbu.assembly.join import (
    BRIDGING_ATOM_MODE, MAX_BRIDGE_SPAN_MISMATCH_A, METAL_METAL_MODE, NOMINAL_D_ML, Bridge,
    BridgingAtom, BuildingBlock, Chelate, IncompatibleJoin, JoinResult, MetalMetal, Mono, join)
from mofsbu.geometry.placer import GEOMETRIES, site_vectors
from mofsbu.geometry.qc import qc
from mofsbu.graph._types import TypedGraph
from mofsbu.graph.from_mol import from_rdkit
from mofsbu.identity.keys import l1_graph_hash
from mofsbu.sites.frames import BindingMode, max_bridged_metals
from mofsbu.sites.model import Site, frame_lobes, perceive, vacancy_sites
from mofsbu.sites.state import refresh_state

#: {coordination number: the polyhedra that have it}.  Derived from the placer's own
#: table rather than retyped, so a geometry added there cannot go missing here.
GEOMETRIES_FOR_CN: dict[int, tuple[str, ...]] = {
    cn: tuple(sorted(name for name, cns in GEOMETRIES.items() if cn in cns))
    for cn in sorted({cn for cns in GEOMETRIES.values() for cn in cns})
}


# ── Kind C: inference that branches or refuses ───────────────────────────────

def geometry_branches(cn: int, geometry: str | None = None) -> tuple[str, ...]:
    """The polyhedra a centre of this CN could adopt — the Kind-C branch list.

    Naming a geometry collapses the branch to one, which is a caller making the choice
    explicitly rather than the model guessing on their behalf.
    """
    if geometry is not None:
        if geometry not in GEOMETRIES:
            raise ValueError(
                f"unknown coordination geometry {geometry!r}; have {sorted(GEOMETRIES)}")
        if cn not in GEOMETRIES[geometry]:
            raise ValueError(
                f"{geometry} is not a CN-{cn} geometry; it has "
                f"{sorted(GEOMETRIES[geometry])}")
        return (geometry,)
    options = GEOMETRIES_FOR_CN.get(int(cn), ())
    if not options:
        raise ValueError(
            f"no coordination geometry for CN {cn}; have {sorted(GEOMETRIES_FOR_CN)}")
    return options


def resolve_geometry(cn: int, geometry: str | None = None) -> str:
    """The ONE geometry for this centre, or a refusal naming the alternatives.

    Ground rule 5 at its sharpest.  A CN-4 centre is tetrahedral or square planar, and the
    difference is not cosmetic: it changes the site frames, the accessible vertices, every
    downstream join, and — once S5 lands — the L2 tag.  Defaulting to either one would
    make the model's most consequential guess its most invisible.
    """
    options = geometry_branches(cn, geometry)
    if len(options) > 1:
        raise AmbiguousSpecError(
            f"CN {cn} does not determine a coordination geometry: it could be "
            f"{' or '.join(options)}, and those are different structures. Name one, or "
            f"call geometry_branches({cn}) and build both — this is a Kind-C branch "
            f"(design doc §6.7), not a missing default.")
    return options[0]


# ── blocks ───────────────────────────────────────────────────────────────────

def _with_state(graph: TypedGraph, sites: Sequence[Site], coords: np.ndarray,
                ) -> BuildingBlock:
    states = refresh_state(sites, coords, graph=graph,
                           symbols=[graph.label(i).element for i in graph.nodes()])
    return BuildingBlock(graph=graph, sites=tuple(sites), geometry=coords,
                         state={(s.atom_idx, s.slot): s for s in states})


def metal_block(symbol: str, oxidation_state: int, *, cn: int,
                geometry: str | None = None, spin_class: str = "hs",
                charge: int | None = None, multiplicity: int | None = None,
                ) -> BuildingBlock:
    """One metal centre with every coordination vertex empty, at the origin.

    Raises rather than guessing when `cn` admits more than one polyhedron — see
    `resolve_geometry`.  `metal_block_branches` is the same call in branching form.

    Multiplicity is DERIVED from the d-count and the spin class, never defaulted to 1: a
    high-spin Fe(III) is a sextet, and a module whose whole argument is "do not guess"
    handing back a singlet for it would be the loudest possible contradiction.

    The metal's per-atom `formal_charge` is **0** — charge is graph-level (D15), and the
    oxidation state travels in its own label field.  Writing it twice made this producer
    disagree with `from_rdkit` and `examples.py` about the same species (B12).
    """
    from mofsbu.electrons import spin_class_multiplicity

    chosen = resolve_geometry(cn, geometry)
    if multiplicity is None:
        multiplicity = spin_class_multiplicity(symbol, oxidation_state, spin_class)
    g = TypedGraph(charge=oxidation_state if charge is None else charge,
                   multiplicity=multiplicity, name=f"{symbol}({chosen})")
    g.add_atom(symbol, formal_charge=0,
               oxidation_state=oxidation_state, spin_class=spin_class)
    directions = [tuple(float(x) for x in v) for v in site_vectors(chosen, cn, 1.0)]
    return _with_state(g, vacancy_sites(0, (0.0, 0.0, 0.0), directions), np.zeros((1, 3)))


def metal_block_branches(symbol: str, oxidation_state: int, *, cn: int,
                         geometry: str | None = None,
                         **kw: Any) -> tuple[BuildingBlock, ...]:
    """Every polyhedron this CN admits, as separate blocks — Kind C enumerated."""
    return tuple(metal_block(symbol, oxidation_state, cn=cn, geometry=g, **kw)
                 for g in geometry_branches(cn, geometry))


def ligand_block(mol: Any, *, charge: int, name: str = "",
                 multiplicity: int = 1) -> BuildingBlock:
    """A perceived, framed ligand from an embedded RDKit molecule.

    Perception happens HERE, once, and never again: everything downstream inherits
    through atom maps (D5).  The molecule must already carry a conformer — a site without
    a frame cannot be joined, and embedding is a Kind-A step that belongs to whoever owns
    the seed.
    """
    from mofsbu.geometry.embed import coordinates

    if not mol.GetNumConformers():
        raise AmbiguousSpecError(
            f"ligand {name or '<unnamed>'} has no conformer, so its donors have no "
            "frames and nothing can be aligned to them. Embed it first "
            "(geometry.embed.embed_molecule) — which conformer you embedded is a Kind-A "
            "choice and travels with the seed, not with the identity.")
    graph = from_rdkit(mol, charge=charge, multiplicity=multiplicity, name=name)
    return _with_state(graph, perceive(mol), coordinates(mol))


# ── the tree ─────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class Construction:
    """One leaf: the product, and the ordered path of choices that reached it."""

    block: BuildingBlock
    steps: tuple[dict[str, Any], ...]
    strain: float
    #: Atom count of the block this path started from.  The seed is always `join`'s first
    #: argument, so its atoms keep indices 0..seed_atoms-1 in every product along the
    #: path — which is what lets a recorded step address a vertex by index at any depth.
    seed_atoms: int = 0

    @property
    def choice_vector(self) -> dict[str, Any]:
        """The path AS a choice vector — what D11 makes the conformer's label."""
        return {"op": "construct", "n_steps": len(self.steps), "steps": list(self.steps)}

    @property
    def digest(self) -> str:
        return digest_of(self.choice_vector)

    @property
    def key(self) -> frozenset[str]:
        """Order-independent identity of the path: the SET of steps it took.

        Two orderings of the same joins reach the same product — the anchor never moves,
        so each ligand lands on its own vertex regardless of when — and this is what lets
        the enumerator emit that product once instead of once per permutation. It is the
        "one node, two routes" claim made at the level where the routes are generated.

        Metals added to one bridging atom are the exception, and are numbered: each is placed
        by those before it, and two of them can be the same recorded step.
        """
        out, count = [], 0
        for step in self.steps:
            tag = digest_of(step)
            if step.get("mode") == BRIDGING_ATOM_MODE:
                count += 1
                tag = f"{tag}@{count}"
            out.append(tag)
        return frozenset(out)


@dataclass(frozen=True)
class BranchTree:
    """The leaves, plus what happened to everything that is not a leaf."""

    leaves: tuple[Construction, ...] = ()
    capped: bool = False
    #: Why a branch was refused, as `{reason: count}`.  A tree with no leaves has to be
    #: able to say why — silence was a real bug once (`test_a_run_that_queues_nothing_
    #: explains_itself`), and an enumerator is exactly where it would recur.
    refusals: dict[str, int] = field(default_factory=dict)

    def __iter__(self) -> Iterator[Construction]:
        return iter(self.leaves)

    def __len__(self) -> int:
        return len(self.leaves)

    def explain(self) -> str:
        if self.leaves:
            note = f"{len(self.leaves)} construction(s)"
            return note + (" (capped — there are more)" if self.capped else "")
        if not self.refusals:
            return ("no constructions: nothing was offered to join (no open donors, or "
                    "no open vertices to put them on)")
        worst = sorted(self.refusals.items(), key=lambda kv: -kv[1])
        return "no constructions; every branch was refused: " + "; ".join(
            f"{reason} (x{n})" for reason, n in worst)


#: Every mode `enumerate_constructions` can step by, in the order it offers them.
GROW_MODES = (BindingMode.MONODENTATE.value, BindingMode.CHELATE.value,
              BindingMode.BRIDGE_MU2.value, BRIDGING_ATOM_MODE, METAL_METAL_MODE)

#: One proposed step: which partner, the sites on the block and on the partner, and how.
Step = tuple[int, tuple[Site, ...], tuple[Site, ...], Any]


def _candidate_steps(block: BuildingBlock, partners: Sequence[BuildingBlock],
                     modes: Sequence[str], *, toward: TypedGraph | None = None,
                     ) -> tuple[list[Step], dict[str, int]]:
    """Every step this block could try, in a fixed order.

    One-point steps go both ways: a partner's donor onto this block's vertex (adding a
    ligand) and this block's donor onto a partner's vertex (adding a metal).  The other modes
    add a ligand by two donors onto one metal (either way round), a ligand across two of this
    block's metals, a metal to a donor atom that already
    binds one, and a metal bonded to a metal.  With `toward`, an sp2 donor's lone pairs are
    branched over too, which is what reaches a syn-syn bridge, and a bridging atom is only
    built to a size that node has.

    Deterministic ordering is not tidiness: the output order is what `max_products`
    truncates, so an unstable order would make a capped tree depend on dict iteration.

    Skipped candidates are COUNTED, not dropped, so an empty tree can say why.
    """
    out: list[Step] = []
    skipped: dict[str, int] = {}
    by_site = lambda s: (s.atom_idx, s.slot)  # noqa: E731
    own_vacancies = sorted(block.open_vacancies(), key=by_site)
    own_donors = sorted(block.open_donors(), key=lambda s: s.atom_idx)
    one_point = [m for m in modes if m not in GROW_MODES[1:]]
    sizes = None if toward is None else _bridge_sizes(toward)

    def lobes(donor: Site) -> range:
        return range(1 if toward is None else max(1, len(frame_lobes(donor.frame))))

    for p, partner in enumerate(partners):
        donors = sorted(partner.open_donors(), key=lambda s: s.atom_idx)
        vacancies = sorted(partner.open_vacancies(), key=by_site)
        # (site on THIS block, site on the partner) — the order `join` expects, so the
        # growing block stays its first argument and keeps its atom numbering.
        pairs = [(v, d) for d in donors for v in own_vacancies]
        pairs += [(d, v) for d in own_donors for v in vacancies]
        for site_a, site_b in pairs:
            donor = site_b if site_a.is_vacancy else site_a
            for mode in one_point:
                if mode not in donor.binding_modes:
                    reason = (f"{donor.donor_type} does not bind {mode!r}; it offers "
                              f"{', '.join(donor.binding_modes)}")
                    skipped[reason] = skipped.get(reason, 0) + 1
                    continue
                for well in range(len(torsion_wells_for(donor, mode))):
                    for lobe in lobes(donor):
                        out.append((p, (site_a,), (site_b,),
                                    Mono(binding_mode=mode, torsion_well=well,
                                         lone_pair=lobe)))
        for mode in (BindingMode.CHELATE.value, BindingMode.BRIDGE_MU2.value):
            if mode in modes and donors and sum(mode in d.binding_modes for d in donors) < 2:
                reason = (f"{partner.graph.name or 'a ligand'} has fewer than two donors that "
                          f"bind {mode!r}")
                skipped[reason] = skipped.get(reason, 0) + 1
        if BindingMode.CHELATE.value in modes:
            out += [(p, v, d, Chelate()) for d, v in _chelate_pairs(donors, own_vacancies)]
            out += [(p, d, v, Chelate()) for d, v in _chelate_pairs(own_donors, vacancies)]
        if BindingMode.BRIDGE_MU2.value in modes:
            out += _bridge_steps(p, own_vacancies, donors)
        if BRIDGING_ATOM_MODE in modes and vacancies:
            out += _bridging_atom_steps(p, block, vacancies, sizes)
        if METAL_METAL_MODE in modes:
            out += [(p, (v,), (w,), MetalMetal()) for v in own_vacancies for w in vacancies]
    return out, skipped


def _chelate_pairs(donors: Sequence[Site], vacancies: Sequence[Site],
                   ) -> list[tuple[tuple[Site, ...], tuple[Site, ...]]]:
    """Two donors that chelate, with two vertices of one metal: `join` judges the bite."""
    able = [d for d in donors if BindingMode.CHELATE.value in d.binding_modes]
    return [((d, e), (v, w)) for d, e in permutations(able, 2)
            for v, w in combinations(vacancies, 2) if v.atom_idx == w.atom_idx]


def _bridge_steps(p: int, vacancies: Sequence[Site], donors: Sequence[Site]) -> list[Step]:
    """A partner's ligand across two vertices on two of this block's metals."""
    able = [d for d in donors if BindingMode.BRIDGE_MU2.value in d.binding_modes]
    return [(p, (v, w), (d, e), Bridge(lone_pairs=_facing_lobes((d, e), (v, w))))
            for d, e in permutations(able, 2)
            for v, w in combinations(vacancies, 2) if v.atom_idx != w.atom_idx]


def _facing_lobes(donors: Sequence[Site], vacancies: Sequence[Site]) -> tuple[int, int]:
    """The lone pairs whose own metal-metal separation is closest to the one that is there.

    A carboxylate's lobes imply 2.67 to 5.52 A between its two metals.  Taking a pair that
    implies the wrong one turns the ligand inside out, carbon towards the metals.
    """
    (d, e), (v, w) = donors, vacancies
    if any(not s.frame for s in (d, e, v, w)):
        return (0, 0)
    here = float(np.linalg.norm(np.subtract(v.frame["origin"], w.frame["origin"])))

    def implied(i: int, j: int) -> float:
        tips = [np.add(f["origin"], NOMINAL_D_ML * np.asarray(f["axis"], dtype=float))
                for f in (frame_lobes(d.frame)[i], frame_lobes(e.frame)[j])]
        return float(np.linalg.norm(tips[0] - tips[1]))

    options = product(range(len(frame_lobes(d.frame))), range(len(frame_lobes(e.frame))))
    return min(options, key=lambda ij: (round(abs(implied(*ij) - here), 6), ij))


def _bridge_sizes(g: TypedGraph) -> dict[str, set[int]]:
    """`{atom label: how many metals such an atom binds in g}`, bridging atoms only."""
    out: dict[str, set[int]] = {}
    for a in g.nodes():
        n = sum(g.is_metal(b) for b in g.neighbors(a))
        if not g.is_metal(a) and n > 1:
            out.setdefault(str(g.label(a)), set()).add(n)
    return out


def _bridging_atom_steps(p: int, block: BuildingBlock, vacancies: Sequence[Site],
                         sizes: dict[str, set[int]] | None = None) -> list[Step]:
    """A partner's metal onto a donor atom of this block that already binds one."""
    out: list[Step] = []
    g = block.graph
    for donor in sorted((s for s in block.sites if not s.is_vacancy),
                        key=lambda s: s.atom_idx):
        near = g.neighbors(donor.atom_idx)
        bound = sum(g.is_metal(n) for n in near)
        most = max_bridged_metals(donor.donor_type, len(near) - bound)
        if bound:
            out += [(p, (donor,), (v,), BridgingAtom(n_metals=n, torsion_well=well))
                    for v in vacancies for n in range(bound + 1, most + 1) for well in (0, 1)
                    if sizes is None or n in sizes.get(str(g.label(donor.atom_idx)), ())]
    return out


def torsion_wells_for(donor: Site, mode: str) -> tuple[float, ...]:
    """The wells this donor branches over in this mode.  `TORSION_FREE` gives exactly one.

    That single-well answer is the declared guard against conformer explosion, and it is
    why `aqua` never doubles the tree.
    """
    from mofsbu.sites.frames import torsion_wells

    return torsion_wells(donor.donor_type, BindingMode(mode))


def enumerate_constructions(
    seed: BuildingBlock,
    partners: Sequence[BuildingBlock],
    *,
    degree: int = 1,
    modes: Sequence[str] = (BindingMode.MONODENTATE.value,),
    max_products: int = 1000,
    with_geometry: bool = True,
    toward: TypedGraph | None = None,
    unique: bool = False,
) -> BranchTree:
    """Walk the Kind-B branch tree `degree` additions deep.

    Breadth first, so a cap truncates the deepest level rather than an arbitrary subtree,
    and so `degree=2` always contains every `degree=1` product's children.

    The growing block is always the FIRST argument to `join`, which makes its atom
    numbering stable across the whole path: a vertex recorded at step 1 still means that
    vertex at step 3, and a replayed path can therefore address sites by index without
    carrying a chain of atom maps.

    `unique` keeps one of the products of a step that are turned, mirrored or renumbered
    copies of each other (`_shape`).  Mirror images count as copies, so it is off by default.

    `toward` names the node to reach.  A product is then kept only if its bonding is still
    part of that graph, if it has no clash, and if no product of the same step has the same
    shape (`_shape`).  Of the arrangements of one species, the `KEPT_PER_SPECIES` whose metals
    a partner can best still bridge go on, and `capped` then says some were left.
    """
    partners = [replace(p) if p is seed else p for p in partners]   # a second one, not itself
    unique = unique or toward is not None
    if degree < 1:
        raise ValueError(f"degree {degree} builds nothing; the smallest construction is 1")
    if degree > 1 and not with_geometry:
        raise ValueError(
            "degree > 1 needs geometry: the next step's candidates are the product's OPEN "
            "sites, and openness is a per-geometry fact (`sites.state`). A graph-only "
            "product cannot say which of its vertices are still reachable, and treating "
            "unknown as open is how a second ligand gets joined onto a buried donor.")
    refusals: dict[str, int] = {}
    n_seed = len(seed.graph)
    frontier = [Construction(seed, (), 0.0, n_seed)]
    leaves: dict[frozenset[str], Construction] = {}
    parts: dict[str, bool] = {}
    capped = thinned = False

    for _level in range(degree):
        nxt: dict[frozenset[str], Construction] = {}
        shapes: set[tuple] = set()
        for node in frontier:
            candidates, skipped = _candidate_steps(node.block, partners, modes,
                                                   toward=toward)
            for reason, n in skipped.items():
                refusals[reason] = refusals.get(reason, 0) + n
            allowed: dict[tuple, bool] = {}
            for p, sites_a, sites_b, mode in candidates:
                if toward is not None:
                    # Vertex, well and lobe do not change the graph, so ask once per atom pair.
                    ask = (p, type(mode), *(s.atom_idx for s in (*sites_a, *sites_b)))
                    if ask not in allowed:
                        allowed[ask] = _may_join(node.block, partners[p], sites_a, sites_b,
                                                 mode, toward, parts)
                    if not allowed[ask]:
                        refusals[NOT_TOWARD] = refusals.get(NOT_TOWARD, 0) + 1
                        continue
                try:
                    result = join(node.block, partners[p], sites_a, sites_b, mode=mode,
                                  with_geometry=with_geometry)
                except IncompatibleJoin as exc:
                    refusals[exc.verdict.reason] = refusals.get(exc.verdict.reason, 0) + 1
                    continue
                step = dict(result.choice_vector, partner=p)
                child = Construction(result.block, node.steps + (step,),
                                     max(node.strain, result.strain), n_seed)
                if child.key in nxt:
                    continue                     # same joins, different order
                if toward is not None and with_geometry and _clashes(child.block):
                    refusals["clash"] = refusals.get("clash", 0) + 1
                    continue
                if unique:
                    shape = _shape(child.block)
                    if shape in shapes:
                        continue                 # a turned or renumbered copy
                    shapes.add(shape)
                if toward is None and len(leaves) + len(nxt) >= max_products:
                    capped = True
                    break
                nxt[child.key] = child
            if capped:
                break
        if toward is not None:
            nxt, cut = _most_open(nxt, partners)
            thinned = thinned or cut
        leaves.update(nxt)
        frontier = list(nxt.values())
        if capped or not frontier:
            break

    ordered = tuple(sorted(leaves.values(), key=lambda c: (len(c.steps), c.digest)))
    if toward is not None and len(ordered) > max_products:
        ordered, capped = ordered[-max_products:], True      # the deepest are the point
    return BranchTree(ordered, capped=capped or thinned, refusals=refusals)


NOT_TOWARD = "not a part of the node being grown toward"


def _may_join(block: BuildingBlock, partner: BuildingBlock, sites_a: Sequence[Site],
              sites_b: Sequence[Site], mode: Any, toward: TypedGraph,
              parts: dict[str, bool]) -> bool:
    """Would the product still be part of `toward`?  Asked of the graph, before placing it.

    `parts` remembers the answer per product graph.
    """
    try:
        graph = join(block, partner, sites_a, sites_b, mode=mode, with_geometry=False).block.graph
    except IncompatibleJoin:
        return True                              # the real join reports the reason
    key = l1_graph_hash(graph)
    if key not in parts:
        parts[key] = is_part_of(graph, toward) and _can_finish(graph, toward)
    return parts[key]


def is_part_of(part: TypedGraph, whole: TypedGraph) -> bool:
    """Is `part`'s bonding contained in `whole`'s: same atoms' labels, same bond types?"""
    from networkx.algorithms.isomorphism import GraphMatcher

    def labelled(g: TypedGraph) -> Any:
        out = nx.Graph()
        out.add_nodes_from((i, {"label": str(g.label(i))}) for i in g.nodes())
        out.add_edges_from((u, v, {"etype": et}) for u, v, et in g.edges())
        return out

    have, need = whole.element_counts(), part.element_counts()
    if any(need[el] > have.get(el, 0) for el in need):
        return False
    return GraphMatcher(labelled(whole), labelled(part),
                        node_match=lambda a, b: a["label"] == b["label"],
                        edge_match=lambda a, b: a["etype"] == b["etype"],
                        ).subgraph_is_monomorphic()


#: How many arrangements of one species a growth toward a node carries to the next step.
KEPT_PER_SPECIES = 8


def _most_open(found: dict[frozenset[str], Construction], partners: Sequence[BuildingBlock],
               ) -> tuple[dict[frozenset[str], Construction], bool]:
    """The arrangements of each species to go on from, and whether any were left behind."""
    spans = [float(np.linalg.norm(np.subtract(d.frame["origin"], e.frame["origin"])))
             for p in partners for d, e in combinations(p.open_donors(), 2)
             if d.frame and e.frame and BindingMode.BRIDGE_MU2.value in d.binding_modes]
    groups: dict[str, list[tuple[tuple, frozenset[str]]]] = {}
    for key, c in found.items():
        rank = (*_bridge_room(c.block, spans), c.digest)
        groups.setdefault(l1_graph_hash(c.block.graph), []).append((rank, key))
    keep = {key for g in groups.values() for _, key in sorted(g)[:KEPT_PER_SPECIES]}
    return {k: c for k, c in found.items() if k in keep}, len(keep) < len(found)


def _bridge_room(block: BuildingBlock, spans: Sequence[float]) -> tuple[int, float]:
    """`(-metal pairs a partner's bridge could span, how well it would fit)`: lower is better."""
    tips: dict[int, list[np.ndarray]] = {}
    for s in block.open_vacancies():
        if s.frame:
            tips.setdefault(s.atom_idx, []).append(
                np.add(s.frame["origin"], NOMINAL_D_ML * np.asarray(s.frame["axis"])))
    if not spans:
        return (0, 0.0)
    misses = [min(abs(float(np.linalg.norm(x - y)) - span)
                  for x in tips[a] for y in tips[b] for span in spans)
              for a, b in combinations(sorted(tips), 2)]
    fits = [m for m in misses if m <= MAX_BRIDGE_SPAN_MISMATCH_A]
    return (-len(fits), round(sum(fits), 3))


def _can_finish(part: TypedGraph, whole: TypedGraph) -> bool:
    """Can every ligand of `part` still get the metal contacts it has in `whole`?

    A step binds new pieces only, so a ligand gains a contact only when a metal is added: one
    that hangs on a single metal when no metal is left to come can never become a bridge.
    """
    left = len(whole.metals()) - len(part.metals())
    final: dict[tuple, set[int]] = {}
    for what, n in _ligand_contacts(whole):
        final.setdefault(what, set()).add(n)
    return all(any(0 <= n_end - n <= left for n_end in final.get(what, ()))
               for what, n in _ligand_contacts(part))


def _ligand_contacts(g: TypedGraph) -> list[tuple[tuple, int]]:
    """`(a ligand's atoms, how many metal bonds it has)` for each ligand."""
    return [(tuple(sorted(str(g.label(a)) for a in f)),
             sum(g.is_metal(b) for a in f for b in g.neighbors(a)))
            for f in g.ligand_fragments()]


def _symbols(block: BuildingBlock) -> list[str]:
    return [block.graph.label(i).element for i in block.graph.nodes()]


def _clashes(block: BuildingBlock) -> bool:
    rows = {n: k for k, n in enumerate(block.graph.nodes())}
    report = qc(_symbols(block), np.asarray(block.geometry, dtype=float),
                {(rows[i], rows[j]) for i, j, _ in block.graph.edges()})
    return not report.ok


def _shape(block: BuildingBlock) -> tuple:
    """A key two products share when one is a turned, mirrored or renumbered copy of the other.

    The graph, plus every distance between atoms and open vertices, by element (0.05 A bins).
    """
    key = l1_graph_hash(block.graph)
    if block.geometry is None:
        return (key,)
    points = list(zip(_symbols(block), np.asarray(block.geometry, dtype=float)))
    points += [("*", np.add(s.frame["origin"], NOMINAL_D_ML * np.asarray(s.frame["axis"])))
               for s in block.open_vacancies() if s.frame]
    kinds = [k for k, _ in points]
    xyz = np.array([x for _, x in points])
    d = np.linalg.norm(xyz[:, None] - xyz[None, :], axis=-1)
    return (key, tuple(sorted((*sorted((kinds[i], kinds[j])), int(round(d[i, j] / 0.05)))
                              for i in range(len(points)) for j in range(i))))


def construct(seed: BuildingBlock, partners: Sequence[BuildingBlock],
              path: Sequence[dict[str, Any]] | Construction | dict[str, Any], *,
              with_geometry: bool = True) -> Construction:
    """Rebuild a construction from its recorded path.  A pure function of its inputs.

    This is the half of D13 that makes a stored conformer a regenerable object rather than
    frozen coordinates: hand back the same seed, the same partners and the same path, and
    the same structure comes out — at whatever fidelity you now want to spend on it.

    Every step is addressed exactly as it was recorded, and a step that under-determines
    its join raises rather than filling the gap in.  A replay that quietly substituted a
    default would return a *different structure wearing the original's provenance*, which
    is the single worst failure available to this layer.
    """
    steps = _steps_of(path)
    partners = [replace(p) if p is seed else p for p in partners]
    block, strain, taken = seed, 0.0, []
    n_seed = len(seed.graph)
    for n, step in enumerate(steps, start=1):
        donors = step.get("donors") or [step.get("donor")]
        vacancies = step.get("vacancies") or [step.get("vacancy")]
        nucleus = step.get("mode") == METAL_METAL_MODE
        if not all(isinstance(x, dict) for x in (vacancies if nucleus else donors + vacancies)):
            raise AmbiguousSpecError(
                f"step {n} records no donor/vacancy pair, so there is nothing to replay. "
                f"A path is the exact sequence of joins, not a description of one.")
        try:
            p = int(step["partner"])
            partner = partners[p]
        except (KeyError, TypeError, ValueError):
            raise AmbiguousSpecError(
                f"step {n} does not say which partner it joined; with {len(partners)} "
                f"available there is no way to choose one that is not a guess.") from None
        except IndexError:
            raise AmbiguousSpecError(
                f"step {n} names partner {step['partner']}, but only {len(partners)} were "
                f"supplied. Replay needs the SAME partners, in the same order.") from None

        # Which side held which role is recorded, not re-derived: `order` says whether the
        # growing block brought the donor (adding a metal) or the vertex (adding a ligand),
        # and guessing it from the blocks would silently repair a corrupted path into a
        # different structure wearing the original's provenance.
        if nucleus:
            sites_a = [_find_site(block, vacancies[0].get("atom"), vacancies[0].get("slot"),
                                  f"vacancy (step {n})")]
            sites_b = [_find_site(partner, vacancies[1].get("atom"), vacancies[1].get("slot"),
                                  f"vacancy (step {n})")]
        else:
            donor_first = step.get("order") == "donor-block-first"
            ours, theirs = (block, partner) if donor_first else (partner, block)
            d = [_find_site(ours, x.get("atom"), 0, f"donor (step {n})") for x in donors]
            v = [_find_site(theirs, x.get("atom"), x.get("slot"), f"vacancy (step {n})")
                 for x in vacancies]
            sites_a, sites_b = (d, v) if donor_first else (v, d)
        result = join(block, partner, sites_a, sites_b, mode=_recorded_mode(step),
                      seed=int(step.get("seed", 0)), with_geometry=with_geometry)
        block, strain = result.block, max(strain, result.strain)
        taken.append(dict(result.choice_vector, partner=p))
    return Construction(block, tuple(taken), strain, n_seed)


def _recorded_mode(step: dict[str, Any]) -> Any:
    """The join mode a recorded step took, with every coordinate it chose."""
    mode = step.get("mode", BindingMode.MONODENTATE.value)
    roll = float(step.get("roll_deg", 0.0))
    if mode == METAL_METAL_MODE:
        declared = step.get("d_mm_source") == "override"
        return MetalMetal(d_mm=float(step["d_mm"]) if declared else None, roll_deg=roll)
    if mode == BRIDGING_ATOM_MODE:
        return BridgingAtom(n_metals=int(step["n_metals"]),
                            torsion_well=int(step.get("torsion_well", 0)), roll_deg=roll)
    if mode == BindingMode.BRIDGE_MU2.value:
        return Bridge(lone_pairs=tuple(int(d.get("lone_pair", 0)) for d in step["donors"]))
    if mode == BindingMode.CHELATE.value:
        return Chelate()
    # `lone_pair` defaults to 0 rather than raising on an older path, and that is safe
    # for the one reason a replay default ever is: 0 IS what those paths did — it is
    # the stored `frame`, and the lobes were not selectable when they were written.
    return Mono(binding_mode=mode, torsion_well=int(step.get("torsion_well", 0)),
                lone_pair=int(step["donor"].get("lone_pair", 0)), roll_deg=roll)


def _steps_of(path: Sequence[dict] | Construction | dict) -> list[dict]:
    if isinstance(path, Construction):
        return list(path.steps)
    if isinstance(path, dict):
        steps = path.get("steps")
        if steps is None:
            raise AmbiguousSpecError(
                "a construction choice vector must carry its `steps`; without them the "
                "digest identifies a path nobody can walk.")
        return list(steps)
    return list(path)


def _find_site(block: BuildingBlock, atom: Any, slot: Any, what: str) -> Site:
    """The site a recorded step refers to, or a refusal that says what it looked for."""
    if atom is None:
        raise AmbiguousSpecError(f"{what} records no atom index")
    for site in block.sites:
        if site.atom_idx == atom and (slot is None or site.slot == slot):
            return site
    raise AmbiguousSpecError(
        f"{what}: no site at atom {atom}"
        + (f" slot {slot}" if slot is not None else "")
        + ". Replay addresses sites by the index they had when the path was recorded, so "
        "this means the seed or the partners are not the ones it was recorded against.")


def constructions_as_joins(tree: BranchTree) -> list[JoinResult]:
    """`BranchTree` in the shape `grow`'s settled signature promised.

    The path, not the last join, is what a multi-step growth means — so the choice vector
    carried here is the whole construction's and `strain` is the worst step on it, the
    same "the path is as viable as its worst point" reading M8 will use for barriers.
    """
    return [JoinResult(block=c.block, atom_map={i: i for i in range(c.seed_atoms)},
                       choice_vector=c.choice_vector, strain=c.strain)
            for c in tree.leaves]


def replayable(construction: Construction) -> ChoiceVector:
    """The construction's choice vector, keyed — what a `geometries` row would store."""
    return ChoiceVector(construction.choice_vector)
