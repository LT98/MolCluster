"""The only write surface (ground rule 1) and the query surface over it.

`put_structure` is the point where a typed graph and its canonical map become a
persisted record.  It is idempotent on the identity key: inserting the same structure
twice yields ONE row and TWO provenance edges, which is the D2 claim made real —
identity on the node, sequence on the edges.
"""
from __future__ import annotations

import json
import math
import sqlite3
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, NamedTuple

from mofsbu.assembly.choice import ChoiceVector
from mofsbu.graph import BridgeClass, EdgeType, TypedGraph, canonical_order, certificate_digest
from mofsbu.identity import block_id, hill_formula, l0_composition, l2_isomer_tag, wl_index
from mofsbu.naming import compose_label, decompose
from mofsbu.registry.db import Registry, utcnow
# MethodSpec lives in `_types` beside `Fidelity` so that `energy` (which produces
# numbers) and this module (which stores them) share one definition without either
# importing the other.  Re-exported here because callers have always imported it
# from `mofsbu.registry`.
from mofsbu._types import Fidelity, MethodSpec, MofsbuError
from mofsbu.versions import ALGO_VERSIONS

_BRIDGE_RANK = {BridgeClass.NONE: 0, BridgeClass.TERMINAL: 1, BridgeClass.MU2: 2,
                BridgeClass.MU3: 3, BridgeClass.MU_N: 4}


class Put(NamedTuple):
    """`created` distinguishes a fresh row from a recognised duplicate.

    `canonical_order` (from `put_structure`) is the CALLER's graph in canonical order: entry
    `c` is the caller's atom at canonical position `c`.  Pass it with anything the caller
    indexed in its own numbering — coordinates, sites, states — so they are linked to the
    stored structure by canonical position, not by an atom number (D30, B28).
    """

    id: int
    created: bool
    canonical_order: list[int] | None = None


class RegistryError(MofsbuError):
    pass


@dataclass(frozen=True)
class Provenance:
    """A DAG edge: how this structure came to be.  Never part of its identity."""

    kind: str = "assembly"          # ingest | assembly | reaction | relaxation | traceback
    #: Either a bare structure id, or `(structure_id, stoich)`.  A diaqua complex needs
    #: to say TWO waters: the reagent table's key is (reaction, structure, role), so a
    #: repeated bare id collapses to one row and the equation loses an atom count.
    reagent_ids: tuple[int | tuple[int, int], ...] = ()
    #: What the step released, on the product side of the arrow (`role = 'leaving'`):
    #: the water a release step displaces.  Same id / `(id, n)` forms as `reagent_ids`.
    leaving_ids: tuple[int | tuple[int, int], ...] = ()
    note: str = ""
    atom_map: dict[int, int] | None = None
    choice_vector_digest: str | None = None
    depth: int | None = None
    intermediate: bool = False


# ── derivation ───────────────────────────────────────────────────────────────

def _set_column(values: Iterable[str]) -> str:
    """Bracketed-comma form, so LIKE '%,Cu,%' cannot match a prefix of another value."""
    vals = sorted(values)
    return "," + ",".join(vals) + "," if vals else ""


def formula(g: TypedGraph) -> str:
    counts = g.element_counts()
    metal_counts: dict[str, int] = {}
    for i in g.metals():
        el = g.label(i).element
        metal_counts[el] = metal_counts.get(el, 0) + 1
    organic = {k: v for k, v in counts.items() if k not in metal_counts}
    head = "".join(f"{el}{metal_counts[el]}" if metal_counts[el] > 1 else el
                   for el in sorted(metal_counts))
    return head + hill_formula(organic)


def display_label(g: TypedGraph, aliases: dict[str, str] | None = None, *,
                  l2_tag: str = "", l2_known: bool = False) -> str:
    """Composed from the GRAPH, never from an author-supplied name.

    `TypedGraph.name` is deliberately not consulted.  It was, and the result looked
    convincing exactly where it was least trustworthy: a hand-typed name made
    author-written examples read perfectly while anything the enumerator generated
    degraded to a bare formula that collides across isomers.  A label has to be a
    function of the structure or it is not a label, it is a memory of what someone
    called it once.
    """
    return compose_label(g, aliases=aliases, l2_tag=l2_tag, l2_known=l2_known)


def _derive_columns(g: TypedGraph, *, l2_tag: str = "", l2_known: bool = False
                    ) -> dict[str, Any]:
    metal_nodes = g.metals()
    edges = g.edges()
    return {
        "formula": formula(g),
        "metals": _set_column(g.label(i).element for i in metal_nodes),
        "n_metals": len(metal_nodes),
        "n_atoms": len(g),
        "net_charge": g.net_charge(),
        "multiplicity": g.multiplicity,
        "ox_states": _set_column(
            f"{g.label(i).element}{g.label(i).oxidation_state:+d}"
            for i in metal_nodes if g.label(i).oxidation_state is not None
        ),
        "max_bridge_class": g.max_bridge_class().value,
        "n_dative_bonds": sum(1 for _u, _v, et in edges if et is EdgeType.DATIVE),
        "has_metal_metal": int(any(et is EdgeType.METAL_METAL for _u, _v, et in edges)),
        "display_label": display_label(g, l2_tag=l2_tag, l2_known=l2_known),
    }


# ── methods ──────────────────────────────────────────────────────────────────

def find_method_id(reg: Registry, spec: MethodSpec) -> int | None:
    """The id of an existing method row, or None.  Never inserts.

    `method_id` registers on miss, which is right when you are about to store a number
    and wrong when you are asking "has this already been computed?" — that question is
    asked before deciding whether to spend an hour of xTB, and it must not have the side
    effect of creating the row it was looking for.
    """
    row = reg.conn.execute(
        "SELECT id FROM methods WHERE code=? AND code_version=? AND method=? "
        "AND solvent IS ? AND charge IS ? AND multiplicity IS ? AND extras_json=?",
        (spec.code, spec.code_version, spec.method, spec.solvent, spec.charge,
         spec.multiplicity, json.dumps(spec.extras, sort_keys=True, separators=(",", ":")))
    ).fetchone()
    return None if row is None else int(row["id"])


def method_id(reg: Registry, spec: MethodSpec) -> int:
    extras = json.dumps(spec.extras, sort_keys=True, separators=(",", ":"))
    key = (spec.code, spec.code_version, spec.method, spec.solvent,
           spec.charge, spec.multiplicity, extras)
    row = reg.conn.execute(
        "SELECT id FROM methods WHERE code=? AND code_version=? AND method=? "
        "AND solvent IS ? AND charge IS ? AND multiplicity IS ? AND extras_json=?", key
    ).fetchone()
    if row:
        return row["id"]
    try:
        cur = reg.conn.execute(
            "INSERT INTO methods (code, code_version, method, solvent, charge, multiplicity, "
            "extras_json) VALUES (?,?,?,?,?,?,?)", key)
    except sqlite3.IntegrityError:                      # another worker registered it first
        row = reg.conn.execute(
            "SELECT id FROM methods WHERE code=? AND code_version=? AND method=? "
            "AND solvent IS ? AND charge IS ? AND multiplicity IS ? AND extras_json=?",
            key).fetchone()
        if row is None:
            raise
        return int(row["id"])
    return int(cur.lastrowid)


# ── structures ───────────────────────────────────────────────────────────────

def put_structure(
    reg: Registry,
    g: TypedGraph,
    *,
    l2: str | None = None,
    provenance: Provenance | None = None,
    tags: Iterable[str] = (),
) -> Put:
    """Persist a typed graph as a structure record.  Idempotent on (L0, L1, L2).

    Stores the canonical order alongside the hash rather than recomputing it later:
    it is the coordinate system every site annotation keys against, and it is only
    deterministic relative to a pinned algorithm version (ground rule 6).
    """
    order = canonical_order(g)                       # computed ONCE, reused below
    l0 = l0_composition(g)                           # raises if charge/spin unset
    l1 = certificate_digest(g, order)
    tag2 = l2_isomer_tag(g) if l2 is None else l2

    row = reg.conn.execute(
        "SELECT id FROM structures WHERE l0_composition=? AND l1_graph_hash=? "
        "AND l2_isomer_tag=?", (l0, l1, tag2)
    ).fetchone()

    if row is not None:
        sid, created = int(row["id"]), False
    else:
        source = "geometry" if l2 is not None else ""
        cols = _derive_columns(g, l2_tag=tag2, l2_known=bool(source))
        try:
            cur = reg.conn.execute(
            "INSERT INTO structures (l0_composition, l1_graph_hash, l2_isomer_tag, block_id, "
            " wl_index, typed_graph_hash, canonical_order_json, algo_l0, algo_l1, algo_l2, "
            " algo_canon, formula, metals, n_metals, n_atoms, net_charge, multiplicity, "
            " ox_states, max_bridge_class, n_dative_bonds, has_metal_metal, display_label, "
            " created_at, l2_source) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            (l0, l1, tag2, block_id(l0, l1, tag2), wl_index(g),
             reg.store.put(g.to_json()), json.dumps(order),
             ALGO_VERSIONS["l0_composition"], ALGO_VERSIONS["l1_certificate"],
             ALGO_VERSIONS["l2_isomer_tag"], ALGO_VERSIONS["canonical_order"],
             cols["formula"], cols["metals"], cols["n_metals"], cols["n_atoms"],
             cols["net_charge"], cols["multiplicity"], cols["ox_states"],
             cols["max_bridge_class"], cols["n_dative_bonds"], cols["has_metal_metal"],
                 cols["display_label"], utcnow(), source),
            )
        except sqlite3.IntegrityError:
            # Lost a race: another worker inserted this identity between our SELECT and
            # our INSERT.  The UNIQUE constraint is what makes that safe rather than
            # silently duplicating, and re-reading is the correct resolution — the other
            # worker's row IS this structure.  Idempotency on its own is not concurrency
            # safety; check-then-act needs the constraint to arbitrate.
            existing = reg.conn.execute(
                "SELECT id FROM structures WHERE l0_composition=? AND l1_graph_hash=? "
                "AND l2_isomer_tag=?", (l0, l1, tag2)).fetchone()
            if existing is None:
                raise
            sid, created = int(existing["id"]), False
        else:
            sid, created = int(cur.lastrowid), True
            _put_structure_metals(reg, sid, g)
            _put_structure_fragments(reg, sid, g)

    for tag in tags:
        reg.conn.execute(
            "INSERT OR IGNORE INTO structure_tags (structure_id, tag) VALUES (?,?)", (sid, tag)
        )
    if provenance is not None:
        put_reaction(reg, sid, provenance)
    if not created:
        _check_canonicalisation(reg, sid)
    return Put(sid, created, list(order))


def _check_canonicalisation(reg: Registry, structure_id: int) -> None:
    """Canonical positions only link two numberings made by the same recipe."""
    row = reg.conn.execute("SELECT algo_canon FROM structures WHERE id=?",
                           (structure_id,)).fetchone()
    if row is not None and row["algo_canon"] != ALGO_VERSIONS["canonical_order"]:
        raise RegistryError(
            f"structure {structure_id} froze its canonical order under "
            f"{row['algo_canon']!r}, this code computes {ALGO_VERSIONS['canonical_order']!r}; "
            f"positions from two recipes do not name the same atoms")


def _site_cmap(reg: Registry, structure_id: int,
               canonical_order: list[int] | None) -> dict[int, int]:
    """{caller atom -> canonical position}: the caller's own map, else the stored graph's."""
    if canonical_order is None:
        return canonical_map(reg, structure_id)
    return {int(atom): c for c, atom in enumerate(canonical_order)}


def _stored_order(reg: Registry, structure_id: int) -> list[int]:
    row = reg.conn.execute("SELECT canonical_order_json FROM structures WHERE id=?",
                           (structure_id,)).fetchone()
    if row is None:
        raise RegistryError(f"no structure {structure_id}")
    return [int(a) for a in json.loads(row["canonical_order_json"])]


def _graph_in_rows(reg: Registry, structure_id: int, link: list[int]) -> TypedGraph:
    """The structure's graph renumbered so atom k describes geometry row k."""
    graph = get_graph(reg, structure_id)
    stored = _stored_order(reg, structure_id)
    if [int(r) for r in link] == stored:
        return graph
    if sorted(int(r) for r in link) != list(range(len(graph))):
        raise RegistryError(f"a geometry link of structure {structure_id} is not a "
                            f"permutation of its {len(graph)} atoms")
    row_of = {stored[c]: int(link[c]) for c in range(len(stored))}
    d = graph.to_dict()
    by_old = {a["i"]: a for a in d["atoms"]}
    old_of = {r: s for s, r in row_of.items()}
    d["atoms"] = [dict(by_old[old_of[k]], i=k) for k in range(len(stored))]
    d["bonds"] = [dict(b, i=row_of[b["i"]], j=row_of[b["j"]]) for b in d["bonds"]]
    return TypedGraph.from_dict(d)


def geometry_link(reg: Registry, geometry_id: int) -> list[int]:
    """Geometry `geometry_id`'s link: entry `c` is the row of the atom at canonical position c.

    Refuses rather than guesses when the geometry predates the link (B28).
    """
    row = reg.conn.execute("SELECT canonical_order_json FROM geometries WHERE id=?",
                           (geometry_id,)).fetchone()
    if row is None:
        raise RegistryError(f"no geometry {geometry_id}")
    if row["canonical_order_json"] is None:
        raise RegistryError(
            f"geometry {geometry_id} was stored before rows were linked to the graph (B28); "
            f"its rows cannot be read against the structure until "
            f"scripts/recover_atom_links.py has recovered the link")
    return [int(r) for r in json.loads(row["canonical_order_json"])]


def geometry_graph(reg: Registry, geometry_id: int) -> TypedGraph:
    """The structure's graph numbered like geometry `geometry_id`'s rows.

    The only way to read a geometry's rows against its structure (D30): atom k of the
    returned graph is row k of the geometry, whichever build numbered it.
    """
    row = reg.conn.execute("SELECT structure_id FROM geometries WHERE id=?",
                           (geometry_id,)).fetchone()
    if row is None:
        raise RegistryError(f"no geometry {geometry_id}")
    return _graph_in_rows(reg, int(row["structure_id"]), geometry_link(reg, geometry_id))


def _put_structure_metals(reg: Registry, sid: int, g: TypedGraph) -> None:
    tally: dict[tuple[str, int | None, str | None], int] = {}
    for i in g.metals():
        lab = g.label(i)
        key = (lab.element, lab.oxidation_state, lab.spin_class)
        tally[key] = tally.get(key, 0) + 1
    for (sym, ox, spin), n in tally.items():
        reg.conn.execute(
            "INSERT OR REPLACE INTO structure_metals (structure_id, symbol, oxidation_state, "
            "spin_class, count) VALUES (?,?,?,?,?)", (sid, sym, ox, spin, n)
        )


def _put_structure_fragments(reg: Registry, sid: int, g: TypedGraph) -> None:
    """The searchable decomposition.  Queries go through here; labels come later."""
    for frag in decompose(g):
        reg.conn.execute(
            "INSERT OR REPLACE INTO structure_fragments (structure_id, fragment_l1, formula, "
            "count, bridge_class, n_metals_bound) VALUES (?,?,?,?,?,?)",
            (sid, frag.l1, frag.formula, frag.count, frag.bridge_class, frag.n_metals_bound))


def alias_fragment(reg: Registry, fragment_l1: str, name: str, *, source: str = "") -> None:
    """Give a fragment a human name.  Display only — no query depends on it."""
    reg.conn.execute(
        "INSERT INTO fragment_aliases (fragment_l1, name, source, created_at) VALUES (?,?,?,?) "
        "ON CONFLICT(fragment_l1) DO UPDATE SET name=excluded.name, source=excluded.source",
        (fragment_l1, name, source, utcnow()))


def fragment_aliases(reg: Registry) -> dict[str, str]:
    return {r["fragment_l1"]: r["name"]
            for r in reg.conn.execute("SELECT fragment_l1, name FROM fragment_aliases")}


def relabel_all(reg: Registry) -> int:
    """Recompute every cached label from its graph and the current aliases.

    The cache exists so a listing need not re-parse thousands of graphs; this is how it
    is refreshed after aliases change.  Labels are still never searched.
    """
    aliases = fragment_aliases(reg)
    # Read everything before the first write (#110): an UPDATE issued while the SELECT is
    # still stepping upgrades its read snapshot, and a commit from another connection in
    # between fails it at once with "database is locked", without waiting.
    rows = reg.conn.execute("SELECT id, typed_graph_hash, l2_isomer_tag, l2_source "
                            "FROM structures").fetchall()
    labels = []
    for row in rows:
        g = TypedGraph.from_json(reg.store.get(row["typed_graph_hash"]))
        labels.append((compose_label(g, aliases=aliases, l2_tag=row["l2_isomer_tag"],
                                     l2_known=row["l2_source"] == "geometry"), row["id"]))
    reg.conn.executemany("UPDATE structures SET display_label=? WHERE id=?", labels)
    return len(labels)


def put_reaction(reg: Registry, product_id: int, prov: Provenance) -> int:
    cur = reg.conn.execute(
        "INSERT INTO reactions (product_structure_id, kind, intermediate, atom_map_json, "
        " choice_vector_digest, depth, note, created_at) VALUES (?,?,?,?,?,?,?,?)",
        (product_id, prov.kind, int(prov.intermediate),
         json.dumps(prov.atom_map) if prov.atom_map else None,
         prov.choice_vector_digest, prov.depth, prov.note, utcnow()),
    )
    rid = int(cur.lastrowid)
    for sid, stoich in _reagent_counts(prov.reagent_ids).items():
        reg.conn.execute(
            "INSERT INTO reaction_reagents (reaction_id, structure_id, stoich) VALUES (?,?,?)",
            (rid, sid, stoich),
        )
    for sid, stoich in _reagent_counts(prov.leaving_ids).items():
        reg.conn.execute(
            "INSERT INTO reaction_reagents (reaction_id, structure_id, stoich, role) "
            "VALUES (?,?,?,'leaving')", (rid, sid, stoich))
    return rid


def _reagent_counts(reagents: Iterable[int | tuple[int, int]]) -> dict[int, int]:
    """`(id, n)` pairs and bare ids, summed into one count per structure.

    A bare id repeated is the same claim as `(id, 2)`, so both spellings survive; the
    summing is what stops `[Zn(H2O)4]` from recording one water for four.
    """
    counts: dict[int, int] = {}
    for reagent in reagents:
        sid, stoich = reagent if isinstance(reagent, tuple) else (reagent, 1)
        if stoich < 1:
            raise RegistryError(
                f"reagent {sid} has stoichiometry {stoich}; a species that is not "
                f"consumed is absent from the equation, not present zero times")
        counts[int(sid)] = counts.get(int(sid), 0) + int(stoich)
    return counts


# ── hiding a structure (the soft delete) ─────────────────────────────────────
# There is no `delete_structure` in this module, and that is the decision rather than an
# omission.  `structures` cascades to geometries, site_catalog, site_state and the
# `reactions` edges that point at it, so a real delete of one row takes provenance with
# it.  Measured on the working registry: 457 of 594 structures — 77% — have more than one
# incoming edge, so "delete this one entry" usually severs some other route's history.
# Under D2 that is the NORMAL state of an enumeration, not an edge case, because
# re-deriving an identity you already have is most of what an enumeration does.
#
# Everything here is regenerable except provenance.  So the registry hides.


def reaction_reagent_ids(reg: Registry, reaction_id: int) -> list[int]:
    """Every structure this edge cites, in any role — the `reagent_ids` of a route row."""
    return [r[0] for r in reg.conn.execute(
        "SELECT structure_id FROM reaction_reagents WHERE reaction_id = ?", (reaction_id,))]


def is_construction(route: Mapping[str, Any]) -> bool:
    """True for a `place` edge: the runner built the product whole, so it cites nothing (D29).

    `route` is a row carrying `reagent_ids` (`incoming_routes`, `outgoing_routes`); a row
    without the key raises `KeyError`, because absent is not "cites nothing".
    """
    return len(route["reagent_ids"]) == 0


def incoming_routes(reg: Registry, structure_id: int) -> list[dict[str, Any]]:
    """Every provenance edge that arrives at this structure, with its reagents.

    This is what makes a delete refusable with a reason rather than with a warning: the
    caller can show the other routes that would be severed.

    `choice_vector_digest` and `atom_map_json` are in the projection because without them
    two routes to one node come back looking identical apart from their id and note — and
    "these are the same product reached two ways" is a claim a reader should be able to
    check rather than take on trust. They are what makes the edges distinguishable, which
    is the half of D2 that lives off the node.
    """
    out = []
    for row in reg.conn.execute(
            "SELECT id, kind, intermediate, depth, note, created_at, "
            " choice_vector_digest, atom_map_json FROM reactions "
            "WHERE product_structure_id = ? ORDER BY id", (structure_id,)):
        item = dict(row)
        item["reagent_ids"] = reaction_reagent_ids(reg, row["id"])
        out.append(item)
    return out


#: The one role that makes an edge "consume" a structure for `outgoing_routes`.  A
#: `solvent` or `leaving` term is the proton's carrier on a deprotonation edge (H2O in,
#: H3O+ out), not a piece being built on; counting it would make that couple a hub that
#: "leads to" every deprotonated species in the registry.
CONSUMING_ROLE = "reagent"


def outgoing_routes(reg: Registry, structure_id: int) -> list[dict[str, Any]]:
    """Every provenance edge that consumes this structure as a `reagent`, with its product.

    The counterpart of `incoming_routes`, same projection plus `product_structure_id`.
    Only `role = 'reagent'` counts (`CONSUMING_ROLE`); `stoich` is this structure's own.
    """
    out = []
    for row in reg.conn.execute(
            "SELECT r.id, r.kind, r.intermediate, r.depth, r.note, r.created_at, "
            " r.choice_vector_digest, r.atom_map_json, r.product_structure_id, "
            " rr.stoich FROM reaction_reagents rr JOIN reactions r ON r.id = rr.reaction_id "
            "WHERE rr.structure_id = ? AND rr.role = ? ORDER BY r.id",
            (structure_id, CONSUMING_ROLE)):
        item = dict(row)
        item["reagent_ids"] = reaction_reagent_ids(reg, row["id"])
        out.append(item)
    return out


def set_hidden(reg: Registry, structure_id: int, hidden: bool = True, *,
               reason: str = "") -> dict[str, Any]:
    """Hide (or restore) one structure.  Nothing is deleted and nothing cascades.

    A hidden structure keeps its row, its geometries, its blobs and every reaction edge
    that mentions it, and it keeps its L0/L1/L2 identity — so a later run that re-derives
    it is still recognised under D2 instead of inserting a duplicate.  It simply stops
    appearing in listings, which is the whole of what "delete this mistake" actually
    needs to mean here.
    """
    row = reg.conn.execute("SELECT id, hidden FROM structures WHERE id = ?",
                           (structure_id,)).fetchone()
    if row is None:
        raise RegistryError(f"no structure {structure_id}")
    reg.conn.execute(
        "UPDATE structures SET hidden = ?, hidden_at = ?, hidden_reason = ? WHERE id = ?",
        (int(bool(hidden)), utcnow() if hidden else None,
         reason if hidden else "", structure_id))
    return {"structure_id": structure_id, "hidden": bool(hidden),
            "was_hidden": bool(row["hidden"]),
            "routes": len(incoming_routes(reg, structure_id))}


# ── geometries ───────────────────────────────────────────────────────────────

def put_geometry(
    reg: Registry,
    structure_id: int,
    xyz_text: str,
    *,
    fidelity: Fidelity,
    method: MethodSpec,
    energy: float | None = None,
    converged: bool | None = None,
    relaxed_from: int | None = None,
    choice_vector: ChoiceVector | dict | None = None,
    seed: int | None = None,
    qc: dict | None = None,
    canonical_order: list[int] | None = None,
    distorted: bool = False,
    derived_from: int | None = None,
) -> Put:
    """Store one geometry realisation.  `method` is required, not optional.

    Coordinates are stored exactly as built, with their link to the structure's graph
    (D30): `canonical_order` is the builder's (`Put.canonical_order`).  Without it, a
    relaxation inherits its parent's (it keeps its input's rows), and anything else is
    taken to be in the stored graph's numbering — accepted only if its elements line up
    and, for a RAW construct, no graph bond is broken, since a construct places every bond
    at its length and a broken one means another numbering.  `distorted` exempts a start
    pulled apart on purpose (a route `perturb`).

    `derived_from` names the connectivity-changed geometry this one files under the species
    it became (D31, `assembly.derive`).

    Fidelity is a property of the geometry, never of the structure (D4), so one
    identity can carry a raw construct, an xTB relaxation and a DFT relaxation at once.

    The choice vector is DIGESTED here rather than read out of the dict.  This used to be
    `(choice_vector or {}).get("digest")` and nothing in the tree has ever written that
    key, so `choice_vector_digest` was NULL on all 191 stored geometries — 99 of which
    carried a perfectly good vector in `choice_vector_json` — and `ix_geometries_choice`
    indexed nothing.  Reading a key the producer may or may not have set is the wrong
    shape for this: the digest is a property OF the vector, so the writer computes it and
    no producer can forget to.  `seed` falls back to the one inside the vector (the
    placer puts it there) because a stored geometry without its seed is not regenerable.
    """
    cv = ChoiceVector.coerce(choice_vector)
    if seed is None and cv is not None:
        seed = cv.seed
    if fidelity is Fidelity.HEURISTIC:
        # HEURISTIC means "a table said so, nothing was computed about THIS structure".
        # There is no such thing as a geometry produced that way, and letting one in
        # would put coordinates below `RAW` on a ladder every best-geometry query reads
        # as "more evidence is better".
        raise RegistryError(
            "Fidelity.HEURISTIC is an activation-ease rung (D18), not a geometry rung; "
            "a geometry starts at RAW")
    struct = reg.conn.execute(
        "SELECT n_atoms FROM structures WHERE id=?", (structure_id,)
    ).fetchone()
    if struct is None:
        raise RegistryError(f"no structure {structure_id}")

    n_atoms = int(xyz_text.strip().splitlines()[0])
    if n_atoms != struct["n_atoms"]:
        raise RegistryError(
            f"geometry has {n_atoms} atoms, structure {structure_id} has {struct['n_atoms']}"
        )

    link = _link_for(reg, structure_id, xyz_text, fidelity, canonical_order, relaxed_from,
                     distorted)
    mid = method_id(reg, method)
    coords_hash = reg.store.put_text(xyz_text)
    row = reg.conn.execute(
        "SELECT id FROM geometries WHERE structure_id=? AND coords_hash=? AND method_id=?",
        (structure_id, coords_hash, mid),
    ).fetchone()
    if row is not None:
        return Put(int(row["id"]), False)
    changed, conn_json = _connectivity_verdict(reg, structure_id, xyz_text, fidelity, link)
    arr_changed, arr_json = _arrangement_verdict(reg, structure_id, xyz_text, fidelity,
                                                 link, relaxed_from)

    try:
        cur = reg.conn.execute(
            "INSERT INTO geometries (structure_id, coords_hash, n_atoms, fidelity, method_id, "
            " energy, converged, relaxed_from, choice_vector_digest, choice_vector_json, seed, "
            " qc_json, connectivity_changed, connectivity_json, canonical_order_json, "
            " derived_from, created_at, arrangement_changed, arrangement_json) "
            "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        (structure_id, coords_hash, n_atoms, int(fidelity), mid, energy,
         None if converged is None else int(converged), relaxed_from,
         cv.digest if cv is not None else None,
         cv.to_json() if cv is not None else None,
             seed, json.dumps(qc) if qc else None, changed, conn_json,
             None if link is None else json.dumps(link), derived_from, utcnow(),
             arr_changed, arr_json),
        )
    except sqlite3.IntegrityError:                      # concurrent identical geometry
        existing = reg.conn.execute(
            "SELECT id FROM geometries WHERE structure_id=? AND coords_hash=? AND method_id=?",
            (structure_id, coords_hash, mid)).fetchone()
        if existing is None:
            raise
        return Put(int(existing["id"]), False)
    gid = int(cur.lastrowid)
    _refresh_best_geometry(reg, structure_id)
    return Put(gid, True)


def _parse_xyz(xyz_text: str) -> tuple[list[str], list[list[float]]]:
    lines = xyz_text.strip().splitlines()
    atoms = [ln.split() for ln in lines[2:2 + int(lines[0])]]
    return [a[0] for a in atoms], [[float(x) for x in a[1:4]] for a in atoms]


def _link_for(reg: Registry, structure_id: int, xyz_text: str, fidelity: Fidelity,
              canonical_order: list[int] | None, relaxed_from: int | None,
              distorted: bool) -> list[int] | None:
    """The new geometry's rows-to-graph link, or a refusal (D30)."""
    from mofsbu.geometry.connectivity import connectivity_check

    n = int(xyz_text.strip().splitlines()[0])
    if canonical_order is not None:
        _check_canonicalisation(reg, structure_id)
        link = [int(a) for a in canonical_order]
        if sorted(link) != list(range(n)):
            raise RegistryError(f"canonical_order is not a permutation of {n} atoms")
    elif relaxed_from is not None:
        row = reg.conn.execute("SELECT canonical_order_json FROM geometries WHERE id=?",
                               (relaxed_from,)).fetchone()
        if row is None:
            raise RegistryError(f"relaxed_from geometry {relaxed_from} does not exist")
        return None if row["canonical_order_json"] is None else \
            [int(r) for r in json.loads(row["canonical_order_json"])]
    else:
        link = _stored_order(reg, structure_id)
    symbols, coords = _parse_xyz(xyz_text)
    graph = _graph_in_rows(reg, structure_id, link)
    try:
        report = connectivity_check(symbols, coords, graph)
    except MofsbuError as exc:
        raise RegistryError(
            f"{exc}: these coordinates are not in the numbering they were linked to "
            f"structure {structure_id} by — pass put_structure's canonical_order") from None
    if fidelity <= Fidelity.RAW and not distorted and report.broken:
        raise RegistryError(
            f"this construct does not realise structure {structure_id}'s graph through its "
            f"link ({report.describe()}); a construct places every bond at its length, so its "
            f"atoms are numbered differently — pass put_structure's canonical_order, or "
            f"distorted=True for a start pulled apart on purpose")
    return link


def _parse_xyz(xyz_text: str) -> tuple[list[str], list[list[float]]]:
    lines = xyz_text.strip().splitlines()
    atoms = [ln.split() for ln in lines[2:2 + int(lines[0])]]
    return [a[0] for a in atoms], [[float(x) for x in a[1:4]] for a in atoms]


def _connectivity_verdict(reg: Registry, structure_id: int, xyz_text: str,
                          fidelity: Fidelity, link: list[int] | None,
                          ) -> tuple[int | None, str | None]:
    """E1: (connectivity_changed, connectivity_json) for a geometry about to be stored.

    Above RAW only: a construct is placed FROM the graph, so a contact it gets wrong is a
    clash, which QC reports.  The geometry is judged against the graph read through its own
    link (D30); a geometry with no link (stored before it, B28) is left NULL with the reason
    rather than judged against atoms its rows may not be.
    """
    if fidelity <= Fidelity.RAW:
        return None, None
    from mofsbu.geometry.connectivity import connectivity_check

    version = ALGO_VERSIONS["connectivity"]
    if link is None:
        return None, json.dumps({"unchecked": "no link between this geometry's rows and the "
                                              "structure's graph (B28)", "version": version})
    report = connectivity_check(*_parse_xyz(xyz_text),
                                _graph_in_rows(reg, structure_id, link))
    return int(report.changed), json.dumps({**report.to_dict(), "version": version})


def _arrangement_verdict(reg: Registry, structure_id: int, xyz_text: str,
                         fidelity: Fidelity, link: list[int] | None,
                         relaxed_from: int | None) -> tuple[int | None, str | None]:
    """L2's E1: (arrangement_changed, arrangement_json) for a geometry about to be stored.

    A relaxation is judged against the geometry it started from, both read through their
    own links (D30): the tag before and after.  No source (nothing was relaxed) or no
    link means no verdict, with the reason.
    """
    if fidelity <= Fidelity.RAW or relaxed_from is None:
        return None, None
    version = ALGO_VERSIONS["l2_isomer_tag"]
    source = reg.conn.execute("SELECT structure_id, coords_hash, canonical_order_json "
                              "FROM geometries WHERE id=?", (relaxed_from,)).fetchone()
    if link is None or source is None or source["canonical_order_json"] is None:
        return None, json.dumps({"unchecked": "no link between the rows and the "
                                              "structure's graph (B28)", "version": version})
    before = l2_isomer_tag(
        _graph_in_rows(reg, int(source["structure_id"]),
                       [int(r) for r in json.loads(source["canonical_order_json"])]),
        _parse_xyz(reg.store.get(source["coords_hash"]).decode())[1])
    after = l2_isomer_tag(_graph_in_rows(reg, structure_id, link), _parse_xyz(xyz_text)[1])
    return int(after != before), json.dumps({"before": before, "after": after,
                                             "version": version})


#: Two runs of one correction method on one set of coordinates are one number.
SOLVATION_REPEAT_TOL = 1e-6


def put_solvation_correction(
    reg: Registry,
    geometry_id: int,
    *,
    method: MethodSpec,
    e_gas: float,
    e_solv: float,
) -> Put:
    """Record a continuum correction on one stored geometry (C16/C17, D-TBD).

    `method` is the CORRECTION's theory and its `solvent` is the medium token
    ('model:solvent').  `e_gas` and `e_solv` are that method's energies on this
    geometry's coordinates without and with the continuum; `dG_solv` is derived here so
    no caller can store one that disagrees with them.
    """
    from mofsbu._types import split_medium

    geom = reg.conn.execute(
        "SELECT g.id, g.structure_id, m.solvent AS base_solvent, "
        "       s.net_charge, s.multiplicity "
        "FROM geometries g JOIN structures s ON s.id = g.structure_id "
        "LEFT JOIN methods m ON m.id = g.method_id WHERE g.id=?", (geometry_id,)).fetchone()
    if geom is None:
        raise RegistryError(f"no geometry {geometry_id}")
    if method.solvent is None:
        raise RegistryError(
            "a solvation correction needs the medium it corrects to: method.solvent is "
            "None, which means gas phase")
    try:
        split_medium(method.solvent)
    except ValueError as exc:
        raise RegistryError(str(exc)) from None
    if geom["base_solvent"] is not None:
        raise RegistryError(
            f"geometry {geometry_id}'s energy is already in {geom['base_solvent']!r}; a "
            f"continuum correction on top of a continuum counts solvation twice")
    if method.charge is None or method.multiplicity is None:
        raise RegistryError(
            "a continuum correction depends on the charge and spin it was computed at; "
            "method.charge and method.multiplicity must be stated")
    if (method.charge, method.multiplicity) != (geom["net_charge"], geom["multiplicity"]):
        raise RegistryError(
            f"correction computed at charge {method.charge:+d}, multiplicity "
            f"{method.multiplicity}; structure {geom['structure_id']} is charge "
            f"{geom['net_charge']:+d}, multiplicity {geom['multiplicity']}")
    if not (math.isfinite(e_gas) and math.isfinite(e_solv)):
        raise RegistryError(f"non-finite energies: e_gas={e_gas!r}, e_solv={e_solv!r}")

    mid = method_id(reg, method)
    dG = float(e_solv) - float(e_gas)
    row = reg.conn.execute(
        "SELECT id, dG_solv FROM solvation_corrections WHERE geometry_id=? AND method_id=?",
        (geometry_id, mid)).fetchone()
    if row is not None:
        if abs(float(row["dG_solv"]) - dG) > SOLVATION_REPEAT_TOL:
            raise RegistryError(
                f"geometry {geometry_id} already has dG_solv={row['dG_solv']:+.6f} eV from "
                f"this method; the new value {dG:+.6f} eV disagrees, so one of the two "
                f"runs is not the method its row says it is")
        return Put(int(row["id"]), False)
    cur = reg.conn.execute(
        "INSERT INTO solvation_corrections (geometry_id, method_id, e_gas, e_solv, dG_solv, "
        "created_at) VALUES (?,?,?,?,?,?)",
        (geometry_id, mid, float(e_gas), float(e_solv), dG, utcnow()))
    return Put(int(cur.lastrowid), True)


def solvation_corrections(reg: Registry, geometry_id: int,
                          medium: str | None = None) -> list[sqlite3.Row]:
    """The corrections stored on one geometry, optionally in one medium.  Empty = none."""
    sql = ("SELECT sc.*, m.code, m.code_version, m.method, m.solvent AS medium, "
           "       m.extras_json FROM solvation_corrections sc "
           "JOIN methods m ON m.id = sc.method_id WHERE sc.geometry_id=?")
    args: list[Any] = [geometry_id]
    if medium is not None:
        sql += " AND m.solvent=?"
        args.append(medium)
    return reg.conn.execute(sql + " ORDER BY m.id", args).fetchall()


#: Two Hessians of one method on one set of coordinates are one spectrum (cm⁻¹).
VIBRATION_REPEAT_TOL = 0.5


def put_vibrations(reg: Registry, geometry_id: int, *, method: MethodSpec, spectrum: Any,
                   symmetry_note: str | None = None) -> Put:
    """Store a geometry's vibrational spectrum (`energy.thermo.Spectrum`), D38.

    Refused unless the Hessian method is the theory of the geometry's own energy, so a
    term's E and G_corr are one theory.  A repeat must agree to `VIBRATION_REPEAT_TOL`.
    """
    geom = reg.conn.execute(
        "SELECT g.id, g.energy, g.structure_id, m.code, m.code_version, m.method, "
        "       m.solvent, m.charge, m.multiplicity, s.net_charge, s.multiplicity AS smult "
        "FROM geometries g JOIN methods m ON m.id = g.method_id "
        "JOIN structures s ON s.id = g.structure_id WHERE g.id=?", (geometry_id,)).fetchone()
    if geom is None:
        raise RegistryError(f"no geometry {geometry_id}")
    if geom["energy"] is None:
        raise RegistryError(f"geometry {geometry_id} has no energy for a spectrum to correct")
    theory = (method.code, method.code_version, method.method, method.solvent,
              method.charge, method.multiplicity)
    own = (geom["code"], geom["code_version"], geom["method"], geom["solvent"],
           geom["charge"], geom["multiplicity"])
    if theory != own:
        raise RegistryError(
            f"geometry {geometry_id}'s energy is {own}; a Hessian from {theory} would put "
            f"two theories in one term")
    freqs = [float(f) for f in spectrum.frequencies]
    if not all(math.isfinite(f) for f in freqs) or spectrum.symmetry_number < 1:
        raise RegistryError(f"spectrum for geometry {geometry_id} is not finite or has "
                            f"symmetry number {spectrum.symmetry_number!r}")
    mid = method_id(reg, method)
    row = reg.conn.execute("SELECT id, frequencies_json FROM vibrations "
                           "WHERE geometry_id=? AND method_id=?", (geometry_id, mid)).fetchone()
    if row is not None:
        old = json.loads(row["frequencies_json"])
        if len(old) != len(freqs) or max((abs(a - b) for a, b in zip(old, freqs, strict=True)),
                                         default=0.0) > VIBRATION_REPEAT_TOL:
            raise RegistryError(
                f"geometry {geometry_id} already has a spectrum from this method that "
                f"disagrees with the new one; one of the two Hessians is not the method its "
                f"row says it is")
        return Put(int(row["id"]), False)
    cur = reg.conn.execute(
        "INSERT INTO vibrations (geometry_id, method_id, frequencies_json, n_imag, "
        "lowest_cm1, symmetry_number, symmetry_note, moments_json, mass, linear, created_at) "
        "VALUES (?,?,?,?,?,?,?,?,?,?,?)",
        (geometry_id, mid, json.dumps([round(f, 3) for f in freqs]),
         sum(f < 0 for f in freqs), min(freqs, default=0.0), int(spectrum.symmetry_number),
         symmetry_note, json.dumps([float(m) for m in spectrum.moments]),
         float(spectrum.mass), int(bool(spectrum.linear)), utcnow()))
    return Put(int(cur.lastrowid), True)


def get_vibrations(reg: Registry, geometry_id: int) -> Any:
    """The stored spectrum of one geometry as an `energy.thermo.Spectrum`, or None."""
    from mofsbu.energy.thermo import Spectrum

    row = reg.conn.execute("SELECT * FROM vibrations WHERE geometry_id=? ORDER BY id LIMIT 1",
                           (geometry_id,)).fetchone()
    if row is None:
        return None
    return Spectrum(frequencies=tuple(json.loads(row["frequencies_json"])),
                    moments=tuple(json.loads(row["moments_json"])), mass=float(row["mass"]),
                    linear=bool(row["linear"]), symmetry_number=int(row["symmetry_number"]))


def _refresh_best_geometry(reg: Registry, structure_id: int) -> None:
    """Maintain the best-available pointer.  The ONLY writer of these two columns.

    Highest fidelity wins; a converged geometry beats an unconverged one at the same
    fidelity; and only then does energy break the tie.  A geometry whose connectivity
    changed (E1) is never best: it realises a different species than this structure.

    ENERGY IS NEVER COMPARED ACROSS METHOD ROWS.  One rung of the ladder can be served
    by two theories — ML is served by MACE-MP-0 and MACE-OMOL-0, whose absolute energies
    sit on entirely different scales — and "lowest energy wins" between them is not a
    choice between two geometries, it is a comparison of two reference energies, which
    means nothing.  The rule between methods is stated instead of computed: a
    charge-aware method outranks a charge-blind one at the same rung (it saw something
    the other could not), and after that the older method row wins, so the pointer is
    deterministic and does not move when an unrelated model is installed.
    """
    row = reg.conn.execute(
        "SELECT g.id AS id, g.fidelity AS fidelity FROM geometries g "
        "LEFT JOIN methods m ON m.id = g.method_id "
        "WHERE g.structure_id=? AND g.connectivity_changed IS NOT 1 "
        "AND g.arrangement_changed IS NOT 1 "
        "ORDER BY g.fidelity DESC, (g.converged IS 1) DESC, "
        "         COALESCE(json_extract(m.extras_json, '$.charge_blind'), 0) ASC, "
        "         COALESCE(m.id, 0) ASC, "
        "         CASE WHEN g.energy IS NULL THEN 1 ELSE 0 END, g.energy ASC, g.id ASC "
        "LIMIT 1",
        (structure_id,),
    ).fetchone()
    if row is None:
        reg.conn.execute(
            "UPDATE structures SET best_geometry_id=NULL, best_fidelity=NULL WHERE id=?",
            (structure_id,))
    else:
        reg.conn.execute(
            "UPDATE structures SET best_geometry_id=?, best_fidelity=? WHERE id=?",
            (row["id"], row["fidelity"], structure_id))


def geometries_from_choice(reg: Registry, choice: ChoiceVector | dict | str,
                           ) -> list[sqlite3.Row]:
    """Every geometry built from one choice vector — the query the index exists for.

    Returns a family, not a row, and that is the point (D11): one choice vector sampled
    at several seeds is one L3 branch with stochastic duplicates in it, and collapsing
    those duplicates is exactly what geometric clustering is for.  A digest string is
    accepted so a caller holding a stored row can ask the question without rebuilding
    the vector.
    """
    d = choice if isinstance(choice, str) else ChoiceVector.coerce(choice).digest
    return list(reg.conn.execute(
        "SELECT * FROM geometries WHERE choice_vector_digest = ? ORDER BY id", (d,)))


def backfill_choice_digests(reg: Registry, *, dry_run: bool = False) -> int:
    """Give stored geometries the digest their vector always implied.  Returns the count.

    Strictly additive: it touches only rows where the digest is NULL and the vector is
    present, and it does not rewrite `choice_vector_json` — a digest is a pure function
    of the vector, so the stored text does not need to be canonicalised for the two to
    agree.  Rows written before anything recorded a vector at all stay untouched, because
    there is nothing to derive a key from and inventing one would be provenance fiction.

    Not called by `migrate`.  Nothing about the schema is wrong, so this is a data
    decision — M5/S0(b) — and it belongs to whoever owns the database.
    """
    rows = reg.conn.execute(
        "SELECT id, choice_vector_json FROM geometries "
        "WHERE choice_vector_digest IS NULL AND choice_vector_json IS NOT NULL").fetchall()
    n = 0
    for row in rows:
        try:
            cv = ChoiceVector.from_json(row["choice_vector_json"])
        except (ValueError, MofsbuError):
            continue        # a vector that cannot be parsed is reported by neither a
            # crash nor a guess: it keeps its NULL and stays visibly un-keyed.
        if not dry_run:
            reg.conn.execute(
                "UPDATE geometries SET choice_vector_digest=?, seed=COALESCE(seed, ?) "
                "WHERE id=?", (cv.digest, cv.seed, row["id"]))
        n += 1
    if not dry_run:
        reg.conn.commit()
    return n


def backfill_connectivity(reg: Registry, *, dry_run: bool = False) -> dict[str, Any]:
    """Give geometries stored before E1 their connectivity verdict.  Returns counts.

    Touches rows above RAW with no verdict yet: never judged, or left `unchecked` for want
    of a link (B28) — after `scripts/recover_atom_links.py` those have one.  The verdict is
    `put_geometry`'s, read through each geometry's own link.  Moves the best-geometry
    pointer of every structure that gains a `1`.

    Not called by `migrate`, for the reason `backfill_choice_digests` is not.
    """
    rows = reg.conn.execute(
        "SELECT id, structure_id, coords_hash, fidelity, canonical_order_json FROM geometries "
        "WHERE connectivity_changed IS NULL AND fidelity > ? ORDER BY id",
        (int(Fidelity.RAW),)).fetchall()
    out: dict[str, Any] = {"checked": 0, "changed": 0, "unchecked": 0, "refused": {}}
    touched: set[int] = set()
    for row in rows:
        try:
            changed, detail = _connectivity_verdict(
                reg, int(row["structure_id"]), reg.store.get(row["coords_hash"]).decode(),
                Fidelity(int(row["fidelity"])),
                None if row["canonical_order_json"] is None
                else [int(r) for r in json.loads(row["canonical_order_json"])])
        except (MofsbuError, OSError, ValueError) as exc:
            why = f"{type(exc).__name__}: {str(exc).splitlines()[0][:120]}"
            out["refused"][why] = out["refused"].get(why, 0) + 1
            continue
        if changed is None:
            out["unchecked"] += 1
        else:
            out["checked"] += 1
            out["changed"] += changed
        if not dry_run:
            reg.conn.execute("UPDATE geometries SET connectivity_changed=?, "
                             "connectivity_json=? WHERE id=?", (changed, detail, row["id"]))
            if changed:
                touched.add(int(row["structure_id"]))
    if not dry_run:
        for sid in touched:
            _refresh_best_geometry(reg, sid)
        reg.conn.commit()
    return out


# ── sites (M4) ───────────────────────────────────────────────────────────────

def put_sites(reg: Registry, structure_id: int, sites: list, *, algo: str | None = None,
              reperceive: bool = False, canonical_order: list[int] | None = None) -> int:
    """Write the site catalog for a structure.  Perceive ONCE per structure (D5).

    Sites are keyed by CANONICAL atom index, so they survive recall and re-ordering.  The
    index comes from the numbering the sites were perceived in: pass the builder's
    `canonical_order` (`Put.canonical_order`) whenever that is not the stored graph's (B28).

    **A structure that already has a catalog keeps it, unless that catalog was written by
    a different version of perception.**  Keeping it is the D5 rule: `site_catalog` is
    geometry-INDEPENDENT, so a second build of the same identity has nothing new to say,
    and replacing it cascades into `site_state` and destroys the per-geometry state of
    every geometry already stored.  Under D2, re-deriving an identity the registry already
    has is the EXPECTED outcome for most of an enumeration, so that cascade would fire
    constantly.

    A version mismatch is the one case where keeping it is worse.  An older catalog is not
    a differently-worded answer to the same question — it is the answer to a question the
    current recipe no longer asks, and ground rule 6 says a version bump marks affected
    rows stale rather than silently re-labelling them.  So a structure whose catalog
    predates the current `ALGO_VERSIONS["perception"]` is rewritten the next time anything
    touches it, and the caller is expected to write fresh state for the geometry in hand
    (`runner._record_sites` does exactly that, in that order).  State on OTHER geometries
    is lost, which is the honest outcome: it was derived from a catalog now known to be
    wrong, and a stale state row is worse than an absent one (ground rule 9).

    `catalog_drift` reports whether a later perception disagreed at the SAME version; see
    its docstring.  That is a different question from this one and is not this function's
    to fix.  Pass `reperceive=True` to replace deliberately at any version.
    """
    algo = algo or f"perception/{ALGO_VERSIONS['perception']}"
    cmap = _site_cmap(reg, structure_id, canonical_order)
    existing = get_sites(reg, structure_id)
    # Stale means OLDER, which is a comparison within one recipe — `perception/1` against
    # `perception/2`.  A catalog from a different recipe entirely (`inherited/…`, written
    # when an assembly step carried sites through an atom map) is not an out-of-date
    # answer to this question, and treating it as one made the two paths take turns
    # deleting each other's catalog, and each geometry's state with it.  D5's rule
    # decides that case instead: the first catalog stands, and `catalog_drift` reports a
    # disagreement rather than repairing it.
    family = algo.split("/", 1)[0]
    stale = bool(existing) and any(
        r["algo_perception"] != algo and str(r["algo_perception"]).split("/", 1)[0] == family
        for r in existing)
    if existing and not reperceive and not stale:
        return len(existing)
    reg.conn.execute("DELETE FROM site_catalog WHERE structure_id=?", (structure_id,))
    n = 0
    for site in sites:
        canonical_idx = cmap[site.atom_idx]
        reg.conn.execute(
            "INSERT INTO site_catalog (structure_id, canonical_idx, role, slot, "
            " donor_type, labile, charge_after, live_dof, binding_modes, frame_json, "
            " algo_perception) "
            "VALUES (?,?,?,?,?,?,?,?,?,?,?)",
            (structure_id, canonical_idx, getattr(site, "role", "donor"),
             getattr(site, "slot", 0), site.donor_type, int(site.labile),
             site.charge_after, site.live_dof, _set_column(site.binding_modes),
             json.dumps(site.frame) if site.frame else None, algo))
        n += 1
    # DONORS only, in both columns.  A vacancy is a site and is not a donor, so counting
    # it in `n_perceived_donors` would inflate a number whose whole job is to say how many
    # donor atoms the ligand set has, and its empty `donor_type` would put a blank entry
    # into the searchable `donor_types` set.  `n_open_sites` is where vacancies show up,
    # and that is computed from site_state by `_refresh_open_sites`.
    donors = [s for s in sites if getattr(s, "role", "donor") == "donor"]
    reg.conn.execute(
        "UPDATE structures SET donor_types=?, n_perceived_donors=? WHERE id=?",
        (_set_column({s.donor_type for s in donors}), len(donors), structure_id))
    return n


def get_sites(reg: Registry, structure_id: int) -> list:
    return list(reg.conn.execute(
        "SELECT * FROM site_catalog WHERE structure_id=? ORDER BY canonical_idx",
        (structure_id,)))


def catalog_drift(reg: Registry, structure_id: int, sites: list, *,
                  canonical_order: list[int] | None = None) -> list[str]:
    """Donor types where a fresh perception disagrees with the stored catalog.

    Expected to be empty, and now a guard rather than a known finding.  It was written
    for a case that was NOT empty: **identity ignores bond order (D15) and perception
    read it.**  A monodentate acetate bound through either of its two oxygens is ONE
    identity — C=O/C-O(-) resonance forms are deliberately hashed the same — but
    `to_rdkit` renders the two routes as `[O]=C([O-])C` and `[O-]C(=O)C`, and perception
    saw two carboxylate donors in the second and one in the first, so the catalog was not
    a pure function of the identity it hung off.

    `sites.perception.DELOCALISED_GROUPS` closed that: an oxo-acid is matched as a whole
    group and its oxygens are typed and charged uniformly, with no bond order read
    anywhere.  `tests/test_sites_state.py::test_no_build_route_drifts_from_the_stored_catalog`
    is the gate, over the build routes in `tests/build_routes.py`.

    This stays because `put_sites` keeps the FIRST catalog an identity is given, so a
    perception that becomes route-dependent again would silently tell the second route it
    was wrong about its own donors.  Reported, never swallowed.
    """
    cmap = _site_cmap(reg, structure_id, canonical_order)
    # Donors only.  Vacancies are a property of the GEOMETRY that was built — how many
    # vertices the placer left empty — not of the identity, so two routes to one structure
    # legitimately differ in them and comparing them here would report drift for a
    # difference that is not perception's.
    stored = {(r["canonical_idx"], r["donor_type"]) for r in get_sites(reg, structure_id)
              if r["role"] == "donor"}
    if not stored:
        return []
    incoming = {(cmap[s.atom_idx], s.donor_type) for s in sites
                if getattr(s, "role", "donor") == "donor"}
    return [f"{'stored' if x in stored else 'perceived'} idx={x[0]} {x[1]}"
            for x in sorted(stored ^ incoming)]


def put_site_state(reg: Registry, structure_id: int, geometry_id: int, states: list,
                   *, fidelity: Fidelity = Fidelity.RAW,
                   frames: dict[tuple[int, int], dict] | None = None,
                   canonical_order: list[int] | None = None) -> int:
    """Write per-geometry site state.  The second tier of D5.

    Keyed `(site_id, geometry_id)`: one structure's sites have as many state rows as it
    has geometries, because that is the point — a site buried in the raw construct and
    exposed after an xTB relaxation is the same catalog row with two different states,
    and D11 makes that flip a conformer trigger.

    `structures.n_open_sites` is refreshed from the BEST geometry's states only.  Summing
    across geometries would count one site once per relaxation, and a structure relaxed
    twice would look twice as reactive as the same structure relaxed once.

    States and `frames` are in the numbering of the build that computed them; pass its
    `canonical_order` when that is not the stored graph's (B28).

    `frames`, keyed `(atom_idx, slot)` like the states, are this geometry's own site frames.
    The catalog keeps one identity's first frames (D5); these are the ones `load_block` needs
    to join onto THIS geometry.
    """
    frames = frames or {}
    cmap = _site_cmap(reg, structure_id, canonical_order)
    # Keyed by (canonical_idx, slot), not by atom alone: a metal carries one catalog row
    # per vacant vertex, all on its own atom, so an atom-keyed lookup would collapse every
    # vacancy of a centre onto whichever row came back last and write four states onto one
    # site.
    by_key = {(row["canonical_idx"], row["slot"]): row["id"]
              for row in get_sites(reg, structure_id)}
    n = 0
    for state in states:
        canonical_idx = cmap[state.atom_idx]
        site_id = by_key.get((canonical_idx, getattr(state, "slot", 0)))
        if site_id is None:
            # This geometry perceived a donor the stored catalog does not have — the
            # resonance seam `catalog_drift` documents.  The catalog is the authority on
            # which sites EXIST (it is the geometry-independent tier), so a state with no
            # catalog row is dropped rather than inventing a site that this structure's
            # identity does not agree it has.
            continue
        from mofsbu.sites.state import STATE_METHOD

        ease = state.ease
        spec = ease.method if ease is not None else STATE_METHOD
        reg.conn.execute(
            "INSERT INTO site_state (site_id, geometry_id, status, pka, fukui, "
            " buried_vol, marginal_de, ease_scalar, ease_components_json, confidence, "
            " provisional, fidelity, method_id, frame_json) "
            "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?) "
            "ON CONFLICT(site_id, geometry_id) DO UPDATE SET "
            " status=excluded.status, pka=excluded.pka, fukui=excluded.fukui, "
            " buried_vol=excluded.buried_vol, marginal_de=excluded.marginal_de, "
            " ease_scalar=excluded.ease_scalar, "
            " ease_components_json=excluded.ease_components_json, "
            " confidence=excluded.confidence, provisional=excluded.provisional, "
            " fidelity=excluded.fidelity, method_id=excluded.method_id, "
            " frame_json=COALESCE(excluded.frame_json, site_state.frame_json)",
            (site_id, geometry_id, state.status.value, state.pka, state.fukui,
             state.buried_vol, state.marginal_de,
             ease.scalar if ease else None,
             json.dumps(ease.components) if ease else None,
             ease.confidence if ease else None,
             int(ease.provisional) if ease else 0,
             int(fidelity), method_id(reg, spec),
             json.dumps(f) if (f := frames.get((state.atom_idx, getattr(state, "slot", 0))))
             else None))
        n += 1
    _refresh_open_sites(reg, structure_id)
    return n


def _refresh_open_sites(reg: Registry, structure_id: int) -> None:
    """`structures.n_open_sites` from the best geometry's state rows.

    NULL when the structure has no state rows at all — which is a different fact from
    zero, and the reason this column stayed NULL for three milestones rather than being
    filled with a plausible integer.
    """
    row = reg.conn.execute(
        "SELECT COUNT(*) AS n FROM site_state ss "
        " JOIN site_catalog sc ON sc.id = ss.site_id "
        " JOIN structures s ON s.id = sc.structure_id "
        "WHERE sc.structure_id=? AND ss.geometry_id = s.best_geometry_id "
        "  AND ss.status='open'", (structure_id,)).fetchone()
    any_state = reg.conn.execute(
        "SELECT 1 FROM site_state ss JOIN site_catalog sc ON sc.id = ss.site_id "
        "WHERE sc.structure_id=? LIMIT 1", (structure_id,)).fetchone()
    reg.conn.execute("UPDATE structures SET n_open_sites=? WHERE id=?",
                     (int(row["n"]) if any_state else None, structure_id))


def get_site_state(reg: Registry, structure_id: int,
                   geometry_id: int | None = None) -> list:
    """State rows for a structure, for one geometry or for its best one."""
    if geometry_id is None:
        best = reg.conn.execute(
            "SELECT best_geometry_id FROM structures WHERE id=?", (structure_id,)
        ).fetchone()
        if best is None or best["best_geometry_id"] is None:
            return []
        geometry_id = best["best_geometry_id"]
    return list(reg.conn.execute(
        "SELECT ss.*, sc.canonical_idx, sc.donor_type, sc.role, sc.slot FROM site_state ss "
        " JOIN site_catalog sc ON sc.id = ss.site_id "
        "WHERE sc.structure_id=? AND ss.geometry_id=? ORDER BY sc.canonical_idx",
        (structure_id, geometry_id)))


# ── reads ────────────────────────────────────────────────────────────────────

def get_structure(reg: Registry, ref: int | str) -> sqlite3.Row:
    col = "id" if isinstance(ref, int) else "block_id"
    row = reg.conn.execute(f"SELECT * FROM v_structures WHERE {col}=?", (ref,)).fetchone()
    if row is None:
        raise RegistryError(f"no structure with {col}={ref!r}")
    return row


def get_graph(reg: Registry, structure_id: int) -> TypedGraph:
    """Round-trip the stored graph back into an object."""
    row = reg.conn.execute(
        "SELECT typed_graph_hash FROM structures WHERE id=?", (structure_id,)).fetchone()
    if row is None:
        raise RegistryError(f"no structure {structure_id}")
    return TypedGraph.from_json(reg.store.get(row["typed_graph_hash"]))


def canonical_map(reg: Registry, structure_id: int) -> dict[int, int]:
    """{atom index -> canonical index}, as frozen at insert.  Never recomputed."""
    row = reg.conn.execute(
        "SELECT canonical_order_json FROM structures WHERE id=?", (structure_id,)).fetchone()
    if row is None:
        raise RegistryError(f"no structure {structure_id}")
    return {v: k for k, v in enumerate(json.loads(row["canonical_order_json"]))}


def best_geometry(reg: Registry, structure_id: int,
                  min_fidelity: Fidelity | None = None) -> sqlite3.Row | None:
    if min_fidelity is None:
        row = reg.conn.execute(
            "SELECT g.* FROM geometries g JOIN structures s ON s.best_geometry_id = g.id "
            "WHERE s.id=?", (structure_id,)).fetchone()
        return row
    return reg.conn.execute(
        "SELECT * FROM geometries WHERE structure_id=? AND fidelity>=? "
        "AND connectivity_changed IS NOT 1 AND arrangement_changed IS NOT 1 "
        "ORDER BY fidelity DESC, energy ASC LIMIT 1",
        (structure_id, int(min_fidelity))
    ).fetchone()


def geometry_xyz(reg: Registry, geometry_id: int) -> str:
    row = reg.conn.execute(
        "SELECT coords_hash FROM geometries WHERE id=?", (geometry_id,)).fetchone()
    if row is None:
        raise RegistryError(f"no geometry {geometry_id}")
    return reg.store.get_text(row["coords_hash"])


def export_xyz(reg: Registry, geometry_id: int, path: str | Path) -> Path:
    """Files are a VIEW of the registry, never a record in it."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(geometry_xyz(reg, geometry_id), encoding="utf-8")
    return p


# display_label is deliberately absent: it is a projection, not a query surface.
_SORTABLE = {"id", "formula", "net_charge", "n_metals", "n_atoms", "multiplicity",
             "best_fidelity", "best_energy", "created_at"}


def find(
    reg: Registry,
    *,
    l0: str | None = None,
    l1: str | None = None,
    formula_like: str | None = None,
    metal: str | None = None,
    n_metals: int | None = None,
    charge: int | None = None,
    max_bridge_class: str | None = None,
    has_metal_metal: bool | None = None,
    min_fidelity: Fidelity | None = None,
    has_route: bool | None = None,
    tag: str | None = None,
    fragment_l1: str | None = None,
    fragment_formula: str | None = None,
    sort: str = "id",
    order: str = "asc",
    limit: int = 100,
    offset: int = 0,
) -> list[sqlite3.Row]:
    """Query across the four filter axes.  Parameterised throughout."""
    if sort not in _SORTABLE:
        raise RegistryError(f"cannot sort on {sort!r}; allowed: {sorted(_SORTABLE)}")
    if order.lower() not in ("asc", "desc"):
        raise RegistryError(f"bad order {order!r}")

    where: list[str] = []
    args: list[Any] = []
    for clause, value in (
        ("l0_composition = ?", l0),
        ("l1_graph_hash = ?", l1),
        ("formula LIKE ?", f"%{formula_like}%" if formula_like else None),
        ("metals LIKE ?", f"%,{metal}," if metal else None),
        ("n_metals = ?", n_metals),
        ("net_charge = ?", charge),
        ("max_bridge_class = ?", max_bridge_class),
        ("best_fidelity >= ?", None if min_fidelity is None else int(min_fidelity)),
    ):
        if value is not None:
            where.append(clause)
            args.append(value)
    if has_metal_metal is not None:
        where.append("has_metal_metal = ?")
        args.append(int(has_metal_metal))
    if has_route is not None:
        where.append("n_incoming_routes > 0" if has_route else "n_incoming_routes = 0")
    if tag is not None:
        where.append("id IN (SELECT structure_id FROM structure_tags WHERE tag = ?)")
        args.append(tag)
    # Structural search: "which structures contain this ligand" is an indexed join on the
    # fragment's own identity, never a string match on a name.
    if fragment_l1 is not None:
        where.append("id IN (SELECT structure_id FROM structure_fragments "
                     "WHERE fragment_l1 = ?)")
        args.append(fragment_l1)
    if fragment_formula is not None:
        where.append("id IN (SELECT structure_id FROM structure_fragments WHERE formula = ?)")
        args.append(fragment_formula)

    sql = "SELECT * FROM v_structures"
    if where:
        sql += " WHERE " + " AND ".join(where)
    sql += f" ORDER BY {sort} {order.upper()} LIMIT ? OFFSET ?"
    return list(reg.conn.execute(sql, (*args, limit, offset)))
