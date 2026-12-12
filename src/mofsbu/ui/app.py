"""FastAPI application for the read-only registry viewer.

Design constraints, all load-bearing:

* **Read-only by construction.**  Every connection is opened with
  ``file:...?mode=ro`` plus ``PRAGMA query_only``.  There is no write path in this
  module at all, so a write attempt fails loudly at the SQLite layer.
* **Reads the ``v_structures`` view, never the base tables**, so the registry's
  internal layout can change underneath the viewer (schema.sql says so explicitly).
* **Parameterised SQL only.**  The only identifiers that ever reach a query string
  are drawn from module-level whitelists (:data:`SORTABLE`, :data:`BRIDGE_CLASSES`).
* **The database is a live reference, not a captured constant.**  Every endpoint asks
  :class:`~mofsbu.ui.active.ActiveDatabase` where the registry is at request time, so the
  builder's database switch moves the viewer with it.  It is still a *path* — the
  connections opened from it are as read-only as they ever were.
* **Hidden structures are filtered, not deleted.**  ``hidden`` is a soft-delete flag
  (see ``registry/api.set_hidden`` for why a real delete is refused).  Listings exclude
  it by default and ``include_hidden=1`` brings it back, so nothing becomes unreachable.
* **Reserved columns degrade, they do not crash.**  ``donor_types``,
  ``binding_modes``, ``n_open_sites`` (M4/M5) and ``reactions.depth`` are NULL in a
  current database.  Their filters keep strict SQL semantics (NULL never matches),
  and ``/api/filters`` reports which of them are unpopulated so the UI can disable
  the control rather than omit it.
"""
from __future__ import annotations

import json
import sqlite3
import urllib.parse
from pathlib import Path
from typing import Any, Callable, Iterable

from fastapi import Depends, FastAPI, HTTPException, Query
from fastapi.responses import HTMLResponse, JSONResponse, PlainTextResponse
from fastapi.staticfiles import StaticFiles

from mofsbu.registry.store import BlobStore

STATIC = Path(__file__).parent / "static"

#: Columns a client may sort by.  Anything else is a 400 — never interpolated.
SORTABLE: frozenset[str] = frozenset({
    # display_label is absent on purpose: it is a projection, not a sort key.
    "id", "formula", "l0_composition", "block_id",
    "n_metals", "n_atoms", "net_charge", "multiplicity", "n_dative_bonds",
    "max_bridge_class", "has_metal_metal", "n_open_sites",
    "best_fidelity", "best_energy", "best_n_atoms", "best_converged",
    "n_geometries", "n_incoming_routes", "created_at",
})

BRIDGE_CLASSES: tuple[str, ...] = ("none", "terminal", "mu2", "mu3", "muN")

#: Reserved-until-a-later-milestone columns the UI must show but may not rely on.
RESERVED = {
    "donor_types": ("structures", "M4"),
    "binding_modes": ("structures", "M5"),
    "n_open_sites": ("structures", "M4"),
    "depth": ("reactions", "M8"),
    "choice_vector_json": ("geometries", "M5"),
}

MAX_LIMIT = 1000


# ── connection ───────────────────────────────────────────────────────────────

def read_only_uri(db_path: Path | str) -> str:
    """``file:`` URI that SQLite will only ever open for reading."""
    posix = Path(db_path).expanduser().resolve().as_posix()
    return "file:" + urllib.parse.quote(posix, safe="/:") + "?mode=ro"


def open_read_only(db_path: Path | str) -> sqlite3.Connection:
    """A connection that cannot write: read-only URI *and* ``query_only``."""
    # check_same_thread=False is required, not a shortcut: FastAPI runs a synchronous
    # `yield` dependency in one threadpool thread and the endpoint that consumes it in
    # another, so a per-request connection legitimately crosses threads.  It is never
    # used by two threads at once — one request owns it from open to close — and it is
    # read-only besides.  Without this every request fails with "SQLite objects created
    # in a thread can only be used in that same thread".
    con = sqlite3.connect(read_only_uri(db_path), uri=True, check_same_thread=False)
    con.row_factory = sqlite3.Row
    con.execute("PRAGMA query_only = ON")
    return con


def _rows(cur: Iterable[sqlite3.Row]) -> list[dict[str, Any]]:
    return [dict(r) for r in cur]


def has_column(con: sqlite3.Connection, table: str, column: str) -> bool:
    """Does this database have that column yet?

    The viewer opens `mode=ro` and therefore CANNOT migrate: a registry written before a
    column existed stays that way until something writable touches it.  So every query
    over a column added after M3.5 has to ask first, or a viewer pointed at an older
    file dies on `no such column` — which is a packaging accident presented as a bug in
    the page.  `table` is never user input; it comes from a literal in this module.
    """
    try:
        return any(r[1] == column for r in con.execute(f"PRAGMA table_info({table})"))
    except sqlite3.Error:
        return False


def _like(term: str) -> str:
    """Escape LIKE wildcards so a user's ``%`` searches for a literal ``%``."""
    return "%" + term.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_") + "%"


# ── filter → SQL ─────────────────────────────────────────────────────────────

def _where(params: dict[str, Any]) -> tuple[str, list[Any]]:
    """Build the WHERE clause for /api/structures.  Values are always bound."""
    sql: list[str] = []
    args: list[Any] = []

    def add(clause: str, *vals: Any) -> None:
        sql.append(clause)
        args.extend(vals)

    # ── axis 1: composition / metal / charge / spin ──
    if q := params.get("q"):
        # Free text is STRUCTURAL: whole-structure formula, the L0 key, the formula of any
        # ligand fragment, or a fragment's alias (`tHQ`, `chloride`) resolved to the
        # fragment it names (#53).  It deliberately does not search display_label — a label
        # is composed after retrieval and must never be an input to it; an alias is matched
        # to a fragment identity, and the structures are found through that identity.
        add("(v.formula LIKE ? ESCAPE '\\' OR v.l0_composition LIKE ? ESCAPE '\\'"
            " OR v.id IN (SELECT structure_id FROM structure_fragments"
            "             WHERE formula LIKE ? ESCAPE '\\')"
            " OR v.id IN (SELECT sf.structure_id FROM structure_fragments sf"
            "             JOIN fragment_aliases fa ON fa.fragment_l1 = sf.fragment_l1"
            "             WHERE fa.name LIKE ? ESCAPE '\\'))", *([_like(q)] * 4))
    if fragment := params.get("fragment"):
        add("v.id IN (SELECT structure_id FROM structure_fragments WHERE fragment_l1 = ?)",
            fragment)
    if metals := params.get("metal"):
        # `metals` is stored comma-delimited and comma-bracketed (',Cu,Cu,')
        # precisely so an element match is a LIKE and not a join.
        add("(" + " OR ".join(["v.metals LIKE ?"] * len(metals)) + ")",
            *[f"%,{m},%" for m in metals])
    if (x := params.get("n_metals_min")) is not None:
        add("v.n_metals >= ?", x)
    if (x := params.get("n_metals_max")) is not None:
        add("v.n_metals <= ?", x)
    if (x := params.get("charge_min")) is not None:
        add("v.net_charge >= ?", x)
    if (x := params.get("charge_max")) is not None:
        add("v.net_charge <= ?", x)
    if (x := params.get("multiplicity")) is not None:
        add("v.multiplicity = ?", x)

    # ── axis 2: connectivity / binding mode ──
    if bridges := params.get("max_bridge_class"):
        add("v.max_bridge_class IN (" + ",".join("?" * len(bridges)) + ")", *bridges)
    if (x := params.get("has_metal_metal")) is not None:
        add("v.has_metal_metal = ?", int(x))
    if donors := params.get("donor_type"):                       # RESERVED M4
        add("(" + " OR ".join(["v.donor_types LIKE ?"] * len(donors)) + ")",
            *[f"%,{d},%" for d in donors])
    if (x := params.get("n_open_sites_min")) is not None:        # RESERVED M4
        add("v.n_open_sites >= ?", x)

    # ── axis 3: energy / fidelity ──
    if (x := params.get("fidelity_min")) is not None:
        add("COALESCE(v.best_fidelity, v.best_geom_fidelity) >= ?", x)
    if (x := params.get("converged")) is not None:
        add("v.best_converged = ?", int(x))
    if (x := params.get("energy_min")) is not None:
        add("v.best_energy >= ?", x)
    if (x := params.get("energy_max")) is not None:
        add("v.best_energy <= ?", x)

    # ── axis 4: provenance ──
    if (x := params.get("has_route")) is not None:
        add("v.n_incoming_routes > 0" if x else "v.n_incoming_routes = 0")
    if (x := params.get("depth_max")) is not None:               # RESERVED M8
        add("(SELECT MIN(r.depth) FROM reactions r"
            " WHERE r.product_structure_id = v.id) <= ?", x)

    if tag := params.get("tag"):
        add("EXISTS (SELECT 1 FROM structure_tags t"
            " WHERE t.structure_id = v.id AND t.tag = ?)", tag)

    # The soft delete.  Hidden rows are excluded from every listing unless asked for,
    # which is the only thing "hidden" means — the row, its geometries and its
    # provenance are all still there, and `include_hidden` is how you get back to a
    # structure you hid by mistake.
    if params.get("hidden_supported") and not params.get("include_hidden"):
        add("v.hidden = 0")

    return (" WHERE " + " AND ".join(sql)) if sql else "", args


DEPTH_EXPR = ("(SELECT MIN(r.depth) FROM reactions r "
              "WHERE r.product_structure_id = v.id) AS min_depth")


# ── app ──────────────────────────────────────────────────────────────────────

def sweep_stale_runs(db_path: Path, store_root: Path) -> list[dict]:
    """Close out runs whose process is gone, once, as this server takes the database over.

    A server starting is the clearest possible statement that the previous one is not
    running any more, and a run it left mid-flight is the thing this page would otherwise
    show as ongoing for ever.  Writing, so it happens HERE and not on the read path: the
    viewer's contract is that a page load never writes, and a listing that repaired the
    database as a side effect of being looked at would break it.

    Failures are swallowed on purpose — this is housekeeping, and a registry that cannot
    be swept (read-only file, a lock held elsewhere) is still a registry worth serving.
    """
    from mofsbu.registry import Registry
    from mofsbu.registry.jobs import sweep_interrupted

    try:
        with Registry(Path(db_path), BlobStore(store_root)) as reg:
            swept = sweep_interrupted(reg)
    except Exception as exc:                                             # noqa: BLE001
        print(f"  (could not check for interrupted runs: {type(exc).__name__}: {exc})")
        return []
    for item in swept:
        print(f"  run {item['run_id']} is {item['now']} — {item['reason']}"
              + (f"; {item['returned_claims']} task(s) returned to the queue"
                 if item["returned_claims"] else ""))
    return swept


def create_app(db_path: Path, store_root: Path,
               active: "ActiveDatabase | None" = None, *,
               token: str | None = None, cookie: str = "mofsbu_token") -> FastAPI:
    """Build the viewer app.  No server is started; tests use ``TestClient``.

    `active` is the switchable registry reference shared with the builder.  It defaults
    to a fresh one wrapping `db_path`, so the two-argument call every test and script
    already makes keeps working and simply cannot switch.

    `token`, when given, gates every request on it (`ui.access`); the launcher passes
    one, so a server on a shared machine answers only its own user.

    An absent registry is created here, empty, rather than left to 503 every read: every
    launch path goes through this function, and a fresh checkout has no `data/` at all.
    The 503 below stays for the case it actually describes — a database that goes missing
    while the server is running.
    """
    from mofsbu.registry.db import ensure_registry
    from mofsbu.ui.active import ActiveDatabase

    db_path = ensure_registry(Path(db_path), "created empty at viewer startup")
    active = active or ActiveDatabase(db_path)
    store = BlobStore(store_root)
    sweep_stale_runs(db_path, store_root)

    app = FastAPI(
        title="mofsbu viewer",
        description="Read-only browser over the mofsbu structure registry (M3.5).",
        version="0.1",
    )
    if token:
        from mofsbu.ui.access import install

        install(app, token, cookie)
    # The builder writes specs, library entries and run/task rows.  It is mounted here for
    # convenience but shares nothing with the read-only registry connections above: see
    # ui/builder.py for why that boundary is kept.
    from mofsbu.ui.builder import build_router

    # The blob store is deliberately NOT switched alongside the database.  It is
    # content-addressed: a geometry's .xyz is keyed by the hash of its own text, so two
    # registries that both contain a structure point at one blob rather than at two
    # copies of it.  Giving each database its own store would duplicate every shared
    # geometry and gain nothing.
    app.include_router(build_router(db_path, store_root,
                                    Path(db_path).parent / "specs", active=active))
    app.state.db_path = db_path                  # where it STARTED; see active for now
    app.state.active = active
    app.state.store = store
    # Exposed so callers (and the read-only test) can get a connection the same way
    # the endpoints do.  There is deliberately no writable counterpart.
    app.state.connect = lambda: open_read_only(active.path)

    def db() -> Any:
        path = active.path
        if not path.exists():
            raise HTTPException(503, f"registry not found: {path}")
        con = open_read_only(path)
        try:
            yield con
        finally:
            con.close()

    Con = Depends(db)

    # ── listing ──────────────────────────────────────────────────────────────
    @app.get("/api/structures")
    def list_structures(                                          # noqa: PLR0913
        con: sqlite3.Connection = Con,
        q: str | None = Query(
            None, description="free text over formula / L0 / fragment formula / fragment alias"),
        fragment: str | None = Query(None, description="fragment L1 hash — structural search"),
        metal: list[str] | None = Query(None, description="element symbol, repeatable"),
        n_metals_min: int | None = None,
        n_metals_max: int | None = None,
        charge_min: int | None = None,
        charge_max: int | None = None,
        multiplicity: int | None = None,
        max_bridge_class: list[str] | None = Query(None),
        has_metal_metal: bool | None = None,
        donor_type: list[str] | None = Query(None, description="populated by put_sites"),
        n_open_sites_min: int | None = Query(None,
            description="open sites on the best geometry; NULL until state is computed"),
        fidelity_min: int | None = None,
        converged: bool | None = None,
        energy_min: float | None = None,
        energy_max: float | None = None,
        has_route: bool | None = None,
        depth_max: int | None = Query(None, description="RESERVED M8"),
        tag: str | None = None,
        include_hidden: bool = Query(False,
            description="include soft-deleted structures (nothing is ever really deleted)"),
        sort: str = "id",
        order: str = "asc",
        limit: int = 100,
        offset: int = 0,
    ) -> dict[str, Any]:
        if sort not in SORTABLE:
            raise HTTPException(400, f"cannot sort by {sort!r}; allowed: "
                                     f"{', '.join(sorted(SORTABLE))}")
        if order.lower() not in ("asc", "desc"):
            raise HTTPException(400, "order must be 'asc' or 'desc'")
        for b in max_bridge_class or []:
            if b not in BRIDGE_CLASSES:
                raise HTTPException(400, f"unknown bridge class {b!r}; allowed: "
                                         f"{', '.join(BRIDGE_CLASSES)}")
        limit = max(1, min(int(limit), MAX_LIMIT))
        offset = max(0, int(offset))

        # A registry written before the soft delete existed has no `hidden` column, and
        # the viewer cannot migrate it (mode=ro).  Nothing can be hidden in such a file,
        # so the filter is simply not applied rather than the query failing.
        hidden_supported = has_column(con, "structures", "hidden")
        clause, args = _where({**locals(), "hidden_supported": hidden_supported})
        total = con.execute(f"SELECT COUNT(*) FROM v_structures v{clause}", args).fetchone()[0]
        # `sort`/`order` are whitelisted above; every value is still bound.
        rows = _rows(con.execute(
            f"SELECT v.*, {DEPTH_EXPR} FROM v_structures v{clause}"
            f" ORDER BY v.{sort} IS NULL, v.{sort} {order.upper()}, v.id ASC"
            f" LIMIT ? OFFSET ?", [*args, limit, offset]))
        n_hidden = con.execute("SELECT COUNT(*) FROM structures WHERE hidden = 1"
                               ).fetchone()[0] if hidden_supported else 0
        return {"total": total, "limit": limit, "offset": offset,
                "sort": sort, "order": order.lower(), "rows": rows,
                "n_hidden": n_hidden, "include_hidden": bool(include_hidden)}

    # ── one structure ────────────────────────────────────────────────────────
    @app.get("/api/structures/{structure_id}")
    def get_structure(structure_id: int, con: sqlite3.Connection = Con) -> dict[str, Any]:
        row = con.execute(
            f"SELECT v.*, {DEPTH_EXPR} FROM v_structures v WHERE v.id = ?",
            (structure_id,)).fetchone()
        if row is None:
            raise HTTPException(404, f"no structure {structure_id}")
        row = dict(row)
        geoms = _rows(con.execute(
            """SELECT g.id, g.fidelity, g.energy, g.converged, g.n_atoms, g.coords_hash,
                      g.l3_conformer_id, g.created_at, g.relaxed_from,
                      g.choice_vector_json IS NOT NULL AS has_choice_vector,
                      m.code, m.code_version, m.method, m.solvent
               FROM geometries g LEFT JOIN methods m ON m.id = g.method_id
               WHERE g.structure_id = ?
               ORDER BY g.fidelity DESC, g.id ASC""", (structure_id,)))
        for g in geoms:
            g["is_best"] = g["id"] == row["best_geometry_id"]
            # cheap, and it stops the UI offering a geometry whose blob is gone
            g["blob_present"] = _blob_ok(g["coords_hash"])
        routes = _rows(con.execute(
            """SELECT id, kind, intermediate, depth, note, fidelity, created_at,
                      choice_vector_digest
               FROM reactions WHERE product_structure_id = ? ORDER BY id""",
            (structure_id,)))
        _price_routes(con, routes)
        return {"structure": row, "geometries": geoms, "routes": routes}

    def _price_routes(con: sqlite3.Connection, routes: list[dict[str, Any]]) -> None:
        """Attach dE to each route, or the stated reason it has none, and what it cites.

        `reagent_ids` and `is_construction` come from the edge's own rows, not from the
        priced terms, so a route that fails to price is still not taken for a `place` edge.

        Read-only throughout: `ReadOnlyRegistry` wraps the connection this request already
        holds at `PRAGMA query_only = ON` rather than letting `Registry` open a writable
        one of its own.  No chemistry is run — every number comes from a stored energy.
        """
        from mofsbu.energy.routes import price_reaction
        from mofsbu.registry import ReadOnlyRegistry, is_construction, reaction_reagent_ids

        reg = ReadOnlyRegistry(conn=con, store=store)
        for route in routes:
            route["reagent_ids"] = reaction_reagent_ids(reg, route["id"])
            route["is_construction"] = is_construction(route)
            try:
                priced = price_reaction(reg, route["id"])
            except Exception:                 # noqa: BLE001 - a panel must still render
                route.update(can_price=False, why_not="could not be priced", steps=[],
                             total_dE=None)
                continue
            route.update(can_price=priced["can_price"], why_not=priced["why_not"],
                         steps=priced["steps"], total_dE=priced["total_dE"])

    def _blob_ok(digest: str | None) -> bool:
        if not digest:
            return False
        try:
            return store.has(digest)
        except ValueError:                    # not a sha256 digest → treat as absent
            return False

    # ── the edges at a node, for a walk ──────────────────────────────────────
    #: What a walk needs about a species: how to name it, what it is, and whether
    #: anything recorded reaches it — which is what says the walk can go on from there.
    SPECIES_COLS = ("id", "display_label", "formula", "net_charge", "multiplicity",
                    "n_metals", "n_incoming_routes")
    #: How many edges consume a species, counted as `registry.api.outgoing_routes` counts
    #: them: as a `reagent` only, never as the proton couple's solvent or leaving group.
    SPECIES_SELECT = (", ".join(f"v.{c}" for c in SPECIES_COLS)
                      + ", (SELECT COUNT(DISTINCT rr.reaction_id) FROM reaction_reagents rr"
                        " WHERE rr.structure_id = v.id AND rr.role = 'reagent')"
                        " AS n_outgoing_routes")

    @app.get("/api/structures/{structure_id}/routes")
    def structure_routes(structure_id: int,
                         inferred: int = Query(
                             0, description="also derive splits nobody recorded"),
                         con: sqlite3.Connection = Con) -> dict[str, Any]:
        """The edges at this structure, priced, and enough about every species they name.

        `routes` arrive here (made from); `consumed_by` leave from here, taking this
        structure as a `reagent` (`registry.api.outgoing_routes`).  A walk offers both,
        and each entry says which it is in `direction`.

        `get_structure` answers the incoming half too, but it also lists every geometry
        and asks the blob store about each one.  A walk asks this once per hop and wants
        neither, so it gets its own door.  `species` carries one row per structure the
        terms mention, so a candidate can be named and its own reachability shown
        without a request per candidate.

        `inferred=1` adds what `decompositions` derives from composition, in a list of
        its own.  A `place` edge cites nothing (D29), so a structure the runner built
        whole has no recorded precursor at all — derivation is the only answer to what
        it is made of, and keeping it in a separate key is what stops it being read as
        a record.
        """
        from mofsbu.registry import ReadOnlyRegistry, outgoing_routes

        row = con.execute(f"SELECT {SPECIES_SELECT} FROM v_structures v WHERE v.id = ?",
                          (structure_id,)).fetchone()
        if row is None:
            raise HTTPException(404, f"no structure {structure_id}")
        routes = _rows(con.execute(
            """SELECT id, kind, intermediate, depth, note, fidelity, created_at,
                      choice_vector_digest
               FROM reactions WHERE product_structure_id = ? ORDER BY id""",
            (structure_id,)))
        _price_routes(con, routes)
        for r in routes:
            r["direction"] = "made_from"
        keep = ("id", "kind", "intermediate", "depth", "note", "created_at",
                "choice_vector_digest", "product_structure_id")
        consumed = [{k: r[k] for k in keep} | {"direction": "consumed_by"}
                    for r in outgoing_routes(ReadOnlyRegistry(conn=con, store=store),
                                             structure_id)]
        _price_routes(con, consumed)
        derived = _derived_routes(con, structure_id) if inferred else []
        return {"structure": dict(row),
                "routes": routes, "consumed_by": consumed, "derived": derived,
                "species": _species(con, routes + consumed + derived)}

    def _derived_routes(con: sqlite3.Connection,
                        structure_id: int) -> list[dict[str, Any]]:
        from mofsbu.energy.routes import decompositions
        from mofsbu.registry import ReadOnlyRegistry
        try:
            return decompositions(ReadOnlyRegistry(conn=con, store=store), structure_id)
        except Exception:                 # noqa: BLE001 - a panel must still render
            return []

    @app.get("/api/paths/price")
    def price_path_route(
            nodes: str = Query(..., description="the walk: target first, comma separated"),
            via: str = Query("", description="one edge per gap — a reaction id (made "
                                             "from), c<id> (consumed by), or d<part>"),
            medium: str | None = Query(None, description="'model:solvent' (e.g. "
                                                         "alpb:water); omitted = gas"),
            proton_sink: int | None = Query(None, description="a free base that takes each "
                                                              "released proton instead of "
                                                              "water"),
            con: sqlite3.Connection = Con) -> dict[str, Any]:
        """What a whole route costs, node by node, with the target at zero.

        A GET, and the query string is the shareable link: the viewer has no write path
        and a stored path would need one.  Composing the steps is `pathways.route` and
        not this module — it is arithmetic over stored energies, and it is tested.
        """
        from mofsbu._types import MofsbuError
        from mofsbu.pathways.route import price_path
        from mofsbu.registry import ReadOnlyRegistry

        try:
            walk = [int(n) for n in nodes.split(",") if n.strip()]
            edges: list[int | str] = [e.strip() if e.strip()[:1] in ("c", "d") else int(e)
                                      for e in via.split(",") if e.strip()]
        except ValueError as exc:
            raise HTTPException(400, f"malformed path: {exc}") from exc
        try:
            return price_path(ReadOnlyRegistry(conn=con, store=store), walk, edges,
                              solvent=medium or None, proton_sink=proton_sink)
        except MofsbuError as exc:
            raise HTTPException(400, str(exc)) from exc

    @app.get("/api/pricing_options")
    def pricing_options(con: sqlite3.Connection = Con) -> dict[str, Any]:
        """What a route can be priced under here: the media some energy carries a
        correction in, and the free bases a released proton can go to instead of water."""
        from mofsbu.pathways.route import proton_sinks
        from mofsbu.registry import ReadOnlyRegistry

        media = [r[0] for r in con.execute(
            "SELECT DISTINCT m.solvent FROM solvation_corrections sc "
            "JOIN methods m ON m.id = sc.method_id WHERE m.solvent IS NOT NULL "
            "ORDER BY m.solvent")]
        return {"media": media,
                "proton_sinks": proton_sinks(ReadOnlyRegistry(conn=con, store=store))}

    def _species(con: sqlite3.Connection,
                 routes: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
        ids = sorted({int(t["structure_id"]) for r in routes
                      for s in (r.get("steps") or ()) for t in (s.get("terms") or ())})
        if not ids:
            return {}
        marks = ",".join("?" * len(ids))
        rows = con.execute(
            f"SELECT {SPECIES_SELECT} FROM v_structures v WHERE v.id IN ({marks})",
            tuple(ids))
        return {str(r["id"]): dict(r) for r in rows}

    # ── coordinates ──────────────────────────────────────────────────────────
    @app.get("/api/geometries/{geometry_id}/xyz", response_class=PlainTextResponse)
    def geometry_xyz(geometry_id: int, con: sqlite3.Connection = Con) -> PlainTextResponse:
        row = con.execute("SELECT coords_hash FROM geometries WHERE id = ?",
                          (geometry_id,)).fetchone()
        if row is None:
            raise HTTPException(404, f"no geometry {geometry_id}")
        digest = row["coords_hash"]
        try:
            text = store.get_text(digest)
        except (KeyError, ValueError, OSError):
            # a database can outlive its blobs (store pruned, DB copied alone).
            # That is a 404 about a missing document, not a server fault.
            raise HTTPException(404, f"blob {digest} not in store") from None
        return PlainTextResponse(text, media_type="text/plain; charset=utf-8")

    @app.get("/api/structures/{structure_id}/xyz", response_class=PlainTextResponse)
    def structure_xyz(structure_id: int, con: sqlite3.Connection = Con) -> PlainTextResponse:
        """Coordinates alone, for a hover preview — `get_structure` prices every route."""
        rows = con.execute(
            """SELECT g.coords_hash FROM geometries g
               JOIN structures s ON s.id = g.structure_id
               WHERE g.structure_id = ?
               ORDER BY (g.id = s.best_geometry_id) DESC, g.fidelity DESC, g.id ASC""",
            (structure_id,)).fetchall()
        if not rows:
            raise HTTPException(404, f"structure {structure_id} has no geometry")
        for row in rows:
            try:
                return PlainTextResponse(store.get_text(row["coords_hash"]),
                                         media_type="text/plain; charset=utf-8")
            except (KeyError, ValueError, OSError):
                continue                  # the row outlived its blob; try the next rung
        raise HTTPException(404, f"structure {structure_id}: no geometry blob is in the store")

    # ── run spec (copy-paste) ────────────────────────────────────────────────
    @app.get("/api/structures/{structure_id}/spec")
    def get_spec(structure_id: int, geometry_id: int | None = None,
                 con: sqlite3.Connection = Con) -> JSONResponse:
        row = con.execute(
            "SELECT id, l0_composition, l1_graph_hash, l2_isomer_tag, display_label,"
            " formula, best_geometry_id FROM v_structures WHERE id = ?",
            (structure_id,)).fetchone()
        if row is None:
            raise HTTPException(404, f"no structure {structure_id}")
        if geometry_id is not None:
            g = con.execute("SELECT id, choice_vector_json, seed, choice_vector_digest"
                            " FROM geometries WHERE id = ? AND structure_id = ?",
                            (geometry_id, structure_id)).fetchone()
            if g is None:
                raise HTTPException(404, f"no geometry {geometry_id} on structure {structure_id}")
        else:
            g = con.execute(
                """SELECT id, choice_vector_json, seed, choice_vector_digest
                   FROM geometries WHERE structure_id = ? AND choice_vector_json IS NOT NULL
                   ORDER BY fidelity DESC, id ASC LIMIT 1""", (structure_id,)).fetchone()
        cv = g["choice_vector_json"] if g is not None else None
        if cv:
            try:
                spec: Any = json.loads(cv)
            except json.JSONDecodeError:
                spec = {"raw_choice_vector": cv}
            if isinstance(spec, dict):
                spec.setdefault("structure_id", row["id"])
                spec.setdefault("geometry_id", g["id"])
                spec.setdefault("seed", g["seed"])
        else:
            # Empty is the expected pre-M5 state, not an error: choice vectors are
            # written by `construct` from M5 onward.
            spec = {
                "note": "no choice vector recorded (pre-M5 structure)",
                "structure_id": row["id"],
                "l0": row["l0_composition"],
                "l1": row["l1_graph_hash"],
                "l2": row["l2_isomer_tag"],
                "display_label": row["display_label"] or row["formula"],
                "geometry_id": g["id"] if g is not None else row["best_geometry_id"],
            }
        return JSONResponse(spec)

    # ── sidebar vocabulary ───────────────────────────────────────────────────
    @app.get("/api/filters")
    def filters(con: sqlite3.Connection = Con) -> dict[str, Any]:
        def split_set(column: str) -> list[str]:
            out: set[str] = set()
            for (raw,) in con.execute(
                    f"SELECT {column} FROM v_structures WHERE {column} IS NOT NULL"):
                out.update(p for p in str(raw).split(",") if p)
            return sorted(out)

        agg = con.execute(
            """SELECT MIN(net_charge) cmin, MAX(net_charge) cmax,
                      MIN(best_energy) emin, MAX(best_energy) emax,
                      MIN(n_metals) mmin, MAX(n_metals) mmax, COUNT(*) n
               FROM v_structures""").fetchone()
        present = [r["max_bridge_class"] for r in con.execute(
            "SELECT DISTINCT max_bridge_class FROM v_structures")]
        inactive = []
        for col, (table, milestone) in RESERVED.items():
            n = con.execute(f"SELECT COUNT(*) FROM {table} WHERE {col} IS NOT NULL").fetchone()[0]
            if not n:
                inactive.append({"column": col, "table": table, "populated_by": milestone})
        return {
            "metals": split_set("metals"),
            "bridge_classes": [b for b in BRIDGE_CLASSES if b in present],
            "fidelities": [r[0] for r in con.execute(
                "SELECT DISTINCT fidelity FROM geometries ORDER BY fidelity")],
            "donor_types": split_set("donor_types"),          # RESERVED M4 → []
            "multiplicities": [r[0] for r in con.execute(
                "SELECT DISTINCT multiplicity FROM v_structures ORDER BY multiplicity")],
            "tags": [r[0] for r in con.execute(
                "SELECT DISTINCT tag FROM structure_tags ORDER BY tag")],
            "charge": {"min": agg["cmin"], "max": agg["cmax"]},
            "energy": {"min": agg["emin"], "max": agg["emax"]},
            "n_metals": {"min": agg["mmin"], "max": agg["mmax"]},
            "n_structures": agg["n"],
            "sortable": sorted(SORTABLE),
            "reserved_inactive": inactive,
        }

    @app.get("/api/build")
    def build() -> dict[str, Any]:
        """Which code is serving this page — version, branch, commit, checkout.

        Served from the app rather than baked into the HTML: the pages are static files,
        so a stamp written into them would say whatever it said when they were written.
        On the app it is a property of the running server, which is what the question
        means.  No database is touched, so it answers before a registry exists.
        """
        from mofsbu.versions import build_info, build_line

        return {**build_info(), "line": build_line()}

    @app.get("/api/meta")
    def meta(con: sqlite3.Connection = Con) -> dict[str, Any]:
        return {
            "db": str(active.path),
            "db_name": active.path.name,
            "store": str(store.root),
            "read_only": True,
            "algo_versions": {r["name"]: r["version"] for r in
                              con.execute("SELECT name, version FROM algo_versions")},
        }

    # ── the pages ────────────────────────────────────────────────────────────
    @app.get("/", response_class=HTMLResponse)
    def index() -> HTMLResponse:
        page = STATIC / "index.html"
        if not page.exists():                       # pragma: no cover - packaging error
            raise HTTPException(500, "index.html missing from mofsbu/ui/static")
        return HTMLResponse(page.read_text(encoding="utf-8"))

    @app.get("/graph", response_class=HTMLResponse)
    def graph() -> HTMLResponse:
        """Walk provenance backwards and draw what each route cost."""
        page = STATIC / "graph.html"
        if not page.exists():                       # pragma: no cover - packaging error
            raise HTTPException(500, "graph.html missing from mofsbu/ui/static")
        return HTMLResponse(page.read_text(encoding="utf-8"))

    # The tab strip and the database picker are the same on all four pages, so they
    # are fetched as files rather than pasted into each one.  Mounted last: a prefix
    # mount would otherwise shadow any later route beginning with /static.
    app.mount("/static", StaticFiles(directory=STATIC), name="static")

    return app
