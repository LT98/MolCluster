# Implementation plan — what is left to build

> **Looking for the map, not the detail?** `CODE_ARCHITECTURE.md` is the quick reference:
> module table, invariants, decision ledger one-liners. This document is the detail behind
> it — remaining milestones, exit gates, open decision gates.

**This file holds only unfinished work.** M0–M5 are done; they and the full changelog live in
[`archive/PLAN_completed.md`](archive/PLAN_completed.md). Things that are *built and behaving
wrongly* are not milestones — they are in [`BUGS.md`](BUGS.md).

**Companion to** [`DESIGN_registry_assembly.md`](DESIGN_registry_assembly.md). That doc says
*what* is being built and *why* (ledger D1–D39). This doc says *what code exists*, *in what
order*, and *what has to be true before the next thing starts*.

**Form:** dependency-ordered milestones, no calendar dates. Each has the modules it lands, an
exit gate (a test that must pass, not a feeling), and an effort size (S ≈ a sitting or two,
M ≈ a week of focused evenings, L ≈ multi-week / headline cost).

## Where the work stands

| | |
|---|---|
| **Done** | M0 rails · M1 descriptors · M2 graph + identity · M3 registry · M3.5 viewer · M4 sites · **M5 assembly** |
| **Partly done** | **M7** screening tier — backends, `MethodSpec`, the reference scheme, the relax runner, the `alpb:water` and `alpb:dmf` media (solvation S1–S3), `price_path`, E1 (with D30's atom links) and the funnel measurement (F0, F1) all shipped; route enumeration and the seams are open, and the regression has a harness with no recorded result |
| **In progress** | **M6** polynuclear nodes — the first milestone that builds a real SBU. S0 closed (D20/D24/D25 called, [B12](archive/BUGS_resolved.md) fixed); the bridge and metal–metal joins are built; `WORKPLAN_M6.md` carries the slice-level detail |
| **Started** | **M7R** refine tier (the first reportable number) — the GPU4PySCF backend (first half of E4), stage 5a and ΔG(T) from MACE Hessians (E3, D38) are built; the spin ladder, E5 and E6 remain |
| **Then** | M8 pathways (the actual contribution) · M9 folded in opportunistically |

```
[M0 · M1 · M2 · M3 · M3.5 · M4 · M5 — done] ─► M6 polynuclear ─────────────────┐
                                                                               ├─► M8 pathways (+E7)
   M7 screen (WORKPLAN_M7, E1, E-MH, E2) ─► M7R refine (E3–E6, GPU4PySCF) ─────┘
```

**Open decision gates:** C2's energy window (blocked on [B9](BUGS_details.md#b9)), C6 and C7 (forced by
M8), C11–C14 (M7), C16–C21 (solvation, partly called), whether xTB stays. See §3. C9, C10 and
C15 are called — D24, D25, D29.

**Energy work follows [`WORKPLAN_energy.md`](WORKPLAN_energy.md).** The builder is a model
generator; MACE relaxes, ranks within an identity, triages routes and accelerates Hessians and
sampling. Reported numbers are stage-5 recipe results (DFT//MACE + SMD + qRRHO, calibrated), so
**M7 produces screening numbers and M7R produces the first reportable ones**; its slice table
maps each E-slice to one of them. Gate E1 (connectivity check after relaxation) comes before any
number is reported. Solvation detail is [`WORKPLAN_solvation.md`](WORKPLAN_solvation.md). The
presentation-level view, with comparisons and benchmarks, is
[`reports/PROJECT_PLAN.md`](reports/PROJECT_PLAN.md).

**Called 2026-09-29; measured 2026-10-02 to 10-05:** MACE-MH-1 is charge- and spin-blind and DFT
prefers MACE-OMOL-0's Ni minima, so MH-1 is selectable only (`mace-mh-1`). **MACE-POLAR-1-L** is
given charge and spin and, as an S → L funnel, costs ~0.8× all-OMOL-0. **Stage 5a (2026-10-22)**
does not separate it from OMOL-0 (mean ΔE 0.080 vs 0.084 eV over 9 species each), so **whether
it becomes the relaxer is still open** and rests on cost; OMOL-0 stays. 5a's finding is
electronic: MACE + DFT single point matches the DFT minimum for the Ni(II) species and misses by
0.08–0.24 eV on the deprotonated bis-THQ species, whose DFT minimum carries ~0.9 unpaired
electrons on Ni (a ligand radical). The DFT backend is **GPU4PySCF**, built (`energy/dft.py`).
Whether xTB stays is reopened. Results in `WORKPLAN_energy.md` §3a.

---

## 0. Ground rules (invariants — true from the first commit, never retrofitted)

These are cheap to hold now and expensive to add later. Every one of them is a test in M0–M3.

1. **One insert path.** Nothing writes to the registry except `registry.api.put_structure` /
   `put_geometry` / `put_reaction`. No script writes a `.xyz` as a primary record. Files are a
   *view*, exported from the registry.
2. **Identity comes only from the typed graph.** No filename, no build order, no SMILES, no
   dict key ever carries meaning. If you can't recover it from `structures` + `geometries`, it
   doesn't exist.
3. **Every number carries `(fidelity, method, algo_version)`.** No bare float is stored anywhere.
   A value without provenance is a bug, not a shortcut.
4. **No `if n_metals == 1` branch, ever** (D12). Mononuclear is N=1 through the general code path.
   A reviewer grepping for `n_metal`/`single_metal` should find nothing but tests.
5. **`construct` is deterministic** given `(choice_vector, seed)` and **emits its choice-vector**
   (D13). Any ambiguity (CN, geometry, protonation, spin) *branches explicitly* — a silent default
   is a bug. There is a test that asserts an ambiguous spec raises rather than defaults.
6. **Algorithm versions live in one file** (`mofsbu/versions.py`). Changing a hash recipe bumps a
   version and marks affected rows stale; it never silently re-labels old records.
7. **A schema file is not a migration.**  `CREATE TABLE IF NOT EXISTS` creates what is
   absent and does NOTHING to a table that already exists, so a column added later is
   silently missing from every database written before it.  `Registry.migrate` therefore
   reconciles: it builds the target schema in memory, adds columns this database lacks,
   and recreates views (a stale `CREATE VIEW IF NOT EXISTS` is never updated).  Additive
   changes are applied; anything destructive is recorded and left alone.  The same rule
   applies one level up to spec files, which are versioned with a migration.
8. **Missing functions get a STUB, never a downgrade.**  When a step needs something that
   does not exist yet, define the call with its real signature and have it raise — do not
   reshape the pipeline around what happens to be implementable today.  The interface is
   the design decision; the body is schedulable work.  Reshaping instead is how the
   protomer enumeration became "deprotonate one, then two" and how pocket selection became
   "take the first one".
   **A stub must fail loudly.**  `raise NotImplementedError("... — needs M5")`, or return a
   value that is visibly a placeholder (`?L2`).  It must never return a plausible default:
   a stub that quietly answers is indistinguishable from a working function until the
   answers are wrong, which is exactly how a registry full of impossible molecules got
   written and believed.
9. **Parallelism is opt-in, and the laptop is the default.**  Nothing spawns worker
   processes unless the machine is explicitly declared a workstation
   (`MOFSBU_PROFILE=workstation`, or `MOFSBU_WORKERS=N`).  The default is one in-process
   worker, so running a build on the laptop cannot swamp it.  Scaling up is a
   configuration change, never a code change.
10. **Two-machine parity.** The L1 key is computed by a path available on *both* machines — the
   canonical certificate is pure Python and depends on no optional native package (D16).
   Nothing that is installed on only one machine may ever produce a key, or the laptop and the
   workstation disagree about identity. The golden-hash test in M2 is what enforces this.
11. **A reported energy is a recipe result.** MACE and MACE+continuum numbers are the screening
   tier: they relax, rank, triage and accelerate, and are never presented as a result. A number
   is at the recipe of its equation's weakest term (`WORKPLAN_energy.md` §0), and a recipe is a
   named, versioned composite — ground rule 3 applied to an equation rather than to one value.

---

## 1. Package map and API surface

This section was originally a contract to code against, written before the code existed. Most
of it now exists, and where the built thing differs from the original sketch, **the code is the
contract** — the sketch is not a target to migrate toward. So §1 is split:

* **§1a** is a map of what is built, verified against the modules. Signatures are exact as of
  the last audit; treat the module as authoritative if they ever disagree again.
* **§1b** is design intent for what is *not* built. Those signatures are still proposals.

Types are indicative throughout (dataclasses, `from __future__ import annotations` everywhere).

---

### 1a. Built — the seams M5–M8 will call

#### `mofsbu/graph/` — the typed molecular graph (identity substrate)

```python
# _types.py
class EdgeType(str, Enum):
    COVALENT = "cov"; DATIVE = "dat"; METAL_METAL = "mm"
class BridgeClass(str, Enum):                 # DERIVED, never stored as an edge (D14)
    NONE; TERMINAL; MU2; MU3; MU_N

@dataclass(frozen=True)
class NodeLabel:
    element: str; formal_charge: int = 0
    oxidation_state: int | None = None        # per-center, D12 — set on metals
    spin_class: str | None = None             # per-center, D12 — e.g. "hs", "ls"
    role: str = "atom"

class TypedGraph:
    def add_atom(self, ...) -> int
    def add_bond(self, i: int, j: int, etype: EdgeType, *, order: float = 1.0) -> None
    def neighbors(self, i, etype: EdgeType | None = None) -> list[int]
    def metals(self) -> list[int]
    def bridging_metals(self, i: int) -> tuple[int, ...]   # µ-ness is COUNTED, not tagged
    def bridge_class(self, i: int) -> BridgeClass
    def ligand_fragments(self) -> list[tuple[int, ...]]
    def net_charge(self) -> int                            # graph-level (D15)
    def localised_charge(self) -> int                      # the per-atom sum, separately
    def subgraph(self, idxs) -> TypedGraph
    def relabel(self, mapping: dict[int, int]) -> TypedGraph
    def permuted(self, seed: int) -> TypedGraph            # the build-order-invariance test
    def to_networkx(self) -> nx.Graph
    def to_json(self) -> bytes / from_json(blob) -> TypedGraph
```

A µ2-carboxylate is **not** a duplicated fragment: its atoms appear once, and its two O atoms
each carry a `DATIVE` edge to a different metal. Nothing tags the pair — `bridge_class` counts
the distinct metals reached (D14).

```python
# canon.py — D16.  Pure Python: no optional native package may produce a key (ground rule 10)
def certificate_digest(g, order=None) -> str      # PRIMARY key producer
def canonical_order(g, *, max_leaves=200_000) -> list[int]   # individualisation-refinement
def canonical_certificate(g) -> Certificate
def canonical_index_map(g) -> dict[int, int]
def wl_hash(g, iterations=3) -> str               # fast BUCKET INDEX, not a key
def automorphism_generators(g, ...) / automorphism_group(g, ...) / atom_orbits(g)
def is_isomorphic(a, b) -> bool                   # certificate compare
def vf2_isomorphic(a, b) -> bool                  # collision resolver ONLY

# from_mol.py — the molecular input path
def from_rdkit(mol, ...) -> TypedGraph
def from_smiles(...) -> TypedGraph
def mol_from_smiles(smiles, *, embed=False, seed=0xC0FFEE) -> Chem.Mol
```

There is **no `nauty_canon`**, and `pynauty` is imported nowhere — dropped with D16.

#### `mofsbu/identity/` — the composite L0–L3 key

```python
def l0_composition(g) -> str            # "Cu2_C8H20O8_q0_s3|Cu:+2/hs,Cu:+2/hs"
def l1_graph_hash(g) -> str             # = certificate_digest(g); version ALGO_VERSIONS['l1_certificate']
def wl_index(g) -> str                  # the bucket, stored in its own column
def block_id(l0, l1, l2=L2_UNSET, l3=L3_UNSET) -> str
def identity(g, *, geom=None) -> dict[str, str]
def hill_formula(counts: dict[str, int]) -> str
```

`l2_isomer_tag` / `l3_conformer_id` exist with their final signatures and return the unset
placeholder — see §1b.

#### `mofsbu/registry/` — SQLite + content-addressed blobs

```python
class BlobStore:
    def __init__(self, root: str | Path)
    def put(self, data: bytes) -> str            # sha256 hex; store/ab/cdef….bin
    def put_text(self, text: str) -> str
    def get(self, digest) -> bytes / get_text(digest) -> str
    def path(self, digest) -> Path / has(digest) -> bool

class Registry:                                   # context manager; owns conn + migrations
    def __init__(self, db_path, store: BlobStore | None = None, ...)
    def migrate(self, note: str = "") -> None     # additive reconcile; a schema file is not a migration
    def record_algo_versions(self) / stale_algo_versions() -> dict[str, tuple[str, str]]
    def count(self, table: str) -> int
```

`api.py` is the **only write surface** (ground rule 1). It returns a `Put` NamedTuple, not a
bare id, because "was this newly inserted or recognised under D2" is the answer most callers
need:

```python
def put_structure(reg, g, *, l2=None, provenance: Provenance | None = None, tags=()) -> Put
def put_geometry(reg, structure_id, xyz_text: str, *, fidelity: Fidelity, method: MethodSpec,
                 energy=None, converged=None, relaxed_from=None,
                 choice_vector=None, seed=None, qc=None) -> Put
def put_reaction(reg, product_id: int, prov: Provenance) -> int   # ONE provenance object
def put_sites(reg, structure_id, sites, *, algo="perception/1", ...) # written ONCE per structure
def put_site_state(reg, structure_id, geometry_id, states, ...)     # per geometry
def get_structure(reg, ref: int | str) -> sqlite3.Row               # id or block_id
def get_graph(reg, structure_id) -> TypedGraph
def get_sites(reg, sid) / get_site_state(reg, sid, ...) / canonical_map(reg, sid)
def best_geometry(reg, structure_id, min_fidelity=None) -> sqlite3.Row | None
def catalog_drift(reg, structure_id, sites) -> list[str]            # the D15 guard
def set_hidden(reg, structure_id, hidden=True, ...)                 # hide IS the delete
def incoming_routes(reg, structure_id) -> list[dict]
def display_label(g, aliases=None) -> str                           # derived, never a lookup key
def export_xyz(reg, geometry_id, path) -> Path                      # files are a VIEW
def find(reg, *, l0=None, l1=None, formula_like=None, metal=None, n_metals=None, charge=None,
         max_bridge_class=None, has_metal_metal=None, min_fidelity=None, has_route=None,
         tag=None, fragment_l1=None, fragment_formula=None,
         sort="id", order="asc", limit=100, offset=0) -> list[sqlite3.Row]
```

`put_structure` is **idempotent** on `(L0, L1, L2)`: the same key returns the existing id and
adds a provenance edge. That single property is what makes "one node, two build routes" real.

Rows come back as `sqlite3.Row`, not as typed record objects — there is no `StructureRecord` or
`GeometryRecord`.

#### `mofsbu/sites/` — perceive once, refresh accessibility

```python
# perception.py — takes an RDKit mol, NOT a graph
@dataclass(frozen=True)
class DonorSite: ...
def find_donor_sites(mol) -> list[DonorSite]
def deprotonate(mol, sites) -> tuple[Chem.Mol, list[DonorSite]]     # (was sketched as `activate`)
LABILE_DONOR_PATTERNS / DELOCALISED_GROUPS                          # group-level typing (D15)

# frames.py — D13
class LiveDOF(str, Enum): TORSION_LIVE; TORSION_FREE
class BindingMode(str, Enum): MONODENTATE; CHELATE; BRIDGE_*; ...
@dataclass(frozen=True)
class SiteFrame: ...
def site_frame(mol, donor_idx, donor_type, conf=None, ...) -> SiteFrame
def live_dof(donor_type) -> LiveDOF
def binding_modes(donor_type) -> tuple[BindingMode, ...]
def torsion_wells(donor_type, mode=BindingMode.MONODENTATE) -> tuple[float, ...]

# model.py — the pocket layer M5 needs
@dataclass
class Site: ...                                   # DONOR or VACANCY
def perceive(mol, *, with_frames=True) -> list[Site]
def vacancy_sites(metal_idx, origin, directions) -> list[Site]
@dataclass
class Pocket: ...
def chelate_pockets(...) / find_pockets(...) / find_pocket(mol, sites, **predicate)
def shifting_pocket_donors(mol, sites) -> frozenset[int]

# state.py — NEVER perceives (there is a test counting calls)
class SiteStatus(str, Enum): OPEN; OCCUPIED; BLOCKED
@dataclass
class SiteState: ...
def refresh_state(...) -> list[SiteState]
def buried_volume(coords, site, *, radius=3.5, ...) -> float

# inherit.py — M5 consumes this
def inherit_sites(parent_sites, atom_map: AtomMap, ...) -> list[Site]
def merge_inherited(*groups) -> list[Site]

# protomers.py — protonation as an enumerated branch, not a default
@dataclass
class Protomer: ...
def enumerate_protomers(...) / labile_sites(mol, donor_type=None) / configuration_key(...)
```

#### `mofsbu/descriptors/` — the shared lookup substrate

TSV-backed (C8 resolved), loaded through functions rather than exposed as module-level dicts,
so a missing row raises `UnknownDescriptor` at the point of use:

```python
@dataclass(frozen=True)
class DonorDescriptor: donor_type; pka; pka_sigma; hsab; ... ; source; source_version
@dataclass(frozen=True)
class MetalDescriptor: symbol; charge; ionic_radius; hsab; preferred_cn; d_electrons; ...
def donor_table(path=None) -> dict[str, DonorDescriptor]        # data/reference/donor_descriptors.tsv
def metal_table(path=None) -> dict[tuple[str, int], MetalDescriptor]
def donor(donor_type) -> DonorDescriptor                        # raises UnknownDescriptor
def metal(symbol, charge) -> MetalDescriptor
def known_donor_types() / known_ions() / sync_to_registry(reg, ...)

# ease.py — D18
@dataclass(frozen=True)
class EaseRecord: components: dict[str, float]; scalar; fidelity; confidence; provisional; method
def activation_ease(site, *, partner=None, conditions=None, state=None) -> EaseRecord
def deprotonation_energy(backend, symbols, positions, ...) -> float    # the charge-aware rung
def hsab_match(donor, metal) -> float                                  # RAISES — C7 open
```

#### `mofsbu/geometry/` — local geometries, the placer, QC

There is **no `local.py`** and no `templates.py`; `site_vectors` lives in `placer.py`.

```python
# placer.py
def site_vectors(geometry: str, n: int, d: float = 2.05) -> np.ndarray
GEOMETRIES: dict[str, dict[int, str]]             # CN -> local geometry; CN=5 fixed
@dataclass
class LigandPlacement: ...                        # incl. azimuth_step / oop_step = the replay coords
@dataclass
class PlacementResult: ...
def place_mononuclear(...) -> PlacementResult     # fills ONE coordination sphere in one shot
def to_rdkit(metal, ligands, result, ...)

# distances.py — M–L target distance is a property of the PAIR
def metal_donor_distance(metal, donor_element, ...) -> Distance
def base_distance(metal) -> float

# qc.py
def check_clashes(symbols, coords, bonded, ...) -> list[Clash]
def check_metal_bonds(coords, metal_idx, donor_idxs, ...) -> list[BadBond]
def qc(symbols, coords, bonded, ...) -> QCReport

# embed.py
def embed_molecule(mol, *, seed=0xC0FFEE, relax=True) -> Chem.Mol
def embed_with_report(...) / coordinates(mol) / set_coordinates(mol, coords) / to_xyz(mol, comment="")
```

#### `mofsbu/energy/` — backends behind one protocol

```python
class Fidelity(IntEnum):
    HEURISTIC = -1      # ease only; put_geometry REFUSES it (D18)
    RAW = 0; FF = 1; ML = 2; XTB = 3; DFT = 4

@dataclass(frozen=True)
class MethodSpec:
    code; version; method; solvent; charge; multiplicity; extras

class EnergyBackend(Protocol):
    def single_point(...) -> EnergyResult
    def relax(...) -> RelaxResult
class NullBackend / XTBBackend / MACEBackend (MP-0) / MACEOmolBackend (OMOL-0)
#   charge_aware / spin_aware are CLASS ATTRIBUTES — "does this model see charge?" in one place

def backend_for(fidelity, *, ml_model=None, ...) -> EnergyBackend
def get_backend(name, **kw) / available_backends() -> dict[str, bool]
def high_spin_multiplicity(symbol, charge) -> int
def spin_class_multiplicity(...) / combined_multiplicity(...) / check_spin(...)

# relax.py
def relax_geometry(coords, symbols, *, charge, multiplicity, ...) -> ...
def single_point(...) / available_modes(ml_model=None) / mode_status(ml_model=None)

# reference.py — REFUSES bad subtractions (D17)
def reaction_terms(reg, reaction_id) -> tuple[Term, ...]
def check_balance(reg, reaction_id) -> BalanceReport
def check_reference_quality(reg, reaction_id, ...) -> ReferenceQuality
def reaction_balanced_energy(reg, ...) -> ReactionEnergy      # strict=False to reproduce legacy
def store_reaction_energy(...) / put_balanced_reaction(...)
#   charge_separation blocks in gas, is a caveat in a continuum; solvent='alpb:water' is met by
#   energies computed in it or by stored corrections, never both (C16–C18)

# solvation.py — the screening continuum (C17): xTB gas + ALPB on the SAME geometry
def correct(reg, geometry_id, medium) -> ...         # writes through registry.put_solvation_correction

# routes.py — prices one edge for a reader; a refusal is data.  decompositions() is `inferred`
# protons.py — protomer pairs linked by AH + n H2O -> A(n-) + n H3O+ (the isodesmic edges)
```

`pathways/route.py` composes priced edges into a route (`price_path`: running sum, pivots,
`basis`, net-equation quality, `proton_sink` per D28). It does not search, score or rank.

#### The run layer, and `scripts/`

`spec.py` (`BuildSpec`, versioned + migrated, currently v8) is the input; `runner.plan` writes
tasks and `runner.work` drains them; `registry/jobs.py` is the queue. `naming.py` derives labels
from retrieved rows and is never an input to retrieval.

There is **no unified `mofsbu` CLI with subcommands.** `pyproject.toml` declares one console
script, `mofsbu-ui`. Everything else is a standalone file under `scripts/`: `build.py`,
`run_spec.py`, `verify_registry.py`, `regress_m7.py`, `seed_demo_registry.py`,
`build_metal_descriptors.py`, `check_cases.py`, `regen_golden.py`, `viewer.py`, `check.sh`,
`solvate.py`, `link_protomers.py`, `build_zn_thq.py`, `callgraph.py`.
Those scripts contain no logic — they parse args and call the package. Consolidating them behind
one entry point is M9, not a thing that already happened.

---

### 1b. Design intent — not built, signatures still proposals

Do not code against these as though they were real; each currently raises. `NotBuiltYet`
(a `NotImplementedError` subclass) means *missing body*; `EnergyBackendUnavailable` means
*missing install*. Never collapse the two (ground rule 8).

*Built since this list was written, and removed from it:* `l2_isomer_tag` / `l3_conformer_id`
(`identity/isomers.py`, `identity/conformers.py`), `assembly/choice.py`, `assembly/construct.py`,
and every join in `assembly/join.py` including `Bridge` and `MetalMetal` — see
`CODE_ARCHITECTURE.md` §2.

```python
# geometry/placer.py — reconciliation (S3) -> M6.  SIGNATURES NOW IN THE CODE, bodies raise.
@dataclass                    # element is NOT always a metal: a bridging atom is a centre (§4)
class Center: element; cn; local_geometry; charge=0; oxidation_state=None; spin_class=None
@dataclass
class InterCentreConstraint:                                   # note the British spelling
    centres; mm_distance; mm_lo; mm_hi; bridge_bite_deg; metal_metal_bond   # the last = C10
    def window(self, *, tol=0.15) -> tuple[float, float] | None
def place_multicentre(centers, joins, constraints, *, seed=0) -> PlacementResult
#   `joins` is still UNTYPED.  WORKPLAN_M6 §7 lists `Join` as named-but-undefined, and what
#   the placer receives from the join path is S3's call — so it stays undefined, not guessed.
# geometry/qc.py — S6, in BadBond's shape one level up
class BadIntercentre(NamedTuple): centres; distance; target; tol; symbols; source
def check_intercentre(coords, constraints, *, metal_idxs, symbols=None) -> list[BadIntercentre]
# multi-metal `to_rdkit` is S7 and is a WIDENING of the existing one, not a second function

# geometry/templates.py — NOT WRITTEN.  M6's declared plan B (see §4)
def node_template(name) -> TemplateNode          # "cu_paddlewheel", "fe3_mu3_oxo", "zn4o"
def graft(template, joins, *, seed) -> PlacementResult

# pathways/ — M7 (WORKPLAN_M7 S2–S4): the seams and route enumeration, naive policies only
def policy_for(kind, name) -> Policy                        # pathways/policy.py; raises listing known names
def routes_to(reg, structure_id, *, max_depth, route_filter="all") -> list[Route]   # route.py
def route_energies(reg, route, *, fidelity, step_filter="all", ranking="none")      # evaluate.py

# energy/ — M7 and M7R (WORKPLAN_energy §5)
def connectivity_check(symbols, coords, graph) -> ConnectivityReport   # E1; mismatch -> connectivity_changed
class MACEMHBackend(MACEBackend): head: str; charge_aware: bool         # E-MH; head is in the MethodSpec
class DFTBackend: single_point / relax / hessian                        # E4, GPU4PySCF; fills Fidelity.DFT
def free_energy(spectrum, T, multiplicity) -> FreeEnergy               # E3, built (D38); thermo.py
def escalation_set(reg, routes, k=3) -> EscalationSet                   # E5, energy/escalate.py
def speciation(reg, species, conditions) -> Speciation                  # E7

# pathways/ — M8
@dataclass
class ProxyRecord: concurrent_bond_changes; exchange_lability; coulomb_penalty; bep_estimate; ...
def barrier_proxy(reg, reaction) -> ProxyRecord
def score_path(reg, reaction_ids) -> PathScore   # max_barrier, cumulative_dG, sink_flag, sink_node
def compare_paths(reg, paths) -> PathComparison
def enumerate_paths(reg, target_id, reagent_pool, *, max_steps=6) -> list[list[int]]
```

---

## 2. Remaining milestones

*(M5 met its exit gate and its bookkeeping landed at M6/S0 — moved to
[`archive/PLAN_completed.md`](archive/PLAN_completed.md), which also carries the four things it
handed forward. Two of them, the reserved-vertex placer call and the enumerator's symmetry
collapse, are M6's.)*

### M6 — Polynuclear nodes, emerging from joins · **L**

**The framing changed before any of it was built, and the measurements are in
[`WORKPLAN_M6.md`](WORKPLAN_M6.md).** This section described M6 as generalising the placer to
"coordination centers + inter-center constraints" and called it the headline engineering cost.
It is not where the cost is. A Cu paddlewheel builds QC-clean from machinery that already
exists — well-1 site frames plus `_linalg.kabsch` — and hashes to its M2 fixture at **both L0
and L1**, with no solver anywhere. A polynuclear node is what a sequence of joins *produces*;
M–M distance is an **output to validate**, not an input to impose (**D20**).

**What the battery turned up instead — there are two bridge mechanisms, and only one is
supported:**

* **A — multi-atom bridge** (carboxylate O,O; pyrazolate N,N): two donors, one per metal.
  Geometry comes from the donors' lone-pair axes, and `site_frame(..., well=)` already knows
  both — but `sites.model.perceive` stores only well 0, so the syn-syn bridge that makes
  paddlewheels is unreachable. One branch away.
* **B — single-atom bridge** (µ2-OH, µ3-O, µ4-O): one donor, two to four metals. Not
  expressible at all: a donor with two neighbours has one axis, a bare oxo has none, and
  `GEOMETRIES` has no bent CN-2. The fix is a reframing — **a bridging atom is a centre whose
  vertices are metal positions** — and it lands µ3 and µ4 skeletons on the literature values
  exactly.

**Where they collide is the real work.** In a paddlewheel the bridges alone fix M···M. In an
oxo-centred cluster the central atom fixes it too, and the two disagree — by 0.595 Å for
Fe₃(µ₃-O) and 0.491 Å for Zn₄O. A rigid ligand cannot open its O–C–O the way a real one does,
so this is a measured limitation, reported as strain and closed by relaxation. **This is what
`place_multicentre` is for**, and the reason to keep it: the paddlewheel never needs it, and the
oxo clusters cannot be built without it. It is one scalar per edge, not a general solver.

**Work** — ✅ the lone-pair well as a Kind-B branch, ✅ recorded in the choice vector and
✅ `join`'s `n_metals > 1` guard lifted, which together make a bridged dimer emerge from two
one-contact joins at 2.673 Å. Also built since: `bridge_compatible` / `Bridge` (one ligand
across two metals in one move), bridging atoms as centres (`bridging_metal_positions`), and the
declared nucleus (`metal_metal_compatible` / `MetalMetal`, with `metal_metal_distance`,
which refuses a named motif rather than guessing a bond order). **Still to build:**
reconciliation via `place_multicentre` (S3), `check_intercentre` (S6) and multi-metal
`to_rdkit` (S7). The first two are stubs that raise `NotBuiltYet`; `to_rdkit` still takes one
metal.

**Ground-truth targets:** a battery, not one motif — paddlewheel, under-bridged Cu₂(µ-O₂CH)₂,
its benzoate analogue, a pyrazolate dimer, Cu₂(µ-OH)₂, Fe₃(µ₃-O) in both valence patterns, and
Zn₄O. Between them: both mechanisms, nuclearity 2/3/4, with and without an M–M bond,
carboxylate and not, symmetric and mixed-valence.

**S0 is closed, and the battery's targets are written down before anything builds them.**
`data/reference/node_cases.tsv` holds each cluster's mechanism, local geometry, M···M and the
window it must land in. It is the interface for adding a case — add a row, no code changes —
and `tests/test_m6_battery.py` checks the rows against each other, against the fixture graphs,
and against the code's own `site_vectors`, so a typo in a target is not discovered as a clash
out of a placer that is working correctly. One row carries `blocked_on` rather than numbers —
[B14](BUGS_details.md#b14) for the pyrazolate bridge ([B13](archive/BUGS_resolved.md), the hydroxide
one, is fixed and its row now has targets) — and the blockers themselves are asserted, so the battery cannot claim to be waiting on a defect
that has been fixed. **Its numbers are typical of the named compound class, not a refinement of
a deposited structure**: no CIF was consulted, which is why every row carries a window and why
narrowing one against the CSD is a prerequisite for any quantitative claim it backs.

**Exit gate — the strong one:** the **sequential** route (Cu₂(µ-HCOO) + HCOO) and the
**nucleus-first** route (declare the dimer, add bridges) reach **one** node with **two**
incoming provenance edges. That is M5's "one node, two routes" generalised to polynuclear, and
it is M8's Path A vs Path B made buildable here. Plus: the battery builds QC-clean or is refused
with a stated number; each cluster's M···M is within literature range; a relaxation does not
tear a node apart — judged by E1's `connectivity_changed`, not by eye; and S5's two routes to
the bis-formate dimer (sequential, two-on-one) are enumerated over every construction choice,
each reaching the node in at least one QC-clean variant, with every other variant reported with
its number. *Called 2026-10-08,* replacing "the failed route `Cu(HCOO)₂ + Cu` is refused with
its measurement (1.46 Å)": built from the ground up both routes reach the product, and the
1.46 Å was the *anti* binding the code was limited to before S1 (WORKPLAN_M6 §S5,
[B27](BUGS_details.md#b27)). M6 says which routes *can* reach a node; which is favoured is an energy
question for M7/M8.

**Plan B, declared in advance (see §4):** `geometry/templates.py` — place from a stored
reference node geometry and graft ligands onto it (`ebu_tools_v2.PaddlewheelBuilder` is the
seed). Templates are a *geometry source*, not a second identity path — they enter through the
same API. Trigger date **2026-10-14**, kept because the plan asks for a date rather than a mood,
while recording that the risk it guards has largely retired.

---

### M7 — Route evaluation at the screening tier · **M**

**What M7 is now.** It covers [`WORKPLAN_M7.md`](WORKPLAN_M7.md) (the four named seams, route
enumeration, per-step energies, the archive regression) plus the energy slices that make a
screening number honest: **E1** (connectivity check after relaxation), **E-MH** (the MACE-MH
relaxer and its comparison with MACE-OMOL-0), **E2** (the screening label, the ALPB–GBSA error
bar, `hydration_change`, the pH / water-reference terms and the solvation §3a pricing rules),
and solvation **S0** (ledger calls for C16–C21) and **S7** (the archive's solvation sweep). M7
produces numbers that decide *what escalates*. It produces nothing that is reported: that is
M7R, by ground rule 11.

**Built already** — `energy/backends.py` (xTB via tblite, MACE-MP-0, MACE-OMOL-0, Null) behind one
protocol; a `MethodSpec` on every stored number; the `relaxed_from` fidelity ladder exercised by
a real relax runner; `energy/reference.py`, which **refuses** unbalanced and non-isodesmic
equations (D17) and blocks `charge_separation` in gas; the `alpb:water` medium on stored
energies (solvation S1–S3, written after every run by `finalise_run`); and `pathways/route.py`'s
`price_path`, which composes a route a reader walks. Nothing enumerates routes, and nothing
records a decision about what to compute.

**The regression.** `scripts/regress_m7.py` is the harness, in two stages, and **no result from
either is recorded anywhere.** Stage 1 (`--refs`, minutes, needs tblite) recomputes the four
reference energies the archived Fe(III) run subtracted: a calculator-identity check, not a
ranking check (WORKPLAN_M7 C14). Stage 2 (`--rankings`) needs the archived candidate set
re-derived under a different construction path, and is deferred to M8 (WORKPLAN_M7 S7). The
archived equation needs `strict=False` and carries `isodesmic=False`; the comparison is between
the old number and the new one, not an endorsement of the old scheme.

**Exit gate:**
- E1 in place: a relaxation that forms or breaks a bond is marked `connectivity_changed` and
  excluded from energy selection;
- `routes_to` and `route_energies` return M6's two paddlewheel routes with per-step energies or
  a stated reason per step, and each seam honours an injected restrictive policy (WORKPLAN_M7
  S3–S5);
- every number shown carries the screening label and its ALPB–GBSA spread;
- E-MH recorded in `reports/` with its outcome chosen, and the stage-2 relaxer set accordingly;
- regression stage 1 recorded, both metals (WORKPLAN_M7 S6);
- the xTB decision made (§3).

---

### M7R — Refine and calibrate: the first reportable number · **L**

**What M7R is.** Stage 5 and stage 6 of [`WORKPLAN_energy.md`](WORKPLAN_energy.md): **E3** (MACE
Hessian → `vibrations` and ΔG(T) — built, D38; the task kind and the page are left), **E4** (the GPU4PySCF
`DFTBackend` with the spin and oxidation-state checks — built; the `smd:water` producer and the
spin ladder are left), **E5** (`escalation_set` and the `refine` task kind) and **E6**
(calibration; its pKa and Cu log β benchmark is designed, C22). The escalation unit is the equation, so the two
demo routes escalate as a closed set (~15 species, ~45 DFT jobs).

**Exit gate:**
- ✅ 5a recorded (2026-10-22, `WORKPLAN_energy.md` §3a "Stage 5a"): the stage-2 relaxer's
  geometries against DFT re-optimisation on ~10 species (RMSD, and ΔE of the single point at the
  relaxer geometry minus the DFT minimum; proposal < 0.05 eV mean). Outcome: 0.084 eV (OMOL-0),
  0.080 eV (POLAR-L) — within the proposal for the Ni(II) species, not for the ligand-oxidised
  ones;
- the two demo routes refined end to end, every term at one recipe (DFT//MACE + SMD +
  qRRHO(MACE)), with the refusal codes (`not_a_minimum`, `oxidation_state_mismatch`) exercised;
- the E6 calibration fit on the pKa and log β set (acetic acid, phenol, catechol, H₂O/H₃O⁺;
  Ni(II)–acetate, –Cl⁻ and the first hydrolysis), its slope, intercept and scatter recorded in
  `reports/` as the reported uncertainty.

M7R's exit is the first time the project may print an energy as a result.

---

### M8 — Reactions + pathways (the actual contribution) · **L**

**Part of the evaluation half landed early.** `pathways/route.py` composes priced edges into a
route: a running sum with the target at zero, a refusal when consecutive steps do not join, and
the shed/unconsumed multisets that say what each number is an energy *of* — with `basis`, the
token that decides when two routes may be compared at all. It is driven by the `/graph` page
(`docs/gui/05_graph.md`) against the preserved Ni/tHQ/Cl/water dataset. It **does not** search,
score or rank, and nothing below is pre-empted: C6 and C7 are still the first calls M8 forces.

**Co-ligand rungs (D26).** A v8 spec builds co-ligand counts within a window of 2 below
saturation and, with `pathways`, steps the co-ligand inside it, so a solvated centre's seeds are
one ladder and solvent loss is an edge. The preserved Ni/tHQ/Cl/water dataset was built from a
v7 spec and does **not** have them. Called: the slice is re-built as v8 at CN `4,6`, window 2
(`data/reference/spec_ni_thq_cl_slice_v8.json`, 3059 tasks), and `MAX_PATHWAY_TASKS` is 4000
so that fits uncut.

**Work** — `pathways/reaction.py`, `proxy.py`, `score.py` (max barrier, cumulative ΔG, rate-limiting step,
**sink detection**), `search.py`, the A-vs-B driver script, a real `Ranking` behind M7's seam 4,
and **E7** — the speciation solver that turns refined route legs into equilibrium constants at a
stated pH and concentration. Route enumeration (`routes_to`) moved to M7. The archive's
rankings re-derivation (WORKPLAN_M7 S7) lands here if anything needs it.

**Decision gates: C6** (barrier-proxy form) and **C7** (partner dependence — factorized vs. stored
matrix). Both are forced here and not before. C6's pivot constraint is already narrowed: a pivot
is never a barrier, and is shown for reference only.

**Exit gate — the first real result, in two tiers** (ground rule 11):
- *Screening (needs M6 + M7):* the Cu paddlewheel **Path A (nucleus-first) vs. Path B
  (sequential)** ordering, and whether it is stable under the cheap proxies — this is what
  decides C6. M6/S5's sequential vs. two-on-one routes to the bis-formate dimer are ranked the
  same way — every construction variant that builds, relaxed in a continuum, E1-clean — since
  M6 only says that both reach the node (WORKPLAN_M6 §S5).
- *Reported (needs M7R):* the same comparison at the refine recipe, with per-step numbers,
  intermediates as first-class registry nodes, calibrated error bars, and a written report in
  `reports/`. Secondary: sink detection reproduces the EDTA sequestration finding from
  `solvation_report.md`, generalized from endpoints to intermediates — a solvation result, so it
  needs the medium (built) and, to be reported, M7R.

---

### M9 — Usability skin · **S** · *fold in opportunistically*

CLI subcommands, a `report` command that renders a structure/pathway summary, optional
`viz.py` (port `ebu_viz.py`), and a notebook-free query helper. Do this in slivers as each
milestone lands, not as a block at the end.

## 3. Open decision gates (placed where code forces them)

| Gate | Milestone | Forced by | What you need in hand to decide |
|---|---|---|---|
| **C2** — L3 thresholds (θ_geom **called**, energy window open) | **M7**, at stage-2 pruning (`WORKPLAN_energy.md` stage 2 proposes 0.25 eV within an identity) | conformer pruning can't run without the window | θ_geom = 0.15 Å, calibrated. The window waits on [B9](BUGS_details.md#b9) — the measurement available today is contaminated by the rigid-core defect — and on the relaxer call, since it is a window in that model's energies |
| **C6** — barrier proxy | **M8**, before the first path score | `PathScore.max_barrier` needs a definition | whether the paddlewheel A-vs-B ordering is stable under the cheap proxies alone |
| **C7** — partner dependence | **M8**, alongside C6 | `ease(site, partner)` is called at query time | how many (site, partner) pairs you actually intend to screen — the factorization only pays off if that number is large |
| **C11–C14** — how a policy is named, what a verdict records, which archived duplicate is the reference, what the calculator check means | **M7**, WORKPLAN_M7 S0 | the first seam | recommendations in `WORKPLAN_M7.md` §7; none has a ledger entry yet |
| **C16–C18** — where a medium is recorded, the ML + xTB composite, charge separation | **M7**, solvation S0 | already built provisionally (S1–S3) | nothing new — the calls are bookkeeping for code that exists |
| **C19–C21** — explicit shells, their count, the proton reference | **M7** (the E2 pricing rules) and after **M7R** (shells, S4–S6) | E2; then S4 | partly called 2026-09-28 (`WORKPLAN_solvation.md` §3a); the stopping tolerance for frozen clusters is S5's |
| **Does xTB stay** | **M7**, before E2 fixes the screening error bar | E2 computes the ALPB–GBSA spread | `WORKPLAN_energy.md` §3a — xTB is the only screening-rung continuum, so dropping it removes C17's composite; recommendation: keep it narrowly |
| **E-MH outcome** — which model relaxes, which evaluates | **M7** | stage 2 of every run | the study is done: MH-1 is out (charge- and spin-blind); POLAR-1-L and OMOL-0 are not separated by stage 5a, so the call rests on cost. OMOL-0 stays until it is made |

*Resolved: C1 → D10 · C4 → D12 · C5 → D18 · C8 → curated tables · C9 → D24 (multiplicity is
stated, because coupling is not derivable) · C10 → D25 (an M–M edge is declared, never inferred
from distance) · C15 → D29 (a `place` edge cites nothing).*

*Called 2026-09-29 by the user, without a D-number:* the DFT backend is GPU4PySCF (built); M7
and M7R are separate milestones. The same call moved relaxation to MACE-MH; the E-MH study then
ruled MH-1 out as the relaxer.

**D-numbers.** Three plans say "D-TBD" or "next free" (WORKPLAN_M7's C11–C14, the solvation and
energy workplans). Numbers are taken in merge order from **D30**; a plan never reserves one in
advance, because two branches reserving the same number is how the ledger collides.

One further call was open and is **not** a milestone gate — the L2 backfill-versus-version
decision ([B2](BUGS_details.md#b2)). Called as **D22** (no backfill in either direction) and closed
by **D32**: every path tags, and registries written before `iso2` are regenerated.

Rule for all of them: when a gate is called, **write the resolution into the design doc's
Decision Ledger with a new D-number and a changelog line**, then code against it. A gate
resolved only in your head is how the two documents drift apart.

---

## 4. Risk register and the escape hatches

| Risk | Signal it's happening | Escape hatch |
|---|---|---|
| **M6 overruns** | the battery still will not build | switch to `geometry/templates.py` (grafting onto stored reference nodes). **Trigger: 2026-10-14** — written down at M6's start, as this row asks. Largely retired in advance: the paddlewheel builds QC-clean at 2.673 Å from existing machinery, so the constrained placer this hatch was written against is not on the critical path. What remains is reconciling oxo-centred clusters, measured at ~0.5 Å. |
| **Two machines disagree about identity** | a fixture hash differs laptop vs. workstation | already mitigated by ground rule 10 (D16: the certificate is pure Python; no optional native package can produce a key). The golden-hash test in M2 is what catches it — do not skip it. |
| **L3 conformer explosion** | thousands of near-identical rows per (L1, L2) | choice-vector dedup runs *before* geometric clustering; cap conformers per (L1,L2); `TORSION_FREE` sites never branch (that tag is the guard) |
| **A screening number is read as a result** | a MACE+ALPB ΔE quoted beside a pKa or log β | ground rule 11; the recipe label on every number; the rest of the energy risks are `WORKPLAN_energy.md` §6 |
| **M7R stalls on the DFT install** | GPU4PySCF lacks SMD, VV10 or memory for a Ni complex at def2-TZVPD | `WORKPLAN_energy.md` §3a's verification list runs *before* E4 is sized; a missing piece is `EnergyBackendUnavailable`, never a quiet fallback to another level |
| **The relaxer changes under the data** | E-MH adopted and old geometries mixed with new in one equation | a relaxer is part of the `MethodSpec`, so `energy/reference` already refuses the mix; old rows keep their method (D19) |
| **Identity retrofit pressure** | a temptation in M5/M6 to "just add a flag" to L1 | the M2 discrimination table is the contract; changing it means a version bump and a re-hash of the corpus, which is exactly the cost that should make you think twice |
| **Scope creep into periodic frameworks** | topology/net questions start appearing in tickets | out of scope for v1 (design §11) — record them as future work; MOFid/MOFkey is the reference oracle when you get there |

---

## 5. What the tool can do after each remaining milestone

| After | You can… |
|---|---|
| *(today)* | store, dedupe, query and **see** every structure built; ask a stored structure what sites it has, which are open, and which are worth spending QM on; build a mononuclear structure from stored blocks and rebuild it exactly from its provenance (M5) |
| M6 | build real SBUs — paddlewheels, µ₃-oxo trimers, Zn₄O — not just mononuclear nodes, and see, for every construction choice of a formation route, whether it reaches the node or is refused with its number |
| M7 | ask what a whole **route** costs at the screening tier, in a stated medium and with an error bar — with the decision points for spending QM selectively in place, and every one of them still answering "compute it" |
| M7R | report a route's energy as a result: DFT//MACE + SMD + qRRHO, calibrated against pKa and log β, with the calibration scatter as its error bar |
| M8 | compare two synthesis routes to the same product and say which is more viable, and why — and at a stated pH and concentration, what fraction of the metal is in each form |

---

## 6. Test strategy (what "done" means, per layer)

**Fixture set.** Hand-written typed graphs live in `mofsbu/examples.py`, not `tests/fixtures/`,
so scripts, notebooks and the demo registry all draw on the same ones. `examples.ALL` currently
holds **17**: water, formate, formic acid, BTC (both protonation states), Cu paddlewheel,
Fe₃-µ₃-oxo in two valence patterns, **Zn₄O**, the Zn₂ bridged/chelated discrimination pair, the
Pt(NH₃)₂Cl₂ build-order pair, Fe hexaaqua high/low spin, and the cyclohexane / two-cyclopropanes
1-WL collision. Parameterised families (`paddlewheel`, `hexaaqua`, `aqua_carboxylate`,
`bipyridine`, `metal_bipy`) sit alongside them.

**What this list still does not have:** mononuclear Zn/BDC, BDC, bipy as a `TypedGraph`, EDTA,
anthrarufin, and the cis/trans anthrarufin–Cu pair. None of them are M6 targets — M6's are
`data/reference/node_cases.tsv` and the fixtures it names, all of which exist.

Four kinds of test, each with a job:

- **Invariance/property tests** — atom-order shuffles, insert idempotency, `construct` determinism.
  These guard the ground rules in §0 and are the ones that catch silent identity corruption.
- **Discrimination tests** — pairs that *must* differ, and pairs that *must not*, at each of L0/L1/L2/L3.
  Write them as one table so the identity boundaries are readable in one place.
- **Golden/regression tests** — the WL hashes of the fixture set (two-machine parity); the
  archived Ni/Fe/BTC + solvation numbers as `tests/test_energy_cases.py` (M7, WORKPLAN_M7 S1);
  and the E6 calibration fit, the only check against experiment (M7R).
- **Negative tests** — ambiguous spec raises instead of defaulting; a bad geometry is rejected by QC
  rather than silently stored; a version bump marks rows stale rather than re-labelling them; and
  the energy refusals — `connectivity_changed`, `not_a_minimum`, `oxidation_state_mismatch`, a
  mixed medium inside one equation, pricing with no solvated root.

Not aiming for coverage percentages. Aiming for: **every claim in the design doc's ledger has a test
that would fail if the claim stopped being true.**

---

## 7. What to do next, concretely

1. **D31 (D11's connectivity half) — single-piece filing merged (#65); separations wait for the
   second-shell probe.** A connectivity-changed relaxation that stays one piece is filed under
   the species it became (`assembly/derive.py`), by new relax tasks on their own (indexed,
   rev 69). Left: the separations, held back until the second-shell probe decides each one: held in the second shell → an outer-sphere adduct (C19 shell record); leaving →
   labelled unstable, locked away. Broken skeletons stay refused.
   **Called 2026-11-11: registries built before #69 are regenerated, not repaired**, so
   `scripts/file_derived_species.py --apply` is not run on them. On `THQ_run`, 45% of the 4511
   connectivity-changed relaxations started with a metal–H contact under 1.6 Å (median 1.01 Å),
   against 1% of unchanged ones: the derived species there are mostly construction artefacts.
   The copy counts #65 measured (4036 / 5892 `salt_study_k1`, 3122 / 4511 `THQ_run`) describe
   that pre-#69 data, not what a regenerated registry will show.
2. **What the funnel measurement left (rev 87, `WORKPLAN_energy.md` §3a).** Duplicate-stopping
   was measured and not built. Open for the user: (a) whether neutral C–OH donors (protonated
   peri-OH, formic acid) are enumerated on M(II) at all — 37 % of Cu–O breaks in the capture
   undo exactly that bond; (b) whether κ²-nitrate is missing from the enumeration; (c) whether
   a relaxation whose bonding changes stops early (right 128 of 137 times on the capture, 54 %
   of single-precision steps) instead of being finished and filed under D31.
3. **The spin ladder and the oxidation-state check on the redox-active species (E4).** Stage 5a
   is done (2026-10-22, `WORKPLAN_energy.md` §3a): the four deprotonated bis-THQ species carry
   ~0.9 unpaired electrons on Ni at their DFT minimum, not the ~1.8 of a Ni(II) triplet. Before
   any of them is priced at the refine tier: the next multiplicity (singlet / broken symmetry)
   for each, and `check_oxidation_state` wired so they are refused rather than mislabelled. The
   relaxer call (POLAR-L vs OMOL-0) is no longer waiting on 5a; it is a cost call.
4. **Decide whether xTB stays** before E2 fixes the screening error bar on it.
5. **Record M7's regression stage 1** — `python scripts/regress_m7.py --refs --json …`, minutes
   on a machine with tblite — and make the C11–C14 / C16–C18 ledger calls (bookkeeping).
6. **Work M6 in `WORKPLAN_M6.md`'s order — less critical (called 2026-10-02).** What remains is
   reconciliation (`place_multicentre`) and `check_intercentre`, both stubs, plus widening
   `to_rdkit` past one metal. They serve M6's oxo-centred clusters (Fe₃O, Zn₄O); the paddlewheel
   M7 needs builds without them (D20). The plan-B trigger is **2026-10-14** (§4).
7. **L2 follow-ups (D32, rev 70).** (c) A step aimed at one product isomer joins rigidly onto the parent
   rung, so it can clash where `place` searched the whole sphere (measured: one Ni–catechol
   step, 0.31 Å over). Under a relaxing run mode the relaxation decides; under `construct` it
   is a QC rejection. (d) B10's Δ/Λ check now covers cis-bis-chelates and the tetrahedral
   `P`/`M` twist too. (e) **Run size.**
   One sphere per isomer multiplies a run: Cu + anthrarufin + acetate/EDA/NH₃ at CN 4–6 plans
   61,573 tasks (10,004 at placement 5), CN 4+5 39,150, CN 4 alone 5,762; EDTA κ≤6 on top
   plans 813,323. Square-pyramidal spheres dominate. A spec needs a way to keep isomers that
   matter downstream (D10) without enumerating every one, or a run is scoped by CN. Every
   `grow` stores a new geometry and relaxation is deduplicated per starting geometry, so
   each step is also a relaxation (Cu–ATF solvothermal spec: 38,320 relaxations without
   pathways, up to 105,738 with). Open call: relax a step's product only when it is a new
   structure, or keep it as a second starting point for the same species.

### Less critical — triaged 2026-10-02

*Backlog, not scheduled.* Each is small and needs a yes or no before it is done; none blocks M7.

- Ledger calls for C11–C14 (`WORKPLAN_M7.md` §7) and C16–C18 (built provisionally), from D30.
- C19–C21 leftovers: the frozen-cluster stopping tolerance (solvation S5), and S per solvent.
- The water-activity constant: RT ln 55.5 (`WORKPLAN_energy.md`) vs RT ln 55.3
  (`WORKPLAN_solvation.md` C21) — one value, both docs.
- `WORKPLAN_solvation.md` §4: state that S4–S6 wait for E6, as `WORKPLAN_energy.md` §5 does.
- `WORKPLAN_M7.md` §10: the M7 resize is done; correct the rest after the ledger calls.
- **`OVERVIEW.md` for the other nine packages**, `registry` and `assembly` first. Generated
  tables are free; each hand-written top needs the package read.
- Open bugs: none blocks M7 or M7R. **B9 stays in the backlog** (called 2026-10-02); C2's energy
  window is tracked in §3 on its own.

### To source — literature, not code

- The experimental pKa₁ of tHQ. Stage 6 needs it before the free-ligand row can calibrate
  (`WORKPLAN_energy.md` "Why now"); the analogue 2,5-dihydroxy-1,4-benzoquinone is 2.95 / 5.25.
- The variational cluster-continuum reference (Pliego & Riveros), cited in
  `WORKPLAN_solvation.md` §3a item 6 as "to be checked".

### Reminders — done when their trigger lands, not before

- `docs/gui/05_graph.md`'s pivot text — when C6's reference-intermediate labelling ships.
