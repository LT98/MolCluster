# Code architecture — the quick reference

**This file is the map.** Read it first; go elsewhere when you need to know *why*.

| Document | Holds |
|---|---|
| `PLAN_implementation.md` | what is **left to build** — remaining milestones, exit gates, open decision gates |
| `DESIGN_registry_assembly.md` | the **reasoning** — decision ledger, subsystems, open checkpoints |
| `BUGS.md` | what is **built and behaving wrongly**: a checklist, one line per bug, details in `BUGS_details.md`. New bugs are GitHub issues labelled `bug` |
| `archive/` | finished milestones, resolved bugs, and the full changelogs |

Rule for keeping this file useful: if something here needs a paragraph, it belongs in one of
the others with a pointer from here. Rule for keeping the set useful: an item leaves the active
document the moment it is done — it moves to `archive/`, it is not struck through in place.

---

## 1. The shape of the system, in one paragraph

A **build spec** (serialisable) is turned into **tasks** by `runner.plan`; a worker executes
them via `runner.work`. Executing a task means: enumerate protomers → perceive donor sites →
place ligands around a metal → extract a **typed graph** → hash it into a **composite
identity** → store the structure once, its geometries many times. Energies attach to
geometries, never to structures. Sites attach to structures once (`site_catalog`) and to each
geometry separately (`site_state`). Everything a number came from — code, version, method,
charge, spin — travels with it in a `methods` row.

---

## 2. Module map

| Path | Purpose | State |
|---|---|---|
| `_types.py` | `Fidelity` ladder, `MethodSpec`, exception hierarchy | ✅ |
| `spec.py` | `BuildSpec` — a run is DATA. Versioned + migrated (v14). Counts accept ranges (`"1~3"`), expanded at construction. `routes` (`RouteSpec`) are explicit label-addressed construction routes, one `route` task per variant of the route's `vary` (construction choices enumerated, not pinned); `relax_fmax` / `relax_steps` set relax convergence (None = relax defaults, 0.05 eV/Å, D35); `relax_dtype` sets MACE's precision (single with a double finish by default, D37) | ✅ |
| `runner.py` | `enumerate_plan` enumerates, `plan` writes tasks, `work` executes them. The two never assume one process | ✅ |
| ↳ `execute_run` | the only place the worker pool is built — CLI and page share it. `plan_workers` divides the declared workers between the build queue and the relax queue (spawn, never fork: CUDA) | ✅ |
| ↳ `estimate` | the same enumeration with no registry — what the builder page shows before you submit | ✅ |
| ↳ `grow` tasks | `spec.pathways`: the rung below each product, and the `join` between them. Under `co_ligand_counts: range` (D26) a co-ligand is a step too (reagent = the `co_ligand` task's free species) and no rung leaves more than `co_ligand_window` vertices empty, so a metal/CN's seeds form one ladder rooted at the lowest in-window co-ligand state — never the bare metal. `MAX_PATHWAY_TASKS` cuts the walk and reports the uncapped size | ✅ |
| `config.py` | Data root, machine profile, device, ML model, memory floors — all **declared, never detected** | ✅ |
| `headroom.py` | `shortfall(gpu=)`: free RAM / device memory against the declared floors, asked by `runner.work` before every claim; a shortfall leaves the task pending | ✅ |
| `versions.py` | `ALGO_VERSIONS` — pinned recipe versions (ground rule 6) | ✅ |
| **graph/** | | |
| `graph/_types.py` | `TypedGraph`, `NodeLabel`, `EdgeType{COVALENT,DATIVE,METAL_METAL}` | ✅ |
| `graph/canon.py` | Canonical certificate (individualisation-refinement) + WL bucket index | ✅ |
| `graph/from_mol.py` | RDKit mol → typed graph. The molecular input path | ✅ |
| **identity/** | | |
| `identity/keys.py` | L0 composition, L1 certificate hash, `block_id` | ✅ |
| ↳ `l2_isomer_tag` | cis/trans, fac/mer, Δ/Λ; centres keyed by orbit, donor classes within a ligand compared on their own, `?` when the geometry does not decide (D32) | ✅ *(`identity/isomers.py`; needs a geometry, so `""` without one; every writer passes its coordinates)* |
| ↳ `l3_conformer_id` | choice-vector label + geometric verifier | ✅ *(`identity/conformers.py`; θ_geom = 0.15 Å calibrated, energy window open)* |
| **sites/** | | |
| `sites/perception.py` | Which atoms can bind a metal, and what type of donor they are | ✅ |
| `sites/frames.py` | **A site is a FRAME, not a vector** (D13). `live_dof`, `binding_modes`, `torsion_wells` | ✅ |
| `sites/model.py` | `Site`, `perceive`, `chelate_pockets`, `shifting_pocket_donors` | ✅ |
| `sites/state.py` | Per-geometry `SiteStatus` + occlusion. **Never perceives** | ✅ |
| `sites/inherit.py` | Remap sites through an atom map; frames survive untouched | ✅ *(M5 consumes)* |
| `sites/protomers.py` | Protonation as an enumerated branch, not a default | ✅ |
| **descriptors/** | | |
| `descriptors/tables.py` | Curated donor TSV + generated metal TSV (C8) | ✅ |
| `descriptors/ease.py` | Activation-ease floor (**D18**). Components ▸ scalar | ✅ |
| ↳ `hsab_match` | partner term | 🔴 **stub → C7 open** |
| **geometry/** | | |
| `geometry/placer.py` | `place_mononuclear` — fills ONE coordination sphere in one shot, in one `arrangement` (isomer) of every ligand: `vertex_arrangements` counts them under proper rotations and swaps of identical ligands / interchangeable donors (`donor_classes`), `arrangement_contains` says which product isomers a step from a parent isomer can reach (D32). Takes `reserve=` (which vertices stay open), because a caller that can only say *how many* gets its two vacancies trans. `LigandPlacement.lone_pair` picks which lobe of a monodentate sp2 donor binds (a carboxylate syn or anti to its free O); `torsion_well` / `azimuth_step` / `oop_step` pin the pose instead of searching it — all four reachable from a `place` payload component | ✅ |
| ↳ `cis_vertices` | the mutually-cis vertex set to reserve, **measured** off the polyhedron rather than read from an index convention. `runner._execute_place` reserves one whenever a rung leaves ≥2 vertices open, which is what makes the pathway ladder's co-ligand series connect | ✅ |
| ↳ `bridging_metal_positions` | mechanism B: a bridging ATOM is a centre whose vertices are metal positions. Reads the bonding, not a frame — a lone-pair lobe is the wrong bisector for a bridge | ✅ |
| `geometry/qc.py` | Clash + distance checks; structured report | ✅ |
| `geometry/connectivity.py` | **E1**: `connectivity_check` — graph edges broken past 1.30× their ideal length, non-edges formed inside 1.10× (`geometry.distances` lengths). `put_geometry` stores the verdict on every geometry above RAW (`geometries.connectivity_changed`), and beside it L2's analogue for a relaxation — the tag before and after (`arrangement_changed`, D32); best-geometry and `energy.reference` never select a `1` of either. Judged against the graph through the geometry's own link (D30); a geometry with no link is left NULL with the reason ([B28](archive/BUGS_resolved.md)) | ✅ |
| ↳ `check_intercentre` | compares a node's M···M with its literature window (`node_cases.tsv`). A report on a relaxed node, not a gate on a build (D40) | ✅ |
| `geometry/distances.py` | M–L target distance as a property of the *pair*. `metal_metal_distance` is the M–M half and has **no table behind it**: a named motif is refused, because the element symbols do not carry the bond order | ✅ |
| `geometry/embed.py` | ETKDG + MMFF | ✅ |
| `geometry/_linalg.py` | Pure rotation/alignment math, one copy. **Two rotation forms on purpose** — matrix and Rodrigues are not bit-identical and frames were built with the latter | ✅ |
| **energy/** | *How the pieces below combine — screen, select, refine, calibrate — is [`WORKPLAN_energy.md`](WORKPLAN_energy.md); MACE numbers are the screening tier* | |
| `energy/backends.py` | The registry: a key or a fidelity rung → a backend (`get_backend`, `backend_for`, `ML_BACKENDS`), and the names scripts and tests import, re-exported | ✅ |
| `energy/base.py` | What every backend shares: `EnergyResult`, `RelaxResult`, the `EnergyBackend` protocol, `_Base`, and `optimise` (`lbfgs` for screening; `precon_lbfgs`, double precision only, for the thermo tightening, D39) | ✅ |
| `energy/xtb.py`, `energy/null.py` | GFN2-xTB through tblite (gas and ALPB); the deliberately non-physical test backend | ✅ |
| `energy/mace.py` | MACE-MP-0 / OMOL-0 / MH-1 / POLAR-1 (S/M/L), one shared calculator per process (#104); a loader option is added in one place, `_loader_kwargs` (cuEquivariance kernels, D36). MH's head and POLAR's size are in the `MethodSpec`; every MH head is charge- and spin-blind, POLAR is given both | ✅ |
| `energy/dft.py` | `DFTBackend`: GPU4PySCF, the `Fidelity.DFT` rung — single point, geomeTRIC relax, SMD/PCM, Mulliken spin. `check_oxidation_state` raises `oxidation_state_mismatch`. No Hessian (§3a) | ✅ |
| `energy/relax.py` | `relax_geometry`, `single_point`, `mode_status` | ✅ |
| `energy/thermo.py` | Thermochemistry from a Hessian (D38): Eckart-projected `normal_modes`, `symmetry_number`, and `free_energy(spectrum, T, multiplicity)` — 1 M, rigid rotor, quasi-RRHO. Spectra are stored (`registry.put_vibrations`), G(T) never is; `scripts/thermo.py` produces them | ✅ |
| `energy/reference.py` | **Refuses bad subtractions** (D17). Balance + isodesmic quality. `charge_separation` blocks in gas, is a caveat in a continuum; `solvent='alpb:water'` (or `'alpb:dmf'`, `energy.solvation.MEDIA`) is met by energies computed in it or by stored corrections, never both (C16–C18) Each check has a `*_for_terms` twin so an equation that is not a row is weighed by the same rules | ✅ |
| `energy/routes.py` | Prices one edge **for a reader**: a refusal comes back as data, not as an exception, because a panel listing twelve routes cannot be one raise. `decompositions` answers what a structure could have been made from — arithmetic over the registry, flagged `inferred`, never mixed with what was recorded (C15 → D29) | ✅ |
| `energy/protons.py` | Finds protomer pairs and links them with a balanced `AH + n H2O → A(n−) + n H3O+`. The H₂O/H₃O⁺ couple exists because a bare proton has no electrons to price; these are the **only isodesmic edges in the project** | ✅ |
| **assembly/** | | |
| `assembly/join.py` | `BuildingBlock`, `open_sites`, `compatible`/`chelate_compatible`, `join(a, b, sites_a, sites_b, mode=)` with modes `Mono`/`Chelate`/`Bridge`/`MetalMetal` (each holds only its verdict, bonds, choice vector and placement), `chelate_reach`, `grow`. `Mono` takes `lone_pair=` — which lobe of an sp2 donor binds is worth 2.8 Å of M···M and has no default in the chemistry | ✅ |
| ↳ `metal_metal_compatible`/`MetalMetal` | vertex to vertex, no ligand between them — the **declared nucleus**. The one join whose M···M is an *input*, because there is no ligand to derive it from (D20) | ✅ |
| ↳ `bridge_compatible` / `Bridge` | one ligand across vertices of **different** metals in one move. Verdict is a **distance** (no common origin to subtend an angle at) and is necessary-not-sufficient — where the mismatch lands depends on the vertex axes, so `qc` is the arbiter | ✅ |
| ↳ `BridgingAtom` | one more metal on a donor atom that already binds one (µ-oxo, -hydroxo, -aqua), a metal per join; `sites.frames.max_bridged_metals` is the limit (D41) | ✅ |
| `assembly/choice.py` | `ChoiceVector`, canonical form, version-prefixed digest, JSON round trip | ✅ |
| `assembly/construct.py` | deterministic construct + branch-tree enumerator + Kind-C refusals. `toward=` grows to a named node: every mode of `GROW_MODES`, only parts of that graph kept, 8 arrangements per species carried on (D41) | ✅ |
| `assembly/release.py`, `assembly/trace.py` | `release` takes off a ligand (terminal, chelating or bridging), `release_metal` a metal on one bond; `trace_back` applies them to a built node until only free metals and ligands are left, and `store_trace` writes the steps as `traceback` reactions (D41) | ✅ |
| `assembly/shells.py` | `first_shells`: the species a complex could be in a solvent, one ligand apart, as balanced steps; `open_to_octahedral` adds the vertices a 3–5-coordinate metal lacks (D44). Lists, never ranks | ✅ |
| `assembly/route_steps.py` | Executes a `RouteSpec`. Ground-up steps: `sphere` / `free_ligand` build and store through the `place` / `ligand` tasks' own paths, `load` reads a stored structure back, so a join acts only on registry entries. Then `join` (`lone_pair` and `torsion` may be stated geometrically — `{toward: label}`, `{bring, toward}` — because a well index is not a face, B27), `release`, `reserve`, `bridge`, `store` (`from` = reagents, `leaving` = released species), `perturb`; in-memory `metal`, `ligand`, `cap` remain. Labels are carried through every join's and release's atom maps; every stored geometry carries its clash QC; a `perturb` start is a RAW geometry with its displacement in the choice vector, never a construct. `scripts/route_report.py` reads the results back | ✅ |
| `assembly/derive.py` | **D31/D32**: `derive_species` applies an E1 verdict to a geometry's own graph — donor bonds to a metal and proton transfers, split into pieces (only a neutral closed-shell leaver); `file_derived` stores a single-piece result as its own structure with a `relaxation` edge and returns a separation as refused (pending the second-shell probe), called by the relax task and `scripts/file_derived_species.py`. An arrangement change (same graph, new L2) is filed the same way, under the tag of its own coordinates. Refusals carry their reason | ✅ |
| `assembly/persist.py` | `store_block` stores an assembled block: L2 from its geometry, sites by inheritance, provenance (`reagent_ids`, `leaving_ids`). `load_block` reads one back as a joinable block — graph, coordinates, catalog sites, recomputed state checked against the stored rows; frames from the geometry's own state rows (`site_state.frame_json`), else the catalog's if this is the geometry they describe or a rigid copy; a relaxed geometry (no state rows) is `NotBuiltYet` until S7. **Writes nothing itself** — orchestrates `registry.api` | ✅ |
| **registry/** | | |
| `registry/api.py` | **The only write surface** (ground rule 1) | ✅ |
| `registry/db.py` | Connection + additive migration (schema file is not a migration) | ✅ |
| `registry/store.py` | Content-addressed blob store for .xyz | ✅ |
| `registry/jobs.py` | Runs/tasks queue, claim/complete/cancel/resume | ✅ |
| ↳ `run_liveness` | is a process still behind this run? pid (proof, same host) + heartbeat (only when nothing is claimed). `sweep_interrupted` acts on it when a process takes the database over | ✅ |
| `registry/verify.py` | Does every stored row still agree with its recipe? Includes each geometry's link (D30): a wrong one is an error, a missing one stale | ✅ |
| `registry/recover.py` | B28: links geometries stored before D30 to their graph — match by bonds, relaxations inherit, pulled-back starts only in the stored numbering; coordinates untouched, mis-keyed site states dropped. Run by `scripts/recover_atom_links.py`, dry run by default | ✅ |
| `naming.py` | Labels are **derived from retrieved rows**, never an input to retrieval | ✅ |
| `electrons.py` | Electron counts and multiplicities (`check_spin`, `spin_class_multiplicity`, `combined_multiplicity`, d counts); shared by assembly and every energy backend, so it imports nothing from either | ✅ |
| `ui/` | Read-only viewer + spec builder + run inspector (FastAPI + 3Dmol.js) | ✅ |
| `slurm.py` | A run executed as a Slurm job (D34): partitions, node load and GRES, job state (cached), `sbatch` with the run's compute snapshot as the job environment, `scancel`. Every queue call goes through `_run` with a timeout | ✅ |
| `ui/access.py` | The per-user access token: the launcher gates every request on it, because `127.0.0.1` is reachable from every account and the builder writes. `create_app` without a token is ungated (tests, scripts) | ✅ |
| `ui/static/chrome.{js,css}` | The four pages' shared tab strip and registry picker. `MOFSBU_PAGES` is the one list of pages; a new page is an entry there and a route | ✅ |
| `ui/static/routes.js` | How to read a provenance edge, shared by the registry panel and the energy graph: what to call a species, when two edges are one chemistry, how a dE carries its caveat. Pure functions; each page lays them out for the width it has | ✅ |
| `ui/static/preview.js` | Geometry without leaving the page — a hover popover and an embedded viewer, **one WebGL context each**, fed by the cheap per-structure xyz endpoint. Used by `graph.html`; `index.html` still has its own | ✅ |
| `ui/static/graph.html` | `/graph`: walk provenance back (made from) and forward (consumed by), fork, and compare routes on one energy diagram. Hand-drawn SVG — an energy-level diagram is not a chart type a library ships | ✅ |
| `pathways/route.py` | Composes what `energy/routes.py` prices one edge at a time: the running sum with the target at zero, the check that consecutive steps actually join, and the shed/unconsumed multisets that say what a `y` is an energy **of**. `basis` is the token that decides when two routes may be compared. Legs go either way (`c<id>` = consumed by, entering at −dE); a route's quality is its **net equation**'s, a turn is a flagged **pivot**, and a route composed from rows is `composed` with the rows as `witness` | ✅ |
| `pathways/` (rest) | path scoring, barrier proxy, search | 🔴 **→ M8** *(the DAG's edges are written and now priced; nothing ranks them — C6, C7)* |

---

## 3. Data model, condensed

```
structures      one row per IDENTITY (L0/L1/L2).  UNIQUE(l0, l1, l2_isomer_tag)
  geometries    many per structure — the fidelity ladder.  best_geometry_id pointer
  site_catalog  one per (structure, canonical_idx).  GEOMETRY-INDEPENDENT, written once
  site_state    one per (site, geometry).  status + ease.  Recomputed per geometry
  reactions     provenance edges INTO a product.  atom_map_json, choice_vector_digest
methods         what produced a number.  Referenced by every stored value
  solvation_corrections  dG_solv on ONE geometry from a named 'model:solvent' method.
                absent = not computed there; methods.solvent NULL = gas phase
runs / tasks    the queue.  plan() writes, work() drains
                a run has FOUR endings: done, failed, cancelled (asked for) and
                interrupted (the process stopped existing — derived, never written
                by the process it happened to)
```

**Identity on the node, sequence on the edges** (D2). One structure reachable two ways is
one row with two incoming `reactions` edges — 441 such products exist today.

---

## 4. Invariants that actually bite

1. **One write surface.** All inserts go through `registry/api.py`. Nothing else opens a
   cursor to write.
2. **No bare floats.** Every stored number carries a `MethodSpec` + `Fidelity`.
3. **Declared, never detected.** Device (`MOFSBU_DEVICE`), workers (`MOFSBU_PROFILE`/
   `MOFSBU_WORKERS`, split by `MOFSBU_RELAX_WORKERS`), ML model (`MOFSBU_ML_MODEL`). A build
   never seizes hardware on its own — but a declared count is *used*, including one passed
   as `workers=`, and it is divided between the two queues rather than exceeded.
4. **Ambiguity branches, it does not default.** CN, protonation, spin — enumerate the
   alternatives as separate calls.
5. **A stub never returns a plausible value.** `NotBuiltYet` = missing body;
   `EnergyBackendUnavailable` = missing install. Never collapse the two.
6. **Pinned recipe versions.** Bump `ALGO_VERSIONS`; never silently re-label existing rows.
7. **Fidelity is a property of a GEOMETRY**, never of a structure. Exception:
   `Fidelity.HEURISTIC = -1` is an *ease* rung and `put_geometry` refuses it.
8. **Perceive once per structure.** `site_catalog` is written once and kept *within a
   perception version*; a catalog older than `ALGO_VERSIONS["perception"]` is rewritten the
   next time anything touches the structure, and its `site_state` goes with it (D19).
   `refresh_state` never perceives (there is a test counting calls).
9. **Absent ≠ zero.** An uncomputed ease component is omitted, `n_open_sites` is NULL not 0,
   and a missing number never renders as a low one.
10. **An old spec plans the run it planned.** A `BuildSpec` field that changes enumeration
   gets a migration setting every older `spec_version` to the old behaviour, and a test pins
   the old plan by digest against the planner as it stood — not against the migration
   (`test_co_ligand_counts.py`, D26). A new default applies only to a spec written at the
   new version.

---

## 5. Decision ledger — one line each

Full text in `DESIGN_registry_assembly.md` §7.

| | |
|---|---|
| **D1** | Central object = recursive `BuildingBlock`; assembly re-exposes open sites |
| **D2** | Identity ≠ address ≠ provenance. Identity on node, sequence on edges |
| **D3** | L1 = canonical hash of an explicit typed graph; never SMILES/InChI. *Producer superseded by D16* |
| **D4** | Fidelity/coords live in child `geometries`; structure identity is fidelity-invariant |
| **D5** | Sites by **canonical index**; `site_catalog` (geometry-free) + `site_state` (per-geometry); inherit via atom map |
| **D6** | Ease = **named components** + derived scalar, tagged by fidelity |
| **D7/D12** | Polynuclear-native from v1 via the typed graph; mononuclear = N=1 |
| **D8** | Pathways = reaction DAG; viability = path-level score |
| **D9** | SQLite registry + content-addressed blob store |
| **D10** | L2 is in scope; discriminator is downstream **relevance**, not ΔE |
| **D11** | L3 = provenance-primary (choice-vector), geometry-verifier |
| **D13** | A site is **frame + live-DOF tag + binding-mode set**; torsion stored as a discrete well index |
| **D14** | Bridging is **derived**, not an edge type (`EdgeType` is `{COVALENT, DATIVE, METAL_METAL}`) |
| **D15** | Net charge is **graph-level**; bond order excluded from the hash (resonance/Kekulé) |
| **D16** | L1 = sha256 of a canonical **certificate**, not the WL hash (1-WL cannot separate µ2-bridging from chelating). WL is a bucket index; nauty is unused |
| **D17** | An energy difference needs an **isodesmic** equation, not merely a balanced one |
| **D18** | Ease floor is zero-QM; **absent components stay absent**; `provisional` = "the table value is the wrong question" |
| **D19** | Re-derive what is only an **annotation** (`site_catalog`); **version** what is an address (identity). A stored identity keeps the answer its own recipe version gave |
| **D26** | New specs build co-ligand counts `[full − 2, full]` (`co_ligand_counts: range`, `co_ligand_window` 2) in the requested polyhedron and step the co-ligand inside that window, root = lowest in-window state, no bare metal; specs ≤ v7 read as `fill` and replay byte-identically |
| **D27** | A species is entered in the form it exists in the medium; its charge is read off that form, and nothing is protonated upward |
| **D28** | A released proton goes to water unless the reader names another base (`proton_sink`); a query-time choice, never stored |
| **D29** | A `place` edge cites nothing; "made of what" is the composed ladder, never the free ion. CN is a construction scaffold — "saturated" is not a node property |
| **D30** | Coordinates are stored as built; each geometry records its rows' link to canonical positions; nothing reads rows by position across builds (`geometry_graph`) |
| **D31** | A relaxation that changes connectivity is filed under the species it became (new L1, `relaxation` edge); metal-donor bonds and proton transfers only, single piece only; a separation is held back pending the second-shell probe |
| **D32** | L2 is written by every path from its own coordinates (orbit-keyed centres, donor classes, `?` kept); one sphere per isomer for every ligand; a relaxation that changes the arrangement is filed under the isomer it became. Pre-`iso2` registries are regenerated |
| **D33** | `relax_dtype: float32` relaxes in single precision and finishes in double; the method row records `relax_dtype` (absent = double), and reuse and the proton couple key on it |
| **D34** | A run carries its hardware as a stored snapshot and is executed by its server, one run at a time, or by one Slurm job |
| **D35** | Relaxations converge to 0.05 eV/Å unless the spec names a threshold; specs before v13 keep 0.20; a relaxation is reused only for a request it meets |
| **D36** | cuEquivariance kernels are a declared, per-run choice (`MOFSBU_MACE_CUEQ`), not part of the method |
| **D37** | From spec v14 MACE relaxes in single precision with a double finish unless `relax_dtype: float64`; older specs keep what they ran |
| **D38** | A geometry's vibrational spectrum is stored; G(T) is computed on request, never stored; an equation with a species that has no spectrum is refused (`no_thermo`) |
| **D39** | Screening relaxes with plain LBFGS; the tightening before a Hessian uses preconditioned LBFGS, double precision only |
| **D40** | The builder gets the bonding right at generic distances; relaxation sets the distances. No multi-centre placer |
| **D41** | A bridging atom takes one metal per join; `grow(toward=)` reaches a node step by step, `trace_back` takes one apart into `traceback` reactions |
| **D42** | After a relaxation, two metals within 1.05 × their covalent radii are bonded, and the result is filed as the species it became |
| **D43** | MACE-OMOL-0 refuses a multiplicity above 11, the range it was trained on |
| **D44** | First shells in a solvent are listed as species one ligand apart (`first_shells`); which is favoured is an energy question |

**Open checkpoints:** C2 **half-resolved** (θ_geom = 0.15 Å, calibrated on xTB-relaxed
geometries; the energy window stays open — see ISSUES 6b), C6 (barrier proxy — M8),
C7 (partner dependence — M8). *Resolved: C1→D10, C4→D12, C5→D18, C8→curated tables.*

---

## 6. Known seams

One place where the code is internally consistent and still reports something misleading.
Full diagnosis and current measurements in `BUGS_details.md`; one line each here.

| | Seam | Bites when |
|---|---|---|
| [B3](BUGS_details.md#b3) | Structures built before M4's second half have no `site_state`, so `n_open_sites` is NULL | a query treats NULL as 0 and reports a fully-occupied structure. Self-heals as `perception/2` re-derivation reaches each one (D19) |

*Closed, and both worth reading before touching perception: `site_catalog` was not a pure
function of identity, and a coordinated donor was perceived as no donor at all —
`archive/BUGS_resolved.md`.*

---

## 7. Where to start reading, by task

| If you're touching… | Read first |
|---|---|
| identity / hashing | `graph/canon.py`, then DESIGN §4 |
| a new donor type | `sites/perception.py` + `data/reference/donor_descriptors.tsv` (a type with no row fails a test) |
| energies | `energy/reference.py` docstring — it explains what it refuses and why |
| the build pipeline | `runner.execute`, top to bottom |
| anything stored | `registry/api.py` — it is the only writer |
| the web UI | `docs/BUGS_details.md` — B5/B6 are the open ones, already diagnosed |
