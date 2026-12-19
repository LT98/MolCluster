# Completed plan — milestones M0–M5, decided architecture, and the full changelog

**Archive.** Nothing here is scheduled work. `PLAN_implementation.md` is the active plan
(remaining milestones, open gates, live risks); this file is where a milestone goes once its
exit gate is met, so the active plan stays short enough to read.

Read this when you need to know *what was already decided and why* — the ground rules in
§0 of the active plan are the short version, and these are the receipts.

**Contents**
1. [Completed milestones](#1-completed-milestones) — M0, M1, M2, M3, M3.5, M4, M5
2. [Interface architecture](#2-interface-architecture-decided-and-built) — the inputs/outputs split
3. [Salvage ledger](#3-salvage-ledger--what-happened-to-legacy)
4. [Changelog](#4-changelog) — rev 1 → rev 23

---

## 1. Completed milestones

Each kept in the form it had when it was written, including its exit gate, so a regression
can be checked against the gate that was actually agreed rather than a remembered version
of it.

### M0 — Consolidate to one lineage + build the rails · **S**

**Why first:** the design doc calls this out (§2 "code hygiene"). Two git commits and five parallel
script versions is a correctness hazard, not just untidiness.

**Work**
- Declare **`legacy/ebu_core.py` the single salvage source**. `ebu_tools.py`, `ebu_tools_v2.py`,
  `ebu_toolkit.py` and all notebooks are archive-only — read for ideas, never ported wholesale.
  (Exception: `ebu_tools_v2.PaddlewheelBuilder.build_paddlewheel` is the seed for M6 templates.)
- `mofsbu/versions.py`, `mofsbu/config.py` (paths to `data/registry.db`, `data/store/`),
  structured logging, `mofsbu/types.py` for the shared `Vec3/Coords/AtomMap/Provenance` aliases.
- `pytest` + `ruff` + a `make check` (or `scripts/check.sh`) that runs both. `tests/conftest.py`
  with a `tmp_registry` fixture.
- Delete the `.ipynb_checkpoints` tree from `legacy/`; add a `legacy/README.md` recording the
  salvage verdicts from §5 below.

**Exit gate** — `pip install -e .` + `pytest` green on **both** machines; `mofsbu --version` prints
the pinned algo-version block; one smoke test imports every subpackage.

---

### M1 — Descriptor layer · **S** · *(off critical path — do early anyway, it's cheap)*

**Why early:** it is a lookup table, it unblocks C5/C6/C7, and it means no structure ever has an
empty ease field.

**Work** — `descriptors/donors.py`, `descriptors/metals.py`, `descriptors/ease.py` (heuristic tier
only — no QM in this milestone). Coverage target: every `donor_type` that `perception.py` can emit,
and the metals in play (Zn²⁺, Cu²⁺, Ni²⁺, Fe²⁺/³⁺, Zr⁴⁺, Cr³⁺, Al³⁺). Every row carries
`source` + `source_version`.

**Decision gate: C8** (where the numbers come from, how provenance is pinned) — must be answered
before the first row is typed, or you'll be re-sourcing the table later.

**Exit gate** — a test that iterates every donor type in `LABILE_DONOR_PATTERNS` + the neutral
classifier and asserts a `DONOR_TABLE` row exists (**no silent gaps**); `activation_ease` returns a
`fidelity="heuristic"` record with `provisional=True` for in-pocket / H-bonded donors (the
anthrarufin peri-OH case).

---

### M2 — Typed graph + identity · **M** · *the foundation; get it wrong and everything downstream is wrong*

**Key insight that de-risks this milestone: identity needs no 3D.** You can hand-write the Cu
paddlewheel and Fe₃-µ₃-oxo graphs as fixtures and fully test polynuclear identity **before the
placer exists**. Do exactly that — it front-loads the D12 commitments where they're cheap.

**Work** — `graph/` (types, TypedGraph, from_rdkit with explicit dative pairs), `graph/canon.py`
(WL primary, nauty optional, VF2 collision), `identity/` (L0 with per-center ox-state/spin, L1,
L2 stub with final signature, L3 stub, `block_id`).

**Exit gate — all of these are tests:**
1. **Build-order invariance:** the same molecule assembled in 3 different atom orders → identical L1.
2. **Coordination-isomer discrimination:** µ2-bridging vs. two terminal carboxylates → **different L1**.
3. **L1 correctly does *not* separate cis/trans** of the same connectivity (that's L2's job) — this
   test documents the boundary and fails loudly if someone "fixes" L1 to over-discriminate.
4. **Mixed valence:** Fe₃(µ₃-O) with FeII/FeIII/FeIII vs. all-FeIII → **different L0** (D12).
5. **Two-machine parity:** the WL hash of the fixture set is identical on laptop and workstation
   (commit the expected hashes as a golden file).
6. **Collision path exercised:** a synthetic WL collision resolves correctly through VF2.

> *Editorial note, added later:* gates 5 and 6 are worded in the pre-D16 world, where WL was the
> key producer. They were met — and are still met — by the **canonical certificate**; WL was
> demoted to a bucket index during M2 itself when 1-WL proved unable to separate µ2-bridging from
> chelating. The golden file in `tests/golden_hashes.json` holds certificate digests. Left
> unrewritten because this is the record of what was agreed at the time; see D16.

---

### M3 — Registry v1 + the walking skeleton · **M**

**Work** — `registry/schema.sql` (the §5 tables, with `algo_versions`, a `migrations` table, and
indices on `l1_graph_hash`, `(structure_id, fidelity)`), `BlobStore`, `api.py`,
`scripts/ingest.py`.

**Denormalised query columns on `structures`** (§2.5 — cheap now, a migration later):

| Axis | Columns |
|---|---|
| composition / metal / charge / spin | `formula`, `metals` (sorted symbols), `n_metals`, `net_charge`, `multiplicity`, `ox_states` |
| connectivity / binding mode | `max_bridge_class`, `binding_modes` (set), `donor_types` (set), `n_open_sites`, `cn_by_centre` |
| energy / fidelity | on `geometries`: `fidelity`, `converged`, `energy`, `method_id`; plus `best_fidelity` on `structures` |
| provenance / route | on `reactions`: `product_id`, `reagent_ids`, `choice_vector_digest`, `depth`; index both directions |

Plus **`display_label`** on `structures`: a derived, human-readable string
(`"Cu2(mu-O2CH)4 · paddlewheel · q0"`). Non-unique, regenerable, **never used for lookup** —
identity stays the hash.  This is the filename problem solved properly rather than reintroduced:
a UI that lists 64-character digests is unusable, but meaning must not creep back into the key.

**Walking skeleton (do this before polishing anything):** SMILES → TypedGraph → L0/L1 →
`put_structure` → `put_geometry(raw)` → `export_xyz` round-trip. A thin end-to-end path this early
is what surfaces integration mistakes while they're still cheap.

**Real-data test — BLOCKED, needs a call.** Ingesting `legacy/ebu_outputs/*.xyz` (90 files) is
stuck on something structural, not incidental: **an `.xyz` file carries no charge and no
multiplicity**, and `l0_composition` refuses to guess either (ground rule 5).  Bond perception
from coordinates is straightforward; charge and spin are not recoverable from geometry.  Options,
in increasing order of effort: (a) a manifest CSV mapping file -> (charge, multiplicity), part
auto-filled from the legacy filenames that encode it (`_q-4`, `Zn2+`) and part filled by hand;
(b) infer charge from perceived ligand protonation plus metal oxidation state, which is a guess
wearing a rule; (c) skip the corpus and let M6 regenerate it.  (a) is the honest one and keeps the
filename as a migration *input* that is then discarded — meaning still does not live in filenames
going forward.  Until this is decided, M3's real-data test is the fixture round-trip instead.

**Original text:** ingest the ~200 `legacy/ebu_outputs/*.xyz` files. Their *filenames* carry the
old meaning (`T3b_Zn2+_BTC[s2]_bipy[s1]_..._q-1`) — parse them into records, then **throw the
filename away**. This both migrates the corpus and proves the "meaning lives in rows" claim on
messy real data. Expect duplicates to collapse; that collapse count is itself a result worth noting.

**Exit gate** — inserting the same structure twice yields one row and two provenance edges;
blob round-trip is byte-identical; the best-geometry pointer moves when a higher-fidelity geometry
lands and does *not* move for an equal/lower one; the full legacy corpus ingests with zero
unparseable records (or an explicit, listed skip set).

---

### M3.5 — Output viewer · **S/M** · *sequenced before M4 on purpose*

**Why here and not at the end:** M4 is the site-frame work — outward axes, torsion references,
binding modes.  Debugging that from printed floats is miserable; you want arrows on atoms.  The
legacy ingest puts ~90 real geometries in the registry at M3, so the viewer has content the day
it exists.

**Work** — `mofsbu/ui/`: a FastAPI app over the registry (read-only) plus one self-contained HTML
page.  Endpoints: `GET /structures` (filter + sort + paginate over the columns above),
`GET /structures/{id}`, `GET /geometries/{id}/xyz` (from the blob store), `GET /spec/{id}`
(the run spec that produced it, for copy-paste).  Front end: filter sidebar, results table,
3Dmol.js pane.  `python -m mofsbu.ui` opens it.

**Read-only by decision.** The viewer cannot write to the registry, so it needs no job state,
no queue, no failure handling — and it stays disposable.  To act on something you select, copy
its spec into a notebook or the CLI.

**Exit gate** — filter the ingested corpus by metal and by binding mode and get the right counts;
select a row and see its geometry render; `display_label` is legible for every ingested record;
the app opens read-only (a write attempt fails loudly, and there is a test asserting that).

---

### M4 — Sites v1 · **M**

**Work** — `sites/perception.py` (port `donor_perception.py`, re-keyed to **canonical** indices
from `canonical_order`), `sites/frames.py` (**promote `_donor_placement_frame` out of the placer**
— D13's central move), `live_dof` / `binding_modes` / `torsion_wells` tables, `site_catalog` +
`site_state` writes, heuristic ease from M1, `sites/inherit.py`.

**Decision gate: C5** — ✅ **called as D18** (design doc §7). Zero-QM heuristic floor; absent
components stay absent; `confidence = coverage × sharpness`; `provisional` = "the table value is
the wrong question here". C7 deliberately left open — the floor is partner-free by design.

**Exit gate** — all four met; tests in `tests/test_sites_state.py`.
- ✅ **Canonical-index stability:** shuffle input atom order → identical `site_catalog` rows.
- ✅ **Perceive-once:** a counter proving `find_donor_sites` runs once per structure and
  `refresh_state` never re-perceives. (Patched in *both* namespaces — `sites.model` binds the
  name at import, so patching only the defining module makes the test pass by observing
  nothing.)
- ✅ **Frame reproducibility:** a frame read back from the DB reproduces the re-derived frame to
  1e-6 (this is the whole point of promoting it out of the stochastic search).
- ✅ Known-molecule coverage: BTC → 3 carboxylate **pockets** each offering mono/chelate/mu2;
  EDTA → 4 carboxylate groups (8 O) + 2 backbone N; bipy → 2 pyridyl N with `TORSION_LIVE`;
  aqua/primary-amine → `TORSION_FREE`. *Wording reconciled:* this gate counted at GROUP level
  and perception is per ATOM. Both are right and they are different layers — whether two donors
  can chelate is a property of the **pair**, which is the pocket layer's question, not the
  donor's.

---

### M5 — Recursive assembly (N=1 path of the general operation) · **L**

**Work** — `assembly/block.py`, `join.py` (frame-alignment compatibility + join), `choice.py`
(ChoiceVector, digest, replay), `construct.py` (deterministic construct + branch-tree enumerator),
atom-map site inheritance, and `identity/l2_isomer_tag` filled in for real.

**Decision gate: C2** — θ_geom (RMSD on rigid core + coordination sphere) and the energy window.
This is the first milestone that actually *manufactures* conformers, so it is the first point the
numbers are forced. Suggested way to set them rather than guess: build the fixture set, plot the
pairwise core-RMSD distribution, and put θ_geom in the valley between the stochastic-duplicate peak
(Kind A) and the real-branch peak (Kind B) — i.e. calibrate from data you now have.

**Exit gate — the three headline validations:**
1. ✅ **One node, two routes:** a structure built in two different orders lands on **one** L1 node
   with two incoming provenance edges. (This is the D2 claim, tested.)
2. ✅ **cis/trans survive:** anthrarufin–Cu cis and trans persist as distinct records carrying
   different choice-vectors, and are **not** merged by geometric clustering even when
   near-degenerate (this is D10/D11 tested — the discriminator is relevance, not ΔE).
3. ✅ **Replay:** reconstructing from a stored `(choice_vector, seed)` reproduces coordinates
   within tolerance. If this fails, stored conformers are frozen coordinates, not regenerable
   objects.

Plus: `construct` on an ambiguous spec (CN not determined) **raises/branches** rather than
defaulting.

**Status: met.** S1–S7 built, all three gates pass in `tests/test_m5_exit_gates.py`.

**C2 came out half-called, and the half that was refused is the more interesting one.** θ_geom
= 0.15 Å (**D21**), calibrated on xTB-relaxed geometries because RAW constructs turned out to
have *no* stochastic spread to calibrate against — a join is a deterministic function of its
choice vector. The energy window is deliberately unset: the only measurement available is
contaminated by the rigid-core defect ([B9](../BUGS.md#b9)), and a window set from it would
bake that defect into a stored threshold.

**Its bookkeeping landed late, at M6/S0** — D21, D22 and D23 written up, and
`ALGO_VERSIONS["l3_conformer_id"]` taken off `"0-stub"` to `conf1`. Recorded here because it
is the one process failure this milestone had: the code was right and the ledger was a
milestone behind it, which is exactly the drift the two-document split exists to prevent.

**Carried out of M5 — unbuilt, so not bugs (see `BUGS.md`'s scope note). M6 owns the last
two:**

* **The L3 energy window is unset.** Half of C2. Blocked on `BUGS.md` B9 rather than on missing
  data.
* **Symmetry collapse in the enumerator.** 405 leaves over 5 distinct L1 at CN 6 degree 2. The
  enumerator deliberately does not merge leaves sharing an L1 (cis and trans share one too); now
  that L2 and θ_geom both exist, the collapse they were waiting for is buildable.
* **Driving the enumerator from the run pipeline** for `degree > 1` (S4.1). `runner.plan` still
  refuses it, now because the pipeline does not drive the *tree* rather than because the tree
  does not exist. The **ladder** is driven: `spec.pathways` plans the rung below each product
  and joins the step between them, which is S4.1 for the one shape a mononuclear sweep makes.
* **Which vertices an intermediate leaves empty is not chosen.** `place_mononuclear` fills
  vertices in its own order, so a CN-6 centre carrying four co-ligands comes back with its two
  empty vertices **trans** — and a chelating ligand that subtends ~90° cannot reach them, so
  that rung's step is refused (`chelate_cannot_span`) with the measurement in the task row. The
  ladder therefore connects the unsaturated series but not the co-ligand-saturated one. The fix
  is for the placer to take the vertices to reserve, which is placer work, not pathway work —
  and it is M6/S4, where a bridge needs the same thing for the same reason.

---

## 2. Interface architecture (decided and built)

Notebooks were the surrogate because there was nowhere else to put an interface.  The durable
answer is not one app; it is a split, because the two halves have opposite risk profiles.

**Inputs — a declarative spec file, and every UI is a thin editor of it.**
D13 already says `construct` is a deterministic function of `(choice_vector, seed)`.  Make that
spec a YAML file and the consequences follow: a run is reproducible by handing someone the file,
a notebook cell is five lines, a CLI invocation is `mofsbu build spec.yaml`, and a future form is
a spec editor rather than a new source of truth.  Nothing about the interface becomes
load-bearing, which is what makes it safe to keep changing it while the science is still moving.
Notebooks stay the working input surface for now — they are fine at this job once the API behind
them is thin.

**Outputs — a read-only viewer over the registry.**
Read-only is the whole risk story: it cannot corrupt anything, it needs no job state, and it can
be thrown away and rebuilt in a day.  That is what makes a browser UI affordable now when a real
GUI is not.  FastAPI + a single self-contained HTML page + 3Dmol.js; `python -m mofsbu.ui`.

**3D carries over either way.**  Legacy `ebu_viz.py` used py3Dmol, which is the same 3Dmol.js the
browser page uses — the notebook path and the viewer path share a renderer, so reinstating
visualisation is not two pieces of work.

**What this costs M3:** the denormalised query columns and `display_label` above.  All four filter
axes are in scope, including provenance — those columns are nearly free to add now and require a
migration plus a re-walk of the reaction DAG later.

**What is deliberately not being built yet:** a desktop GUI (too much surface while iterating),
and any interface that launches computations (job state is where these tools rot).  Both stay
reachable: the spec file is the seam a richer input UI plugs into, and a runner can be added
behind the same API once the pipeline stops changing shape.

---

## 3. Salvage ledger — what happened to `legacy/`

| Legacy | Verdict | Destination |
|---|---|---|
| `donor_perception.py` | **Port near-verbatim** — best-conditioned module you have | `sites/perception.py` (re-key to canonical idx) |
| `ebu_core._donor_placement_frame` | **Promote** — this is D13's frame | `sites/frames.py` |
| `ebu_core._best_azimuthal_rotation` | Replace with discrete torsion wells; keep as a clash-scoring fallback | `assembly/join.py` |
| `ebu_core._kabsch_align`, `_rot`, `_rotate_around_axis`, `_arbitrary_perpendicular` | Port as-is (pure math) | `geometry/_linalg.py` |
| `ebu_core._place_ligand_dg`, `_rigid_place_single_anchor` | Port as the **N=1 path** inside the general placer | `geometry/placer.py` |
| `ebu_core._site_vectors`, `CN_GEOMETRIES` | Port **and fix CN=5** (currently mapped to "planar") | `geometry/local.py` |
| `ebu_core._pair_chelate_compatible`, `_ligand_chelate_compatible`, `_interior_rotatable_bonds` | Port into the compatibility test | `assembly/join.py` |
| `geometry_qc.py` | Port + extend with `check_intercenter` | `geometry/qc.py` |
| `ebu_toolkit.formation_energies`, `solvation_sweep` | **Rewrite** against the new reference scheme; keep as numeric oracle | `energy/` + M7 regression tests |
| `xtb_energy.py`, `xtb_energy_metal.py`, `solvation_model.py` | Superseded; retain as M7 oracles only | — |
| `energy_model.py`, `dft_predict.py` (MACE) | Port behind the backend protocol | `energy/backends.py` |
| `ebu_tools_v2.PaddlewheelBuilder` | **Seed for M6 templates** | `geometry/templates.py` |
| `ebu_viz.py` | Optional, M9 | `viz.py` |
| `ebu_tools.py`, `ebu_tools_v2.py`, `ebu_toolkit.py`, all `.ipynb` | **Archive only — do not port** | stay in `legacy/` |
| `autonomous_enumerate_sbus` | **Do not port** — superseded by the choice-vector branch tree | `assembly/construct.py` |

---

## 4. Changelog

Newest first. A revision line is the record of one landed change: what was wrong, what was
built, and what the building turned up that the diagnosis had not.

- *(rev 90)* **`grow` takes chelates, drops copies on request, and a complex's first shells can be
  listed (D44, PR #125).** Two-donor joins existed but `grow` never offered them, in either direction
  (a ligand onto the metal, or a complex's free pocket onto a second metal, the library half of
  #112); two ligands on a six-coordinate Cu gave 735 products for 20 arrangements; and nothing
  listed what a complex could become by swapping a ligand for solvent. Built: `chelate` steps,
  `unique=`, and `assembly/shells.py`. What building it turned up: `release` could not read a
  nitrate's charge (its nitrogen makes four bonds), and #122 was wrong as filed
  and is corrected: a neutral alcohol binds with its proton on and the right charge; what is wrong
  is its site record, named after the anion and missing from a placed complex.
- *(rev 89)* **Polynuclear nodes grow step by step, trace back, and relax intact (M6, D40–D43, PR #123).**
  An oxide could hold one metal only: after the first it read as occupied, and the geometry for
  the rest (`bridging_metal_positions`) had no caller. `grow` tried one-point joins alone, the
  last bridge of a stepwise paddlewheel was refused, and `release` refused any ligand on two
  contacts. Built: `BridgingAtom`; `grow(toward=graph)` over every mode; `release` for bridges
  and chelates, `release_metal`, `trace_back` and `store_trace`; metal–metal bonds formed or
  broken on relaxation (`conn2`); `qc.check_intercentre`; and MACE-OMOL-0 refusing a
  multiplicity above 11. Removed: `place_multicentre`, `Center`. The oxide of the reference
  nodes now carries its −2, as `from_rdkit` writes it, so the L1 of `zn4o` and both `fe3_mu3_oxo`
  fixtures moved; entries a run
  stored did not. What building it turned up: a construction's key was a
  *set* of steps, so the same metal added twice to one atom read as once; a released carboxylate
  was given charge 0 instead of −1; at the other bonds' 1.10 limit a relaxed Fe₃O read as having
  three Fe–Fe bonds, so metals use 1.05; and a formate put on inside out passes QC (noted under
  F3). The approach-cone check is vectorised, 7.5× faster with identical answers on 6,000 random
  cases. Measurements: `WORKPLAN_M6.md` §S3.
- *(rev 88)* **Thermochemistry: spectra stored, free energy at any temperature (D38, PR #121).**
  Every energy so far was a 0 K electronic energy, and the critique was that nothing could be
  said at room temperature. Built: `energy/thermo.py` (Eckart-projected normal modes, σ from
  the graph automorphisms that are rotations of the geometry, `free_energy` at 1 M with
  quasi-RRHO); the `vibrations` table with `put_vibrations`/`get_vibrations`, refusing a
  spectrum from another theory than its geometry's energy; `MACEBackend.hessian`;
  `temperature=` on `reaction_balanced_energy`/`energy_for_terms`, which draws every term
  from a geometry with a spectrum or refuses the species (`no_thermo`), while
  `store_reaction_energy` refuses a ΔG; and `scripts/thermo.py`, which tightens a species'
  best geometry to 0.01 eV/Å, pushes off modes beyond 50i cm⁻¹ and stores the spectrum and
  the new geometry's continuum corrections. Step 0 (Slurm job 103, 20 Cu–anthrarufin
  geometries) set the recipe: single-then-double tightening 4.35× faster than double, the
  double finish 0 steps on all 20, energies within 0.074 kcal/mol; cuEquivariance Hessians
  1.57× faster with identical frequencies. Building it turned up: a planar molecule was
  being treated as linear (one rigid mode leaked into water's spectrum) until the test
  against ASE's RRHO caught it; and on linear water LBFGS, which has no line search,
  stepped back uphill onto the zero-force saddle from a 0.1 Å push, so the push now
  escalates to 0.3 Å and keeps only a result that is lower. Then the optimiser was measured
  (Slurm jobs 108–109, 120 Cu–anthrarufin starts, WORKPLAN_energy §3a): preconditioned LBFGS in
  float64 found the identity's lowest minimum in 6 of 8 identities against 1 of 8 for plain
  LBFGS at the same cost, but returns NaN in float32, so screening stays float32 LBFGS and the
  thermo tightening switched to it (D39, `optimise(optimizer="precon_lbfgs")`); with its line
  search the first 0.1 Å push already leaves linear water's saddle. Left (PR B): a `thermo` task
  kind and spec field, and a temperature on the graph page (presets 298.15 K and
  333.15 K).
- *(rev 87)* **The relaxation funnel measured, and single precision made the relax default
  (D37, PR #120).** F0's capture ran on 24 Cu–ATF identities × 10 raw starts, MACE-OMOL-0 in
  float32 with a float64 finish plus an all-float64 baseline (Slurm jobs 101–102); F1,
  `scripts/funnel_replay.py`, replays it as a streaming worker would meet the starts and scores
  every (check interval, merge distance, force gate). Built: `funnel_eval.py` takes a
  precision-qualified model key (`mace_omol:float32`, deterministic as D33 runs it), and the
  replay with six tests on synthetic trajectories. What it turned up: stopping duplicates
  loses an identity's lowest minimum on 4–10 of 24 with rigid-core matching and saves at most
  1.8 % with all-atom matching, so the runner mode (F2/F5/F6) is not built; float32 then
  float64 cost 0.25× all-float64 with 0 float64 steps on all 240 starts, so spec v14 relaxes in
  single precision by default and older specs keep double; 53 % of relaxations change bonding
  and take 54 % of the steps, mostly water (70 of 144 broken Cu–O) and neutral C–OH (53)
  leaving Cu, with nitrate going κ² and, in 9, a Cu–C contact to an aromatic C–H after an OH
  left. The replay first ran for minutes per policy (canonical labelling recomputed per
  comparison); caching each start's canonical core made the whole grid 3 s, checked equal to
  `core_rmsd` on real data. A start that ends as another species is excluded from its
  identity's minima, since D31 files it elsewhere.
- *(rev 86)* **MACE can run on cuEquivariance kernels (D36, PR #119).** The speed probe on 24
  raw Cu–ATF constructs relaxed to 0.05 eV/Å (Slurm jobs 95 and 97) measured: cuEquivariance
  1.39× faster in float64 (median 0.000, max 0.25 kcal/mol), nothing in float32; 32-bit
  relaxation 3.8×; batching force calls nothing in float64 and at most 1.46× in float32;
  skipping the stress term ~1%; FIRE 2× slower; preconditioned LBFGS no faster, but ending
  lower than plain LBFGS on 13 of 24 (median 1.3, up to 30.6 kcal/mol), which goes to the
  conformer-sampling question, not to speed. Built from that: `MOFSBU_MACE_CUEQ`, a compute
  key that adds `enable_cueq` to every MACE loader through the `_loader_kwargs` hook (#118);
  the method row is unchanged and the relax task records the kernels. Not built: batched
  relaxation (measured no gain where the cost is, float64).
- *(rev 85)* **`energy/backends.py` split by responsibility, no behaviour change (PR #118).**
  The 861-line module held five jobs: electron counting, the result types and protocol, four
  backend families, the MACE calculator cache, and the registry. Assembly imported it to count
  electrons, and `dft.py` reached back into it through five function-local imports, with a
  `# noqa: E402` import at the bottom of `backends.py` closing the cycle. Now:
  `mofsbu/electrons.py` (spin and electron counts; it imports nothing from assembly or energy),
  `energy/base.py` (results, protocol, `_Base`, and `optimise`, the seam for another optimiser),
  `energy/null.py`, `energy/xtb.py`, `energy/mace.py` (one `_calculator` built from a
  `_loader_kwargs` hook, which MACE-MH overrides for its head instead of duplicating the
  method), and `energy/backends.py` as the registry, re-exporting the names scripts and tests
  import. Every backend's `relax` defaults to `DEFAULT_RELAX_FMAX` / `DEFAULT_RELAX_STEPS`
  (MACE had a literal 0.05, all had a 250-step cap); every direct caller passes its own steps,
  so nothing changes. Checked: on water and two Cu–ATF species, across Null, xTB (gas and
  ALPB), MACE-OMOL-0, MP-0, MH and POLAR-S, the method rows, step counts and coordinates are
  identical before and after, and energies agree within 1.3e-12 eV. Building it turned up that
  the descriptors package was the wrong home for electron counting: its `__init__` loads the
  sites layer and RDKit (~180 ms), which every energy import would then pay.
- *(rev 84)* **Command-line runs go to Slurm too (`run_spec.py --slurm`), and GPU work
  can be a Slurm job (review follow-up, PR #116).** Only the builder page could submit a run
  to Slurm; a spec run from a shell executed in that shell, invisible to the queue the QE
  jobs share. `run_spec.py SPEC --db … --slurm --cpus N [--partition --mem-gb --time]` plans
  the run here and hands it to `slurm.submit_planned`, now shared with the page, with the
  shell's `MOFSBU_*` settings as its snapshot. Outside the repository: the toolbox's
  `gpujob` runs any GPU command as a job, and `share/slurm_gpu_gres.sh` declares the two
  cards as GRES with `ConstrainDevices=yes`. Applying that needs root, so it is the user's
  step; until then a run's card is pinned by `CUDA_VISIBLE_DEVICES`, as before, and Slurm does
  not know it is busy. Processes outside Slurm (the desktop, Ollama, a GUI server) stay
  untracked either way.
- *(rev 83)* **Relaxations converge to 0.05 eV/Å by default (D35, review P1, PR #116).** The
  default was 0.20 eV/Å. Measured on 20 relaxed Cu–ATF geometries (MACE-OMOL-0, float64):
  every one carried imaginary modes and sat a median 11 kcal/mol (2–22) above the minimum it
  reached at 0.01. At 0.05 the median gap is 2.1 kcal/mol (74% of the drop recovered; one
  species still 18 short), for a median 97 steps against 20 at 0.20 (0.01: about 276).
  Spec v13 makes 0.05 the default; older specs migrate to the 0.20 they ran. Building it
  turned up a reuse hole: with no threshold named, `existing_relaxation` took any finished
  relaxation, so a tighter default would have been answered with the old loose ones. The
  payload now always carries the resolved threshold, and reuse needs a relaxation that
  reached the request or was asked for at least as much and stopped at its step cap. The
  builder page posts `spec_version` 1, so it names 0.05 itself. Tightening also moved
  weakly bound ligands: a distance-only bond check flagged changes in 12 of 20 between 0.20
  and 0.05, not yet confirmed with the pipeline's own connectivity check.
- *(rev 82)* **Four small fixes: the geometry rows, search by fragment name, the vacancy
  frame, and two of the three third-party warnings fixed at their source (B17, #53, B11, #95,
  #96, PR #114).**
  - *B17.* Picking another geometry left `method` and `converged` describing the first.
    Those two rows now have one writer, `geometryRows`, called by `showGeometry`.
  - *#53.* The free-text search matched formulas only, so `tHQ` or `nitrate` found nothing
    though the page shows them. It now also matches a fragment alias and finds the
    structures through that fragment's identity (`fragment_aliases` → `structure_fragments`);
    display labels are still never searched. Only names a spec gives a molecule are aliases,
    so `chloride` is found only where a spec named it.
  - *B11.* `vacancy_sites` uses `_linalg.unit`: identical frames for real directions, a valid
    axis instead of a near-infinite one for a zero-length direction.
  - *#95.* ASE 3.30.0 no longer assigns `ndarray.shape`; `environment.yml` asks for
    `ase>=3.30`. conda-forge lists 3.30.0 but its solver would not install it here, so
    `ebu` has it from pip (`--no-deps`; ASE's three requirements were already met).
  - *#96.* MACE sets `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD` on import, which made every
    `torch.load` in the process unpickle arbitrary code, with a warning each time. The
    backend now builds its calculator with `weights_only=False` given to that build's loads
    only (`backends._load_mace_checkpoint`) and removes the variable. OMOL-0, MP-0, MH and
    POLAR-S each load and relax without it.
  - *#94 stays open and visible.* e3nn 0.4.4, pinned exactly by mace-torch up to 0.3.17,
    still compiles with `torch.jit`, so its deprecation warning prints on every model load.
    No warning is silenced: each one is seen, then fixed or knowingly left (the call that
    reversed a first draft which filtered it). Found on the way: `cuequivariance_ops_torch`
    calls `warnings.simplefilter("once")` on import, which overrides any filter set before
    it. `environment.yml` notes the torch limit to watch.
- *(rev 81)* **Hardware and scheduling by hand from the page: per-run settings, a run
  queue, and Slurm jobs (D34, part of #103, #110, PR #111).** A GUI-only user could pick a
  device and a worker count, nothing else, and nothing could be scheduled: a submit started
  at once, two submits shared cards and cores, and a change on the page reached runs already
  going (the declaration was process-wide, and a respawned relax worker re-read it). Built:
  (1) the builder's hardware panel gains the four settings that were environment-only
  (relax-only workers, free-RAM and free-GPU-memory floors, relax recycling), checked whole
  before any is applied, and lists every card with its memory, load and processes from
  `nvidia-smi`, for choosing by hand; (2) a run stores the declaration it was submitted with
  (`runs.compute_json`) and executes under it, the executing run owning the compute
  environment keys while a page change is held for the next run; (3) a server executes one
  run at a time, first come first served, a waiting run `queued` under the server's
  `host:pid` (`runs.executor_json`); (4) a run can be submitted as a Slurm job (partition,
  CPUs, memory, time limit), preselected where a queue exists, executed by
  `scripts/run_spec.py --execute-run ID` with the snapshot as its environment, named
  `mofsbu-run:ID` in `squeue`/`sq`. `run_liveness` judges a queued run by its owner — a live
  server pid or a job still in `squeue` — so waiting, however long, is never swept as
  stale; an owner that is gone makes it `interrupted`, never restarted on its own. Cancel
  takes a queued run out of its queue (`scancel` for a job). Measured on the workstation: a
  14-task construct run submitted from the API to the `debug` partition with 2 CPUs ran as
  job 80, sized its workers from the allocation (`cpus=2 (slurm-allocation)`), and closed
  `done`; two server runs queued as executing and `queued #1`, and cancelling both closed
  the queued one at once and stopped the running one cooperatively. Found while building
  it: #110, `relabel_all` updating rows while its SELECT was still open, so a commit from
  another connection failed it with `database is locked` and rolled back the run's
  `finish_run` (an intermittent failure of a resume test); it now reads first and writes in
  one `executemany`, and executors close a run out in a write of its own. Also: Slurm does
  not schedule the cards on this node (no GRES), so a Slurm run's card is exported and not
  enforced, which the page states; the earlier advice to start the GUI server itself as a
  Slurm job is superseded — the server can stay light and send runs as jobs.

- *(rev 80)* **A GUI server one of several users can run on the workstation (part of #103, #109, PR #111).**
  The workstation is getting a second user who works only in the GUI, and five things
  assumed one user. (1) Workers were sized from `os.cpu_count()`, so a server in a Slurm job
  or under `taskset` still planned 127 workers and divided OpenMP threads over 128 CPUs.
  `config.usable_cpus()` reads the affinity mask instead and names its source
  (`slurm-allocation`, `affinity`, `cpu_count`); `max_workers` and `finalise_env` use it, so
  the per-worker thread limits #106 sets at spawn now divide the CPUs actually allowed.
  Measured: under `taskset -c 0-15,64-79`, 32 CPUs and 31 workers; in `srun -c 8`, 8 and 8.
  `MOFSBU_MAX_WORKERS` is a ceiling the launcher sets, enforced on `/api/compute` and on
  submit; the page shows the usable CPUs, warns above them, and says when the server runs
  outside the machine's Slurm queue. Still open in #103: the run record does not store where
  the count came from, and there is no submit-through-`sbatch` option. (2) The builder's
  library wrote into the tracked `data/reference/molecule_library.json`; saves and deletes
  now go to `<data root>/molecule_library.json`, the reference file is read-only from the
  page, and a delete asks first. (3) `127.0.0.1` is reachable from every account, and the
  builder writes (queues runs, switches the whole app's database), so the launcher now
  gates every request on a per-user token (`ui/access.py`, `~/.config/mofsbu/ui-token`,
  0600): printed once in the URL, then a per-port cookie; `X-Mofsbu-Token` for scripts;
  `--no-token` for development. `create_app` without a token is unchanged, so tests and
  scripts are not affected. (4) The page now says a run is tied to its server, and the
  degree note no longer says `join` is missing. (5) A loaded spec is compared, through
  `BuildSpec`, with what the page would send (`POST /api/spec/unsent`), and the fields it
  would drop are listed before a save or submit. Building it turned up more than routes:
  the four salt-study specs lose their `geometries` choice when resubmitted from the page,
  the M6/S5 specs lose `relax_fmax`/`relax_steps`, and #108's `relax_dtype` has no control.
  Also found: a `MOFSBU_DEVICE` exported in a shell profile (`cuda:0,cuda:1` here) reaches
  any server started from that shell, so a launcher that restricts a user to one card must
  pass `--device` explicitly. And #109, fixed here: `pin_env` wrote a relax worker's logical
  card index straight into its `CUDA_VISIBLE_DEVICES`, so under a parent mask (a launcher's
  `CUDA_VISIBLE_DEVICES=1`, a Slurm GPU allocation, `mcgate`'s own test environment) the
  worker ran on the machine's card 0 and recorded it. It now maps the index through the
  parent's mask and refuses a card outside it; the method row's device label is unchanged.

- *(rev 79)* **Single-precision relaxation, opt-in (D33, PR #108).** Relaxations are 94% of a run's wall
  time, and one relax process per card already keeps the card 88% busy (a second adds 4%),
  so the lever is the cost per relaxation. MACE ran in double precision, which these cards do
  at a small fraction of single. Measured on 40 run-3 Cu–anthrarufin complexes (43–65 atoms) on cuda:1: single precision
  throughout is 5.16× faster with the same step counts (median 24, max 49), 40/40 converged,
  and a double single point on its final geometry within 0.002 meV (median, max 2.9) and
  0.002 Å of a double relaxation. Spec v12 adds `relax_dtype` (`float64` default, `float32`):
  relax in single, continue in double from that geometry (4.40×; the double stage took 0 steps
  on all 40), so stored energies, forces and convergence are double. The method row gains
  `relax_dtype: float32` only in that mode, so every existing row keeps its identity; reuse,
  queueing and the proton couple key on it (`ensure_species` used to accept any energy at the
  rung, which would have mixed a double H₃O⁺ into single-precision runs). Rejected: a fixed
  40-step single start (single converges in fewer steps; restarting the optimiser lost its
  history and put 3 of 40 in a neighbouring minimum, up to 61 meV). Found and fixed:
  single-precision GPU relaxations were not repeatable (the same relaxation twice differed in 8
  of 40, one by a neighbouring minimum, 59.5 meV). Two causes, both measured: GPU sums in a
  varying order (repeated force evaluations on one 65-atom complex differed by up to 1.7e-5 eV/Å
  in single, 4.3e-14 in double; PyTorch's deterministic algorithms made them bit-identical), and
  TorchScript fusing e3nn's kernels only after a process's first calls (a worker's first
  relaxation differed by 1.3e-7 Å from its later ones; fusion off removed it, at no cost). The
  single-precision path now runs with both (restored after) and relax workers set
  `CUBLAS_WORKSPACE_CONFIG` at start-up: 40 of 40 relaxations bit-identical across two
  processes, at 4.27–4.30× over double (deterministic with fusion on was 4.06×). Below single is
  not available: MACE converts only to float32 or float64.
- *(rev 78)* **Corrections run while the cards relax (PR #107).** A run's phases ran one after
  another: run 6 (CN 4 top-up) built for ~8 min, relaxed for 7.2 h with exactly 2.0 workers
  busy (one per card) and the CPU idle, then corrected for 27 min (62 workers busy) with both
  cards idle. Now each relax task queues its geometry's `solvate` tasks in the same transaction
  as its result (`runner.queue_solvate`, same criteria as `energy.solvation.uncorrected`, one per
  spec medium, `SOLVATE_PRIORITY` behind every construct). In a run with relax workers on the
  cards, the CPU workers stay while any relaxation is open (`until_relaxed`) and take the
  corrections as they arrive, each started with its share of the cores (`finalise_env`,
  applied at spawn, #102). The finalise stage still links protomers at the end and queues only
  what is left (derived filings). Measured beside it: a second or third relax process per card
  adds 4–6% (21.5 → 22.3 → 22.7 relaxations/min on cuda:1, GPU 88 → 97 → 99%), so one per card
  stays the default and the CPU work is what overlaps.
- *(rev 77)* **A worker's thread limits are set before it starts (#102, PR #106).** `scripts/solvate.py
  --workers` and the finalise drain set `OMP_NUM_THREADS` inside each spawned child, but a
  spawned child imports the parent's main module and the energy stack before its target runs,
  and the thread pools are sized then. Measured with `--workers 4` on 128 cores: 159 threads per
  worker, `OMP_NUM_THREADS` absent from its environment. Now `runner.spawn_env` applies a
  child's settings in the parent while it starts, under a lock, and restores them; every spawn
  goes through it (build, relax, restarted relax, finalise, and the `solvate.py` pool, which
  starts its processes on construction). That alone gave 63 threads, because NumPy's
  OpenBLAS starts its own pool sized from `OMP_NUM_THREADS` beside tblite's OpenMP pool, so
  `finalise_env` also pins `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` to 1: 32 threads per
  worker, the share intended. No speed figure: the machine was loaded by Slurm jobs holding
  112 of its cores (#103).
- *(rev 76)* **One MACE calculator per process; out-of-memory tasks go back to the queue (#104, PR #105).**
  The Cu–anthrarufin CN 6 run (production run 3) lost 319 relaxations to CUDA out-of-memory,
  all from the relax worker on the card that also drives the desktop, after 5,931 good ones;
  the error showed 17.68 GiB *allocated* (live tensors), 5.78 MiB cached. `backend_for` builds
  a backend per call, so every relaxation built a new `MACECalculator` (~400 MiB, 44
  TorchScript modules). Measured on cuda:1 over run 3's first 40 inputs: dead calculators sit
  in reference cycles until Python's cyclic collector runs, which knows nothing of GPU memory.
  Today's path climbed to 12 live calculators and 5.7 GiB allocated; a forced collection per
  task left none (16 MiB); one reused backend stayed at 420 MiB; building calculators alone
  reproduced the pile-up. A build-up, not a leak, and stochastic, which is why one card
  failed and the other did not. Now `energy.backends` keeps one calculator per (loader, model,
  device, dtype, head) per process, reset per structure (`calc.reset()`: ASE's state check
  ignores `atoms.info`, where charge and spin live). Probe after the fix: flat at 420 MiB, one
  calculator. Reuse also saves the model load: 1.07 s per relaxation on the same inputs (5.18 →
  4.11 s). Safeguards regardless of cause: an out-of-memory task (direct, or wrapped by the
  TorchScript interpreter) goes back to `pending` instead of `failed`, up to `OOM_MAX_ATTEMPTS`
  claims; a spawned relax worker then exits and `_supervise_relaxers` starts a fresh one on the
  same card (also after `MOFSBU_RELAX_MAX_TASKS`, unset by default), at most
  `MAX_RELAX_RESTARTS` per run, reported in the run's diagnostics.
- *(rev 75)* **Two writers of one blob both succeed (#93, PR #100).** `BlobStore.put` wrote
  `<digest>.tmp` and renamed it; every writer of identical bytes used that one name, so when
  two workers stored the same blob at once the second rename found the file gone
  (`FileNotFoundError`) and its task was recorded as failed although the blob was stored. It
  cost 3 of 3,242 place tasks in the Cu–anthrarufin CN 4 run and 3 in CN 6 (125 build workers),
  and 2 pathway steps built on the CN 4 rungs. The temporary name now carries the writer's pid
  and a random suffix; both renames land on the same content, and a temporary file left by a
  failed step is removed.
- *(rev 74)* **`solvate.py --workers` hands each worker its slice (#98, PR #99).** Each worker
  queried the uncorrected geometries itself when it started and took `[index::N]`; a worker
  that started after another had committed saw a shorter list, and what fell between the
  slices was never attempted, while the script reported "k of k corrected". It showed as
  `2 of 2` (3 expected) in `test_the_script_splits_the_geometries_over_workers` on a machine
  loaded by the CN 6 campaign, which staggers worker start-up; reproduced by running one worker
  to completion before the other. The parent now takes the list once and passes explicit ids.
- *(rev 73)* **A run corrects into the media its spec names; `alpb:dmf` is one (PR #97).** The
  finalise stage corrected every run into `alpb:water` (`FINALISE_MEDIUM`), while the
  Cu–anthrarufin solvothermal syntheses run in DMF/H₂O. `energy.solvation.MEDIA` gains
  `alpb:dmf` (tblite ALPB `dmf`; water molecule ΔG_solv −0.39 eV in water, −0.30 eV in DMF).
  Spec v11 adds `solvation_media` (a list of `model:solvent`, default `["alpb:water"]`, empty =
  none, an unknown medium refused by name); earlier specs migrate to water alone, which is
  what they ran. `finalise_run` queues one `solvate` task per geometry **and medium** and
  summarises per medium; `energy.solvation.uncorrected` is the one query for what still needs
  a correction. `scripts/solvate.py --workers N` splits an existing registry's geometries over
  N processes (cores shared out as in the finalise drain), committing after every geometry:
  the hand-run shards of rev 71 hit `database is locked` because each held the write lock
  across ten xTB calls. The builder page cannot choose a medium yet (`docs/gui/04_limits.md`).
- *(rev 72)* **A named store is the store used, even when it is empty (B16, PR #91).** The
  Cu–anthrarufin CN 4 run, started with `--db data/campaigns/cu-atf/cu-atf.db` and no
  `--store`, wrote all 17,746 blobs to `data/campaigns/cu-atf/store` while `run_spec.py`'s
  default named `data/store`, so the viewer (which defaults to `data/store`) found no
  coordinates. `Registry.__init__` read `store or BlobStore(<db folder>/store)`, and
  `BlobStore.__len__` makes an empty store falsy: production's `data/store` held no files, so
  it was swapped for one beside the database. The dev checkout's `data/store` holds ~110k
  blobs, which is why the same command wrote where it said there. Now `is None`. B16's original
  report (`--store data/proof_store` ignored, blobs in `data/store`, the folder beside
  `data/proof.db`) is the same cause; rev 70 ticked it on a test that passed by coincidence.
- *(rev 71)* **The finalise stage runs as tasks, and the run page names its phases (#89, #34; PR #90).**
  When a `pathways` run's queue drained, `finalise_run` ran in the parent process: protomer
  linking, then `correct_registry(alpb:water)`, a serial loop of two xTB single points per
  stored energy. It wrote no task rows, did not touch the heartbeat, left the run `pending`,
  and reported to the diagnostics only at the very end. On the Cu–anthrarufin CN 4 campaign
  the inspector read 19,421 / 19,421 settled while the stage ran for 17 h+ (about 7.7 s per
  geometry, 7,836 of ~10,460 done) and every declared worker sat idle. Now linking writes its
  diagnostics as soon as it ends. The corrections are `solvate` tasks, one per geometry that
  lacks one and is not already queued, drained by the run's own worker count on the CPU
  (`finalise_env`: no card, `OMP_NUM_THREADS` = cores / workers) or in-process on a laptop.
  Each task touches the heartbeat; a refusal is `solvation_refused`; their summary is written
  once they settle. `outcome_summary` gains `phases` (generating / optimising / finalising,
  each settled out of its own total, `jobs.TASK_PHASES`), shown under the settled count on the
  run page (#34). `correct_registry` and `scripts/solvate.py` are unchanged for use by hand.
  The CN 4 campaign's remaining corrections were finished by hand in parallel shards.
- *(rev 70)* **L2 wired end to end (D32; B2, B29, #87; PR #88), and every sphere built once per
  isomer (`placement 6`).** Before the Cu–anthrarufin verification run, L2 was written by
  routes only: `place`, `grow` and derived filings stored `''`, so cis and trans were one row.
  Wiring it turned up three more problems. (1) **#87**: donors were grouped by ligand and element,
  so an O,O′ chelate (anthrarufin's phenolate O and quinone O) compared only the chelates' mean
  directions, which are 180° apart in square-planar M(O,O′)₂ either way: cis and trans both read
  `O5=trans`. Donor classes are now each donor's orbit within its own ligand, and a ligand that
  reaches the centre through more than one class gets one comparison per class
  (`O5@3=cis` / `O5@3=trans`). (2) **The placer built one arrangement of every
  monodentate/bidentate sphere**: `_assign_targets` enumerated isomers only for ligands of 3+
  donors (#79) and filled the rest in table order. In a Cu + anthrarufin smoke run, the bis-chelate
  came out trans only and mono-bound pairs cis only, so no tag could have split them. Every
  ligand now goes through `_arrangements` (identical ligands in ascending order, so [M(H₂O)₆] is
  one search; results cached), keyed by `kind` and `donor_classes` set alike at planning and
  build. Run sizes grow: the reference slice plans 1037 tasks instead of 722. (3) **Two chelates
  cis on an octahedron sit ~120° apart** and fell in the 135 ± 15° ambiguity band, and the cis
  pair is chiral while the tag said only `cis`. Chelate pairs now split at 150° and cis gets a
  hand (`cis-Delta`/`cis-Lambda`, `_chirality` about the normal to the two blades). Also: centres
  are keyed by orbit (B29: one dimer, two tags under 30 renumberings → one); an undecided centre
  is written `?` instead of being dropped; `put_geometry` judges each relaxation against its
  source geometry (`arrangement_changed`/`arrangement_json`, excluded from energy and
  best-geometry selection like E1's flag), and `file_derived` files an arrangement change under
  the tag of its own coordinates. Pathways: a parent payload no longer inherits its child's
  isomer index, which produced `pathway_parent_missing`. Each parent isomer is placed, a step
  is planned only to the product isomers that contain it (`arrangement_contains`, any copy of
  the added ligand), and a step waits for its product task, then searches its joins for that
  task's tag or refuses with `pathway_isomer_unreachable`. The Ni–oxalate ladder plans 3
  isomers of Ni(ox)₂(H₂O)₂ (cis-Δ, cis-Λ, trans), and every step builds. Planning cost: an
  octahedral Cu + anthrarufin + acetate spec took 593 s to plan before rotations, relabellings,
  reach checks and `reserve_for` were cached and each isomer class's images computed once;
  29 s after, same 17,430 tasks. B16 did not reproduce
  and is ticked. Pinned plan digests in `test_co_ligand_counts.py` re-pinned (64 → 82,
  722 → 1037 tasks). Also closed: a tetrahedral M(AB)₂ (two unsymmetric chelates, mean
  directions 180° apart) carries its twist, `trans-P` / `trans-M`, so its two hands are two
  rows as the placer builds them; and a label shows the tag when it was read off
  coordinates (`structures.l2_source = 'geometry'`, nothing for a read empty tag) and keeps
  `?L2` only for a row never tagged, so pre-D32 rows keep their cached labels.
- *(rev 69)* **An index on `geometries.derived_from` (D31).** `assembly.derive.file_derived`
  looks a filing up by `derived_from` on every connectivity-changed relaxation, and the column's
  `ON DELETE SET NULL` makes every geometry delete look for rows that point at it; both read the
  whole table. An index in `schema.sql` would fail on a registry made before the column existed,
  because the schema runs before `_reconcile_columns` adds missing columns, so `registry.db` gains
  `LATE_INDEXES`, created after that step and logged as a migration on an existing database. The
  index is partial (`WHERE derived_from IS NOT NULL`): almost every row is NULL. Measured on a
  synthetic table with 1 % of rows set: lookup 26.7 ms → 0.003 ms and delete 54.6 ms → 0.006 ms at
  1 M rows, and 0.003 / 0.007 ms at 5 M, flat with size; the foreign-key check uses the partial
  index too. On a copy of `THQ_run.db` the unfiled-geometry query went from 97 s to 25 ms.
- *(rev 68)* **Both GPUs: one card per worker process (#70, PR #85).**
  `MOFSBU_DEVICE=cuda:0,cuda:1` was refused ("one device per process"), and
  nothing gave a second process a second card: every spawned worker inherited the same device.
  `config.compute_devices` now reads a pool of distinct indexed cards; `compute_device` is still
  one per process (the first). `relax_workers` defaults to one per card, and `runner.worker_env`
  pins relax worker i to card i mod n: it sees only that card (`CUDA_VISIBLE_DEVICES`, as
  `cuda:0`; `MOFSBU_DEVICE_PHYSICAL` keeps the real name, which the relax task detail and the run
  row record). Build workers see no card when relaxation has its own workers. #70: GPU4PySCF
  counts the visible cards once, at import, and uses them all, so selecting a device afterwards
  cannot confine it; `DFTBackend` instead refuses a process that sees more than one card, and
  `config.pin_process` confines a process before CUDA starts. `funnel_eval.py` and
  `dft_reopt.py` call it and take `--shard I/N` (one card per shard) and `--merge`
  (`scripts/_shard.py`). The builder page offers "All N GPUs". Measured: an `ml_go` run (Ni/NH₃,
  20 relaxations, 4 workers) put 10 relaxations on each card and matched a one-card run to
  0.0 eV on every one; two F0 shards ran on cuda:0 and cuda:1 at once and merged; with both
  cards visible the four GPU DFT tests now skip with the reason instead of failing
  (`LinAlgError`), and a process pinned to cuda:1 runs DFT there with cupy seeing one card.
  What the review turned up: the MACE method row records the device, so a worker pinned from
  `cuda:1` (which sees it as `cuda:0`) would have filed results under a new method row and a
  re-run would have recomputed them. A pinned process now carries the declared device
  (`MOFSBU_DEVICE_LABEL`, `config.device_label`), and the method row records that. Bare `cuda`
  is pinned as card 0. A run with one worker still sees every card, so DFT is refused there
  with a pool (`docs/gui/04_limits.md`). Whether a device belongs in method identity at all is
  left open.
- *(rev 67)* **F0: trajectory capture (PR #84).**
  The funnel's partial-relaxation policies (F1–F5) need each relaxation's path, and relax
  returned only its end point. `relax` takes `on_step(energy, fmax, coords)` (`backends.OnStep`),
  called at every optimiser point, the start first; the xTB and MACE backends share one LBFGS
  helper (`_lbfgs`) that attaches it as an ASE observer, so observing costs no extra evaluation,
  and `DFTBackend.relax`'s existing hook now passes coordinates too. `scripts/funnel_eval.py
  --trajectories DIR --every N` writes one `.npz` per relaxation (energy and fmax at every point,
  coordinates every N points plus the last, the start, and structure/start/stage/model), and
  `--sample-from raw` takes starts from raw constructs, because the registries it sampled were
  built before #69 and are to be regenerated (2026-11-11). Smoke run, 2 structures × 2 starts,
  POLAR-S → OMOL-0: 10 files, 55–208 points each, ~30 KB at N = 5. The F0 run itself waits for a
  regenerated registry.
- *(rev 66)* **Ligands bind through more than two donors (#15).** `sites.model.donor_sets` builds
  sets of 3+ donors from the pockets: connected through chelate rings of ≥ 5, one donor per group
  (one O per carboxylate), no two donors a rigid path keeps apart (so tHQ's ring gets none), one
  set per symmetry class (bond order ignored, D15). dien and terpy offer κ3, tren κ3/κ4, EDTA two
  κ3, two κ4, one κ5, one κ6. The placer serves 3+-donor ligands first by `arrangement`, one per
  isomer (`vertex_arrangements`: proper rotations, so Δ and Λ stay two; only ring-closing pairs
  must be cis, so mer exists): dien 2 (fac, mer), tren 1, EDTA κ6 2. Such a ligand is wrapped by
  `geometry.wrap`: distance geometry with a stand-in metal bonded to the donors, the other
  vertices as fixed points, the wrong hand discarded, then MMFF with the donors pinned. Every
  arrangement of dien, tren and EDTA κ5/κ6 passes QC on Ni(II)/octahedral; fac terpy is refused
  (the only fit puckers its rings). Spec v10 adds `max_denticity` (default 6; specs before v10
  read 2 and plan exactly as before): under `chelate` binding the planner adds each donor set as
  a kind and queues one `place` per arrangement. Ni/dien: fac and mer both built; Ni/EDTA: all 20
  arrangements κ3–κ6 built. fac and mer land as two geometries of one structure until B2 tags L2.
  The builder page posts v1 and so stays at pairs (`gui/04_limits.md`). A grow step adding such a
  ligand maps its donors onto the rung below's open vertices (ring pairs cis), wraps it there
  clear of every heavy atom already on the rung, and joins it with `Chelate`, which takes 3+ sites
  (a rigid fit of donors onto vertices, refused beyond 0.3 Å). Ni/water ladders (window 6): dien
  κ3 steps 12/12 done; EDTA κ3 34, κ4 21 (3 refused `chelate_cannot_wrap`), κ5 10, κ6 2.
- *(rev 65)* **A chelate twists to reach its two vertices (#15).** The placer moved each ligand
  rigidly in its embedded shape, so en (anti, N···N 3.77 Å) and bipy (trans, 3.65 Å) could not
  span a cis pair and every build clashed the backbone onto the metal. `geometry.twist` turns the
  single bonds on the path between the two donors: sp³–sp³ in 120° steps, anything touching an
  sp² atom in 180° (a 30° grid as fallback), keeping the clash-free twist whose donor–donor
  distance is closest to the vertices. Only a chelate whose rigid bite is outside
  `BITE_ANGLE_RANGE` is twisted, and the twists are recorded in its choice vector. Ni/octahedral
  construct runs: en 1 → 7 complexes, bipy 1 → 6; oxalate gains its 5-ring O,O′ chelate. A
  grow step's ligand is twisted the same way before `Chelate` joins it (`twist_chelate_for`, aimed
  at `IDEAL_BITE_ANGLE`; the twist is in the task detail): oxalate's chelate steps 12 → 18 done,
  none refused. `chelate_compatible` no longer requires each donor type's own modes to list
  "chelate" (amine and pyridyl N list only "mono"), the rule `chelate_pockets` already follows:
  en's chelate steps now fail only as marginal clashes (built under a relaxing run mode), bipy
  gets 2. Not covered: a third donor (dien, EDTA) that is not bound.
  `ALGO_VERSIONS["placement"]` 4 → 5.
- *(rev 64)* **B8: a donor's approach rays start where the metal sits.** `occlusion` cast its
  rays from the donor's centre, which lies inside a bonded H's sphere, so each bonded atom blocked
  a ~73° wedge wherever it pointed and every amine read BLOCKED (ammonia 0.86). A donor's rays now
  start at `DONOR_RAY_START` (2.0 Å); vacancies keep 0. Every atom still counts, so a bonded H
  that points into the path still blocks. Ammonia, methylamine and ethylenediamine become OPEN
  (0.00–0.16); water reads 0.00. `ALGO_VERSIONS["site_state"]` "1" → "2"; stored rows are not
  re-derived. `BLOCKED_OCCLUSION` stays 0.80; its note now carries the re-measured panel (#14),
  including that most hindered bases (2,6-di-tBu-pyridine, tBu₃N) read OPEN.
- *(rev 63)* **Bugs: a checklist, and details that stay in place.** `docs/BUGS.md` is one line
  per bug (ledger entries, open `bug` issues, resolved entries); the detail sections are renamed
  to `BUGS_details.md`, where a fix adds a `**Fixed (rev N, PR #M).**` note instead of moving
  the entry. `archive/BUGS_resolved.md` keeps what was fixed before this and takes no new entries.
- *(rev 62)* **B20: a charged co-ligand counts in the complex's net charge.** `_build_sphere`
  adds its formal charge × `n_co`, so Ni(II) + catechol + 3 `[Cl-]` is q−1, not q+2. The planner
  skip and the `co_ligand_charged` refusal are removed, so charged co-ligands get ladder steps.
  No re-derivation: existing rows built with a charged co-ligand keep the wrong charge, and those
  registries have to be rebuilt.
- *(rev 61)* **One `join`, with the special cases as mode objects.** `join`, `join_chelate`,
  `join_bridge` and `join_metal_metal` each repeated the merge, charge/multiplicity, site
  inheritance and coordinate stacking (#74's O–H turn had to go in four places). Now
  `join(a, b, sites_a, sites_b, mode=)` does those once, and `Mono`, `Chelate`, `Bridge` and
  `MetalMetal` hold only what differs: the verdict, the bonds, the choice vector and the
  placement. The three variant functions are gone; callers pass a mode. Behaviour-neutral:
  construct builds of the Ni/tHQ/Cl slice (2,616 geometries) and the M6/S5 enumerate route (127)
  reproduce identical L1 hashes, choice-vector digests and coordinate hashes. Likewise in
  `energy/routes.py`: `price_reaction` (recorded edges) and `_derived` (inferred splits) repeated
  the quality → balance → energy → fidelity-gate sequence; both now call `_price`, so the two
  cannot be priced by different rules. `price_reaction` and `decompositions` give identical
  output over all 1,089 edges of `mvp_ni_thq_cl.db`.
- *(rev 60)* **A hydroxyl H no longer points into the coordination sphere (#69, B30).** The
  ligand is placed rigidly, so an O–H on an O not bound to the metal could aim at it (Ni–H 1.86 Å
  on #132). `placer.turn_hydroxyl_h` turns it about its X–O bond until it is ≥ 2.4 Å from every
  metal; `place_mononuclear` and all four `join` variants call it. `placement` → 4. Replayed on the
  stored constructs: salt_study_k1 5,480 changed, none left under 2.4 Å, no new clashes, 58 clashes
  removed; THQ_run 2,828 under 2.0 Å → 0. A QC refusal alone would have left 313 of 1,113
  salt-study structures with no construct at 2.2 Å. Stored rows are unchanged (they keep `3`).
- *(rev 59)* **Stage 5a: DFT re-optimisation of MACE minima (`WORKPLAN_energy.md` §3a).** Ten Ni
  species, OMOL-0 and POLAR-L each re-optimised at ωB97M-V/def2-TZVPD (`scripts/dft_reopt.py`).
  MACE geometry + DFT single point is within 0.07 eV for true Ni(II) triplets and misses by
  0.08–0.24 eV on four deprotonated bis-THQ species whose DFT minimum is a ligand radical (Ni spin
  ≈ 0.9). The two relaxers are not separated; #132's gap was a bad construct (#69). `dft.py` loads
  cuTENSOR (without it, UKS gradients ran out of 20 GB from ~30 atoms) and `relax` takes `on_step`.
- *(rev 58)* **A worker short of memory leaves the task pending instead of failing it.**
  Two declared floors, `MOFSBU_MIN_FREE_RAM_GIB` and `MOFSBU_MIN_FREE_VRAM_GIB` (unset: nothing is
  read). `headroom.shortfall` compares free RAM (`MemAvailable`) and free memory on
  `MOFSBU_DEVICE` (plus what this process's torch and CuPy pools hold unused) with them, and
  `runner.work` asks it before every claim. Under a floor the worker claims nothing, prints the
  reason once, keeps the run's heartbeat and backs off; the task stays pending for it or another
  worker. The VRAM floor applies only to workers that relax at ML or DFT fidelity. A floor that is
  declared but cannot be measured is refused, not skipped. `registry.jobs.has_pending` factored
  out of `waiting_on_live_work`. Motivation: CUDA out-of-memory failures when relaxation, DFT and
  the local LLM server share a card (`WORKPLAN_energy.md` risk "One GPU, three tenants"). Not
  covered: the check is a snapshot, not a reservation, so two workers can both see room for one
  task, and a floor above the card's total memory holds a worker indefinitely.
- *(rev 57)* **Organising: package overviews, a gate that keeps this changelog current, and
  a device setting the code could not use.** Revisions for PRs #31–#68 (2026-09 to 2026-10-26:
  M6 S1–S5, the salt study, solvation S1–S3, reversible hops, MACE-MH/POLAR and GPU4PySCF
  backends, E1, D29, D30, B28 closed, B30 filed as #69) were never written here. That gap is why
  `scripts/check_docs.py` now fails the gate when a branch changes code without changing this
  file. Revs 26–56 backfill them, one per PR, from the PR descriptions. What landed:
  `src/mofsbu/energy/OVERVIEW.md`, a hand-written top (purpose, rules, boundaries) over an API
  table that `scripts/gen_overview.py` generates from the code, with the callers of every
  public name; `tests/test_overview.py` fails when a table is stale. `AGENTS.md` gains a
  "Finishing a change" checklist and puts the overviews in the reading order, and the
  checklist is also the PR template. `energy.backends` no longer imports `assembly` (the lazy
  `NotBuiltYet` import now comes from `_types`, where the class lives), which removes one edge
  of the assembly–energy cycle. `config.compute_device` now refuses a value torch cannot use.
  It used to pass anything starting with `cuda`, so `MOFSBU_DEVICE=cuda:0,cuda:1` got through
  and failed later, inside a MACE call, as `Invalid device string`. A committed vim swap file
  and the `.ua/` knowledge-graph output are ignored. What it turned up: the DFT tests still
  fail with both GPUs visible (`LinAlgError`) and pass with `CUDA_VISIBLE_DEVICES` set to one
  card, independent of `MOFSBU_DEVICE`, so that one is in the backlog, not fixed here.
- *(rev 56)* **New bugs are GitHub issues (#68).** An issue is visible from every branch; a
  section in `BUGS.md` only from the branches that carry it. `BUGS.md` keeps B1–B29 until each is
  fixed or moved; `AGENTS.md`, `README.md` and `CODE_ARCHITECTURE.md` point new bugs at
  `gh issue create --label bug`, and a fix closes its issue with `Fixes #N`. B30 (an O–H hydrogen
  1.3–2.0 Å from the metal that QC passes) filed as #69.
- *(rev 55)* **`is_construction`: one predicate for a `place` edge (#67, D29).**
  `registry.api.is_construction` (true when an edge cites no structure in any role) and
  `reaction_reagent_ids` replace three copies of one query and the `reagent_ids` truthiness tests
  in the pages and tests. Every priced edge in the API carries the flag. Fix: an edge that failed
  to price used to be shown as "built whole" and ranked last, because the pages inferred it from
  the (empty) priced terms. C15 references in source repointed to D29.
- *(rev 54)* **Close B28, file B29, D11 `derived_from` next (#64, docs).** B28 moved to
  `BUGS_resolved.md` after D30's recovery left nothing unmatched in any `data/*.db`. B29:
  `isomer_tag` keys metal centres by canonical index, stable only up to symmetry (it changed in
  298 of 360 random renumberings), latent until L2 is wired. B2 gains what wiring L2 needs.
- *(rev 53)* **D30: each geometry is linked to its graph, not read by row position (#63, B28).**
  Coordinates are stored as built, with `geometries.canonical_order_json` mapping canonical
  position to row; site rows key through the build's own map (D5). Readers go through
  `registry.geometry_graph`/`geometry_link`, and a geometry without a link is refused, never paired
  by position. Relaxations inherit the parent's link; `verify` flags wrong links (error) and
  missing ones (stale). E1's root gate from #62 is replaced by judging every geometry through its
  link. Legacy registries recovered with nothing unmatched.
- *(rev 52)* **E1: connectivity check after relaxation (#62), and the M6/S5 gate called.**
  `geometry.connectivity.connectivity_check` judges every geometry above RAW against its graph
  (bond broken past 1.30× ideal, non-bond formed inside 1.10×) and stores the verdict;
  `connectivity_changed` geometries are excluded from selection. The changes measured on copies
  are real chemistry (donor O closing onto the metal, water or axial O leaving, proton transfer).
  S5 gate: both routes enumerated over every construction choice, ranking moved to M8.
- *(rev 51)* **M6/S5: construction routes from registry entries; the Cu(HCOO)₂ + Cu refusal
  withdrawn (#61).** Spec v9 `routes`: label-addressed construction steps run by
  `scripts/run_spec.py`, `vary` enumerating choices, `release` as the water-loss step,
  `persist.load_block` reading a stored structure back as a joinable block (site frames now stored
  per geometry). Rebuilt from the ground up, both routes succeed under the same physical choice and
  fail under the rest: the September refusal had measured anti-bound formates, the only binding
  available before S1. S5's exit gate and M6 gate 6 marked withdrawn pending a decision. B27
  filed (a torsion-well index is not one face across vertices).
- *(rev 50)* **New backends: MACE-MH-1, MACE-POLAR-1 (S/M/L), GPU4PySCF DFT (#60).** MH-1 is
  charge- and spin-blind in every head, so it carries the `charge_blind` flags and the reference
  scheme refuses it on charged equations. POLAR-1 takes charge and spin. `energy/dft.py` fills
  `Fidelity.DFT` (ωB97M-V/def2-TZVPD, RKS/UKS by multiplicity, `smd:`/`pcm:` media,
  `check_oxidation_state`). Studies: DFT prefers OMOL-0 over MH-1 on all three charged species;
  POLAR-L matches OMOL-0 on 5 of 6 and is 2.1 eV lower on #132; 62 of 84 Ni relaxations change
  connectivity under every model, which made E1 urgent. The default relaxer stays OMOL-0.
- *(rev 49)* **Docs: M7/M7R split, MACE-MH and GPU4PySCF calls, PLAN reconciled with the energy
  plan (#59).** Calls of 2026-09-29 and 2026-10-02 recorded: relaxation moves to MACE-MH after
  study E-MH; the DFT backend is GPU4PySCF; whether xTB stays is reopened (xTB-ALPB is the only
  continuum at the screening rung). Ground rule 11 (a reported number is a recipe result), §3
  gates for C11–C21, new D-numbers from D30 in merge order.
- *(rev 48)* **C15 resolved as D29: `place` edges cite nothing (#58).** What a structure is made of
  is answered by composing the recorded ladder with `price_path`, never by citing the free ion.
  Saturation is not a node property. Pivot nodes on composed routes are never read as barriers.
  Solvation rules called but not built (`WORKPLAN_solvation.md` §3a). Options prototyped and
  measured; giving `place` its reagents is blocked by D17/D26.
- *(rev 47)* **Resume re-declares the run's device and workers before executing (#57, fixes
  #54).**
- *(rev 46)* **Project plan: learning layer, experimental benchmarking and rationale (#56,
  docs).**
- *(rev 45)* **Energy pipeline workplan and presentation-level project plan (#55, docs).**
  `WORKPLAN_energy.md`: MACE-OMOL-0 is the screening and accelerator tier; reported numbers are
  stage-5 recipe results (DFT//MACE + SMD + qRRHO, calibrated against pKa and log β); slices
  E0–E7 with E1 first. `docs/reports/PROJECT_PLAN.md`: the two lines of work, a comparison with
  existing tools at every step, and an eight-item benchmark roadmap. Unsourced: the experimental
  pKa of tHQ.
- *(rev 44)* **Resume executes the run, and Stop cannot strand one (#52, fixes #33).** Resume used
  to requeue tasks and start nothing. It now starts the run's executor from the stored spec,
  revives tasks that failed only on `database is locked`, and closes a run with nothing left to
  do. Stop with no executor and no live workers closes the run at once.
- *(rev 43)* **Many workers without lock failures; submitted specs never cut; the run inspector
  names tasks (#51, B26, B4).** Perception moved before a task's first write, each task commits
  when it finishes, claims are compare-and-set, idle workers back off, and a locked task is
  requeued: 32 workers went from 34 lock failures and a dead worker in 600 s to none in 141 s.
  Caps now apply only to planning the backend starts itself; a submitted spec is planned in full
  with a warning above 12,000 tasks. "What was attempted" describes tasks in the spec's own names.
- *(rev 42)* **Salt study usability: dropping a node cuts routes at it instead of deleting them;
  processes say what they are; the graph walk survives leaving the page (#50).**
- *(rev 41)* **Salt study: NiCl₂ vs Ni(OAc)₂ with THQ, from stated inputs (#49).** Fixes B21
  (empty vertices chosen with the chelates in view), B22 (an anion entered as one was registered
  neutral), B23 (deprotonation edges paired by formula, now exactly one proton apart), B24 (`grow`
  searches join poses: octahedral tHQ steps accepted 0 → 231 of 336) and B25 (`grow` claimed while
  its parent was still building). A `pathways` run finishes by linking protomers and adding ALPB
  corrections; `/graph` gains medium and proton-sink selects; runs record per-task timing.
  Ledger D27 (enter a species in the form it exists in the medium) and D28 (where a released
  proton goes). Study databases stay local.
- *(rev 40)* **Solvation: work plan (C16–C21) and S1, a medium on a stored energy (#48).**
  Cluster-continuum as decided: an implicit continuum on every energy plus a small explicit
  solvent count per species (planned). Measured: ALPB/GBSA run in `ebu`, ddX does not, MACE-OMOL-0
  has no continuum; ALPB vs GBSA spread 0.35–0.96 eV. S1: a `solvation_corrections` table,
  `registry.put_solvation_correction`, and `energy.reference` accepting `solvent='model:solvent'`
  from either in-medium energies or corrected gas-phase ones, never mixed. New quality code
  `charge_separation`; `reference_scheme` bumped to `balanced2`.
- *(rev 39)* **Co-ligand counts in a window, and the steps that link them (#47, D26).**
  `BuildSpec.co_ligand_counts` (spec v8): `fill` is the old behaviour and every older spec migrates
  to it; `range`, the new default, builds counts within `co_ligand_window` (default 2) of full,
  never collapsing the CN. With `pathways`, co-ligand `grow` steps link in-window rungs and the free
  co-ligand is a task of its own; one ladder per metal/CN/polyhedron, no bare-metal row. Old plans
  pinned by digest against the pre-v8 planner.
- *(rev 38)* **Hops go both ways: an exchange composed at a shared parent (#46).**
  `registry.api.outgoing_routes`; `/graph` steps forward to what consumes a node as well as back.
  A consumed-by leg enters at −dE, the route's isodesmic status and caveats come from its net
  equation, and pivots (where the direction reverses) are flagged and never read as barriers.
  No search, scoring or ranking: C6/C7 stay with M8.
- *(rev 37)* **A formation-energy graph built by walking provenance backwards (#45).** A fourth
  page. `pathways/route.py`, the first occupant of the M8 package, composes per-edge prices into
  routes anchored on the target: a step that does not join its nodes is refused by name, the first
  step without a number stops the running sum (a gap is not a zero), and two routes are comparable
  only when they shed the same things. Inferred splits are dashed and badged, never merged with
  recorded edges.
- *(rev 36)* **Provenance: what a route cost, what it was made from, and what it lost (#44).**
  `energy/routes.py` prices an edge for a reader, with refusals as data; `decompositions` lists
  what a structure could have been made from, flagged `inferred`. Deprotonation is a balanced
  reaction, the project's first isodesmic equations (458 edges, none refused). `put_reaction`
  counts repeated reagents (it collapsed them before). The provenance panel collapses duplicate
  edges. Giving `place` edges their reagents was built and reverted; logged as C15.
- *(rev 35)* **MACE-OMOL-0 is handed the charge it is scored at (#43).** Charge and spin were
  written to `atoms.info` keys MACE never reads, so every energy was the neutral one under a
  charged `MethodSpec`; the stored numbers are void, not correctable. A new test scores one
  geometry at two charges and fails if they agree. Also a relax-pool regression assertion at 64
  declared workers, and a Ni(II)/tHQ/Cl/water reference spec.
- *(rev 34)* **M6/S4: a declared nucleus states its own M–M, and a centre says which vertices stay
  open (#42).** The M–M distance is an input for a declared nucleus and nowhere else;
  vacancy–vacancy is a join, not a refusal. The ladder now asks for the vertices it needs, which
  moves `placement` to version 3. `docs/gui/` updated.
- *(rev 33)* **M6/S2: a bridging atom is a centre, and the bonding orients it (#41).** Mechanism B
  complete: `bent` at CN 2, `bridging_metal_positions` reads the bonding, not a `SiteFrame`. B13
  closed (a bare hydroxide perceived zero donors); B15 filed (`[O-2]` types as `[OH-]`). Fixed a
  `cu2_mu2_hydroxide` reference row that was one field short.
- *(rev 32)* **M6: slice 0 closed, and mechanism A's bridge reachable from the assembly path
  (#40).** D20 supersedes DESIGN §6.1: M–M distance is an output to validate, not an input. B12
  fixed (`metal_block` now writes `formal_charge=0`, so one species has one L1 hash). `join_bridge`
  uses the lone pair as the join coordinate; the verdict on a bridge is necessary, not sufficient.
- *(rev 31)* **M7 work plan: evaluate everything, through named decision points (#39, docs).**
  `WORKPLAN_M7.md`: nothing composed steps into routes and nothing decided what to relax. Four
  seams, each a named, versioned policy resolved like `get_backend`, recording a verdict per
  candidate and tested with a restrictive policy injected.
- *(rev 30)* **M6/S1 bridge mechanism (#38).** Both lone pairs of a donor are recorded, not only
  the first; the M6 node battery folded in as a reference table with xfailing gates.
- *(rev 29)* **M6 S0(b): the node battery as data and tests (#37).**
  `data/reference/node_cases.tsv` (seven polynuclear nodes and the numbers a built one is measured
  against) and `tests/test_placer_multicentre.py` (41 tests, 17 strict xfails on `NotBuiltYet`);
  `zn4o` added to the fixtures; CN-5 vertex angles pinned.
- *(rev 28)* **The worker pool is divided between the two queues, and a killed run's end is
  derived (#36, fixes #32).** The builder page never spawned workers, and one queue fed both kinds
  of hardware. `runner.plan_workers` divides the declared total into builders and a relax share,
  `execute_run` is the one place a pool is built, and workers start with spawn (a forked child
  cannot re-initialise CUDA). A run killed with its shell is now `interrupted`, derived from
  claimant pids and `runs.heartbeat_at`, and swept when a process takes the database over.
- *(rev 27)* **M6 planned: two bridge mechanisms, measured (#35, docs).** A multi-atom bridge
  (carboxylate) is one branch away; a single-atom bridge (µ-OH, µ-O) is not expressible yet; where
  the two meet in oxo-centred clusters the M···M constraints disagree by about 0.5 Å. Route
  discrimination became an exit gate. B12, B13 and B14 filed.
- *(rev 26)* **Registry viewer: keyboard paging, range bars, collapsible filter axes, donor
  sketches (#31).** PgUp/PgDn page; min/max boxes became two-thumb bars over the registry's own
  extremes, sending no bound when left full-width; the paging row is frozen; donor chips carry
  their group. No Python changed.
- *(rev 25)* **A sweep is one question: ranges, an estimate, and the ladder's own edges.**
  Three asks from the builder page, and the third one turned out to need the chelate join
  that M5 carried out unbuilt.

  * **Counts accept ranges** (`"1~3"`, `4~6`, also `-` and `..`), expanded in
    `BuildSpec.__post_init__` so the constructor, `from_dict` and `replace` all read them
    identically and the stored spec always holds the integers a run enumerated. A range that
    counts down, spans past 64, or is not a count refuses — a typo that would queue 500
    coordination numbers is the case the ceiling exists for.
  * **`runner.enumerate_plan` / `estimate`.** Planning was enumeration and writing in one
    function, so "how big is this run" was answerable only by submitting it. Split: the page
    asks the *same* enumeration with no registry, which is the only way the number it shows
    can be trusted to be the number it gets.
  * **`spec.pathways`** plans the rung below each product and joins the step between them.
    The parent is the coordinatively *unsaturated* intermediate and not the co-ligand-filled
    complex, because only the former is reachable by addition — and that distinction is the
    whole feature: with the vertices filled, getting from one rung to the next is a
    substitution, which a join cannot express and which is refused with the reason.
  * **`join_chelate` — the two-point join M5 carried out.** Three things the building turned
    up, none of them predicted by "the arithmetic already exists":
    - **The trans case has no bisector.** Two collinear vertices have their midpoint *at* the
      metal, so the "slide out along the bisector" step divided by zero and put a donor 0.1 Å
      from the centre. A trans-spanning chelate is real, so the fix is a direction that
      exists in both cases, not a refusal.
    - **`chelate_compatible` is the wrong gate for a placement.** It compares the direction
      the pocket's *frames* converge on with the vertex separation; a stored frame is one
      torsion well, and an ortho diolate's two wells can point apart, so it reported "spans
      trans" about donors sitting 3 Å apart. `chelate_reach` asks the distance-geometry
      question a rigid move actually has to satisfy — donors a fixed distance apart, each at
      its own bond length — and the two agree wherever the frames do converge.
    - **The same frames got the roll wrong**, which is worse than getting it refused: summing
      two antiparallel axes points *into* the ring, so the ligand was rolled around the metal
      and every product came back a wall of clashes. The direction away from each donor's own
      substituents does not depend on a well and gets the side right by construction; with it
      every buildable step in the Ni/THQ ladder comes back clash-free.
  * **Found in passing:** `put_sites` treated a catalog written by a *different recipe*
    (`inherited/…` vs `perception/…`) as stale, so the assembly path and the runner path took
    turns deleting each other's catalog and each geometry's state with it. Staleness is now
    a comparison within one recipe; D5 decides the other case. Also `run()`'s parallel branch
    called `spec.to_json(None)` on a keyword-only parameter — every multi-worker run would
    have died at the fork, which is only invisible because the laptop default is one worker.

- *(rev 23)* **M4's second half: `site_state` is populated, and C5 is called (D18).**
  The perception half shipped in M3 and has been load-bearing since; the state half sat
  behind an open decision gate, which is why `n_open_sites` was NULL, `BuildingBlock.
  open_sites` raised, and three of four exit-gate items had no test.

  * **C5 → D18.** The floor is the zero-QM heuristic tier, as §6.6 leaned. What the
    leaning did not say, and what turned out to carry the weight: **an absent component
    stays absent.** The scalar renormalises over the components actually present, so a
    geometry-free record (`coverage` 0.55) and one with a steric term (0.80) are
    distinguishable rather than both landing somewhere plausible. `confidence` answers
    "how much of the model ran", not "how right is it". `provisional` marks sites where
    **the table value is the wrong question** — in-pocket donors, wide-sigma class rows —
    which makes the floor's most useful output a QM work list rather than a verdict.
  * **MACE-OMOL-0 is why this was callable now**, and the reasoning is worth keeping:
    deprotonation is a charge change, so a charge-blind potential is blind to it *in
    principle*. Before rev 22 the ladder for the model's primary component ran
    `table → (nothing) → xTB` — the ML rung could not serve it at all. Ratifying a floor
    while the only rung above it is the expensive one is a bad position; now it isn't.
    `descriptors.ease.deprotonation_energy` is that rung and takes any charge-aware
    backend rather than naming one.
  * **`Fidelity.HEURISTIC = -1`**, below `RAW`. The ladder ranks *evidence*, and a pKa read
    out of a file is not the same class of thing as a constructed geometry. Negative so
    every existing `>=` comparison keeps its meaning; `put_geometry` refuses to store a
    geometry at it, because there is no such thing.
  * **Two seams found while building, neither of them a bug in either party:**
    - `site_catalog` **is not a pure function of identity.** D15 excludes bond order from
      the hash so C=O/C–O⁻ resonance forms hash identically; perception reads bond order.
      A monodentate acetate bound through either oxygen is one identity whose two routes
      perceive different donor sets. First catalog stands, `registry.catalog_drift`
      reports the disagreement into the run detail, and resonance-invariant perception is
      filed separately — it needs its own fixture set.
    - **`put_sites` deleted before inserting, and the FK cascade took `site_state` with
      it.** Under D2, re-deriving an identity the registry already has is the *expected*
      outcome for most of an enumeration, so this fired constantly: a structure built
      twice kept state only on its second geometry, and `n_open_sites` counted against a
      best geometry that no longer had any. The catalog is geometry-independent; it is now
      written once per structure and kept.
  * Unfenced: `n_open_sites` is populated from the best geometry's states, the `?sites`
    naming placeholder is gone, the UI filter is no longer RESERVED, and
    `BuildingBlock.open_sites` works — though it **raises on a block with no state** rather
    than treating unknown as open, which is how an assembly step would confidently join
    onto a buried donor.
  * `sites/inherit.py` lands for M5: sites are remapped through the atom map, frames come
    across untouched (re-deriving them would put the stochastic search back in the path
    D13 exists to take it out of), and a non-injective atom map is an error.

  336 passed, 1 skipped.

- *(rev 22)* **`ml_go` named a rung and was quietly one theory: MACE-OMOL-0 alongside
  MACE-MP-0.**

  MACE-MP-0 is trained on Materials Project relaxations and is **blind to formal charge
  and spin**, which is why `energy.reference` refuses it on every charged equation — that
  is, on nearly everything this project computes.  MACE-OMOL-0 is trained on OMol25
  (wB97M-V/def2-TZVPD, eV) and takes **total charge and spin multiplicity as inputs**, so
  the ML rung can now serve the reference scheme instead of only ranking neutral isomers.
  * `MACEBackend` (MP-0) and `MACEOmolBackend` (OMOL-0) share one code path.  What differs
    is declared as class attributes — `charge_aware`, `spin_aware`, the `mace.calculators`
    loader, the checkpoint, the training set — so "does this model see charge?" is
    answered in one place and travels into the `methods` row with every number.  OMOL-0
    sets `atoms.info["total_charge"]` and `atoms.info["total_spin"]` (OMol25's spin is the
    **multiplicity**, 2S+1, not the unpaired count) and runs `check_spin` on what it is
    handed; MP-0 is never asked and so is never checked.
  * **Which model runs is declared, never guessed** — `MOFSBU_ML_MODEL`, or `ml_model` on
    the spec, which wins.  The default stays MP-0 only because that is what every stored
    ML number was produced with.  A typo raises rather than falling back: a misspelling
    that silently selected the charge-blind model would produce numbers that look fine.
    `queue_relax` resolves the choice **at queue time** and stores the answer in the task
    payload, so a queue filled on the workstation and drained on the laptop is one theory.
  * **Two backends, one rung — the storage question.**  Nothing needed migrating: `method`,
    `code_version` (which pins the checkpoint) and `extras_json` are already in the
    `methods` UNIQUE key, and `method_id` is in the `geometries` one, so the same construct
    relaxed by both models is two rows.  What DID need fixing is every query that ordered
    by energy across method rows.  `_refresh_best_geometry` and
    `energy.reference._energy_row` said "highest rung, then lowest energy" — and MP-0 and
    OMOL-0 total energies are different quantities on different scales, so between them
    that rule picks a *model*, not a geometry, for every species, consistently, with
    nothing in the database saying so.  Energies are now compared only within a method
    row; between methods the rule is **stated**: charge-aware outranks charge-blind, then
    the older method row wins, so the pointer is deterministic and does not move when an
    unrelated model is installed.  `reaction_balanced_energy` additionally **pins the
    equation to the theory of its first term**, so a species that has an energy from the
    other model is named as missing rather than substituted.
  * An installed `mace-torch` that predates the `mace_omol` loader (< 0.3.14) reports as
    **not installed** for OMOL-0 and available for MP-0, with the upgrade in the hint —
    the same distinction rev 19 drew between a missing body and a missing install, one
    level down.  `mode_status()` takes the model, because "ml_go is available" is not a
    question that can be answered without it.
  * `SPEC_VERSION` 4 (`ml_model`, defaulting to None = "what this machine declares"; a v3
    spec is not back-filled, because it never expressed a choice).
    `ALGO_VERSIONS["energy_backends"]` 1 → 2: a method row now records `training_set`, and
    `spin_blind` beside `charge_blind`.  Old rows keep `algo=1` and are not re-labelled —
    they are not the same method as anything computed from here on, which is correct.

  304 passed, 4 skipped.

- *(rev 21)* **A re-run recomputed everything, and a run could not be stopped.**

  **The duplicate.**  Re-running an unchanged spec rebuilds the same constructs,
  recognises them by identity (D2) and hands back the geometry ids it already had — and
  rev 20's `queue_relax` then queued a relaxation for every one of them.  In the user's
  registry: relax tasks pointing three deep at the same source geometry, and **124
  completed relaxations whose result `put_geometry` discarded as a duplicate** — the
  calculation had already been paid for by the time anything noticed.  Checking after the
  compute is not checking.
  * `existing_relaxation()` answers "has this already been done?" **before** the task is
    queued, and again in the executor before the backend is called: between queueing and
    claiming, another worker may have done it, and the check is one indexed SELECT
    guarding an hour of xTB.
  * It needed `registry.find_method_id()` — a SELECT-only twin of `method_id()`, which
    registers on miss.  Right when you are about to store a number, wrong when you are
    asking whether one exists: that question must not create the row it looked for.
  * **The key is (source geometry, method, fidelity) — NOT the structure.**  Twelve raw
    constructs of one identity are twelve different starting points; in run 11 they gave
    two distinct minima 0.28 eV apart.  Deduplicating per structure would have collapsed
    those and silently discarded the second, which is the information D10/D11 exist to
    preserve.  `fidelity` is in the key as well as `method_id` because two rungs served by
    backends that describe themselves identically would otherwise collide — a test that
    asks for xTB and was handed an ML result is what put it there.
  * Measured, three consecutive `xtb_go` runs of one spec: **1.77 s, 0.11 s, 0.12 s**, and
    the relaxed-geometry count never moves off 9.
  * The redundancy WITHIN a run (many constructs of one identity) is untouched and
    deliberate: telling those apart is C2's θ_geom, which is still open.

  **The kill switch.**  `POST /api/runs/{id}/cancel`, and a stop button in the run
  inspector.  Cooperative, not a kill: the run is flagged `cancelling`, workers finish
  the task in hand and stop claiming, and everything already computed stays in the
  registry.  A worker killed mid-write is exactly the concurrency case ground rule 1's
  single insert path exists to avoid, and throwing away an hour of xTB to save ten
  seconds is a bad trade.
  * `cancelled` is a task status and a run status of its own.  **A build you stopped is
    not a build that failed** — the same distinction as `rejected` vs `failed`, and for
    the same reason: a run list where every abandoned experiment reads as a crash is a
    run list nobody trusts.  `finish_run` refuses to relabel a stop as `done`, which is
    otherwise exactly what the worker loop exiting normally would do.
  * `claim_task` refuses while a stop is in flight, not only `work()`: a separate worker
    PROCESS can be mid-loop when the flag arrives, and the claim is the one chokepoint
    every worker passes through.
  * `POST /api/runs/{id}/resume` puts the queue back.  Zero revived is a success when the
    run was still `cancelling` (its tasks never left `pending`), so the response says
    which case it was rather than only a count.

  292 passed, 1 skipped.

- *(rev 20)* **M7b — the runner relaxes.  Verified against real GFN2-xTB, not a mock.**
  Rev 19 recorded that no run mode had ever relaxed anything and put a flag in front of
  the hole.  This lands the executor behind it.

  * **A `relax` task, not a step inside the build.**  A completed `ligand` or `place`
    task emits a follow-up `relax` task at `priority=-10`, so the cheap enumeration drains
    first and what remains is all accelerator work.  The reasons are the ones the queue
    exists for: a failed relaxation retries without rebuilding, it survives a closed
    laptop, and one machine can drain a queue another filled.  `tasks.kind` already
    reserved the name.
  * **The construct is never replaced.**  `_execute_relax` writes a SECOND geometry row
    chained by `relaxed_from`, which is §6.2's ladder made real: one identity, several
    realisations, the cheap one recorded as having correctly pointed at the better one.
    A test asserts a failed relax leaves every construct intact and marks only its own
    task failed.
  * **Ligands are relaxed too.**  `energy.reference` refuses to subtract energies computed
    at different levels of theory, so a relaxed complex and an unrelaxed free ligand could
    never appear in one equation — the reference scheme would have had nothing to say.
  * **The device is declared, not detected.**  `config.compute_device()` reads
    `MOFSBU_DEVICE` (cpu | cuda | cuda:N | mps) and `MACEBackend` takes it; the value
    lands in the stored `methods` row, because one model on two pieces of hardware can
    differ in the last decimals.  A run prints its device in its first line, since an idle
    accelerator is otherwise only visible in `nvidia-smi`, an hour later, by accident.
    Detection was considered and rejected for ground rule 9's reason: a build should not
    decide on its own to seize hardware you are using for something else.
  * `RELAXATION_IS_EXECUTED` flips to True.  The flag stays, and `mode_status()` keeps
    reporting `backend_available` and `wired` separately, because "MACE imports" and
    "MACE will run" are different claims and conflating them cost a 500-structure run.

  **Verified end to end**, `run_mode="xtb_go"` against tblite 0.7.0:

      mofsbu run 1: mode=xtb_go  device=cpu  workers=1
      fidelity=RAW  n=  7   mofsbu/frame-directed-placement
      fidelity=FF   n=  2   rdkit/ETKDGv3+MMFF
      fidelity=XTB  n=  9   tblite/GFN2-xTB
      ladder: geometry 10 <- 1, E = -393.472 eV, converged

  **KNOWN GAP, recorded rather than hidden:** the relaxed coordinates are stored against
  the SAME structure identity without re-deriving the typed graph from them.  A relaxation
  that breaks or forms a bond should become a new L3 with a `derived_from` edge (D11,
  §6.2), and detecting that needs a coordinates-to-graph path this package does not have.
  Until it exists, a relax that tears a node apart will be filed under the identity of the
  node it destroyed.  The stored `qc` report is the partial guard.

  280 passed, 1 skipped.

- *(rev 19)* **M1 descriptor layer — and no run mode had ever relaxed anything.**

  **The bug first, because it invalidates a run's label.**  A 500-structure `ml_go` build
  left the GPU idle.  Not a device problem: `relax_geometry` and `single_point` are called
  from **nowhere outside `mofsbu/energy/`**.  `plan()` checked whether the backend was
  importable and then queued ordinary `place` tasks; `execute()` never branches on
  `run_mode` and only ever writes `fidelity=RAW`.  The registry says it plainly — 281 RAW
  geometries, 17 FF, **none at ML**, no `mace` row in `methods` — while `runs` records the
  spec as `ml_go` and the status as `done`.  Rev 16 shipped the pre-flight without the
  executor, which is worse than shipping neither: the check made the option look wired.
  * `energy.relax.RELAXATION_IS_EXECUTED = False` is the one flag, and `mode_status()`
    now reports **two independent facts** — `backend_available` (installed on this
    machine) and `wired` (the pipeline calls it).  Collapsing them is exactly how "MACE
    imports" reached the user as "MACE will run".  `available` is the AND of the two.
  * `plan()` refuses an unwired mode with `NotBuiltYet`, not `EnergyBackendUnavailable`:
    a missing body and a missing install are different failures, and installing MACE does
    not fix this one.
  * Latent behind it: `MACEBackend` defaults to `device="cpu"`, so even once wired the GPU
    stays idle until a device is chosen.  Both are M7b, sequenced next as a separate
    `relax` task kind so a failed relax retries without rebuilding.
  * The 281 stored geometries are **not corrupt** — they are correctly labelled RAW with
    the placer as their method.  What was wrong was the label on the run, not the data.

  **M1, with C8 resolved: the two halves are sourced differently on purpose.**
  * `data/reference/donor_descriptors.tsv` — 36 rows, **hand-curated**, one per donor type
    `sites.perception` can emit.  Aqueous pKa is context-dependent and no package covers
    these classes, so each row names its class of reference and rows that are judgement
    say `estimate` rather than borrowing a citation they do not have.
  * `data/reference/metal_descriptors.tsv` — 35 ions, **generated** by
    `scripts/build_metal_descriptors.py` from `mendeleev` (Shannon radii by charge, CN and
    spin state), with HSAB class, preferred CN and water-exchange lability curated inside
    that generator because no package carries them.  The package version lands in every
    row, so regenerating against a different `mendeleev` is a visible diff (ground rule 6).
    `mendeleev` is a dev dependency; the TSV is what ships.
  * **`pka` runs in one direction only**: the pKa of the acid whose deprotonation exposes
    this donor.  A neutral donor needing no activation (amine, pyridyl, ether) has an
    EMPTY pka — a meaningful answer, not a missing value.  Storing basicity in the same
    column would have put two quantities under one name; a test pins the ordering
    sulfonate < carboxylate < phenolate < alkoxide, which only holds if the sign is
    consistent throughout.
  * `live_dof` is **not** in the TSV despite being a schema column: it is defined by
    `sites.frames.live_dof()` and filled in at load, so the torsion model keeps one home.
  * `donor()` and `metal()` **raise on an unknown key**.  A default row would make "never
    characterised" indistinguishable from a measurement, inside a screening loop.
  * `descriptors/ease.py` is a declared stub naming the checkpoint that blocks it — C5 for
    `activation_ease`, C7 for `hsab_match`.  Both stay open: the tables are facts, the
    ease model is a policy, and shipping the policy unratified is how a leaning becomes a
    decision by accident.
  * `tests/test_descriptors.py` gates coverage **both ways** — every perceivable donor
    type has a row, and no row exists for a type nothing emits.  The perceivable set is
    read out of `perception.py` rather than hand-listed, so it cannot drift.

  268 passed, 1 skipped.

- *(rev 18)* **Every halide co-ligand was rejected by construction, and the message said
  "2 clash(es)".**  Trying iodide in place of the water that fills leftover coordination
  sites produced a run of rejections with no way to tell why.  The cause was one line:
  `placer.D_ML` held a distance per METAL and applied it to every donor, so a Zn(II)
  centre placed an iodide at 2.00 A.  Zn-I is 2.60.  The clash check then compared the
  short bond against van der Waals radii — iodine's 1.98 A against oxygen's 1.52 — and
  the two errors compounded.  Water passed the same test by 0.04 A, which is how a
  systematically wrong table survived: it was only ever asked about oxygen.

  * **`geometry/distances.py`** is the new node.  `d(M, D) = base(M) + delta(element)`,
    where `base` IS the old `D_ML` table (so every O/N-donor geometry ever built is
    bit-identical) and `delta` is a per-element offset **calibrated against typical
    divalent bond lengths, not derived from radii** — radii were tried first and are
    wrong in a consistent direction, because a dative M-O bond is ~0.12 A longer than
    r_cov(M)+r_cov(O) while M-I is about right, so the residual is not a constant.
    Unknown pairs fall back to covalent radii and **carry `source="covalent-radii"`**,
    which travels into the choice vector, the QC notes and the inspector: a QC verdict
    on an uncalibrated pair is evidence about this table, not about the chemistry.
  * The donor's **element is read off the molecule**, never parsed from the donor-type
    name.  `hydrohalide_X` and `halide_I` name the same iodine, and a donor type added
    later must not silently inherit oxygen's bond length.
  * The placer now assigns vertices on **unit** vectors (assignment scores angles, which
    are scale-free) and scales each one by its own donor's distance.  The chelate branch
    takes its bite angle from the law of cosines instead of a symmetric arcsine, so a
    mixed N,O or S,O pocket gets both bonds right; with d1 == d2 it reduces exactly to
    the old expression.  `d_ml=` still overrides everything, which is what the tests
    that pin an exact bond length use.
  * Result: THQ + iodide on Fe(III) builds clean at CN 4 and 6, as `[I-]` and as neutral
    HI.  Cl, Br the same.  *This is not a claim that Zn/I is good chemistry* — it is that
    the refusal now has to come from the chemistry rather than from a table that had
    never heard of iodine.

- *(rev 18)* **The run inspector: a refusal has to say what it refused.**  The console was
  the only place a run's reasoning appeared, and a console that refreshes a progress line
  is not somewhere you can read a rejection.  Everything below is stored on the task row,
  so it is still readable tomorrow.

  * **Structured outcomes.**  `tasks` gains `error_code`, `detail_json`,
    `structure_created`, `geometry_created`.  The message is for reading; the **code** is
    for grouping (200 rejections with one cause should be one line, and free text cannot
    be grouped — "closest 1.40 A" and "closest 1.41 A" are one finding and two strings);
    the **detail** is for diagnosis without re-running anything.
  * **QC reports carry their evidence.**  A clash now records both atoms, their elements,
    which ligand each came from, the measured distance, the limit it was measured
    against, and the overlap; a bad M-L bond records its target distance and where that
    number came from.  `QCReport.code` and `elements_involved()` are what turn a pile of
    refusals into "×212 qc_clash, elements Fe/I".
  * **Regenerated vs skipped, at a glance.**  `structure_created=False` is the D2
    idempotency case — the task ran and wrote nothing because the registry already had
    that identity.  That is a *success*, and it was indistinguishable from building
    something new, so a run of pure duplicates looked exactly like a run of discoveries.
    `attempts > 1` marks a task that had to be re-run.  Both are summary cards and
    per-task badges.
  * **Embed provenance.**  `embed_with_report` records the ETKDG random-coordinates
    retry, whether MMFF or **UFF** parameterised the relaxation, and the exception that
    used to be swallowed by a bare `except: pass`.  A UFF-relaxed conformer is not
    comparable to an MMFF one and a QC clash after a retried embed is as likely to be
    about the embed as about the chemistry — neither was visible.
  * **`co_ligand` with no perceivable donor is an ANSWER.**  This was `perceive(co)[0]`
    and an `IndexError` reported as a machinery failure, for what is a plain statement
    about the co-ligand.  It is now `co_ligand_no_donor` with a hint naming the fix.
  * **`/runs`** renders it: summary cards, causes grouped with counts (click one to filter
    the task list), the planner's never-queued skips beside the workers' rejections, and
    per-task rows saying what was attempted, what came back, and which flags fired.  It
    reads through a read-only connection — the builder writes specs and queues, the
    inspector does not write at all.
  * Gates: `tests/test_distances.py`, `tests/test_run_inspector.py`.

- *(rev 18)* **A latent migration bug, surfaced by adding four columns at once.**
  `_reconcile_columns` stamped every added column with the same migration version
  (`SCHEMA_VERSION * 1000 + len(added)`), which is a UNIQUE violation on
  `migrations.version` as soon as one revision adds more than one column — and the whole
  migration then rolls back.  No revision ever had, so it sat there until rev 18 added
  four to `tasks`; the failure mode would have been every existing registry refusing to
  open after a `git pull`.  One row and one version per column now, verified against a
  real 125-task `runs.db` and gated by `test_several_columns_can_be_added_in_one_revision`.

- *(rev 17)* **Labile-pattern audit: four of twelve new SMARTS could never match.**
  Twelve donor patterns were added to `sites/perception.py` (hydroxamate, oxime, imide,
  acyl sulfonamide, thiophosphate, selenol, peroxy, halide, and three that are gone
  again).  Probing each one against a molecule it must recognise found that **four never
  fired and one fired on the wrong atom**, and that nothing anywhere would have said so.

  The cause is a convention the module documents and the patterns did not follow: the
  donor is the **last atom of the match**.  Spelled the obvious way, an imide
  (`[CX3](=[OX1])[NX3H1][CX3]=[OX1]`) ends on a carbonyl oxygen that carries no hydrogen,
  so the match is made and then silently discarded by the `h_idx` lookup.  Four patterns
  failed exactly this way; `peroxy_O` as `[OX2H1][OX2][#6]` ended on **carbon** and
  duly offered to deprotonate the methyl of CH3OOH to a carbanion.
  * Fixed by putting the donor last, with `$(...)` recursive SMARTS where the environment
    has to be described around it.  `nhydroxy_N` renamed `nhydroxy_O` (its donor is the
    hydroxyl O, not the N).  `acyl_sulfonamide_N` moved **above** `sulfonamide_N`, which
    was claiming the same nitrogen first.  `phosphinate_O` dropped as redundant —
    `phosphonate_O` already matches it — and `dicarbonyl_CH` / `nitro_CH` dropped because
    carbon is not a donor type this package can place; their real donor is the
    delocalised enolate/nitronate oxygen, which `enol_O` already covers.
  * **Halides.**  A halide almost never belongs in a *labile* list: as a ligand it is
    already X- (a whole ligand, i.e. a `co_ligand` such as `[Cl-]`), and on carbon it is
    a leaving group.  The one protic case is free HX, so the pattern is named
    `hydrohalide_X` for what it does.  It exposed a real gap underneath:
    `_classify_anionic` handled O, S and N and returned `None` for everything else, so
    the chloride produced by activating HCl **perceived no donor at all on recall** —
    activation destroying the site it creates, which is the opposite of perceive-once
    (D5).  A `halide_X` branch closes it.
  * `tests/test_donor_patterns.py` is the gate: every pattern must have a probe molecule,
    must fire on it, and must land on the element its own name promises.  A SMARTS added
    without a probe fails the suite, which is the check that was missing.

- *(rev 16)* **M7 first half: energy backends, and a reference scheme that refuses bad
  subtractions.**  `energy/backends.py` puts xTB (tblite), MACE and a test double behind
  one protocol; `energy/relax.py` gets the body its signature has been waiting for since
  M3; `energy/reference.py` is the new part.

  **The thing that was actually wrong is not what §11 said it was.**  The risk register
  described the archived formation energies as "gas-phase GFN2-xTB on isolated highly
  charged anions", and the fix was assumed to be a *balanced* equation.  Writing the
  balance checker disproved that: the legacy scheme

      E_form = E(EBU, q) - E(M^q+) - SUM E(free ligand anion)

  **balances**.  Atoms and charge both.  `docs/reports/ni_btc_report.md` even calls it
  "charge-conserving", correctly.  A balance check alone would have passed the equation
  whose Ni/EDTA verdict later reversed from "-8.5 eV, a deep trap" to "-0.3 eV, near
  parity" the moment a medium was added.  Balance is necessary and **not sufficient**,
  and a scheme that only checked it would have been a fix in name.

  So there are two gates, not one.  The second asks whether the two sides are comparable
  chemistry, and fails the legacy equation on three counts it can measure off the typed
  graph: a **bare ion** (a lone charged metal atom, the `E(M^q+)` term), a **naked
  polyanion** (a metal-free species with |charge| > 1, the `E(BTC^3-)` term), and
  **coordination change** — the count of metal-donor dative bonds must be equal on both
  sides.  That last one is the sharp instrument: it is what separates a ligand-exchange
  equation, where the metal is coordinated throughout and the errors cancel, from a
  formation-from-free-ions equation, where six bonds appear out of nothing.  A test
  asserts the archived equation balances *and* is still refused, so the distinction
  cannot quietly collapse back into a single check.
  * `strict=False` reproduces a legacy number on purpose; the result carries
    `isodesmic=False` and `store_reaction_energy` refuses it without `force=True`,
    stamping `NOT-ISODESMIC:bare_ion,...` into the note when forced.  The caveat travels
    with the number instead of living in a report nobody re-reads.
  * Mixed levels of theory in one equation are refused; a **charge-blind** backend (MACE
    sees elements and positions, not formal charge) is refused on any charged equation,
    which is a property of the `methods` row, not a docstring.  A species with no energy
    is **named**, never skipped — dropping a term from a balanced equation is how you get
    a confidently wrong number.
  * The equation's fidelity is the **weakest** rung in it.  An xTB product minus a
    raw-construct reagent is a raw-construct number.
  * **The spin convention is code now.**  The archived runs used minimal spin for Ni(II)
    and a fixed sextet for Fe(III), passed in through `METAL_MULT`.  Both come out of
    `high_spin_multiplicity` / `minimal_multiplicity`, and which one was used lands in
    the stored `MethodSpec`.  `check_spin` refuses a multiplicity the electron count
    cannot reach — xTB will happily return a number for an even-electron doublet.
  * `MethodSpec` moved to `_types` beside `Fidelity` (one definition, no energy->registry
    dependency; re-exported so every existing import still works).  `xtb_go` joins
    `RUN_MODES` and `SPEC_VERSION` is 3 — no field changed, but a v3 spec must be refused
    by a v2 build with "newer than I understand" rather than a bare run_mode error.
  * `available_modes()` now asks the backends whether they import, so the UI's disabled
    options track the machine.  DFT stays a `NotBuiltYet` — there is no external code
    wired up, and an option that silently ran xTB instead is the failure ground rule 8
    exists for.  `EnergyBackendUnavailable` ("install it") is deliberately a different
    exception from `NotBuiltYet` ("it is not written"): the laptop and the workstation
    give different answers to the first and the same answer to the second.

  **Exit gate: half done, and the other half is blocked on missing data.**
  `scripts/regress_m7.py --refs` recomputes the four archived Fe(III) reference energies
  from `legacy/fe_btc_refs.json` — same species, same method — which checks the backend
  is the calculator that produced the archived numbers.  The ranking regression the plan
  asks for cannot run: `ni_btc_report.md` cites `ni_btc_outputs/` and
  `ni_btc_xtb_results.csv`, neither is in the repo, and `legacy/ni_btc_results.csv` has an
  **empty `formation_eV` column**.  The archived ranking currently exists only as a table
  in a markdown report.  Stage 2 is a declared stub that says exactly this rather than
  regressing against numbers that are not there.

- *(rev 15)* **Migrations that actually migrate.**  Submitting a run against a registry
  created one revision earlier failed with `no such column: runs.diagnostics_json`:
  `migrate()` only ran `CREATE TABLE IF NOT EXISTS`, which does nothing to an existing
  table, so no column added after a database was first written had ever reached it.  It
  now builds the target schema in an in-memory database (letting SQLite parse its own
  schema rather than parsing SQL by hand), adds missing columns via `ALTER TABLE`,
  recreates views — `CREATE VIEW IF NOT EXISTS` silently keeps a stale definition, which
  had left `v_structures` out of date on older files — and records each change in the
  `migrations` table.  Destructive differences are reported and left alone.  Verified
  against the user's own `data/runs.db`, which upgraded in place and then ran their
  anthrarufin/Cu spec to 11 Cu complexes.  **Ground rule 7 added** to say so, since this
  was the second schema change in two revisions to silently break existing data (spec
  files were the first).
- *(rev 14)* **A run that builds nothing now says why**, plus a spec browser in the UI.
  Reported case: anthrarufin + Cu perceived its sites and produced three ligand records
  and no complexes at all.  The spec was correct.  The planner skipped every coordination
  candidate because `co_ligand` was null while the coordination list asked for CN 4 and 6 —
  a bidentate chelate uses two sites and there was nothing to fill the rest — and it did so
  **silently**, so "your filter matched nothing" and "it worked" were indistinguishable
  from outside.  `plan()` now records a diagnostic for every skipped candidate with a
  reason and a concrete hint, stored on `runs.diagnostics_json`, returned by the submit
  endpoint and shown in the page.
  * `allow_unsaturated` added (default off): builds the coordinatively unsaturated product
    instead of skipping.  Off by default because quietly building something smaller than
    asked for is the failure this project keeps rediscovering.
  * Coordination geometry now follows the CN **actually** built, not the requested one —
    after collapsing to an unsaturated product the old code asked for tetrahedral with two
    sites, which the placer rightly refused.
  * A placer refusal is a **rejection, not a failure**.  "A bidentate ligand cannot span a
    linear two-coordinate centre" is chemistry answering; recording it as `failed` makes a
    run full of sound chemistry look like a run full of bugs.
  * **Specs are versioned.**  Adding `run_mode`/`allow_unsaturated` broke every spec
    already on disk, including the tracked reference one; `SPEC_VERSION` is 2 with a
    migration from 1, unknown fields are refused rather than ignored, and a FUTURE version
    is refused rather than guessed at.
  * UI: `/api/specs` lists seed specs from `data/reference/` and `data/specs/` with their
    molecules, metals and degree; one click loads a spec back into the form; non-spec JSON
    (the molecule library) is filtered out rather than listed as broken.
- *(rev 13)* **Spec builder UI, and the first real concurrency bug.**
  `mofsbu/ui/builder.py` + `static/builder.html` at `/builder`: SMILES entry with a live
  RDKit 2D depiction and a read-out of what the pipeline sees (donors, chelate pockets with
  their structural descriptors, how many distinct activation states), a named molecule
  library persisted to `data/reference/molecule_library.json` (tracked, so it travels), the
  run's molecule and metal lists, construction options, and run submission.  Runs execute on
  a background thread and progress is polled from the task table — the page can be closed
  and reopened without losing anything, because the state was never in the page.

  * **Metal centres are optional and first-class.**  A spec with no metals is a molecular
    construction (COF, cage), not a degenerate case; `BuildSpec.__post_init__` requires
    molecules and never metals.  Metal-free runs currently produce activation states and
    sites; joining molecule to molecule is still M5, the same stub that gates degree >= 2.
  * **Unimplemented options are labelled by the BACKEND.**  `/api/capabilities` reports
    which run modes can execute (`energy.relax.available_modes`) and the page renders from
    it, so a disabled option cannot drift out of date against a hard-coded string in the
    markup.  ML and DFT optimisation are shown, disabled, tagged "not implemented — M7",
    and refused server-side at plan time with the reason.
  * The viewer stays read-only.  The builder writes spec files, library entries, and
    run/task rows — never a structure, geometry or label.  Those still only arrive through
    `registry.api` from a worker.

  **The bug the UI found:** submitting two runs at once failed about two times in five with
  `IntegrityError` on the identity constraint.  `put_structure` reads before it writes, so
  two workers both miss and both insert.  *Idempotency is not concurrency safety* — the
  earlier claim that idempotent writes made parallel workers safe was untested, and wrong.
  The UNIQUE constraint is what makes the race safe rather than silently duplicating, so
  the fix is to let it arbitrate and re-read, not to add locking; `put_geometry` and
  `method_id` had the same shape and got the same treatment.  Two deterministic tests now
  interleave two connections explicitly rather than relying on the flake.
- *(rev 12)* **Work is queued, not called** — the decoupling that makes MPI/CUDA a
  configuration change rather than a rewrite.  `mofsbu/spec.py` (a build is serialisable
  data with a content digest), `runs` + `tasks` tables with an atomic IMMEDIATE claim,
  `registry/jobs.py`, `mofsbu/runner.py` (plan / work split), `scripts/run_spec.py`, and a
  worked spec at `data/reference/spec_zn_thq.json` — **that file is the input interface:
  edit it and re-run**.  Nothing assumes planning and execution share a process, a machine
  or a moment, so an MPI launcher or GPU worker becomes another consumer of the task table.
  `rejected` is distinguished from `failed`: a candidate that fails QC is an answer, not a
  crash, and conflating them makes "produced nothing" indistinguishable from "broke".
  Honest limit recorded: SQLite's locking is fine for a workstation with local disk and not
  dependable on a shared cluster filesystem, so no signature in `jobs.py` mentions SQLite.

  **Ground rule 7 added** (agreed with the user, plus one clause): a missing function gets
  a stub with its real signature rather than reshaping the pipeline around what is currently
  implementable — *and the stub must fail loudly*, never return a plausible default, because
  a stub that quietly answers is indistinguishable from a working function until the answers
  are wrong.  Applied immediately: `assembly.join` (`compatible`, `join`, `grow`,
  `BuildingBlock.open_sites`) and `geometry.placer.place_multicentre` are settled interfaces
  that all raise `NotBuiltYet` naming their milestone.  `degree > 1` therefore refuses with
  an explanation instead of silently building a mononuclear complex.

  **Ground rule 8 added:** parallelism is opt-in and the laptop is the default.  Nothing
  spawns a process unless `MOFSBU_PROFILE=workstation` or `MOFSBU_WORKERS=N` is set; an
  unconfigured machine runs one in-process worker.  A test asserts that a run on an
  undeclared machine never touches `multiprocessing.Process`.
- *(rev 11)* **Reference cases became an artifact instead of a claim.**  The 13-molecule
  validation in rev 10 ran in a throwaway shell one-liner: nothing was written, nothing was
  re-runnable, and the only evidence it happened was a paragraph saying so.  Now
  `data/reference/ligand_cases.tsv` holds the cases (tracked — it is the one part of
  `data/` git keeps), `scripts/check_cases.py` runs them and exits non-zero on
  disagreement, and `tests/test_reference_cases.py` parametrises them into the suite so a
  case added there is a permanent regression guard.  **The TSV is the interface for new
  test cases**: add a row, no code changes.

  It earned its keep on the first run by failing two cases — both of which were MY
  expectations, not the code: oxalic acid has 3 protomers, not 4 (its two mono
  deprotonations are symmetry-equivalent), and BTC does chelate, through a single
  carboxylate's own two oxygens as a 4-ring.  Both rows are annotated EXPECTATION
  CORRECTED with the reasoning, so a later reader can see the expectation moved and why —
  rather than finding a number that silently matches whatever the code emits.

  Also noted: generated `.db` files and xyz folders written under `data/` had disappeared
  from disk between runs while `data/store/` survived, which is the OneDrive hazard flagged
  in rev 3.  Set `MOFSBU_DATA` outside the synced tree; the reference cases are unaffected
  because they are tracked rather than generated.
- *(rev 10)* **General driver (`scripts/build.py`) + five defects it exposed.**  Any SMILES
  can now be run through the whole pipeline; `--dry-run` reports protomers, donors and
  pockets without writing.  Enumeration is liberal and identity deduplicates; rejections
  are printed with reasons rather than dropped.  Pointing it at ordinary chelators found:

  * **`pocket_type` was another taxonomy** ("dioxolene", "enolate-carbonyl", ...).  Pockets
    are now described structurally — chelate ring size, how many donors are anionic, which
    donor types — and selected by predicate (`find_pocket(ring_size=5, n_anionic=2)`).
  * **Only 4- and 5-membered chelates were findable.**  Pockets were matched by "attachment
    atoms bonded or identical", which silently misses every 6-ring — including salicylate,
    whose 6-membered chelate is the reason anyone uses it.  Now found by shortest path.
  * **`binding_modes` gated which donors could chelate** — a per-donor-type table that
    denied bipyridine and ethylenediamine any pocket at all.  Whether two donors can
    chelate is a property of the PAIR, so the gate is gone.
  * **Rotatable-bond counting included the bonds at the donors.**  A donor lies on its own
    bond axis, so rotating that bond cannot move it; counting them made every hydroxyl look
    flexible and let a 7-ring "chelate" across a benzene pass as reachable.  Interior bonds
    only (this is what `legacy._interior_rotatable_bonds` did; the port had lost it).
  * **The site frame picked an arbitrary SIDE.**  In tilted mode the axis was rotated about
    a plane normal whose sign came from whichever substituent RDKit listed first, so
    adjacent ring donors could be handed axes 155 degrees apart and a good pocket looked
    impossible.  An sp2 donor has two real lone pairs: the side IS the torsion well (D13),
    so `site_frame(..., well=)` selects it and the pocket test searches both.

  **Feasibility is calibrated, not guessed.**  A rigid pocket must put a metal at a sane
  bite angle and M-D distance without standing inside the ligand.  The M-D cut (1.35) was
  measured: rigid pockets that must be found sit at 1.08-1.14, rigid pairs that must not at
  1.55-1.63.  The predecessor was a raw "predictions within 1.6 A" test that rejected
  doubly-deprotonated THQ's own chelate at 1.61 — a hundredth of an angstrom deciding
  whether the project's central pocket exists.  Verified against 13 reference molecules,
  positive and negative: catechol, salicylate, acac, bipy, en, oxalate, phenanthroline,
  biphenyl-2,2'-diol found; resorcinol, benzene-1,4-diol, phenol, benzene, ethanol not.
- *(rev 9)* **Configuration taxonomy deleted; descriptors derived from Aut(parent).**
  `classify_configuration` was a three-entry lookup on ring distance
  (`{1: ortho, 2: meta, 3: para}`) — a promise to enumerate chemistry in advance that had
  nothing to say about a five-membered ring, two sites on different rings, fac/mer, or any
  scaffold nobody wrote down.  It was also never load-bearing: the 16 -> 7 collapse came
  entirely from L1 hashes, and the names were painted on afterwards.

  * **Automorphisms promoted out of the canonical-labelling search** (`atom_orbits`,
    `automorphism_generators`, `automorphism_group`).  They were already being discovered
    and used for pruning, then discarded — the same move as promoting the site frame out
    of the placer (D13).  Symmetry can now be *asked about*, not just exploited internally.
  * Two activation selections are the same configuration exactly when a symmetry of the
    **parent** maps one onto the other.  The descriptor is the canonical orbit
    representative (`cfg(0,2)`), generated and unique within the family, plus a
    **separation profile** — sorted pairwise topological distances — as the invariant a
    human can read (`sep(3)` is the adjacent pair).  No chemistry is encoded anywhere.
  * Verified general: BTC's three carboxylates are mutually equivalent so every
    doubly-deprotonated selection is ONE configuration (a ring-distance table would have
    called them all "meta"); a four-membered ring, which has no ortho/meta/para at all,
    still gets correct distinct descriptors.
  * **Selection is structural too.**  The build no longer asks for "the ortho protomer";
    it asks for the q-2 protomer that *presents a dioxolene pocket*, and which descriptor
    that turns out to be is a result.  A test asserts exactly one of the three qualifies,
    and independently that it is the one with the smallest separation.
  * A test asserts the orbit partition and the L1 partition agree — two independent routes
    to the same answer, so a disagreement means one of them is wrong.

  **Where configurations belong.**  For THQ protomers, ortho/meta/para is an **L1**
  distinction and always was: the protons sit on different oxygens, so the graphs differ
  and L1 separates them exactly.  The descriptor explains an existing distinction; it does
  not create one.  `?L2` remains for the genuinely different case — same graph, different
  spatial arrangement (cis/trans at a metal centre, fac/mer, Delta/Lambda) — which is M5.
  When it lands it uses this same machinery: L2 is orbits of the coordination sphere under
  Aut(complex), resolved by geometry.  Familiar words stay available as display-only
  aliases keyed on a descriptor, in exactly the way fragments get names, and nothing in the
  pipeline depends on anyone having supplied one.
- *(rev 8)* **Labels became a projection; search became structural.**  `display_label` was
  composed from `TypedGraph.name`, a hand-typed string — so authored examples read
  perfectly and anything the enumerator generated collapsed to a bare formula that
  collides across isomers.  Worse, the viewer's free-text search matched on it, which
  makes a query depend on whether someone had named the thing.

  * `mofsbu/naming.py` composes a label from the graph alone: metal centres plus ligand
    fragments with counts and bridging, e.g. `Zn[H2O]2[THQ-2H(ortho)] q0`.  No author name
    is consulted anywhere.
  * `structure_fragments` (fragment L1 hash, formula, count, bridging) makes "which
    structures contain this ligand" an **indexed join on fragment identity**.  `find()`
    gains `fragment_l1` / `fragment_formula`; the viewer's `q` searches whole formula, L0,
    and fragment formula — never a label.
  * `fragment_aliases` names a **fragment once**, not each structure containing it; aliases
    are display-only, so adding or changing one moves no query.  `relabel_all` refreshes
    the cached labels.
  * `set_display_label` is **removed** — there is no longer any way to write a label by
    hand — and `display_label` is out of the sortable set.  `verify()` fails if a stored
    label or fragment decomposition disagrees with the graph.
  * Tests assert the invariant directly: a string that exists only in a label
    (`"paddlewheel"`) must return zero rows.

  **Placeholders are explicit and ugly on purpose.**  Every label carries `?L2` because
  configurational isomers are not distinguished yet (M5) — so ortho / meta / para siblings
  visibly share a label rather than appearing to be properly named.  `n_open_sites` stays
  NULL and a separate `n_perceived_donors` holds what was actually counted, because open
  vs occupied needs `site_state`, which does not exist yet.  Nothing incomplete is dressed
  up to look finished.
- *(rev 7)* **Viewer thread bug fixed.**  Every request 500'd under a real server while the
  whole test suite stayed green: FastAPI runs a synchronous `yield` dependency in one
  threadpool thread and the endpoint that consumes it in another, so the per-request SQLite
  connection crossed threads and sqlite3 refused it.  Connections are now opened with
  `check_same_thread=False` — safe here because one request owns a connection from open to
  close and it is read-only.  The regression test asserts the property directly (open on one
  thread, execute on another) rather than firing concurrent requests at TestClient, which
  reuses a single worker and passes either way; the useless version was written first and
  discarded after checking that reverting the fix did not make it fail.  **Any test claimed
  as a regression guard should be verified to fail without the fix.**
- *(rev 6)* **Activation states enumerated instead of chosen** (`sites/protomers.py`).  The
  first Zn/THQ build hard-coded "deprotonate one, deprotonate two" and picked hydroxyls by
  list index, which is not activation-at-viable-sites, it is a script author guessing.  THQ
  has four acidic hydroxyls: 16 subsets, which the L1 hash collapses to **seven distinct
  protomers** — nothing is told the molecule's symmetry, the identity layer discovers it.
  The dianion splits into **ortho / meta / para**, and that distinction is chemistry, not
  labelling: `sites/model.pocket_type` shows only the ortho dianion presents a **dioxolene**
  pocket (two anionic oxygens on adjacent carbons), so meta and para THQ(2-) carry the same
  formula and charge and cannot chelate at all.  Coordination is now built on the pocket
  asked for by name (`find_pocket(kind="dioxolene")`) rather than whichever came first;
  the singly-activated enolate-carbonyl complex is kept as a transient.  Deprotonation is
  recorded as a reaction edge with ammonia as the base, so the counterion's charge
  accounting is provenance rather than assertion.

  Known limitation: placement is rigid, so a chelate keeps the FREE ligand's bite angle —
  the dioxolene pocket comes out near 97 degrees where a bound catecholate sits nearer 85,
  because the free dianion's two O(-) repel.  Correct at `raw_construct` fidelity; it wants
  the relaxation of M7, and the geometry ladder is what records the difference.
- *(rev 5)* **Molecular input, sites, and the N=1 placer landed** on the Zn / THQ /
  ammonium test system.  `graph/from_mol.py` (SMILES -> typed graph, with D15 charge
  placement: localised charge stays on an ammonium N, delocalised charge goes to the graph),
  `sites/perception.py` (ported from legacy), `sites/frames.py` (D13 promoted out of the
  placer), `sites/model.py`, `geometry/embed.py` (ETKDG + FF), `geometry/qc.py` (ported),
  `geometry/placer.py` (frame-directed single-centre placement), `registry.put_sites`.
  Four real Zn complexes built, QC-clean, registered with sites — `scripts/build_zn_thq.py`.

  Four defects found and fixed on the way, three of them inherited:
  * legacy perception saw **nothing** on THQ — its ring is not aromatic so `phenolate_O`
    missed the hydroxyls, and C=O was never a donor at all.  Added `enol_O` and
    `carbonyl_O`; the pocket a metal actually binds is the enolate plus its neighbouring
    carbonyl.
  * `GetTotalNumHs()` counts only IMPLICIT hydrogens, so on hydrogens-explicit molecules
    every H-count test in the classifier read zero — water was not a donor and an N-H
    heteroaromatic would have passed as pyridyl.
  * perception rejected any charged atom, so **deprotonating a donor destroyed the site it
    created**; a structure recalled from the registry is normally already activated.
  * the placer handed chelates polyhedron vertices in table order, which on an octahedron
    is a **trans** pair no five-membered ring can span; and forcing a rigid chelate onto
    fixed vertices strained Zn-O from 1.85 to 2.39 A.  Vertices now choose the sector and
    the ligand's own donor-donor distance sets the bite angle — every Zn-O is 2.000 A.
- *(rev 4)* **Integrity checking added** (`registry/verify.py`, `scripts/verify_registry.py`,
  wired into `scripts/check.sh`).  Ground rule 1 said the registry is written only through
  `registry.api`; the demo seed wrote raw INSERTs and produced 40 rows describing impossible
  molecules — a paddlewheel with no M-M bond, `muN` on a two-metal node, 8 dative bonds recorded
  as 3, one geometry shared by four structures, and every `typed_graph_hash` pointing at a blob
  that was never stored.  Nothing caught it because nothing compared a column to its graph.
  `verify()` re-derives every derivable column from the stored typed graph and reports
  disagreements, separating **error** (contradicts its graph) from **stale** (older algorithm
  version — recompute, not corrupt).  Ten tests break something on purpose and assert it is
  reported, because a verifier that only says "fine" is worse than none.  Example structures moved
  into the package (`mofsbu/examples.py`) so tests, scripts and the demo registry share one source
  of real chemistry; the seed now builds through the API.  Placeholder geometry
  (`geometry/layout.py`, spring embedding) is labelled `spring-embed-3d` and synthetic energies
  `synthetic-demo`, so neither can be mistaken for a calculation in the viewer.  `depth` on
  reaction edges reclassified live-from-M3, not reserved-for-M8.
- *(rev 3)* **M3 core landed** — schema (14 live + reserved tables, `v_structures` read view),
  content-addressed `BlobStore`, `Registry` with migrations and algo-version bookkeeping, and the
  single write surface `put_structure`/`put_geometry`/`put_reaction`.  Identity, the canonical
  order and the derived query columns are persisted; duplicate inserts collapse to one row with
  two provenance edges.  **M3.5 viewer landed** in parallel (FastAPI + 3Dmol.js, read-only).
  Schema amendments from viewer feedback: `structure_metals` child table, `min_depth` on the
  view, a stated delimiter convention for set columns.  Added `mofsbu/config.py` (`MOFSBU_DATA`)
  so the registry can live outside a synced folder, and a journal-mode probe in `Registry` that
  degrades WAL -> TRUNCATE -> MEMORY instead of failing at commit with a bare I/O error.
  Legacy-corpus ingest is blocked on a charge/multiplicity decision — see M3.
- *(rev 2)* Added §2.5 **interface architecture**: inputs and outputs split, inputs move to a
  declarative YAML spec (making every UI a thin editor of it, per D13), outputs get a read-only
  FastAPI + 3Dmol.js viewer.  Inserted **M3.5** before M4 so the site-frame work can be debugged
  visually.  M3 gains denormalised query columns for all four filter axes (composition,
  connectivity/binding mode, energy/fidelity, provenance) and a derived non-identifying
  `display_label`.  Recorded that a desktop GUI and any run-launching UI are deferred, and named
  the seams they would attach to.
- *(rev 1)* Initial implementation plan: ground rules; package map with API signatures; milestone
  spine M0–M9 with exit gates; functionality ledger; test strategy; salvage ledger for `legacy/`;
  open checkpoints C2/C5/C6/C7/C8 placed as decision gates; risk register with declared escape
  hatches (notably the M6 template fallback).
