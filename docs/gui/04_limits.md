# What the GUI cannot do yet

Written as limits rather than omissions, because the page states most of them itself —
`/api/capabilities` carries the notes the UI renders, so the boundary is backend-declared
rather than folklore.

## Degree is capped at 1

`BuildSpec.degree` defaults to `1` and `capabilities.max_degree_implemented` is `1`.
Degree 1 means *complete one centre's coordination sphere*. Polynuclear and extended
growth are not submittable from the page.

The page's note says degree 1 is the only degree it submits and that polynuclear nodes are
built from a route spec with `scripts/run_spec.py` (below). `assembly.join.grow(toward=…)` and
`assembly.trace.trace_back` build a polynuclear node step by step and take one apart (D41), but
only as library calls: no run and no page uses them yet.

## The S4 work is not directly exposed

M6/S4 added a **declared nucleus** (`MetalMetal`, an M–M distance the caller states)
and **reserved vertices** (`place_mononuclear(reserve=)`). Neither has a control on the
builder page:

- There is no field for a metal–metal distance, which is consistent — the function refuses
  to invent one and the page has nowhere to declare it.
- There is no vertex-reservation control, and there does not need to be: the runner now
  reserves a mutually-cis set automatically whenever a rung leaves two or more vertices
  open. That is the S4 capability reaching the GUI **as behaviour rather than as a
  control**, and it is why co-ligand ladder runs stopped producing `chelate_cannot_span`.

## Ligands of three or more donors are spec-file only

A v10 spec's `max_denticity` (default 6) lets a ligand bind one metal through 3+ donors
(dien, tren, EDTA), each arrangement planned as its own placement (fac and mer are two). The
builder page posts `spec_version: 1`, which migrates to `max_denticity: 2`, so the page plans
pairs only and has no control for it. Edit the spec file to use it.

## Relaxation precision is not a page control

`relax_dtype: "float32"` relaxes with MACE in single precision and finishes in double (D33): about
4× faster on Cu–anthrarufin complexes, with double-precision energies, and repeatable
(deterministic kernels, TorchScript fusion off). It is the default from spec v14 (D37), and the
builder page sends it explicitly, since it posts `spec_version: 1`; double precision
(`"float64"`) is spec-file only. Its relaxations are filed under their own method rows, so a run
in one precision does not reuse the other's.

## Solvation media are spec-file only

A v11 spec's `solvation_media` names the continua a finished `pathways` run corrects its
energies into: `alpb:water` (the default) and/or `alpb:dmf`. The builder page posts
`spec_version: 1`, which migrates to water alone, and has no control for it. Edit the spec
file, or add a medium to an existing registry with
`scripts/solvate.py --db … --medium alpb:dmf --workers N`. In `alpb:dmf`, a released proton
still goes to H₂O/H₃O⁺ unless **H⁺ to** names a base (dimethylamine, formate) — choose one
that is in the synthesis.

## Construction routes are spec-file only

A v9 spec can carry `routes` — explicit join-by-join constructions, which is how a
polynuclear node is built from a spec (`assembly/route_steps.py`; the M6/S5 specs in
`data/reference/spec_m6_s5_*.json` are the worked example). The builder page has no
control for them and posts `spec_version: 1`, so a spec it submits never has routes. A route
spec loaded into the page is flagged — the routes are listed as something the page cannot
send, and saving or submitting asks first — because resubmitting it from the page drops them.
Run a route spec with `scripts/run_spec.py`. The same check covers every other field the page
has no control for (it always posts the v13 default threshold, `relax_fmax: 0.05`, D35): a geometry choice (the salt-study specs), `relax_fmax`/`relax_steps`,
`relax_dtype`, `max_denticity`, `solvation_media` and the seed. The runs page lists a route task by its name. The page also has no control for `MOFSBU_MACE_CUEQ` (D36): a server started with it set passes it to the runs it submits.

## A spec you submit is never cut; a large one is flagged

A spec you submit — from the builder page or `scripts/run_spec.py` — is planned **in full**,
whatever its size. Above `runner.MAX_PATHWAY_TASKS` (12000 tasks) the estimate adds a `large`
entry and the builder page shows an amber *large run* line; that is a warning about compute
time, not a limit. (Until 2026-09-24 the ladder was cut at the cap and `MAX_COMPOSITIONS` cut
the composition list — the latter silently.)

The caps still exist for planning the **backend starts on its own**:
`enumerate_plan(spec, guard=True)` cuts at `MAX_PATHWAY_TASKS` and `MAX_COMPOSITIONS` (4000 per
metal/count/CN) and reports each cut with `cap` and the uncut size (`uncapped_tasks`), which
`estimate` returns under `capped` and the builder page shows in red.

Sizes, measured on `data/reference/spec_ni_thq_cl_slice.json` re-read as a v8 spec:

| `co_ligand_counts` / window | tasks | large? |
|---|---|---|
| `fill` (what the v7 file plans) | 722 | no |
| `range`, window 0 (no steps) | 243 | no |
| `range`, window 1 | 1141 | no |
| `range`, window 2 (**default**) | 2041 | no |
| `range`, window 3 | 2521 | no |
| `range`, window 2, CN `4,6` | 3059 | no |

The salt study's acetate spec (`spec_salt_nioac2_thq.json`, tHQ up to two protons, CN `4,6`,
window 2) plans 11,064 tasks, just under the warning. To make a run smaller: narrow
`max_distinct_ligands` or the CN list, lower the window, or use `fill`.

## Placer refusals leave holes in a co-ligand ladder

A rung the placer refuses is a rejected `place`, and every step onto it is rejected with
`pathway_parent_missing`. That is now an answer about the chemistry rather than the placer's
vertex bookkeeping: an octahedral centre with chelates and empty vertices builds (B21, fixed),
and what is still refused there — a neutral catechol chelating through its O–H, say — is
refused for a clash QC can name.

## Columns that exist but are empty

`/api/filters` returns `reserved_inactive`, naming each column and the milestone that will
populate it. Currently NULL in a fresh database:

| Column | Table | Filled by |
|---|---|---|
| `donor_types` | structures | M4 |
| `n_open_sites` | structures | M4 |
| `binding_modes` | structures | M5 |
| `choice_vector_json` | geometries | M5 |
| `depth` | reactions | M8 |

Their filters keep strict SQL semantics — NULL never matches — so the control is disabled
with a reason rather than quietly returning nothing.

## Metal-free runs stop early

Metals are optional and a purely molecular construction is a first-class case, but joining
molecule to molecule is M5 work that is not on this path yet. A metal-free run currently
produces **activation states and sites only**.

## Run modes depend on what is installed

`ml_go`, `xtb_go` and `dft_go` are offered only when their backend can run here: MACE, tblite, or
GPU4PySCF with a declared CUDA device. `mode_status()` decides, and the page reports
`available: false` with a note rather than failing at submit time. The `ml_go` model picker lists only installed
models.

## With "All N GPUs", DFT needs at least two workers

Each spawned relax worker sees only its own card. A run with one worker drains its queue
inside the server process, which sees every card, and GPU4PySCF spreads over every card it
can see (#70), so DFT refuses to run there and says why. Declare two or more workers, or a
single card. ML relaxations are not affected: they use the first card.

## The energy graph does not search, score or rank

The graph page composes routes **you** walk. It will not find them for you, and it puts no
route above another.

- **No path search.** There is no "show me the cheapest route to this structure", and no
  "find me an exchange". Every step is chosen, one hop at a time, from what the registry
  records (plus derived splits when asked). Walking back to a shared parent and forward again
  composes an exchange only because you walked it.
- **No scoring, no ranking, no barrier.** The legend reports each route's total, its worst
  single step and its rung. It does not order routes, call one better, or estimate a barrier.
- **A pivot is not a barrier.** Where a composed route turns, the node's `y` is how the
  composition is booked — the bare parent plus every ligand on both sides — not a height the
  exchange passes over. Nothing on the page says whether the exchange is dissociative. A pivot's
  `y` must never feed a barrier proxy (C6), and the legend gives no worst step for such a route.

That is a boundary rather than an omission. Ranking needs a barrier proxy and a decision about
partner dependence — **C6** and **C7** in `DESIGN_registry_assembly.md` — and both are
explicitly scheduled for M8, at the point where the code first forces the call. A drawing tool
pre-empting them would be answering a question nobody has decided how to ask.

What the page will say instead is when two routes *cannot* be compared: it tracks what each has
shed and badges a route whose accounting differs from the others'. [B19](../BUGS_details.md#b19) records
where that warning is still in the wrong place.

**Derived splits are two-part only.** `decompositions` finds pairs of existing structures whose
atoms and charge sum to the target; a three-way split is the ladder M8 builds. And they are a
full scan of the structures table, so they are asked for rather than always on — except at a
node whose recorded edges cite nothing, where derivation is the only answer available.

## Free energies are not on the pages

A reaction can be priced as ΔG(T) from stored vibrational spectra
(`reaction_balanced_energy(..., temperature=T)`, D38), but no page offers a temperature yet:
the energy graph shows electronic ΔE only. Spectra are made with `scripts/thermo.py` from the
command line.

## One solvent, and the medium is not checked against the spec

The `/graph` medium select takes one `model:solvent` token per equation, so a route is priced
in one pure solvent or in gas. **Solvent mixtures are out of scope** (`WORKPLAN_solvation.md`
§3a): nothing builds or prices a MeOH/H₂O shell or continuum.

The spec's co-ligand and the page's medium are still **chosen separately**, and nothing checks
that they agree — a ladder filled with water can be priced in another continuum. Deriving both
from one medium named in the spec is decided and not built (`WORKPLAN_energy.md` stage 0), as is
refusing to price a structure that has no solvated root to compose from.

## Scheduling is by hand

A run goes where you send it (D34); nothing picks hardware or reorders work for you.

- **One run at a time per server.** Runs submitted to the server wait in order of
  submission. There is no reordering and no priority; stop a queued run and resubmit it to
  change its place.
- **Slurm schedules the cards only where the node declares them.** With GPU GRES (and
  `ConstrainDevices`) Slurm assigns the cards and a job sees only its own. Without it a Slurm
  run's card is exported to the job, not reserved, so two jobs can be given the same one: check
  the card list on the builder page, which says which case applies. Runs in this server are
  outside the queue either way.
- **A queued run in a stopped server is not restarted.** It becomes `interrupted` and waits
  for a resume. A Slurm run is the one that survives a server restart.
- **No automatic placement.** Nothing chooses between the server and Slurm, a partition, or
  a card from load; the page shows the load and you choose.

## Two things that are deliberate, not missing

- **The viewer cannot write.** Not an oversight — `mode=ro` plus `PRAGMA query_only`, with
  no write path in the module.
- **A real delete does not exist.** `hide` is a soft-delete flag; `registry/api.set_hidden`
  refuses a true delete, and listings can always bring hidden rows back with
  `include_hidden=1`.
