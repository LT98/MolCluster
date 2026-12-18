# Agent workflow

This repository is a Python/Conda project. Start from the repository root and read this file
before searching broadly.

## Reading order

1. `docs/CODE_ARCHITECTURE.md` — compact module map, invariants, and known seams.
2. `README.md` — setup, command entry points, configuration and data-root rules, and the contribution workflow.
3. The `OVERVIEW.md` of each subpackage the task touches (`src/mofsbu/<pkg>/OVERVIEW.md`):
   purpose, rules, and a generated API table with callers. Read it before the code.
   After changing a public name or signature, run `python scripts/gen_overview.py`.
4. The task-specific module listed below.
5. The focused tests before changing behavior.
6. `docs/PLAN_implementation.md` and `docs/DESIGN_registry_assembly.md` only when the task
   changes an invariant, milestone boundary, or data model decision.

## Document layout

Four active documents, each with one job. Nothing finished stays in an active document.

| | |
|---|---|
| `docs/CODE_ARCHITECTURE.md` | the map — read first |
| `docs/BUGS.md` | the bug **checklist**, one line per bug: ledger entries `B1…B29` (filed before 2026-10-19, details in `docs/BUGS_details.md`) and open `bug` issues. Fixing one means ticking its line and adding a one-line `**Fixed (rev N, PR #M).**` note under its `BUGS_details.md` heading; nothing is moved. **New bugs are GitHub issues** with the `bug` label (`gh issue create --label bug`), so they are visible from every branch; give severity and module in the body. A fix closes its issue from the PR (`Fixes #N`) |
| `docs/PLAN_implementation.md` | **remaining** milestones and open decision gates. A milestone that meets its exit gate moves to `docs/archive/PLAN_completed.md` |
| `docs/DESIGN_registry_assembly.md` | current reasoning — decision ledger D1…, open checkpoints C…. Revisions move to `docs/archive/DESIGN_history.md` |

`docs/archive/` is reference, not scheduled work. Read it to find out why something is the way
it is; never to find out what to do next.

`docs/gui/` is user-facing reference for the HTML GUI — what each page does, the HTTP API, and
what is not reachable from the pages yet. It describes behaviour rather than plans, so it is not
one of the four active documents; it does have to be kept in step with `ui/` when a route or a
control changes, and `04_limits.md` is where a boundary goes rather than being left unstated.

**Rationale goes in docs, not in the code.** A bug fix does not get its history written into
the file it touched. Source comments say what the code does and which invariant it upholds
(one or two lines; a `D…` / `B…` / ground-rule reference is ideal); the diagnosis, the
measurements, and what the fix turned up go in the archive entry. A module docstring may state
the module's contract — it is not a changelog.

Specifically, do not write: what the code *used to* be, which revision changed it, what the
old behaviour got wrong, or a re-argument of a decision the ledger already records.

Existing comments predate this rule and several modules still carry the long form. **Fix them
opportunistically** — when a task already has you editing a file, cut its bug narratives down
to the one-line form and move anything worth keeping to the bug's entry in `docs/BUGS_details.md`. Do not
open a file solely to trim it, and do not bundle a trim into a change that is otherwise about
behaviour without saying so in the summary.

Do not infer current branch state from old session notes. Run `git status --short --branch`,
`git fetch origin --prune`, and compare the checked-out branch with its tracking branch before
branch or merge work. A local branch may be stale even when the completed work exists in another
local ref or on `origin/main`.

## Finishing a change

The plan and the archive are updated **in the same branch as the work**, not afterwards. A change
is not finished until each of these that applies is done:

1. **`docs/archive/PLAN_completed.md` §4** gets a changelog revision (next `rev N`, newest first):
   what was wrong or missing, what was built, and what building it turned up. Name the PR.
2. **`docs/PLAN_implementation.md`** loses what the change finished: the item in §7 (or its
   backlog), the "Where the work stands" row if a milestone moved, and any reminder whose trigger
   landed. A milestone that met its exit gate moves to `PLAN_completed.md` §1.
3. **Bugs:** a fixed bug's line is ticked `[x]` in `BUGS.md`; a `B…` entry also gets a one-line
   `**Fixed (rev N, PR #M).**` note under its heading in `BUGS_details.md`, in place, never moved;
   a fixed issue is closed from the PR (`Fixes #N`).
4. **Decisions:** a called checkpoint becomes a ledger line in `DESIGN_registry_assembly.md`, and
   a revised one moves its old text to `archive/DESIGN_history.md`.
5. **The WORKPLAN the work belongs to** (`WORKPLAN_energy.md`, `_M6`, `_M7`, `_solvation`) marks
   the slice done.
6. **`OVERVIEW.md`** of every package whose public names changed: run
   `python scripts/gen_overview.py`, and edit its hand-written top if a rule or boundary moved.

`scripts/check.sh` enforces item 1 through `scripts/check_docs.py`: a branch that changes `src/`
or `scripts/` without touching the changelog fails the gate. A change with nothing to record
says why in a commit trailer, `Plan-update: none — <reason>`. The other items are checked in
review (`.github/pull_request_template.md`).

## Task routing

| Task | Start here | Typical tests |
|---|---|---|
| Build planning/execution | `src/mofsbu/spec.py`, `runner.py` | `test_relax_pipeline.py`, `test_jobs.py`, `test_rerun_and_cancel.py` |
| Graph identity/canonicalization | `src/mofsbu/graph/`, `identity/` | `test_graph.py`, `test_canon.py`, `test_identity.py` |
| Donor/site behavior | `src/mofsbu/sites/` | `test_sites.py`, `test_donor_patterns.py`, `test_sites_state.py` |
| Geometry/QC | `src/mofsbu/geometry/` | `test_placer.py`, `test_distances.py` |
| Polynuclear nodes (M6) | `docs/WORKPLAN_M6.md` first, then `assembly/join.py`, `geometry/placer.py`, `qc.py` | `test_m6_battery.py` + `data/reference/node_cases.tsv` |
| Registry/schema/migrations | `src/mofsbu/registry/` | `test_registry.py`, `test_migration.py`, `test_verify.py` |
| Energy backends/references (M7 screen, M7R refine) | `docs/WORKPLAN_energy.md` first (the pipeline every energy slice sits in), then `docs/WORKPLAN_M7.md`, `src/mofsbu/energy/`, `scripts/regress_m7.py` | `test_energy.py`, `test_reference.py` |
| Browser/API behavior | `src/mofsbu/ui/` | `test_ui.py`, `test_run_inspector.py` |

`src/mofsbu/registry/api.py` is the only write surface. Preserve graph-derived identity,
method/fidelity provenance, versioned migrations, and the distinction between absent and zero.
Missing milestone functionality must fail loudly with the repository's explicit exception
patterns rather than returning plausible placeholder data.

A reported energy is a **recipe result** (`docs/WORKPLAN_energy.md` stage 5). MACE and
MACE+continuum numbers are the screening tier: they rank, triage and accelerate, and are never
presented as a result.

`docs/reports/PROJECT_PLAN.md` is the presentation-level view: the two lines of work, a comparison
with existing tools at every step, and the benchmark plan. Keep its step names in step with
`WORKPLAN_energy.md` when either changes.

## Environment and validation

The preferred local environment is `ebu`:

```bash
conda run -n ebu bash scripts/check.sh
```

The gate runs the full pytest suite, registry verification, and ruff when installed. For an
iterative change, run the smallest focused test set first, then run the full gate before handoff:

```bash
conda run -n ebu python -m pytest tests/test_registry.py tests/test_migration.py -q
conda run -n ebu bash scripts/check.sh
```

If a dependency is missing, report the environment and install only the missing dependency;
do not silently switch interpreters. Warnings from optional scientific backends are acceptable
only when the relevant tests still pass.

## Search and data hygiene

Prefer searches scoped to `src`, `tests`, `scripts`, and `docs`. `legacy/` is reference material,
not the active implementation. `data/registry.db`, `data/store/`, archive directories, caches,
bytecode, and generated outputs are not source context. Use `git grep`, or `rg` when installed,
with explicit paths and globs instead of searching the repository root. The root `.ignore` keeps
common generated surfaces out of default ripgrep searches.

The registry and blob store are local/regenerable. Do not commit, delete, reset, or copy live
SQLite files or blob trees as part of a code change. Treat edits to curated files under
`data/reference/` as user data: inspect and preserve them unless the task explicitly changes
the reference dataset.

## Git safety

Do not reset, stash, rebase, force-push, or switch branches unless explicitly requested.
Do not commit unless asked. Before merging, fetch first and verify the target branch and
working-tree state. Preserve unrelated local edits and stop if a merge would overwrite them.
