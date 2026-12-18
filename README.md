# MolCluster (`mofsbu`) — assembly and structure registry for MOF SBUs

A method to predict and guide MOF synthesis design by building structures from molecules:
activate molecules at viable sites, expand structures by joining more building blocks, evaluate
synthesis-route viability (reagents → product, with intermediates and conditions), and store
everything for recall and further construction.

## Status

| | |
|---|---|
| **Works** | Donor perception and protomers · mononuclear complexes, every arrangement (isomer) of a coordination sphere · step-by-step growth by `join`, stored as reaction edges · graph-derived identity, so one structure is one entry however it was built · relaxation with xTB, MACE or DFT, with a check that the bonding survived · continuum corrections (ALPB water and DMF) · reaction energies that refuse unbalanced or unjustified equations, and ΔG(T) from stored vibrational spectra · a browser GUI: registry, builder, run inspector, energy graph · runs executed by the server or by Slurm |
| **Partly built** | Polynuclear nodes (M6): the paddlewheel, Fe₃O and Zn₄O grow step by step and trace back to their reagents, as library calls (`assembly.join.grow`, `assembly.trace`); not from a run or a page yet · route evaluation (M7): a route you walk is priced, nothing enumerates routes |
| **Not built** | The refine tier (M7R), which gives the first reportable energies · route search, scoring and ranking (M8) |

**MACE, xTB and continuum energies are the screening tier.** They rank and triage; they are not
results to report. What is left, in order, is in
[`docs/PLAN_implementation.md`](docs/PLAN_implementation.md); what the GUI cannot do is in
[`docs/gui/04_limits.md`](docs/gui/04_limits.md).

## Documentation

| | |
|---|---|
| [`docs/CODE_ARCHITECTURE.md`](docs/CODE_ARCHITECTURE.md) | the map: module table, invariants, known seams. Start here |
| [`docs/gui/`](docs/gui/00_overview.md) | what each page does, the HTTP API, and the limits |
| [`docs/PLAN_implementation.md`](docs/PLAN_implementation.md) | what is left to build: remaining milestones, open decision gates |
| [`docs/DESIGN_registry_assembly.md`](docs/DESIGN_registry_assembly.md) | why: the decision ledger (D1…) and open checkpoints (C…) |
| [`docs/WORKPLAN_energy.md`](docs/WORKPLAN_energy.md) | the energy pipeline, from screening to a reportable number |
| [`docs/reports/PROJECT_PLAN.md`](docs/reports/PROJECT_PLAN.md) | the presentation-level view: aims, comparison with existing tools, benchmarks |
| [`docs/BUGS.md`](docs/BUGS.md) | bug checklist; new bugs are [GitHub issues](https://github.com/LT98/MolCluster/issues?q=is%3Aissue+is%3Aopen+label%3Abug) labelled `bug` |
| [`docs/archive/`](docs/archive) | finished milestones, resolved bugs and the changelog |
| [`AGENTS.md`](AGENTS.md) | the developer and agent workflow |

## Layout

    src/mofsbu/        the package
      graph/           typed molecular graph + canonicalization
      identity/        composite L0-L3 key: composition, graph, isomer, conformer
      sites/           donor perception, frames, protomers (perceive-once)
      descriptors/     per-donor / per-metal tables
      geometry/        the placer, M-L distances, clash and connectivity checks
      assembly/        BuildingBlock, join / release, grow / trace-back, explicit routes
      registry/        SQLite registry + content-addressed blob store
      energy/          xTB / MACE / GPU4PySCF backends, solvation, thermochemistry, pricing
      pathways/        pricing a route of reactions
      ui/              the four GUI pages and their HTTP API
      spec.py          a run as data; runner.py plans and executes it; slurm.py submits it
    scripts/  tests/   command-line drivers and the test suite
    launch/            double-click launchers for the GUI
    docs/              see above
    data/              (git-ignored, except data/reference/) registries, blob stores, outputs
    legacy/            archived pre-rewrite code (reference only)

## Setup

    conda env create -f environment.yml
    conda activate mofsbu
    pip install -e .        # optional: the scripts/ launchers work without it

If the install fails with *"build backend is missing the 'build_editable' hook"*, the
environment's setuptools predates PEP 660 — `pip install -U setuptools` and retry.

That covers construction, the GUI and xTB. The ML and DFT backends are separate installs; see
[Energies](#energies).

## Starting the viewer (no terminal needed)

For anyone who just wants to use the app, there is one file to run:

    ./launch/mofsbu.sh              # Linux / macOS — double-click, or run it
    launch\mofsbu.bat               # Windows — double-click

It finds the conda environment itself, starts the server and opens a browser. To get a
menu entry (or a desktop icon) so it never has to be found in a file manager:

    ./launch/install-desktop-entry.sh
    ./launch/install-desktop-entry.sh --gpu       # a second shortcut that uses the GPU

The launcher takes the two options worth having up front, and passes anything else
through to `scripts/viewer.py`:

    ./launch/mofsbu.sh --gpu --workers 8
    ./launch/mofsbu.sh --db scratch.db --port 8001

It does **not** run `conda activate`. The environment's interpreter is used by full path,
because `activate` needs a shell that has been `conda init`-ed and a double-click does not
give you one. The environment is found by trying the name in `environment.yml`, then
`$MOFSBU_ENV`, then **any** conda env that can import `fastapi`, `uvicorn` and `rdkit` —
so an environment created under a different name still works. Override it directly if you
prefer: `MOFSBU_PYTHON=/path/to/envs/NAME/bin/python ./launch/mofsbu.sh`.

Device and database can also be changed **inside the page** (`/builder`), so neither needs a
restart or a flag. See [Choosing hardware and database](#choosing-hardware-and-database-builder).

**Access token.** Every account on a machine can reach `127.0.0.1`, so the server answers only
to its user's token, kept in `~/.config/mofsbu/ui-token` (created `0600` on first start;
`MOFSBU_UI_TOKEN` overrides it). The URLs printed at start-up carry it once as `?token=…`, and
the browser keeps a cookie after that; `--open` opens the tokenised URL. Scripts send an
`X-Mofsbu-Token` header. `--no-token` serves without one, for development only.

## Running things from a shell

Always run from the **repo root**, never from inside `src/` or a package folder: Python puts the
current directory first on `sys.path`, and a package folder on the path shadows stdlib modules.

    python scripts/viewer.py                      # the GUI, no arguments needed
    python scripts/seed_demo_registry.py          # demo data for it
    python scripts/run_spec.py SPEC.json --db DB --status     # plan and execute a build spec
    python scripts/verify_registry.py --db DB     # check a registry against itself

`data/reference/spec_*.json` are worked example specs. After `pip install -e .`, `mofsbu-ui` and
`python -m mofsbu.ui` also start the GUI. It finds the registry itself: the real one if it exists,
otherwise the demo. A relative `--db` is resolved against the working directory, then
`MOFSBU_DATA`, then the repo root.

These work on an existing registry:

| Script | What it adds |
|---|---|
| `solvate.py` | a continuum correction (`--medium alpb:water` or `alpb:dmf`) to every converged ML energy |
| `thermo.py` | vibrational spectra for chosen species, so their reactions can be priced as ΔG(T) |
| `link_protomers.py` | a balanced deprotonation edge from each protomer to its parent |
| `route_report.py` | a report on what relaxation did to the species of a spec's explicit routes |

**Running a branch next to `main`.** A checkout serves the branch that is checked out in it, so
running a branch is running the viewer *from that directory* on a port of its own:

    cd /path/to/the/branch/checkout
    python scripts/viewer.py --port 8001 --db data/scratch.db

Each page carries a **build stamp** in the top-right — `v0.0.1 · some-branch @ 4c69320*` —
which is the version, the branch, the commit and a `*` for uncommitted changes; the tooltip
adds the checkout path and the commit date. The same line is printed at start-up and served
from `/api/build`. It is read once, when the process starts, because what a running server is
running is what it imported: a stamp that tracked the working tree would report a commit whose
code is not the code answering. Restart to move it.

Give each server its own `--db` as well as its own port. Two checkouts pointed at one registry
is one registry with structures from two versions of the recipe in it, and only
`algo_versions` would say so afterwards.

## Asking for a sweep, and seeing what it costs (`/builder`)

* **Ranges.** Coordination numbers and ligand copies take `4~6` and `1~3` as well as `4,6`
  and `1,2,3` — a sweep from one to three copies is one experiment, and writing it out is
  the notation getting in the way of the question. `-` and `..` work too. The **spec file
  stores the expanded integers**: it is the reproducibility record, so it carries what a run
  enumerated rather than how the request was phrased.
* **The estimate.** A line above the submit button says how many tasks the current spec would
  queue, broken into activation states, coordination spheres and pathway steps, and updates
  about half a second after you stop typing. It comes from the planner's own enumeration
  (`runner.estimate`) with no registry involved, so the number is the number you get — and a
  spec that cannot run yet says why there instead of failing at submit.
* **Pathways.** A ligand-count sweep builds a ladder — M(L), M(L)₂, M(L)₃ — and with this set
  the run also builds the rung *below* each product and performs the step between them with
  `assembly.join`. What that adds is the **edge**: the registry then says M(L)₂ is M(L) plus a
  ligand, with the reagents and the choice vector that regenerates the move, rather than
  leaving a reader to infer it from two formulas. The step usually lands on the identity the
  direct construction already built — one node, two routes (D2) — and the run inspector
  reports that as the confirmation it is. Where the rung below is coordinatively saturated,
  reaching the next one is a *substitution* rather than an addition; that is refused with the
  measurement rather than faked.

## Choosing hardware and database (`/builder`)

* **Device.** A selector lists what this machine actually has (`cpu`, plus each visible CUDA
  device by name, "All N GPUs" when there are several, `mps` where applicable) and what is
  currently declared. It stays a *declaration*: enumerating the GPUs and letting a person choose is not detection, and nothing
  ever selects CUDA because a card is present. Each run stores the declaration it was submitted
  with and executes under it, so changing the page affects only the next run.
* **Database.** A dropdown lists every registry under the data root **with its row count** —
  "which one is my real one" is the actual question, and two plausible filenames do not answer
  it. "new…" creates an empty one. Switching moves the viewer, the builder and the run inspector
  together. The viewer stays read-only across a switch; only paths the server already listed can
  be selected.

## Reading a run (`/runs`)

The console shows a progress line, not a diagnosis. `/runs` is the inspector: what the run
planned, what it never queued and why, what it built, what it *reused* rather than built, and
what it refused — grouped by cause, with the evidence attached.

* **Causes are grouped.** Every rejection carries a machine-readable `error_code`, so 200
  refusals with one cause are one line. Click it to filter the task list.
* **A refusal names what it refused.** A QC clash records both atoms, their elements, which
  ligand each came from, the measured distance and the limit — not just "2 clash(es)".
* **New vs reused.** `reused structure` means the task ran and wrote nothing because the
  registry already had that identity. Under D2 that is a success, not a
  failure to build.
* **Re-attempted / embed retried / UFF fallback** are badges, because each changes what a
  geometry is worth.

Metal–donor distances are per *pair*, not per metal (`geometry/distances.py`): a centre carrying
a water and an iodide has two different M–L distances. A pair the table has not calibrated is
still placed, but its distance is labelled an estimate everywhere it appears.

**Settled, not done.** The headline reads `settled 36 / 36 · 22 built · 14 rejected · 0 failed`.
A rejection is a *settled* outcome — the task ran and the chemistry answered no — so a run full
of rejections is finished, not stuck at 22-of-36. It is deliberately not merged with `failed`:
those are different claims, and `finish_run` returns `done` for a run full of rejections.

**The page stops asking when there is nothing to ask about.** A finished run is a document; it is
not re-fetched or repainted, so an expanded traceback stays expanded. While a run is live the
panel is rebuilt, and open sections are restored by task id. The steady state is one request
every 15 s. The server defaults to `--log-level warning`; pass `--log-level info` to get access
lines back.

## Comparing routes (`/graph`)

The energy graph walks a structure's provenance back to its reagents and forward to what it can
become, prices each step, and draws several routes together. It shows electronic ΔE, in gas or in
a continuum; free energies are on the command line only for now. It does not search for routes or
rank them. [`docs/gui/05_graph.md`](docs/gui/05_graph.md) explains how to read it.

## Re-running and hiding one entry

* **Re-run** replays the task that built a structure — its payload and its run's spec are both
  stored, and `construct` is a deterministic function of the choice vector and seed (D13). The
  usual result is "already present, nothing written", which is reported as the confirmation it
  is. If the stored spec predates a migration the replay can land on a *different* identity
  (same graph, different derived multiplicity, say); the page says so rather than reporting a
  bare new row.
* **Hide** is this project's delete, and it is soft on purpose. The schema cascades hard —
  deleting a structure takes its geometries, `site_catalog`, `site_state` and its `reactions`
  edges — and many structures in the working registry have more than one incoming edge, so
  deleting "one entry" could sever another route's history. Everything here is regenerable
  except provenance. So a hidden structure keeps its row, its blobs, its edges and its
  L0/L1/L2 identity (it is still recognised under D2) and simply leaves the listing.
  Hiding a multi-route structure is refused until confirmed, and the refusal names the routes.
  "show hidden structures" in the sidebar is the way back.

## Energies

Construction and the test suite need no quantum-chemistry stack: the backends sit behind one
protocol, and tests that need one skip themselves. What a machine can run is reported by the code
(`mofsbu.energy.available_backends()`, `mode_status()`), and the builder page offers only that.

| Backend | Run mode | Install |
|---|---|---|
| GFN2-xTB | `xtb_go` | in `environment.yml`; otherwise `conda install -c conda-forge tblite-python ase` or `pip install tblite ase` |
| MACE | `ml_go` | `pip install torch` for your CUDA (or the CPU wheel), then `pip install "mace-torch>=0.3.14"` |
| DFT (GPU4PySCF) | `dft_go` | `gpu4pyscf` and a CuPy that match the CUDA runtime torch uses; see below |

Energies are only ever subtracted through `mofsbu.energy.reference`, which refuses equations it
cannot justify: D17 in the [decision ledger](docs/DESIGN_registry_assembly.md) says why a
*balanced* equation is not enough.

**Relaxation.** Relaxations converge to 0.05 eV/Å unless the spec sets `relax_fmax` (D35).
MACE relaxes in single precision and finishes in double, for about a quarter of the time of double
throughout (D33, D37); `relax_dtype: "float64"` asks for double. Specs written before v14 keep the
settings they ran with. A relaxation that forms or breaks a bond is kept but never used as that
structure's energy; if it stays in one piece it is filed as the species it became (D31).

**Free energies.** `scripts/thermo.py` tightens a chosen species in double precision, computes its
Hessian and stores the vibrational spectrum. `reaction_balanced_energy(..., temperature=T)` then
prices ΔG at any temperature, and refuses the equation if any species has no spectrum (D38, D39).

**Which ML model.** `ml_go` names a rung of the fidelity ladder, not a theory. **MACE-MP-0** (Materials
Project) is blind to formal charge and spin, so the reference scheme refuses it on any
charged equation; **MACE-OMOL-0** (OMol25, wB97M-V/def2-TZVPD) is given the total charge
and spin multiplicity and is accepted. Their energies are on different scales and are
never subtracted from one another — the `methods` row records which model produced each
number, and nothing compares energies across method rows. A spec may pin the model
(`ml_model`), and that beats the environment. MACE-OMOL-0 needs `mace-torch>=0.3.14`.
**MACE-MH-1** (`mh-1`, multi-head) needs `mace-torch>=0.3.16` and runs its `omol` head unless
told otherwise; every head is blind to charge and spin, so it carries MP-0's caveats.
**MACE-POLAR-1** (`-s`, `-m`, `-l`; long-range electrostatics) is given charge and spin like
OMOL-0 and needs `graph-longrange==0.4.0` beside `mace-torch` 0.3.16 — 0.4.3 and 0.4.4 dropped an
argument mace-torch 0.3.16 passes. Each size is its own `methods` row.

**DFT.** `dft_go` and the `Fidelity.DFT` rung are **GPU4PySCF** (default ωB97M-V/def2-TZVPD, RKS for a
singlet, UKS otherwise; continua `smd:<solvent>` and `pcm:<solvent>`). It needs a declared CUDA
device and a CuPy whose CUDA runtime matches the toolkit torch pins — in `ebu`, torch 2.13 pins
CUDA 13.0, so `cupy-cuda13x==14.0.1` with `gpu4pyscf-cuda13x`; CuPy 14.2 bundles a 13.2 runtime
and its reductions then fail to compile against the 13.0 headers.

## Configuration

Hardware and theory are **declared, never detected**, so a build cannot decide on its own to seize
a card or switch models. The builder page sets most of these; from a shell they are environment
variables:

    MOFSBU_DATA               DIR   registries and blob store; default <repo>/data
    MOFSBU_PROFILE            laptop | workstation: one worker, or sized from the CPUs it may use
    MOFSBU_WORKERS            N     say exactly how many workers
    MOFSBU_MAX_WORKERS        N     the most a server may be declared to use, from the page too; unset = no ceiling
    MOFSBU_RELAX_WORKERS      N     how many of them only relax; unset = one per declared card
    MOFSBU_RELAX_MAX_TASKS    N     a relax worker hands over to a fresh process after N tasks; unset = never
    MOFSBU_DEVICE             cpu | cuda | cuda:N | mps | cuda:0,cuda:1: where the ML model and DFT run
    MOFSBU_ML_MODEL           mace-mp-0 (default) | mace-omol-0 | mace-mh-1 | mace-polar-1-{s,m,l}
    MOFSBU_MACE_CUEQ          1     MACE on cuEquivariance kernels (D36): ~1.4x in float64, nothing in float32
    MOFSBU_MIN_FREE_RAM_GIB   G     claim no task while less RAM than this is free; unset = no check
    MOFSBU_MIN_FREE_VRAM_GIB  G     same for MOFSBU_DEVICE, on the workers that relax with ML or DFT
    MOFSBU_SLURM_PARTITIONS   a,b   the partitions the page offers for Slurm runs; unset = all

**Data location.** Keep the registry and blob store out of synced folders (OneDrive, Dropbox): a
sync client copying a live SQLite file corrupts it. If the repo is in one, set `MOFSBU_DATA`:

    export MOFSBU_DATA=~/.local/share/mofsbu      # linux
    setx MOFSBU_DATA %LOCALAPPDATA%\mofsbu        # windows

**Workers.** A declared workstation sizes its workers from the CPUs the process **may use** — its affinity
mask, which a Slurm allocation, a cgroup cpuset or `taskset` narrows — not the machine's count
(#103): one CPU is left free outside Slurm, none inside an allocation. A finalise worker's
OpenMP share is divided the same way. On a machine with a Slurm queue, a server started
outside it says so on `/builder` and at start-up: its workers take cores Slurm has handed to
queued jobs, and Slurm cannot see them.

A worker under a floor leaves its next task **pending** and waits (printing once why), so a
task that would not fit is never started and failed; another worker, or this one once memory
frees, takes it. The check is a snapshot before the claim, not a reservation.

A run holds two kinds of work and they do not want the same hardware: construction
(enumerate, embed, perceive, place, hash) scales with cores, while an ML relaxation on one
card is one device's worth of work however many processes ask for it. So the declared
workers are **divided**, not multiplied — on a declared accelerator one of them feeds the
card and the rest keep building, which is what lets the two halves of a run overlap
instead of queueing behind each other. On CPU there is no split: relaxation is core work
like everything else. `MOFSBU_RELAX_WORKERS=N` states the division outright (`0` shares one
pool). The builder page shows the division it will actually use.

**Two cards.** `MOFSBU_DEVICE=cuda:0,cuda:1` declares a pool: a run gets one relax worker per
card, and each relax worker sees only its own card (`CUDA_VISIBLE_DEVICES`), so the two never
share memory and GPU4PySCF cannot spread across both. Build workers see no card. Each relax
task records the card it ran on. A single process (a script) uses the first card; the
measurement scripts `funnel_eval.py` and `dft_reopt.py` take `--shard I/N` to split their
structures over N processes, one card each, and `--merge` to join the outputs. Ollama shares
the same cards, so set `MOFSBU_MIN_FREE_VRAM_GIB` when it may be loaded. DFT refuses a process
that sees more than one card, so with a pool a DFT run needs two or more workers (one worker
runs in the declaring process, which sees every card).

## Where a run executes

The builder page sends a run either to this server, which executes one run at a time in order of
submission, or to Slurm as a job named `mofsbu-run:ID`, recommended on a shared machine (D34).
Each run stores the compute declaration it was submitted with (`runs.compute_json`) and executes
under it. A Slurm job runs

    python scripts/run_spec.py --execute-run ID --db DB --store STORE

with the run's declaration as its environment, sizes its workers from the allocation, and
logs to `<database folder>/slurm/`. Without GPU GRES on the node, the chosen card is exported
as `CUDA_VISIBLE_DEVICES` and Slurm does not enforce it.

From a shell, the same: plan here, execute as a Slurm job, with the shell's `MOFSBU_*`
settings as the run's declaration:

    MOFSBU_DEVICE=cuda:0,cuda:1 python scripts/run_spec.py SPEC --db DB --slurm --cpus 16 \
        [--workers N] [--partition P] [--mem-gb G] [--time 2-00:00:00]

Where the node declares its GPUs to Slurm (GRES), Slurm hands out the cards and a job sees only
its own.

### A run that was killed rather than stopped

A run row is written by a process, so the one thing it cannot record is that the process
stopped existing — closing the terminal, `kill`, a crash and a flat battery all skip
whatever cleanup was written for them. So the state is **derived** instead. When a process takes a database over — a server
starting, a run starting, a resume — anything nobody is working on any more is closed
out: `interrupted` if there is work left (its stranded tasks go back in the queue and the
run can be resumed), `done`/`failed` if the work was all finished and only the closing
write was lost. "Nobody is working on it" means the processes that claimed its tasks are
gone, checked by pid on the host that wrote them; where that cannot be checked — another
machine, or Windows — the run is reported as unverified rather than assumed dead, and a
run with a task genuinely in flight is never touched.

## Contributing

Work goes through GitHub: a branch per change, a pull request into `main`, and bugs as issues
labelled `bug`. Before opening a pull request, run the gate (the test suite, registry
verification, the documentation check and ruff):

    bash scripts/check.sh

A change to `src/` or `scripts/` also records itself in the changelog in the same branch;
[`AGENTS.md`](AGENTS.md) lists what finishing a change involves. Registries, blob stores and
compute outputs stay out of git: they can be regenerated.
