# The Builder page — `/builder`

*"Writes a spec and queues a run; it never writes structures."* Four numbered sections on
one page, plus two side panels.

The page renders its options from `GET /api/capabilities` rather than from hard-coded
markup, so an unimplemented choice is labelled by the backend and cannot drift out of date
with the code.

## 1 · Molecule

- Enter a SMILES and **preview it before committing**: `POST /api/molecule/preview`
  embeds it, perceives its donor sites, and reports what it found. Capped at 300 atoms.
- Pick the **chelate pocket predicate** — ring size and number of anionic donors — which is
  what selects *which* pocket of a polydentate ligand is used.
- Protomer handling is part of the spec, so deprotonation is an enumerated branch rather
  than an assumption.

## 2 · In this run

- **Metals** — symbol, oxidation state, spin class. Metals are **optional**: a purely
  molecular construction (COF, organic cage) is a first-class case. Metal-free runs
  currently produce activation states and sites only.
- **Coordination number** and **ligands per metal**, both of which accept **ranges**:
  `1~3` means 1, 2 and 3; `1~3, 6` adds 6. A spec stores the expanded list. One range may
  span `MAX_RANGE_SPAN` values, and the page says so instead of leaving it to be found.
- **Geometries** — chosen from the real `GEOMETRIES` table, so `bent` and both CN-5
  polyhedra are offered because the placer has them.
- **Binding modes**, and an optional **co-ligand** given as the species that actually binds
  (`O` for water, `[OH-]` for hydroxide, `[I-]` rather than `I2`). A co-ligand with no
  perceivable donor is refused by name with that hint, not silently dropped.
- **Co-ligand count** (`co_ligand_counts`, D26) — applies to whatever co-ligand or solvent
  is named (water is only the default). `fill` puts one on every vertex the ligands leave;
  `range` (the default for a new spec) also builds the counts down to the **window** below
  full (default 2), the uncovered vertices left **empty in the same polyhedron** — a CN-4 Ni
  with one ligand and two waters is still a square plane with one open vertex, never a
  3-coordinate complex. A count above full needs a higher CN, so it appears only when the CN
  list has one; none is invented. With a co-ligand set, `allow_unsaturated` does not gate
  these — choosing `range` is the request for them. A spec saved before v8 loads as `fill`,
  which is what it planned.
- **Pathways** toggle — record how the rungs of a ligand-count sweep reach each other. The
  intermediate below each product is built and the step between them performed with
  `assembly.join`, so the registry holds the *route* and not just the endpoints. It adds
  the coordinatively unsaturated intermediates to the run. Under `range` a co-ligand is a
  step too — `Ni(H2O)2 + H2O → Ni(H2O)3`, the free co-ligand built and relaxed as a
  reagent — and no rung leaves more than the window's number of vertices empty, so the
  seeds of one metal and CN are one ladder on the graph page, rooted at the lowest
  co-ligand state inside the window. No bare-metal row is made. A window of 0 plans no step.

## 3 · Construction

- **Run mode**, one of four rungs, each reported with whether it is actually available
  here and which *theory* would serve it: `construct` (geometry only), `ml_go`
  (MACE-MP-0 / MACE-OMOL-0), `xtb_go` (GFN2-xTB), `dft_go`.
- For `ml_go`, the **model picker is built from what is installed** — a model that is not
  present cannot be selected, and one that is gets named rather than called "MACE".
- **Estimate before submitting**: `POST /api/estimate` runs the same enumeration
  submitting would, so the number on the page is the number you get. There is a test
  pinning those two together, because otherwise the number is decoration. A spec you submit
  is planned in full; above 12000 tasks (`MAX_PATHWAY_TASKS`) the estimate adds an amber
  *large run* line — a warning about compute time, not a cut (see [limits](04_limits.md)).

## Side panels

**Library** (`GET`/`POST /api/library`) — save molecules you reuse. Two files read as one
list: the shared **reference** library (`data/reference/molecule_library.json`, tracked,
marked "shared" and never deletable from the page) and your **personal** one
(`<data root>/molecule_library.json`), which is where saves and deletes go. A personal entry
with a reference entry's name shadows it. A delete asks first.
**Spec files** (`GET /api/specs`, `GET /api/specs/{source}/{name}`, `POST /api/spec`) —
write, list and reload named specs from `spec_dir`, so a run is reproducible from a file.

## Hardware and database, declared from the page

- `GET`/`POST /api/compute` — enumerate the devices that exist here and **declare** which
  one this server uses, or "All N GPUs" (`cuda:0,cuda:1`: one relax worker per card). Never
  chosen for you. Under the worker count the page says how many CPUs the server may use and
  why — its Slurm allocation, its CPU mask, or the whole machine — warns in amber when the
  count exceeds them, and says when the server runs outside this machine's Slurm queue. A
  server started with `MOFSBU_MAX_WORKERS` refuses a count above it, and the field's `max`
  shows it.
- **More worker settings** (folded): workers that only relax (blank = one per declared
  card), the free-RAM and free-GPU-memory floors below which a worker claims nothing, and
  how many tasks a relax process runs before a fresh one takes over. Blank means unset.
  Each was an environment variable only (`MOFSBU_RELAX_WORKERS`, `MOFSBU_MIN_FREE_RAM_GIB`,
  `MOFSBU_MIN_FREE_VRAM_GIB`, `MOFSBU_RELAX_MAX_TASKS`).
- **Cards on this machine** — every card, read with `nvidia-smi` (so the server opens no
  CUDA context): memory used, load, and the processes on it by name (`mofsbu-relax:12`,
  `ollama`, `pw.x`). A card this server cannot see is listed as such. Information for
  choosing a card by hand; nothing on the page chooses one.
- **These settings belong to the next run.** Each run stores the declaration it was
  submitted with and executes under it (D34). While a run executes in this server, a change
  here is held and applied when it ends, and the page says so in amber.
- `GET`/`POST /api/databases`, `POST /api/database/select` — create a registry, list them,
  and switch the *whole app* to one. The viewer follows the switch, because every endpoint
  asks `ActiveDatabase` where the registry is at request time rather than capturing it at
  start-up.

## Loading a spec the page cannot fully represent

The page posts a subset of the spec. When a spec file is loaded, the page asks
`POST /api/spec/unsent` which of its fields the page's own spec would not carry — routes, a
geometry choice, `relax_fmax`/`relax_steps`, `relax_dtype`, `max_denticity`,
`solvation_media`, a seed — and lists each as `loaded → page value`. Saving or submitting
then asks for confirmation. Run such a spec as written with `scripts/run_spec.py`.

## Where it runs

Two choices, and the page never hides either:

- **A Slurm job** — preselected when the machine has a Slurm queue and this server is not
  itself inside a job, because on a shared machine the queue is what keeps track of who uses
  which cores. Pick the partition (limited to `MOFSBU_SLURM_PARTITIONS` when the launcher
  sets it), CPUs (at least the worker count, at most `MOFSBU_MAX_WORKERS`), memory and time
  limit (blank = the partition's defaults). The page shows the queue's current CPU load and
  whether Slurm schedules the cards: with GRES it assigns the number of cards the device
  choice implies; without it (this workstation) the chosen card is exported to the job and
  **not enforced**, so check the card list first. The job is named `mofsbu-run:ID` in
  `squeue` and `sq`, writes its log to `<database folder>/slurm/run-ID-JOB.out`, sizes its
  workers from its allocation, and keeps going when the server stops.
- **This server** — runs wait their turn and execute one at a time, in order of
  submission, each with the settings it was submitted with. A run here is tied to the
  server: stop it, or close the window it was started from, and the executing run stops
  part-way and the queued ones are left `interrupted`. Nothing restarts them on its own;
  resume them from the run inspector.

## Submitting

`POST /api/runs` plans the run and queues it where the section above says. The message
under the button says which: queued behind N runs, executing now, or submitted to Slurm as
job J. From there the Run inspector owns it — including `cancel` and `resume`.
