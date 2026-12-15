# WORKPLAN — the pKa and Cu log β benchmark (E6, first half)

**Status: designed, not built.** Checkpoint **C22** in
[`DESIGN_registry_assembly.md`](DESIGN_registry_assembly.md) §8 was called on 2026-12-15 with the
recommendations below (§10). This file holds the detail of
slice E6 in [`WORKPLAN_energy.md`](WORKPLAN_energy.md) §5. Stage 6 there ("Calibrate, then
condition") is where the result is used.

## 1. What it is for

A fixed set of experimental equilibrium constants, scored by the pipeline itself. It answers one
question per recipe: **how far are this recipe's reaction free energies from experiment, for
the kinds of reaction the campaigns ask about?**

- **Proton transfers (pKa).** Ligand deprotonation, the formic-acid and dimethylamine
  equilibria from DMF hydrolysis, and hydronium and hydroxide. These test ion solvation, ZPE of
  the X–H bond, and the proton's bookkeeping.
- **Ligand binding at Cu(II) (log β).** Which ligand takes a site, chelation against monodentate
  binding, hydrolysis. These test what a species-formation prediction actually rests on.
- **Ni(II) rows** already named by stage 6 (acetate, Cl⁻, first hydrolysis) stay in the set, so
  the THQ campaign is scored on the same footing.

Until a recipe has a score, the screening tier has no stated error bar. A 0 K screening ΔE is
expected to fail this benchmark. The benchmark exists to put a number on that, not to rescue it.

## 2. Benchmark and calibration are kept apart

Stage 6 says today: fit ΔG_calc against 2.303 RT × experiment on the calibration set, and report
the slope, intercept and scatter as the uncertainty. If the same reactions are both fitted and
scored, the scatter is an in-sample number and understates the error.

Called (C22a):
- Every reaction carries a `split`: `calibration` or `benchmark`.
- A correction fitted in E6 (the slope and intercept, or per-ion shifts like microsolv's) is fitted
  on `calibration` rows only.
- **The reported uncertainty is the error on `benchmark` rows**, at the recipe including the fit.
  With few rows, leave-one-out over all rows is reported beside it.
- The uncalibrated error is reported too, so what the fit bought is visible.

## 3. What is scored: reactions, not absolute constants

Absolute pKa and log β need the solvation free energy of a bare proton or a bare aqua ion, both
large and uncertain. Pairs cancel most of it.

**Proton exchange.** For acids HA and HB:

    HA + B⁻ → A⁻ + HB        ΔG_exp = 2.303 RT [pKa(HA) − pKa(HB)]

(Charges written for neutral acids; cationic acids such as NH₄⁺ follow the same form.)

**Ligand exchange at one Cu(II) fragment.** For ligands L and M with the same denticity:

    [Cu(H₂O)ₙ₋₁L] + M → [Cu(H₂O)ₙ₋₁M] + L     ΔG_exp = −2.303 RT [log β₁(M) − log β₁(L)]

Rows that change the water count, such as a chelate against two monodentates, and stepwise βₙ
rows, need the water reference (C21: monomer at 55.3 M, or the cluster reference). Each such row
names its reference.

**Hydrolysis** (Cu²⁺ + H₂O → CuOH⁺ + H⁺) combines both: it is scored against a proton-transfer
partner, so it needs no bare proton either.

**Temperature rows.** The same reactions above 25 °C, where data exist. They test how G(T)
moves, which a 25 °C set cannot. They need the thermochemistry slice (E3) to mean anything.

## 4. The reference files (curated; user data)

Three files in `data/reference/`, curated by hand under the C8 rule. Every value carries a
source. A value no one has checked against its source does not enter.

**`benchmark_pka.tsv`**: one row per acid–base pair.

| column | meaning |
|---|---|
| `id` | stable key, e.g. `pka_acetic` |
| `acid_smiles`, `base_smiles` | both protonation states, charges explicit |
| `pka` | value at `t_c` |
| `t_c` | temperature, °C |
| `ionic_strength_m` | as reported; `0` if extrapolated |
| `uncertainty` | as reported, or the spread between compilations |
| `solvent` | `water` unless stated |
| `status` | `primary`, or `secondary` (an estimate, or a mixed solvent) |
| `source`, `source_version` | citation, and table or page |

**`benchmark_logbeta.tsv`**: one row per complex.

| column | meaning |
|---|---|
| `id` | e.g. `cu_oac_b1` |
| `metal`, `oxidation_state` | `Cu`, `2` |
| `ligand_smiles`, `n_ligand` | the ligand as bound (deprotonated form) and its count |
| `log_beta` | cumulative βₙ |
| `kind` | `cumulative`, `stepwise`, or `hydrolysis` (*β) |
| `t_c`, `ionic_strength_m`, `uncertainty`, `status`, `source`, `source_version` | as above |

**`benchmark_reactions.tsv`**: the reactions actually scored.

| column | meaning |
|---|---|
| `id` | e.g. `px_oac_dmah` |
| `class` | `proton_transfer`, `ligand_exchange`, `hydrolysis` |
| `lhs`, `rhs` | species ids with stoichiometry |
| `from_rows` | the `benchmark_pka` / `benchmark_logbeta` ids the experimental ΔG is computed from |
| `water_reference` | `none`, `monomer` or `cluster` |
| `split` | `calibration` or `benchmark` (C22a) |
| `primary` | `false` for rows built on secondary values: scored and shown, never counted |

The reactions are listed explicitly, not generated from all pairs. All pairs would weight the
acids with most partners, and a list can be read.

## 5. Candidate contents (to source; no values here)

Values are filled from the compilations below, each checked against its source. The microsolv
set (`~/toolbox/share/microsolv_cuatf_pka.json`) is a starting list, not a source.

**pKa, water, 25 °C:**
- H₃O⁺/H₂O and H₂O/OH⁻ (autoionisation)
- acetic acid, formic acid, dimethylammonium, ammonium
- phenol, catechol (first pKa), salicylic acid: O-donors that bridge toward ATF
- 2,5-dihydroxy-1,4-benzoquinone: the THQ analogue already quoted in `PLAN_implementation.md`
- ATF (1,5-dihydroxyanthraquinone) and tHQ, if aqueous values exist. If only mixed-solvent ones
  do, as `secondary`
- DMF-H⁺: `secondary`; it is an estimate in every source seen so far

**Cu(II) log β, water, 25 °C:**
- hydrolysis: first *β
- acetate β₁, β₂; formate β₁
- nitrate β₁: weak binding, a negative control a recipe should not over-bind
- ammonia β₁–β₄; ethylenediamine β₁, β₂ (the chelate effect against two NH₃)
- oxalate, catecholate, salicylate: O,O-chelates
- the closest published analogue of ATF's peri pocket (a 1-hydroxy-9,10-anthraquinone or
  hydroxy-ketone chelate), if constants exist

**Ni(II):** acetate, Cl⁻, first hydrolysis (stage 6's existing set).

**Temperature rows:** autoionisation of water, ammonium, acetic acid from 25 °C upward. Cu
acetate or Cu hydrolysis at elevated temperature only if a source has them.

**Sources to work from:**
- metal constants: the IUPAC Stability Constants Database, NIST SRD 46 (Critically Selected
  Stability Constants), Martell & Smith, *Critical Stability Constants*;
- acid dissociation constants: the IUPAC compilations;
- temperature dependence: Bandura & Lvov (2006) for water, and the NBS-era
  electromotive-force studies for ammonium and acetic acid.

The exact citation goes in each row.

## 6. How a calculated value is produced

1. **Built by the pipeline.** Benchmark specs (`data/reference/spec_benchmark_*.json`) build
   every species through placement, relaxation, solvation and, when it exists, thermochemistry,
   into a benchmark registry. So the score describes the numbers campaigns get, not a side
   calculation.
2. **One structure per composition, chosen by a rule fixed in advance** (C22b). A Cu complex has
   several CNs and isomers stored. The rule: at T, the Boltzmann-weighted free energy over
   all of a composition's stored minima. That reduces to the lowest one when gaps are large.
   Choosing after seeing the residuals is not allowed.
3. **Every recipe on the same reactions:**

   | recipe | made of |
   |---|---|
   | `screen` | MACE ΔE + ALPB |
   | `screen+T` | adds qRRHO from the MACE Hessian (E3) |
   | `cluster` | microsolv's explicit first shell for ions (#113) |
   | `refine` | DFT//MACE + SMD + qRRHO |

   A reaction a recipe cannot price (a missing term, `not_a_minimum`) is reported as unpriced,
   with its reason, never dropped from the denominator silently.
4. **Conditions:** solutes at 1 M, the water reference each row names, T from the row. Ionic
   strength as C22e decides.
5. **Output:** `scripts/benchmark.py --db … --recipe …` writes a JSON record with the commit,
   recipe, method ids, per-reaction residuals, and per class: n, mean signed error, mean
   absolute error, maximum. Each recorded run is entered in `WORKPLAN_energy.md` §3a with its
   date.

## 7. Acceptance thresholds (C22c)

Defined per class, on held-out (`benchmark`, `primary`) rows only:

- **Proton-transfer acceptance threshold:** a recipe meets it when its mean absolute error over
  the primary held-out proton-transfer reactions is at most **2.0 kcal/mol** (≈1.5 pKa units at
  25 °C).
- **Cu ligand-exchange acceptance threshold:** at most **3.0 kcal/mol** (≈2.2 log β units).

The mean signed error is reported beside each, because a systematic shift is fixable and a
scatter is not. Thresholds apply to a class as a whole, never to one reaction. With fewer than
about 8 primary held-out reactions in a class, the result is reported but not compared with the
threshold.

## 8. What it cannot tell you

- **It does not validate Cu–ATF binding directly.** No constant for it is known to exist. It
  validates the pieces: O,O-chelates, phenolates, carboxylates, hydrolysis.
- **Water only, at first.** The synthesis medium is DMF/water. Constants in DMF are sparse, so
  the medium gap stays a stated limit.
- **The aqua ion's own structure is uncertain.** Cu(II) in water is Jahn–Teller distorted and
  CN 5 and 6 are both argued. Exchange reactions cancel most of it, absolute ones would not.
- **Concentration constants measured at finite ionic strength** are not standard-state
  quantities (C22e).
- **A good score is a statement about these reaction types,** not a licence for species the set
  does not resemble.

## 9. Slices

| # | Slice | Needs |
|---|---|---|
| B0 | this note; C22 called — **done** (2026-12-15) | — |
| B1 | the three reference files, values sourced and checked by the user | — |
| B2 | benchmark specs; build the benchmark registry | compute: ask first |
| B3 | `scripts/benchmark.py` + tests (fixtures with known answers) | B1 |
| B4 | the first recorded result at `screen` | B2, B3 |
| B5 | rescored at `screen+T` | E3 |
| B6 | E6's calibration fit on the `calibration` split; held-out error recorded | B4 or B5 |
| B7 | temperature rows scored | B5 |

## 10. Calls (C22, called 2026-12-15)

Each was called as recommended. C22 takes its D-number when the scorer (B3) lands with a test.

- **a. Split policy:** fixed `calibration` / `benchmark` labels; leave-one-out over all rows
  reported beside them.
- **b. Structure selection:** a Boltzmann sum over a composition's stored minima at T.
- **c. Thresholds:** 2.0 kcal/mol (proton transfer) and 3.0 kcal/mol (Cu ligand exchange), as
  defined in §7.
- **d. Water reference** for rows that change the water count: the monomer at 55.3 M.
- **e. Ionic strength:** only rows at I = 0 or extrapolated to it.
- **f. Temperature rows** are in the first set, and scored once E3 exists (B7).
