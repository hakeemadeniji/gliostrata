# Changelog

All notable changes to GlioStrata will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added — result figures, manuscript results, and sensitivity on TCGA (2026-12-05)
- **An omission, stated plainly.** The T4/T5 read saved each patient's configuration and gain
  but not the inputs needed to re-score a patient, nor IDH or MGMT status. Section 3.6 rules
  out a further read of CGGA, so **the sensitivity analyses and subgroups were not run on the
  registered cohort.** Recorded in section 8. The lead chose TCGA development data over a
  declared repeat read.
- `scripts/t4t5_sensitivity_tcga.py`, results in `docs/sensitivity/`: 283 TCGA patients.
  Under the frozen parameters, mean gain 0.59 months, no patient at
  3 months, harm 0.00. Tier 1: break-even multiplier 3.3;
  0.0% of 1000 joint draws meet both T5 criteria.
  Tier 2 re-optimises the first fifty under twelve settings: the break-even multiplier is
  confirmed, no other setting meets the success criterion, and the safety result holds
  everywhere except at the high end of the assumed ED50, where half the fifty are predicted
  to be harmed.
- Not run: the plan's structural variants that need another functional form, and the
  Verhaak-subtype subgroup.
- `scripts/results_figures.py`: T1 confusion matrix, T2 improvement row, per-patient T5 gains,
  the T4 count beside its null value, and the TCGA tornado. Each ships a CSV.
- Manuscript: results in the abstract, 2.4, 3.9 and 3.10.

### Results — the registered T4/T5 read (2026-11-29)
- One read on the frozen model, ledger entries 26 to 29. All 218 patients scored;
  none excluded. 28 had a microarray record that
  item 11(p.4) set aside.
- **T4 personalisation: PASS.** 9 distinct configurations in the
  top five, lower bound 5, against 3. The same count with no
  personalisation reads 3 to
  4; distinct single best configurations
  3 against 1.
- **T4 optimiser: PASS, saturated** as item 5 said it could be: 100%
  because GP-EI attained the best value for every patient. Mean advantage
  0.21 months.
- **T5 success: FAIL.** 0 of 218 patients reach a 3-month gain. Mean
  predicted gain 0.51 months, maximum 1.24.
- **T5 safety: PASS.** 9 of 218 patients (0.041) have
  no configuration predicted to beat standard therapy; upper bound 0.069.
- Every number is a prediction of a model whose survival component failed external
  validation and whose delivery layer is uncalibrated. Outcome in pre-registration section
  2.6; the result file is committed.
- Nine of the eleven registered thresholds are now decided. T3's two rows wait on data.

### Results — the first two reads under the registration: both FAIL (2026-11-29)
- **T2 improvement row: FAIL.** Variant 2 scores 0.5358 against the
  registered 2024 comparator's 0.5445 on 210 patients of the
  sealed partition. Difference -0.0087 (95% CI -0.0762 to
  +0.0587); required +0.03. Ledger entry 24.
- **T1 subtype accuracy: FAIL.** 95 of 108 correct, 0.8796,
  exact 95% lower bound 0.8030; required 0.88 on the lower bound. Ledger entry
  25. The registered scale contingency applied.
- Both were read once, through the guard, after the DOI was recorded and after the T4/T5
  freeze. Outcomes are in pre-registration section 2.5 and the result files are committed.
- T2's read excluded 8 of the 218 for a missing model
  feature, which shows the withdrawn claim in item 11(g) was untrue as well as unverified.
- The T1 script's note that a permuted-label control gives "about 1/4" is wrong for these
  labels: 69 of 108 are Mesenchymal, and chance agreement is
  0.456, which is what the control returned (0.457).

### Changed — the T4/T5 model is frozen (2026-11-28)
- Item 11(e), (m) and (n): `configs/response_surface_v1.yaml` is `frozen: true`. SHA-256
  `8ec13d4cd15043db1848b4f4cf8689203d73928e914b915904983766447a964d`. Reference SHA-256 `3a1380b2bfe9e98e92a3ccfb3da6c0ebf20ac71e5455f28106a03f4e90c98e43`. Both are in section 8 with the survival
  model's fingerprint.
- **No parameter changed.** The freeze script compared all 189 values before and after. What
  changed is the flag, a date, and commentary that described the draft (three "pending"
  statements about values entered two days ago).
- The four controls and the dry run were re-run on the frozen file and pass. The dry run
  must match the parameter file and the code, so it is this one that the T4/T5 read will
  check itself against.
- **Made before T3's decision date**, by the lead's choice. The delivery parameters stay
  assumed for T4 and T5 whatever T3 returns; T3 data, if it comes, is reported beside them.
- `tests/test_response_surface.py` pins the frozen checksum against the registration.

### Changed — the OSF registration is deposited and recorded (2026-11-28)
- DOI **`10.17605/OSF.IO/H9YT3`**, registered 2026-11-27 (shown on the registration page as "Nov 27, 2026, 2:13 PM"),
  registered commit `c7d7a955427a374ef3aec1d8a3718f8497ee459d` (tag `prereg-deposit`).
- Entered in `configs/registration.yaml` and the pre-registration header in one commit, with
  a row in section 8. No rule changed.
- The read guard's registration gate is now open. Every other gate still applies to each
  read: a registered metric, a sealed partition or frozen scoring rule, one read per
  analysis, and input checksums.
- `tests/test_read_guard.py`: the test that asserted the repository was not registered now
  asserts the recorded DOI, date and commit.

### Fixed — what the secondary review found in the T4/T5 read path (2026-11-28)
- The review prompt written for Cline was run by Claude instead, at the lead's request. The
  report is `docs/reviews/secondary_review_2026-11-28.md`: thirteen findings, each with a
  reproduction on synthetic data. It is a self-review and says so.
- **A breached tie rule was reported as FAIL.** Item 5 registers INCONCLUSIVE when more than
  20 patients are tied. Fixed.
- **The read guard would have refused the read.** The script declared an analysis name the
  guard does not know. It now declares the four registered metrics on the sealed partition,
  checks all four before recording any, and the dry run rehearses the declarations.
- **A verdict step that raised would have lost the read.** Per-patient results are written
  as they are produced and again before any verdict, and a registry refusal is recorded as
  an outcome. `--repeat-reason` lets an interrupted read be repeated as a declared repeat.
- **T4's personalisation count does not read 1 when nothing differs between patients.** In
  the no-modifier control it reads 4 (one seed) and 3 (a seed per patient) across
  20 patients, against a threshold of 3, because one patient's top five already holds
  1 to 3 configurations. The control had counted single best configurations, which
  does read 1. **Disclosed, metric unchanged:** the control reports both, and the T4 result
  is reported beside the null value and the best-only count.
- **The count's bootstrap interval can sit below the count.** A six-patient test run gave 24
  with an interval of 11 to 22. Decided before the read: the lower bound decides, as item 4
  registers, and the interval is reported as computed.
- **Which clinical record is used.** For a patient who also has a record in the microarray
  batch, T4 and T5 now use the record of the batch that made them eligible. Item 11(p.4)
  amended; T2 keeps its own rule.
- Smaller: a missing count is refused where it used to be read as zero; a non-finite age or
  expression value stops the run; `frozen` must be the boolean `true`; the dry-run gate
  requires the same parameter file and the same code; `evaluate` checks the reference's
  recorded checksum and the tropism genes before the access; GP surrogate failures are
  counted and reported.
- Tests: `tests/test_t4t5_cohort.py` 32, new `tests/test_t4t5_evaluate.py` 14.
- Not changed: the shared seed of the two optimisers (registered; no shared evaluated point
  in six paired runs).

### Fixed — the T4/T5 loader could not have run as registered (2026-11-28)
- Three suspicions about the loader, written down for the secondary review, were checked
  before handing them over. **All three were real**, and checking them found more. Nothing
  here touched CGGA: the defects were found by reading the code against the recorded schema
  (ledger entry 23) and by tests on synthetic data.
- **Baselines would have gone to the wrong patients, silently.** Rows with a missing outcome
  were dropped from one table and not the other. An id present in two batches was not
  reduced to one row. The design matrix was re-indexed with zeros, not built by the T2
  helper that refuses unseen categories. Now `gliostrata.evaluation.t4t5_cohort` keeps one
  row per patient, takes complete cases on age and sex (counted, never imputed), builds the
  design with `design_external`, and asserts the rows are in step.
- **The run would have crashed after the read was recorded.** The deconvolution output was
  addressed by column names it does not have. That failure would have come after the ledger
  entry, spending the registered read. Every check that needs no cohort value now runs
  before `record_access`.
- **The modifiers leaked the cohort into each patient's score.** The profiling layer's
  "fractions" standardise across the cohort they are given. The modifiers are now the raw
  per-sample ssGSEA scores, z-scored against TCGA; a test shows a patient's score is the
  same scored alone or with others.
- **Expression is read from counts as log2(CPM + 1) on both sides**, over the 33,212-symbol
  T2 universe. The FPKM reference of 2026-11-27 is superseded. Reference rebuilt on 284 TCGA
  samples, sha256 `3a1380b2…8e43`.
- **The Stupp arm was never applied in the TCGA rehearsal.** It searched the arm levels for
  "tmz", "temo" or "rt", matched none of `ChemoRadiation` / `MonoTherapy` / `NoAdjuvant`, and
  left each patient's own arm. The level is now named exactly in the parameter file and its
  absence is an error. Re-run on Stupp baselines: mean baseline RMST
  14.21 months, gains 0.27 to 1.37
  months, regret reduction 100.0%
  (saturated). All four controls pass.
- **The earlier dry run did not satisfy section 3.8.** It built patients in memory and never
  called the loader. It is kept as `docs/dry_runs/t4t5_metrics_dry_run_60.json` and says so.
  The dry run now writes a synthetic cohort in the real file formats (a repeated id, a
  missing age, a missing sex, a missing outcome, shuffled rows) and runs the same function
  the real read runs. `evaluate` refuses a dry-run file that did not exercise the loader.
- **Something the new dry run showed.** Its random counts carry no signature structure, so
  the synthetic patients' modifier z-scores sit at about -9.5
  and -5.7 against the TCGA reference, and every
  gain is slightly negative. With the modifiers at zero the same patients gain 0.3 to 0.4
  months, as in the rehearsal. So **T5's verdict depends on where the cohort's scores fall
  relative to TCGA's**, and the loader now reports that distribution with the result
  (`standardised_score_summary`). Nothing is re-centred on the cohort.
- Pre-registration: item 11(p) rewritten as (p.1) to (p.5); 11(g)'s unverified claim that
  every one of the 218 has age, sex and arm withdrawn; 11(a) names the level; two rows in
  section 8. T5's scoring set can now fall below 218, declared before the read.
- `tests/test_t4t5_cohort.py`: 21 tests. The alignment test was checked by mutation: shifting
  the predictions by one row fails it for 12 of 12 patients.

### Added — tier 1 of the sensitivity plan, run at full scale (2026-11-28)
- `scripts/t4t5_sensitivity.py`, and `docs/dry_runs/t4t5_sensitivity_tier1.json`: 60
  synthetic patients, 18 swept parameters, 1000 Latin-hypercube draws. **14.1 s**, against a
  measured projection of 14.3 s and the plan's stated "~1 min".
- Not a result: synthetic patients with randomly drawn configurations, so the gains are lower
  than optimiser-chosen ones would be. It validates the machinery at the scale it will run.
- `ed50_cells` dominates both the tornado (0.90-month swing) and the rank indices (ρ −0.71),
  ahead of `delay_cost` and `hill_h`. Under the plan's rule those top two movers select two
  of tier 2's twelve re-optimised settings — chosen by a rule fixed before any of it ran.
- The break-even multiplier is **11.7×** on this synthetic set: the modelled effect would have
  to be about twelve times larger for half the patients to clear three months.
- I had assumed the earlier smoke test was slow without timing it. Measuring first showed
  parameter copying was negligible (0.1 s of 14.3 s) and no optimisation was warranted.

### Fixed — the patient modifiers had no frozen reference (2026-11-28)
- A schema read of CGGA (ledger entry 23, names and dtypes only, no values) was taken to
  write the T4/T5 loader against real column names rather than guesses. It showed the
  clinical table already carries `tme_immune` and `state_mes`, and that raised the question
  the tropism reference exists to answer: **against what are the modifiers standardised?**
- Item 11 applies the modifier slopes "per SD", but **only the tropism half of the frozen
  reference existed.** The modifier SD would have come from the cohort being scored — the
  precise leakage the reference was built to prevent.
- The reference now also carries TCGA mean and SD for `tme_immune` (0.3348 / 0.1761) and
  `state_mes` (0.2689 / 0.1957) over 155 patients. New sha256 `b5839ad3…`, recorded in the
  parameter file and asserted against the file by test.
- Two tests added: every modifier the surface uses must have a frozen reference, and the
  reference must name TCGA and not CGGA. The second test caught a **latent bug** —
  `modifier_names` returned every key under `patient_modifier`, so any annotation placed
  there would have been treated as a term in the surface. Now only entries carrying a value.

### Changed — timeline reformulated against measured velocity (2026-11-28)
- `docs/project_record/07_timeline_2026_11_28.md`. The T4/T5 build schedule finished about
  three months early, so its dates are restated. No registered deadline changes.
- **The design document's compute claim was wrong by five orders of magnitude** where it
  mattered: "each evaluation is microseconds, so T4 and T5 are trivial" costed the objective,
  not the GP surrogate around it. Measured: **33.3 s** per patient at the registered budget of
  60, so a T4+T5 run is ~2 h — fine — but §5's 1000-draw Latin hypercube would be **103 days**
  if each draw re-optimises rather than re-scores (a 225,000× difference).
- The sensitivity plan therefore needs splitting into a re-scoring tier (1000 draws, ~1 min)
  and a re-optimising tier (~10 settings, ~1 h) before it is run. That is a working plan, not
  registered text, so no amendment is needed — but it must be written down before the
  analyses run rather than retrofitted around a slow script.
- Both superseded claims are annotated at their source in `docs/t4t5_model_design.md` rather
  than only corrected elsewhere.

### Added — publication figures on one validated visual system (2026-11-28)
- `src/gliostrata/reporting/figures.py` holds the style; `scripts/t4t5_figures.py` draws
  four figures from committed result files, never from numbers typed into the script.
  Each ships a PDF (vector), a PNG at 300 dpi, and a CSV of its own numbers.
- The palette is validated, not chosen: colour-vision separation PASS (worst pair ΔE 12.6
  deutan, target ≥ 8), normal-vision floor PASS (ΔE 23.0, floor ≥ 15), contrast WARN (orange
  2.88, aqua 2.54, below 3:1). The WARN obligates direct labels **and** a table view; both
  ship, plus a distinct marker per series so identity never rests on colour alone.
- Four layout defects found by rendering and looking, which no palette check catches: median
  labels at the bottom of their block; CAR's single-study median rule rendering as an
  arrowhead; an ED50 label colliding with a curve label; both survival labels stacked where
  the curves are closest.
- The rehearsal-gains figure was rebuilt after review — two means is not a chart, and it had
  used the payload palette for rows that are not payloads. It now plots per-patient gains as
  a distribution in a single hue, which required the controls to persist per-patient values.
- That distribution shows what the mean concealed: all 60 rehearsal patients fall between
  0.27 and 1.37 months, nowhere near T5's 3-month bar and nowhere near harm.

### Disclosed — CAR's primary set rests on one study (2026-11-28, no value changed)
- The project lead asked for a second CAR study in the evidence base. **There is none to
  add.** P2 excludes CAR's only other inert-controlled study (25962108, subcutaneous), P3
  excludes three whose medians are not obtainable, and the (i.7) narrowing excludes five whose
  controls are irrelevant-specificity CAR products or are never described. Admitting one would
  mean relaxing a criterion, not fetching a paper.
- **No minimum-n rule added, no registered value changed.** Such a rule would be
  payload-neutral in wording but CAR-only in effect, composed with CAR's count and Emax both
  visible.
- Item 11(i.7) and §8 now record the thinness, and `emax_result.md` reports the broader
  readings beside the registered one, computed rather than typed: CAR n=1 HR 0.6096
  (registered), n=4 HR 0.6529 (literal), n=2 HR 0.7124 (admitting P2-excluded).
- The report also derives, rather than asserts, that **the registered reading is the most
  favourable of the three** — every broader reading moves CAR further from T5's bar, so the
  thinness confers no advantage.

### Disclosed — T4's regret threshold cannot fail (2026-11-28, nothing changed)
- Item 5 gains a dated note, and §8 a row, recording that T4's regret metric **saturates**:
  regret is measured against the best value found by either method, so a method attaining
  that best for every patient has regret identically zero, the metric reads exactly 100%
  whatever its margin, the bootstrap CI is degenerate, and the ≥25% threshold cannot fail.
- Observed in the registered rehearsal: GP-EI attained the per-patient best for all 50
  held-out TCGA patients; the advantage the metric conceals was 0.21 months of RMST.
- The existing tie rule does not catch this — it is written for patients whose regret is zero
  under *both* methods, and random search's regret was positive for every patient.
- **The metric, threshold, bootstrap and Wilcoxon test are unchanged.** The threshold is now
  reported together with whether the regret saturated, whether GP-EI won on every patient,
  and the mean advantage in months as a non-saturating §3.6 companion. A reader can then see
  that a PASS may mean only "GP-EI was never worse".
- Recorded before any CGGA read rather than in the paper's limitations, so the date shows it
  was known in advance and not offered afterwards as an excuse.

### Added — the four item 11(o) controls, all passing (2026-11-28)
- `scripts/t4t5_controls.py` runs all four pre-read controls and exits non-zero on any
  failure. The survival model is T2's validated `VARIANT_2` fit, not a new one.
- **no-modifier**: 1 distinct configuration across 20 patients, as required.
- **null-payload**: benefit exactly 0.0 across 120 configurations x 20 patients, gain equal to
  the toxicity term's alone to 1e-12 in all 2,400 pairs, every gain negative (-0.111 to
  -0.723 months). This could not have passed under 11(o)(ii) as first written.
- **synthetic** and **TCGA rehearsal** both complete. Rehearsal: mean baseline RMST 13.79
  months on 50 held-out TCGA patients, mean gain 0.586 months, T5 success fraction 0.0 and
  harm fraction 0.0 — the harm row passing non-vacuously, since the null-payload control
  shows harm can occur.
- **Two defects found in the control harness, not the model:**
  - It counted distinct configurations from each patient's single best config. T4's
    registered metric is distinct configs in the **top 5**. Corrected: the rehearsal gives
    **6** on the registered metric against **2** on the wrong one, so the wrong metric sat
    below T4's threshold of 3 and the right one above it.
  - A `nohup … &` inside an already-backgrounded call made a run that never executed report
    success. Caught by the stale timestamp in the output.
- **T4's regret metric saturates.** GP-EI beat random search on every patient (mean advantage
  0.208–0.244 months), so its regret is identically zero, the reduction is exactly 100%, and
  the ≥25% threshold cannot fail. The bootstrap CI would be degenerate too. This is a
  property of the registered definition, so it is disclosed and given a non-saturating
  descriptive companion rather than rewritten with its behaviour already visible.

### Changed — the tropism reference is on FPKM, not CPM (2026-11-27)
- `scripts/t4t5_tropism_reference.py` now builds the frozen TCGA reference on
  **log2(FPKM + 1)** from GDC's `fpkm_unstranded`, matching CGGA's RSEM FPKM release.
- A CPM reference left a measured offset of **-1.36 SD** (NSC chemoattractant panel) and
  **-1.47 SD** (TGFB1), which alone cuts the engrafted-dose factor by **32.8%** for every
  patient. Measured on the same 284 samples, not estimated.
- Not an amendment: item 11(h) requires a frozen TCGA mean and SD and names no normalisation,
  so matching the scoring cohort is an implementation choice inside the registered design.
- Disclosed and not corrected: TCGA's FPKM is GDC STAR-derived, CGGA's is RSEM. Both are
  length-normalised, so the first-order offset is gone and a second-order pipeline difference
  remains.
- sha256 `c5288743...`, recorded in the parameter file and asserted against the file on disk
  by a test — which is what caught the stale checksum when the first edit missed its anchor.

### Closed — the Emax evidence base is complete (2026-11-27)
- The last two articles were retrieved against their corrected identifiers and extracted. All
  three batch-3 rows agreed between both readers. 38 of 40 rows extracted; the remaining 2 are
  the articles item 11(i.8) records as unobtainable, which fail P3 and are reported as such.
- **Final values:** CRAd ratio 1.1250, Emax 0.0589, HR **0.9428** (n=3); prodrug_enzyme ratio
  1.5400, Emax 0.2159, HR **0.8058** (n=10); CAR ratio 2.6913, Emax 0.4950, HR **0.6096**
  (n=1). Item 11(i.6)'s advance expectation holds for every payload.
- `emax_result.md` now distinguishes a closed evidence base from an outstanding one, so the
  two registered-unobtainable rows no longer make the result read as provisional for ever.
- Known weakness, reported rather than patched: **CAR rests on a single study.** 3 of its 4
  eligible studies have `uncertain` controls (irrelevant-specificity CAR products and
  undescribed comparators). The registered rule sets no minimum n, and adding one now — with
  CAR's n and its being the largest Emax both visible — is precisely the change the
  registration exists to prevent.

### Added — 17 retrieved papers extracted; the picture changes (2026-11-27)
- `pdftotext` converted all 17 retrieved PDFs, so the extraction ran here after all. Four
  readers, two independent per article, over two batches split by payload. **2 disagreements in
  17 rows**, both resolved to null by the standing rule and both on studies excluded anyway.
- Still PROVISIONAL: 5 of 40 rows lack full text (2 unobtainable, 3 awaiting retrieval).
- **CRAd collapses**: HR 0.777 (n=1) to **0.9428** (n=3). Its two newly extracted
  vehicle-controlled studies give ratios of 1.125 and 1.102 — almost no effect. CRAd
  previously rested on one study with a ratio of 1.655.
- **prodrug_enzyme holds**: HR 0.840 to **0.8165**, on 9 primary studies rather than 4.
- **CAR gains a primary set** (n=1) and leaves the literal fallback: HR 0.5619 to **0.6096**.
- **Item 11(i.6)'s advance expectation now holds for every payload.** The apparent
  contradiction for CAR in the previous computation was an artefact of a 2-study fallback set.
- The withdrawn direction claim is now demonstrably right to have been withdrawn: the
  narrowing **lowers** Emax for CRAd (HR 0.8483 to 0.9428) and **raises** it slightly for
  prodrug_enzyme (HR 0.8187 to 0.8165). Payload-dependent, as (i.7) now says.

### Fixed — DOIs were read from reference lists (2026-11-27)
- `scripts/t4t5_emax_search.py` took each record's DOI from the last `<ArticleId IdType="doi">`
  in its PubmedArticle element. For any article with a reference list that is a *cited* paper's
  DOI: PMID 37420122 carries 40 of them, 39 being references. Now read from
  `<Article><ELocationID EIdType="doi">`, which cannot be a reference, with an ArticleIdList
  fallback scoped outside `<ReferenceList>`.
- **37 of 108 records had the wrong DOI.** Corrected in place by a new `fix-dois` step, with
  every change recorded in `docs/t4t5_emax_search/doi_correction.json`.
- No screening or extraction decision used the DOI field, so no decision changes. But two of
  the affected records were in the manual download list, so **two of the 19 retrieved PDFs are
  the wrong papers** (PMID 37420122 and 22996231). Neither downloaded paper is among the 108
  search records, so neither may be used.
- PDF-to-record matching was therefore redone against recorded **titles**, not DOIs: 17 of 19
  confirmed, each to exactly one file, and the two that fail are exactly the two bad DOIs.

### Registered — the Emax evidence base is closed (2026-11-27, item 11(i.8))
- The project lead retrieved the paywalled articles manually (19 PDF files). PMID 23969884
  and PMID 21390812 could not be obtained; they fail P3 for inaccessibility and are reported.
- Item 11(i.8) closes the evidence base **before any of the 19 files was opened**: no article is
  added afterwards, whatever the result. Closing now rather than later was chosen because
  retrieval was exhausted.
- The PDFs live in `data/external/t4t5_emax_fulltext_manual/` (git-ignored). They had been
  placed in the repository root, where the next `git add -A` would have published 185 MB of
  copyrighted files to the public repository; moved before any commit.

### Added — the Emax evidence base, computed but PROVISIONAL (2026-11-27)
- Full-text stage complete for the 18 open-access articles. Dual independent extraction with
  **zero** disagreements on any median across all 18 rows, and one control-arm-kind
  disagreement between two inert kinds, which does not change eligibility.
- `scripts/t4t5_emax_finalise.py` adjudicates the two passes by rules fixed in code before
  they saw a disagreement: a number survives only where both extractors read the same number;
  the control arm resolves conservatively; P2 and P4 must be affirmed twice; a record without
  full text keeps its abstract reading and an `uncertain` control.
- `scripts/t4t5_emax_ratios.py` computes `ratio_p`, Emax and the implied hazard ratio for the
  primary and the literal set side by side, with both registered fallbacks. 24 tests.
- **Provisional result**, not registrable: CRAd `narrowed` HR 0.777 (n=1), prodrug_enzyme
  `narrowed` HR 0.840 (n=4), CAR `literal_fallback` HR 0.562 (primary set empty). **22 of 40
  rows still have no full text**, so nothing may be entered in
  `configs/response_surface_v1.yaml` yet.
- **Item 11(i.6)'s advance expectation — that the rule places T5 below its bar — no longer
  holds for CAR** on the evidence so far (0.562 against a bar near 0.59). Recorded as it
  stands, with the three reasons it is premature to call it refuted reported alongside it.

### Withdrawn — the direction claim in item 11(i.7) (2026-11-27)
- Item 11(i.7) claimed the deviation's effect had a known direction: that an active comparator
  yields a smaller ratio, so narrowing to inert controls would lower Emax and widen T5's
  failure. **Withdrawn as unsound.** The reasoning is a non sequitur — removing the smaller
  ratios raises a median — and the premise is empty: of 40 extracted rows **none** was
  classified `active_therapeutic`, so the narrowing excludes only `uncertain` controls, whose
  survival could be anything. The direction is indeterminate a priori.
- The narrowing rule, its structural inclusion test, its fallback and the requirement to
  report both sets are unchanged. Only the advance claim is removed. It had been offered as
  part of why the deviation was acceptable, so withdrawing it weakens that defence; the
  deviation now rests on its disclosure and its structural test alone.

### Deviation — P3's control arm narrowed (2026-11-27, disclosed; after the OSF submission)
- Pre-registration item 11(i.7) records a **disclosed deviation** from (i.3), not an amendment
  to it: (i.6) closed (i.1) to (i.6) when the search ran, and they are unchanged.
- P3 required median survival for "a control arm" without defining one. The qualifying studies
  use untreated or vehicle controls, vectors without their activating prodrug, and parental
  untransduced effector cells, which give systematically different ratios. The **primary**
  qualifying set is now narrowed to studies whose control arm receives no agent intended to
  have anti-tumour activity; the literal reading is reported beside it as a §3.6 exploratory
  analysis, with the count dropped.
- The test is structural — what the control arm received — and never its result, so no study's
  inclusion can depend on the ratio it would contribute. If a payload's narrowed set is empty
  it falls back to the literal (i.3) set, so the deviation can never be worse-evidenced than
  the registration.
- Declared **before** any full text was read: none of the eight abstract-level ratios has a
  confirmed untreated control, so which studies survive the narrowing was unknown as it was
  declared. Its direction is known and runs against the project's own hypothesis — an active
  comparator gives a smaller ratio, so Emax falls and T5 fails by a wider margin.
- Reason it is labelled a deviation rather than a correction: the reading was chosen after the
  literal reading's ratios were visible. The reasoning is in
  `docs/t4t5_emax_search/screening/p3_interpretation.md`, whose superseded first decision is
  kept unedited as the record of what was decided first.

### Changed — the T4/T5 efficacy prior is now mechanical (2026-11-27, after the OSF submission)
- Pre-registration item 11(i) is rewritten as (i.1) to (i.6), **before the search it governs
  was run**. None of the three studies the design document named satisfied "the nearest
  published preclinical study": CRAd's anchor is in ovarian cancer, prodrug's reports a
  tumour-volume ratio rather than a median-survival ratio, and CAR was shortcut to "the
  pessimistic end" of an assumed range.
- `ratio_p` is now the **median of the treated-to-control median-survival ratios across every
  qualifying study**, with qualifying fixed by P1 to P5 and one PubMed query per payload
  written out in (i.4) and run once. Dual independent screening, adjudication, and the whole
  log committed to `docs/t4t5_emax_search/` before any value enters the parameter file.
- Fallback if a payload has no qualifying glioma study: P2 is dropped for that payload alone
  and the disease mismatch is reported with every number for it.
- All three Emax entries in `configs/response_surface_v1.yaml` are therefore
  `pending_registered_search` with no value. The translation factor of 0.5 is unchanged and
  still declared as assumed.

### Added — T4/T5 model design registered (2026-11-27, after the OSF submission)
- Pre-registration item 11 gains (g) to (o): the nine choices `docs/t4t5_model_design.md`
  left to the project lead are decided and registered. Design A is adopted. Frozen survival
  model: variant 2 (age, sex, arm), so that T5 scores all 218 patients. Simulator: a
  closed-form delivery module, declared uncalibrated. Efficacy prior: the rule
  Emax_p = 0.5 x ln(ratio_p), which places T5 below its bar by construction, stated in
  advance. `combo` is defined per carrier. The toxicity and delay term is in the primary
  surface. All 218 patients, with IDH and MGMT in no part of the model, and the cost
  disclosed. Freeze by 2027-02-28. Parameters in `configs/response_surface_v1.yaml`. Four
  pre-read controls added to section 3.8.
- No threshold, decisive bound, decision rule, partition or scoring set changed; item 4's
  configuration space, its two exclusions, its 10 pairs and its 240 combinations stand.
- Three decisions went against the design document's recommendation, each with its reason in
  the text: variant 2 over variant 3, a per-carrier `combo` (all three options offered
  contradicted item 4), and IDH and MGMT in no part of the model rather than as invented
  modifiers.

### Changed — T3 data rule (2026-11-27, after the OSF submission)
- Pre-registration item 3(b): a qualifying PDX source must now span at least three of the
  four Verhaak subtypes, with at least two curves per represented subtype, instead of all
  four. Modern panels label with the Wang 2017 scheme, which has no Neural class, so no
  obtainable dataset could meet the clause as written (`docs/t3_data_search.md`). Any absent
  subtype is named in section 8 when the data arrive, and the coverage limit is reported with
  T3's verdict.
- Pre-registration items 3(e) and 8: both T3 rows are decided on 2027-01-08, independently.
  A row without a secured qualifying source by that date is declared NOT EVALUABLE then, so
  that the T4/T5 freeze is made knowing whether the simulation layer is calibrated.
- Neither T3 threshold changed, nor the RMSE normalisation, nor the bootstrap unit. The
  amendment was made before any T3 source was contacted and before any T3 data was obtained.

### Deposit readiness (2026-11-27)
- Pre-registration header complete except the OSF DOI and the deposit date; the registered
  commit is the tag `prereg-deposit`. Repository: https://github.com/hakeemadeniji/gliostrata
  (private until the deposit). Author email rewritten before the first push
  (`docs/project_record/commit_map.md`).
- CI green on GitHub, the click 8.1 floor included. The sealed manifests are stored
  byte-exact. T2's open items are decided in pre-registration 2.3; GLASS is not used.
  `scripts/osf_bundle.py` assembles the OSF attachments.

### Added — T2 comparator (2026-11-27)
- The registered comparator search (`docs/t2_comparator_search/`) was run once (549 records,
  dual screening, full-text review). It found one model eligible as first registered:
  PMID 38174685, a 7-gene signature. It decides T2's improvement row, applied as published on
  CGGA's own FPKM release (`configs/t2_comparator/primary.json`,
  `data/provenance/cgga_fpkm_sources.json`, `scripts/cgga_fpkm.py`).
- Option B, a refitted best published gene set (`gliostrata.prediction.geneset_comparator`,
  `scripts/t2_comparator.py`), is kept as a descriptive secondary. The improvement row uses a
  batch-stratified C-index. Pre-registration section 2.2 item 2 carries four dated amendments,
  and OSF stopping rule 9 gains one read, after the deposit.

### Added — deposit preparation (2026-11-27)
- `docs/t2_comparator_shortlist.md`: a proposed eligibility rule for T2's 2024 comparator,
  four candidates checked against it (none eligible), and three paths for the lead. Nothing
  registered; no CGGA file opened.
- `docs/deposit_checklist.md`: the ordered steps to an OSF deposit, with two blocking text
  fixes found in pre-registration section 5 and the T1 classifier that section 2.2 item 9(d)
  does not yet name.

### Added — the sealed external partition (2026-11-27)
- `data/partitions/cgga_external_v1.json`: all-test, 218 CGGA patients eligible by the
  registered rule, sealed after the T2 evaluation and before any T4 or T5 computation. It
  records the SHA-256 of the git-ignored eligibility table. CI's partition-drift job lists
  it in `ACTIVE_MANIFESTS`.
- `scripts/cgga_external_eligibility.py` records every run in the access ledger through
  the read guard before opening a CGGA file, reads only the four columns the rule needs,
  and has `--seal`. The seal was one availability access (ledger entry 11).
- Pre-registration section 4.5 names the sealed partition (one dated amendment); section
  5, `docs/osf_final_fields.md` and `docs/cgga_validation.md` updated to match.

### Added — T1 state-deconvolution row (2026-11-27; run before deposit)
- `docs/t1_deconvolution_spec.md`: the mixture-generation specification, committed
  before the run with `scripts/t1_deconvolution_mixtures.py`, its 13 tests and
  `data/provenance/neftel2019_sources.json` (GEO GSM3828672 and the 3CA per-cell
  annotation of the Neftel 2019 atlas; both git-ignored under `data/external/`).
- Result, run once: mean per-state Pearson r 0.9521 (95% CI 0.9430 to 0.9589) on 100
  pseudo-bulk mixtures of malignant cells, against 0.75: PASS by the registry. Run
  before the deposit, so exploratory until it; optimistic by design (malignant cells
  only; the atlas states and the estimator's markers share the Neftel meta-modules).
  Declared secondary (`fraction_method="proportional"`): 0.8541 (0.8358 to 0.8750).
- Pre-registration: a new section 2.4 records the result (in the form of section 2.3), and
  section 5 records the atlas as obtained and the row as evaluated before the deposit;
  two dated amendments. `docs/osf_final_fields.md` updated to match, with the
  specification added to the attachments. The provenance record gains the verified
  terms of both sources.

### Added — pre-registration and the real data layers
- Pre-registration machinery: checksum-frozen threshold registry
  (`evaluation/thresholds.py`), frozen partitions with drift detection
  (`evaluation/partitions.py`), and the `freeze-partition` CLI command,
  including the `--all-test` seal for external cohorts.
- `docs/preregistration.md` (OSF pre-registration, not yet deposited) and
  `docs/osf_final_fields.md` (paste-ready OSF text).
- L0 ingestion: TCGA-GBM bulk RNA-seq, IDH mutation calls and MGMT methylation
  calls (`scripts/download_tcga_*.py`); CGGA RNA-seq ingestion
  (`scripts/download_cgga.py`) and the external-partition eligibility listing
  (`scripts/cgga_external_eligibility.py`).
- L2 from bulk expression, not wired into the pipeline: signature-based Verhaak
  subtype scoring (`profiling/verhaak.py`) and marker-based state/TME scoring
  (`profiling/deconvolve.py`). `scripts/join_molecular_calls.py` and
  `scripts/export_cibersortx.py`.
- L5: fitted Cox proportional-hazards model (`prediction/cox.py`), its T2
  external validation on CGGA (`scripts/validate_cox_cgga.py`) and the IDH
  sensitivity analyses (`scripts/idh_sensitivity_*.py`).
- T2's Brier row (score at 18 months): `scripts/validate_brier_cgga.py`, evaluated once on
  a second read of CGGA and not met (0.2617, 95% CI 0.2391 to 0.2829, against 0.25).
- `docs/project_record/`: a full project record (overview, findings, work log, commit
  history and future plan). Every number in it was cross-checked against its source.
- Read discipline for the held-out cohort: an append-only access ledger
  (`data/access_ledger.jsonl`, with every access to CGGA to date back-filled and
  sourced), a read guard (`evaluation/read_guard.py`) that refuses a value read
  until the registration is deposited and, where one applies, the partition is
  sealed and the analysis not already read, and `gliostrata access-ledger` to
  print the ledger.
- `configs/registration.yaml`: the machine-readable registration state. The OSF
  DOI is `null` until the deposit; a test keeps this file and the
  pre-registration header in agreement.
- L3 from real data (superseded in stage 3b, below: the script is now a thin wrapper
  over `gliostrata build-feature-store --mode real`, and the store keeps all 594
  patients): `scripts/build_tcga_feature_store.py` runs L0 to L3 on the
  TCGA-GBM inputs on disk (155 of 594 patients; every exclusion is counted and
  reported, with the SHA-256 of each input). TCGA only: it reads no CGGA file and
  fits no model. It found that resection extent is absent for the whole cohort and
  that the harmonised cohort's placeholder columns would shadow the L2 outputs in
  `features/store.py`.

- L6: Gaussian-process / expected-improvement optimizer
  (`optimization/bayes_opt.py`).
- Snakemake workflow, DVC pipeline definition and GitHub Actions CI.

### Changed
- The TCGA-GBM clinical cohort is 594 patients (was 583): only contradictory
  diagnoses are dropped. Partition `tcga_gbm_clinical_v2` is the current sealed
  split; `v1` is kept unmodified as a superseded historical record.
- Pre-registration corrected before deposit: the T1 harmonisation rule
  (per-sample z-scoring), two-sided Clopper-Pearson bounds, the T4 tie rule and
  the cohort facts.
- `requests` is declared as a dependency; the download scripts import it.
- Ruff settings moved to `[tool.ruff.lint]`, so ruff no longer warns.
- `gliostrata ingest` and `data/ingest.py` point to the real download scripts
  instead of the roadmap.
- README, `docs/roadmap.md`, `docs/reproducibility.md` and
  `docs/mgmt_idh_calling.md` brought back in line with the code.
- CI partition guardrail: a manifest is active because `ACTIVE_MANIFESTS` lists
  it, not because it is the one manifest that is not v1. A new sealed manifest
  is added to that list in the commit that adds it, so the external partition
  will not be mislabelled "superseded".

### Changed — conditions of the independent review of `b83f9f7` (2026-11-27)
- Read guard hardened: a value read that cites a scoring rule must name a rule id
  from the committed registry `configs/scoring_rules.yaml`; the rule must be
  registered for that analysis and name a frozen scoring-set manifest whose
  checksum still matches; and every input's checksum is recomputed at read time.
  Free text no longer opens the partition gate. Ledger entries that are
  observations or notes can be appended and are never counted as reads.
- The unexplained access to the held-out cohort is identified and recorded: the
  review agent's own workspace-wide text search opened five extracted CGGA text
  files on 2026-11-27 (access ledger entries 8 and 9). No value was used.
  `.clineignore`, `.rgignore` and `.clinerules` keep workspace-wide tools away
  from the two CGGA directories.
- Fold-wise imputation: `fit_clinical_baseline` now fits each cross-validation
  fold's design on that fold's training rows, as its documentation said. The TCGA
  C-index is unchanged (0.673544; 0.665650 without the IDH-mutant patients) and
  the design matrices are byte-identical
  (`tests/fixtures/tcga_fit_fingerprint.json`).
- T2 account corrected: the KPS imputation of variant 1 is stated with its counts
  wherever its fit was shown as 594; the Brier excess is no longer attributed to
  an offset; the internal C-index contrasts are labelled descriptive, with no
  interval.
- CI: the `test` job installs `requirements-lock.txt`; a `test-floor` job runs the
  suite on Python 3.10 from `requirements-floor.txt`; the partition-drift logic is
  `scripts/ci_partition_drift.py`, which tests execute.
- Calibration slope, intercept and decision-curve analysis: decided not to be
  done for this thesis (`docs/cgga_validation.md`, section 12.5).

### Added — stage R1
- `requirements-lock.txt` (37 distributions, Python 3.14.3) and
  `requirements-floor.txt`.
- `scripts/rerun_tcga_internal_cv.py` and its tests; the rerun record
  `data/results/tcga_gbm/foldwise_imputation_rerun.json` (git-ignored).
- `data/provenance/file_manifest_checksums.json`: sizes, row counts and SHA-256 of
  the per-modality GDC file manifests, which carry patient barcodes and are so
  not committed.

### Added — stage 3b: the feature-store contract and the subtype classifier (2026-11-27)
- `gliostrata harmonize-clinical` (`data/clinical.py`): the L1 TCGA clinical table with
  an explicit owned-column list, written to `data/interim/tcga_gbm_clinical_harmonized.parquet`,
  and a separate label table (`data/interim/tcga_gbm_labels.parquet`). It raises on an L2
  or molecular column name that carries a value and on an unknown column; every missing
  value is traced to the raw GDC record for its reason code; nothing is imputed. It also
  writes a provenance sidecar, `data/interim/tcga_gbm_clinical_harmonized_provenance.json`,
  with the SHA-256 of its inputs and outputs; real mode stops without a matching one.
- `gliostrata build-feature-store --mode real|synthetic` (`features/build.py`,
  `features/contract.py`, `features/views.py`): one command for L2 and L3. The store
  holds every cohort patient, one row each, and never filters. It is four files: the
  features, the labels (outcomes are labels, never features), a missing-value reason
  table, and a column-metadata JSON (role, source layer, source file SHA-256, class).
  Model-ready populations are named views (`profiling`, `transferable_model`,
  `molecular_model`), each with its flow counts and per-split counts for
  `tcga_gbm_clinical_v2`. Synthetic mode stays the default and is labelled.
- `profiling/centroid.py`: single-sample subtype assignment, nearest centroid (Pearson)
  over the published Verhaak 2010 840-gene signature (831 genes resolved), each sample's
  log2(TPM+1) z-scored across its own genes. Two frozen centroid sets with checksums in
  `configs/subtype_centroids/`: `verhaak840_tcga_v2train` (the store's per-patient
  subtype) and `verhaak840_tcga_all` (reserved for T1). Training labels: Brennan et al.
  2013; sources and checksums in `data/provenance/subtype_reference_sources.json`.
- `scripts/prepare_subtype_reference.py`, `scripts/build_subtype_centroids.py`,
  `scripts/subtype_scoring_set_dependence.py`, `scripts/compare_subtype_labels.py`.
- `.gitattributes`: the centroid JSON files are byte-exact (no line-ending conversion),
  so their checksums hold on any checkout.
- Tests: `tests/test_feature_store_contract.py`, `tests/test_centroid.py`,
  `tests/test_subtype_scripts.py`.

### Changed — stage 3b (2026-11-27)
- Pre-registration sections 3.3 and 4.5 no longer name `cgga_external_v1` as T1's test
  partition: it is the primary external test for T2, T4 and T5, and T1 is scored on the
  scoring sets of section 2.2 items 9 and 10. Logged as a dated amendment (section 8);
  no threshold, bound, rule, scoring set or partition changed.
- `configs/scoring_rules.yaml`: the T1 rule's description now says what item 9(d)
  registers (each sample z-scored across its own genes), not "per-gene z-scored". Wording
  only; the read guard behaves as before.
- `build_feature_store` takes each input by explicit name and raises on a column
  supplied by more than one input, a null-only column that shadows a computed feature,
  a column its input does not own (an outcome label among them), a stub or
  cohort-relative subtype input in real mode, and a missing value without a reason.
  The stage 3 script's placeholder-dropping workaround is removed.
- Absent never becomes a value: missing resection is `not_available_in_cohort`, never
  "biopsy"; a missing molecular call is no call, never 0; call status has three states
  (called, not tested, tested but not callable); the continuous MGMT score and the
  threshold used are kept; KPS is never imputed in the store. `treatment_arm` is a
  feature, not an outcome.
- Real mode accepts only the centroid set `verhaak840_tcga_v2train`. A sample with no
  finite centroid correlation gets no subtype (`scoring_failed`). A patient sequenced
  only on a non-primary sample is `tested_not_callable` (from the GDC file manifests; one
  IDH case).
- The per-patient subtype is the single-sample call; the cohort-relative
  `subtype_prob_*` columns leave the real store. `optimize` and `generate-protocol`
  refuse the real store rather than encode an absent value as a value.
- `scripts/build_tcga_feature_store.py` is a thin wrapper over
  `gliostrata build-feature-store --mode real`. The DVC stage `build_feature_store` and
  the Snakemake rule (with `source=tcga`) run real mode with the expression input,
  its annotation and the two molecular file manifests; a new `harmonize_clinical` stage and rule precede them.

### Fixed
- `test_argmax_matches_input_subtype` computed an argmax and asserted nothing
  about it; it now asserts the match rate.
- Lint backlog: unused imports, unsorted import blocks, an `== False`
  comparison and an unused variable.

### Added — repository scaffold (v0.1.0)
- Project structure with `src/gliostrata` package layout (L0–L7 modules).
- Click-based CLI (`gliostrata` command) with smoke-test, synthetic-data,
  pipeline-dry-run, and per-layer stub commands.
- Pytest test suite with synthetic-data fixtures; all tests pass on a clean install.
- Configuration files (`configs/*.yaml`) for every layer.
- Snakemake workflow scaffold (`workflow/Snakefile` + `rules/`).
- Documentation: `README.md`, `docs/protocol.md`, `docs/architecture.md`.
- DVC pipeline definition (`dvc.yaml`).
- MIT license.

### Notes
- L0–L7 modules are **stubs** with realistic function signatures and synthetic-data
  implementations where feasible. The actual scientific implementations
  (TCGA ingestion, Verhaak classifier, PhysiCell simulation, BoTorch optimizer,
  DeepSurv survival model, protocol generator) are TODO — see `docs/roadmap.md`.
- Heavy optional dependencies (scanpy, lifelines, botorch, physiCell) are NOT
  required to run the scaffold or the tests.
