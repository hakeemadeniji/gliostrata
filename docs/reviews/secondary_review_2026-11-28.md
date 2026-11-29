# Secondary review, 2026-11-28

**Reviewer.** Claude, running the secondary-review prompt written for Cline, at the project
lead's request, because the intended reviewer was unavailable. The reviewer also wrote most
of the code in scope, so this is a careful self-review and **not an independent second
opinion**. The review was read-only: no repository file other than this report was changed
while it ran. Commit reviewed: `2437aa7`.

## Scope reviewed

Read completely:

- `src/gliostrata/evaluation/t4t5_cohort.py`
- `scripts/t4t5_evaluate.py`
- `src/gliostrata/evaluation/read_guard.py`
- `src/gliostrata/simulation/parameters.py`, `src/gliostrata/simulation/delivery.py`
- `src/gliostrata/prediction/response_surface.py`
- `scripts/t4t5_controls.py`

Read in the parts the questions needed, one level out from the files above:
`src/gliostrata/optimization/bayes_opt.py` (both optimisers, the initial design, the
candidate pool), `src/gliostrata/evaluation/thresholds.py` (`evaluate`),
`scripts/validate_cox_cgga.py` (`one_row_per_patient`, `design_external`),
`scripts/cgga_external_eligibility.py` (`eligible_patients`), `scripts/download_cgga.py`
(the writers of `counts.parquet` and the clinical tables), `scripts/t2_comparator.py`
(its guard declaration and its row rule).

Not finished: see "Not reviewed".

## Commands run

Repro scripts were written outside the repository (session scratchpad, `review/`) and use
synthetic data only. No sealed path was opened; `scripts/t4t5_evaluate.py evaluate` was not
run.

1. `python review/q4_seed_overlap.py .`
2. `python review/q5_guard_and_edges.py .` (guard gates called through `check_access` with a
   stand-in DOI held in memory and one non-sealed input; nothing written to the ledger)
3. `python review/q5_ci_excludes_point.py . {2,6,12}`
4. `python review/q5_tie_rule.py .`
5. `python review/q1_alignment.py .`
6. `python review/q3_nan_count.py .`
7. `python review/t4_metric_without_personalisation.py .`
8. Read-only comparisons of `configs/response_surface_v1.yaml` against
   `docs/t4t5_emax_search/emax_result.json` and the reference file's bytes.
9. `grep` over `src` and `scripts` for unsafe loading, shell use and archive handling.

## Findings

### F1. A breached tie rule is reported as FAIL; the registration requires INCONCLUSIVE
- Class: CONFIRMED
- Severity: high
- Location: `scripts/t4t5_evaluate.py`, `verdicts()` (the `auxiliary = ...` lines)
- What is wrong: Item 5 registers that if more than 20 of the 50 patients are tied, the
  regret threshold "is INCONCLUSIVE whatever its value". The code's comment says the same,
  but the code sets `auxiliary_satisfied=False` and lets the registry decide, and the
  registry returns FAIL for an unmet auxiliary requirement.
- Failure scenario: 25 patients tied, regret reduction 80% (CI 60 to 95), p = 0.0001.
  Registered verdict INCONCLUSIVE; reported verdict FAIL.
- Evidence: `q5_tie_rule.py` prints, for p = 0.0001 and for p = 0.20,
  `FAIL: pre-registered auxiliary requirement not met; 95% CI lower bound 60 >= 25; ...`
- Suggested fix: when `tie_rule_breached` is true, write INCONCLUSIVE with the registered
  reason and the p-value, without asking the registry for a PASS/FAIL.

### F2. The no-modifier control does not measure the registered T4 metric, and the registered metric reaches its threshold with no patient-specific term
- Class: CONFIRMED
- Severity: high
- Location: `scripts/t4t5_controls.py`, `control_no_modifier` (counts the single best
  configuration per patient); `scripts/t4t5_evaluate.py`, `run_t4` (counts the union of each
  patient's top five)
- What is wrong: Item 11(o)(i) says the control "must yield a distinct-configuration count
  of 1". The control counts each patient's best configuration only. The registered metric
  counts distinct configurations across the patients' top fives, and one patient's own top
  five already holds several: 2 to 5 in the loader dry run, 1 to 5 in the 60-patient run.
  So the union can reach the threshold of 3 when nothing differs between patients.
- Failure scenario: every modifier and every tropism score set to zero, 8 synthetic
  patients. Distinct best configurations: 1. Distinct in top five across patients: 3 with
  one seed for all patients (what the control uses), 2 with a seed per patient (what the
  evaluation uses). The union cannot shrink as patients are added.
- Evidence: `t4_metric_without_personalisation.py`:
  `one seed for every patient: distinct best configurations 1; distinct in top 5 across patients 3; per patient [1, 1, 1, 3, 3, 2, 1, 1]`
  `a seed per patient: distinct best configurations 1; distinct in top 5 across patients 2; per patient [1, 2, 2, 2, 2, 2, 2, 2]`
  The committed rehearsal shows the same gap on the held-out TCGA split: union 6,
  best-only 2.
- Suggested fix: a decision for the project lead, of the same kind as the item 5 saturation.
  At minimum the control should report the registered metric in the null setting, and the
  T4 result should be reported beside that null value and beside the best-only count.

### F3. The read guard refuses the access as `evaluate` declares it
- Class: CONFIRMED
- Severity: high (the registered read cannot start; it fails closed, so nothing is read and
  nothing is written to the ledger)
- Location: `scripts/t4t5_evaluate.py`, `ANALYSIS = "t4t5-endtoend"` and the `Access(...)`
  call in `evaluate()`
- What is wrong: The guard requires `analysis` to be a registered metric key and, for a
  scoring rule, an id from `configs/scoring_rules.yaml`. `"t4t5-endtoend"` is neither. That
  registry file itself says T4 and T5 are fixed by the sealed partition, not by a rule. The
  synthetic dry run never calls the guard, so it cannot catch this.
- Failure scenario: after the DOI is recorded and the parameters frozen, `evaluate` stops
  with two refusals.
- Evidence: `q5_guard_and_edges.py`:
  `REFUSED: REGISTRATION GATE: 't4t5-endtoend' is not one of the registered metrics ...`
  `REFUSED: SCORING RULE GATE: 't4t5-endtoend' is not a rule id in configs/scoring_rules.yaml ...`
  The same call with each of the four registered T4/T5 keys and
  `partition="data/partitions/cgga_external_v1.json"` returns `allowed`.
- Suggested fix: declare the access with the sealed partition and the registered metric
  keys. One read serves four metrics, so check all four with `check_access` first and only
  then record them.

### F4. The verdict step can raise after the access is recorded, and the computed results exist only in memory
- Class: CONFIRMED
- Severity: high (a spent read with no result file; the probability is low)
- Location: `scripts/t4t5_evaluate.py`, `score_cohort()` builds the whole document,
  including `verdicts(t4, t5)`, before anything is written
- What is wrong: The threshold registry raises `ValueError` on a non-finite metric and on
  an interval that does not contain its point estimate. Both can happen. (a) The bootstrap
  of the distinct-configuration count can only lose configurations, so with enough
  configurations that appear for one patient only, its upper percentile falls below the
  point estimate. (b) If random search's mean regret is zero, the regret reduction is NaN.
- Failure scenario: (a) 12 configurations each appearing in one patient's top five: point
  17, interval [10, 16], `Malformed confidence interval`. (b) every patient tied:
  `point_estimate must be a finite number, got nan`. In both, about 1.5 hours of per-patient
  results are discarded and the ledger already holds the read.
- Evidence: `q5_ci_excludes_point.py . 12` prints
  `verdicts RAISED ValueError Malformed confidence interval for 'T4_personalization_distinct_configs': requires ci_lower <= point_estimate <= ci_upper, got (10.0, 17.0, 16.0).`
  With 2 and 6 such configurations the interval contains the point and the verdict returns.
  `q5_guard_and_edges.py` prints `RAISED ValueError point_estimate must be a finite number, got nan.`
- Suggested fix: write the per-patient results to disk before any verdict is computed, and
  if the registry refuses an input, record that refusal as the outcome for that metric and
  leave the decision to the project lead.

### F5. Nothing is written between the ledger entry and the end of the run, and the script has no way to declare a repeat
- Class: PLAUSIBLE (code reading; `evaluate` may not be run under the review's rules)
- Severity: medium
- Location: `scripts/t4t5_evaluate.py`, `evaluate()`; `read_guard.check_access`
  ("ONCE PER ANALYSIS")
- What is wrong: `record_access` is followed by roughly 1.5 hours of optimisation (50
  patients twice for T4, up to 218 for T5) and one write at the end. Any interruption
  leaves a ledger entry and no result. The guard then refuses a second read unless
  `repeat_reason` is passed, and the script has no argument for one. T4 and T5 use no
  outcome and are deterministic, so a repeat changes nothing scientifically, but it has to
  be declared.
- Failure scenario: power loss or an exception at minute 80.
- Evidence: the order of statements in `evaluate()`; the guard's `earlier` check.
- Suggested fix: add a `--repeat-reason` argument that is passed through to the guard, and
  write per-patient results as they are produced.

### F6. For a patient present in two batches, the clinical record used may not be the one that made them eligible
- Class: QUESTION
- Severity: medium
- Location: `src/gliostrata/evaluation/t4t5_cohort.py`, `scorable_frame` (calls
  `one_row_per_patient` on the whole table); compare
  `scripts/cgga_external_eligibility.py`, `eligible_patients`
- What is wrong: The partition's eligibility rule keeps a patient's **RNA-seq** row. The
  loader keeps the **first row in stored order** over the whole clinical table. The ingest
  sorts the raw clinical table by batch name, in which `mRNA_array_301` sorts before
  `mRNAseq_325` and `mRNAseq_693`; if the cohort file keeps that order (not verified, since
  that needs the file), then for an id present in the microarray batch and an RNA-seq batch
  age and sex come from the microarray record while the expression comes from RNA-seq. The
  cohort file holds 28 repeated rows (T2's committed result), and item 9 records 28
  labelled microarray patients who also have RNA-seq. Whether the two records agree is not
  known and cannot be checked without reading values. A synthetic probe confirms the rule's consequence: when
  the first stored row lacks age and the second has it, the patient is excluded.
- Failure scenario: a partition patient whose microarray record lacks age, or differs from
  the RNA-seq record.
- Evidence: `q1_alignment.py`: `duplicate_first_row_incomplete: scored 9; C003 excluded for
  missing age True although a complete row exists`. The rule is what item 11(p.4) registers
  and what T2 used, so the code matches the registration; the question is whether the
  registered rule is the intended one.
- Suggested fix: a decision for the project lead. The sealed eligibility table already
  records each patient's batch, so "the row of the batch that made the patient eligible"
  can be applied without reading any value.

### F7. The dry-run gate accepts a dry run made with a different parameter file
- Class: PLAUSIBLE (code reading)
- Severity: medium
- Location: `scripts/t4t5_evaluate.py`, `evaluate()`, the `exercised_loader` check
- What is wrong: Section 3.8 item 3 requires the exact evaluation script to be dry-run
  before the real read. The gate checks only that the dry-run file says it exercised the
  loader. The freeze will change the parameter file (`frozen: true`), so the committed
  dry run, made on the draft, will still satisfy the gate afterwards.
- Failure scenario: freeze, then `evaluate`, with no dry run of the frozen parameters.
- Evidence: the gate reads one key, `exercised_loader`; the dry-run file records
  `parameter_sha256`, which the gate does not compare.
- Suggested fix: require the dry run's `parameter_sha256` to equal the current file's.

### F8. The freeze is a self-declared flag, read loosely, and the reference checksum is not checked at read time
- Class: CONFIRMED for the flag; PLAUSIBLE for the rest
- Severity: medium
- Location: `src/gliostrata/simulation/parameters.py`, `ParameterSet.frozen`;
  `scripts/t4t5_evaluate.py`, `evaluate()`
- What is wrong: `frozen` is `bool(doc.get("frozen", False))`, so the quoted string
  `"false"` reads as frozen. Separately, the reference's SHA-256 is recorded in the
  parameter file and compared by a test, but `evaluate()` does not compare it, so a
  reference edited after the freeze is caught only if the test suite is run.
- Failure scenario: `frozen: "false"` passes `require_frozen`.
- Evidence: `bool("false")` printed `True` for the parsed document with the flag replaced.
- Suggested fix: accept only the boolean `true`, and have `evaluate()` compare the
  reference's bytes with the recorded checksum before the access.

### F9. A missing count becomes zero without an error
- Class: CONFIRMED
- Severity: low (the ingest writes complete matrices, so this is latent)
- Location: `src/gliostrata/evaluation/t4t5_cohort.py`, `read_counts_expression`
  (`groupby(...).sum()` skips missing values)
- What is wrong: Item 11(p.5) says nothing falls back silently. A missing count for one
  gene and one patient is summed as 0, becomes log2(0 + 1) = 0, and changes that patient's
  tropism score with no error.
- Failure scenario: one missing VEGFA count.
- Evidence: `q3_nan_count.py`: `read_counts_expression accepted a missing count; VEGFA for
  the patient is 0.0` and `iPSC-NSC tropism with 4 genes -1.7315, as scored -1.8476`.
- Suggested fix: refuse any non-finite count before the symbols are summed.

### F10. A non-finite age gives a NaN baseline, which is accepted and then counted as neither success nor harm
- Class: CONFIRMED
- Severity: low (latent)
- Location: `t4t5_cohort.py`, `scorable_frame` (`notna()` passes infinity) and
  `build_scorers` (no finiteness check on the baseline);
  `response_surface.configuration_curve` (its range check passes NaN)
- Failure scenario: age stored as infinity.
- Evidence: `q1_alignment.py`: `infinite_age: scored 10; C000 baseline finite False`.
- Suggested fix: require finite age and a finite baseline in the loader.

### F11. A failed surrogate fit is swallowed and leaves no trace
- Class: PLAUSIBLE
- Severity: low
- Location: `src/gliostrata/optimization/bayes_opt.py`, `gp_ei_optimize`
  (`except Exception: ei = np.zeros(...)`)
- What is wrong: If the Gaussian-process fit raises, that iteration takes the first
  candidate in the pool, which is a uniform random draw. The result object does not count
  such iterations, so GP-EI could degrade towards random search in T4 without it being
  visible.
- Suggested fix: count the failures in the result and report the count with T4.

### F12. The two optimisers draw from the same random stream
- Class: CONFIRMED (the overlap of streams); no effect observed
- Severity: low
- Location: `scripts/t4t5_evaluate.py`, `run_t4`; `bayes_opt.py`, `_candidate_configs` and
  `random_search_optimize`
- What is wrong: Both use `np.random.default_rng(seed)`. Random search's 60 points are, in
  order, the first 60 candidates of GP-EI's first acquisition pool. GP-EI evaluates only
  one candidate per pool, and in 6 paired runs the two methods shared no evaluated point.
  The shared seed is what item 5 registers.
- Evidence: `q4_seed_overlap.py`: `identical to the first 60 global candidates ...: 60 of
  60`; `same seed | shared evaluated configurations per run: [0, 0, 0, 0, 0, 0]`.
- Suggested fix: none recommended before the read; the seed is registered.

### F13. Six guards in the loader have no test
- Class: CONFIRMED (by reading the test file against the list of `raise` statements)
- Severity: low
- Location: `src/gliostrata/evaluation/t4t5_cohort.py` lines 66, 102, 129, 192, 212, 217
- What is wrong: no test triggers a missing signature, a counts table without `gene_name`,
  duplicate partition ids, duplicate expression columns, a non-finite tropism score, or a
  non-finite modifier score. The probe confirmed that duplicate partition ids do raise.
  Line 155 (rows out of step) is an internal assertion and is not testable from outside.

## Answers to the scope questions

- **Q1.** No input was found that gives a patient another patient's baseline, tropism score
  or modifier. See "Checked and found sound" and F6, F10.
- **Q2.** Differences between the synthetic cohort and the real formats: (1) the real
  `counts.parquet` stores `gene_name` as the index, the synthetic one as a column; the
  reader ignores pandas metadata, so both read the same. (2) The real counts hold more
  genes than the universe; the synthetic file holds exactly the universe. (3) The real
  clinical table's text columns are pandas `string`, the synthetic ones `object`; a probe
  with `string` and `Int64` columns scored correctly. (4) **The synthetic cohort has no
  microarray-batch rows**, so its repeated id is RNA-seq against RNA-seq with the original
  row first. The real duplicates are microarray against RNA-seq (F6). (5) The dry run never
  calls the read guard (F3).
- **Q3.** F13.
- **Q4.** F12.
- **Q5.** Order in `evaluate()`: dry-run file exists; it exercised the loader; parameters
  frozen; no Emax pending; no result file; TCGA fit; Stupp level; reference scale and load;
  manifest ids; inputs exist; inputs hashed (bytes only); `record_access`; `score_cohort`;
  write. No CGGA table is deserialised before `record_access`. After it, these can raise:
  the counts reader (no `gene_name`, a patient without a column, a universe gene absent,
  negative counts, an empty library); the clinical read; duplicate partition ids; a
  partition patient absent from the table; age that is not numeric; a patient without an
  expression column; a partial tropism panel; a non-finite score; the registry (F4). Of
  these, duplicate partition ids and "every tropism gene is in the universe" need no cohort
  value and could move in front of the access.
- **Q6.** No mismatch. Each Emax in the parameter file equals the value in
  `emax_result.json`, and each recomputes exactly as 0.5 x ln(median of the listed ratios).
  Study counts match. The reference's recorded SHA-256 matches the file.
- **Q7.** Failures the loader tests do not cover: (1) the access declaration is accepted by
  the guard (F3); (2) the tie rule gives INCONCLUSIVE (F1); (3) an interval that excludes
  its point does not lose the results (F4); (4) a missing count is refused (F9); (5) a
  non-finite age or baseline is refused (F10).

## Checked and found sound

- Alignment holds with rows shuffled, ids passed in reverse, extra table rows, ids stored as
  integers in both tables, rows with a null id, and pandas `string` columns.
- A patient in the clinical table without an expression column raises; duplicate partition
  ids raise; age stored as text raises.
- A sex value with stray whitespace or different case is excluded as unseen and counted,
  not coded as the reference level.
- T2's committed result reports 0 patients dropped for an unseen category under variant 2
  on CGGA, so CGGA's sex levels are ones the TCGA fit knows.
- TCGA scored through the loader's own functions gives mean 0 and SD 1 for both modifiers
  and for the single-gene panel.
- The Wilcoxon test is two-sided and drops zero differences, as item 5 registers; the
  bootstrap uses seed 42 and 1000 resamples.
- The T4 fifty and the same patients in T5 get the same seed, so T4 and T5 see the same
  optimiser run for them.
- `yaml.safe_load` is used throughout; no pickle, `eval`, `exec`, `shell=True` or archive
  extraction in the files in scope.
- The guard's gates: a missing registration file reads as not deposited; only a DOI-shaped
  string opens the gate; a refused access is not written.

## Not reviewed

- `scripts/t4t5_emax_finalise.py`, `t4t5_emax_manual.py`, `t4t5_emax_ratios.py`: checked
  only through their output (Q6) and a search for silent fallbacks. Not read line by line.
- `scripts/t4t5_sensitivity.py`: the tier-1 engine was read in part. One naming point:
  the break-even multiplier is applied to every Emax but its implied hazard ratio is
  reported for CRAd only.
- `.gitignore` coverage and secrets in tracked files: not re-audited in this pass.
- The long-running commands were not re-run; their committed outputs were read instead.

No repository file other than this report was created or modified during the review, no
sealed path was opened, and no forbidden command was run.

## Disposition (added after the review, 2026-11-28)

The review above was committed unchanged as `0909ecb` before anything was fixed. What
followed, all before the freeze and before any T4 or T5 read:

| Finding | Outcome |
| --- | --- |
| F1 tie rule | Fixed. A breached tie rule gives INCONCLUSIVE. Tested. |
| F2 T4 count with no personalisation | Disclosed, metric unchanged (project lead). The control reports the registered count in the null setting: 4 with one seed and 3 with a seed per patient over 20 patients, against a threshold of 3. Item 4 and section 8 record it. |
| F3 guard refuses the declaration | Fixed. Four registered metrics declared on the sealed partition, all checked before any is recorded; the dry run rehearses the declarations. Tested. |
| F4 verdict step can raise | Fixed. Results are written before verdicts; a registry refusal is an outcome. For the count whose interval lies below it, the lower bound decides (project lead; item 4). Tested. |
| F5 nothing written during the run | Fixed. One line per finished patient; `--repeat-reason` for a declared repeat. Tested. |
| F6 which batch's record | Amended (project lead). The record of the batch that made the patient eligible; item 11(p.4). T2 keeps its rule. Tested. |
| F7 dry-run gate | Fixed. The dry run must match the parameter file and the code. |
| F8 freeze flag and reference checksum | Fixed. Only the boolean `true` freezes; the reference's checksum is checked before the access. Tested. The freeze remains a flag in the file, backed by the checksum section 8 will record. |
| F9 missing count read as zero | Fixed. Refused. Tested. |
| F10 non-finite age | Fixed. Refused; a non-finite gain makes T5's fractions undefined instead of being counted as neither. Tested. |
| F11 swallowed surrogate failure | Counted and reported with T4 and T5. The fallback itself is unchanged. |
| F12 shared random stream | Not changed. The seed is registered and no effect was observed. |
| F13 untested guards | Three of the six now have tests (no `gene_name`, duplicate partition ids, duplicate expression columns). The two non-finite-score checks now sit behind a new, tested check on the expression matrix. A missing signature is still untested. |
