"""The registered evaluation of T4 and T5 on the sealed external cohort.

This is **the evaluation script** that section 3.8 item 3 requires to be dry-run on synthetic
files in the formats of the real inputs before any real read.

``dry-run``   writes a synthetic cohort in the real formats (a clinical table with the
    cohort's column names and a counts table with a ``gene_name`` column) and runs **the same
    function the real read runs**, loader included. The synthetic cohort deliberately
    contains the cases the loader must survive: a patient id that appears twice, a patient
    with no age, one with no sex, one with no outcome, and rows out of order. An earlier dry
    run (kept as `docs/dry_runs/t4t5_metrics_dry_run_60.json`) built its patients in memory
    and never touched the loader, so it did not satisfy section 3.8 for it; ``evaluate``
    refuses a dry-run file that did not exercise the loader.

``evaluate``  the one registered read. Before it records an access it refuses unless: the
    dry-run output exists and exercised the loader (section 3.8); the parameter file says
    ``frozen: true`` (item 11(e), (m)); no Emax is pending; no result exists (read once);
    and everything that can fail WITHOUT the cohort has already succeeded -- the TCGA fit,
    the frozen reference, the Stupp arm level. A failure after the access is recorded would
    spend the registered read, so as much as possible is moved in front of it.

The four registered metrics:

    T4_personalization_distinct_configs   distinct configurations in the top 5 across the
                                          T4 fifty, by item 4's equivalence rule
    T4_optimizer_regret_reduction_pct     100 * (1 - mean GP-EI regret / mean random regret),
                                          with the Wilcoxon signed-rank auxiliary requirement
    T5_endtoend_rmst_success_fraction     fraction of scored patients with a gain >= 3 months
    T5_safety_predicted_harm_fraction     fraction with a gain < 0

The T4 fifty are the first fifty by sorted patient id within the partition (item 7). Any of
them that cannot be scored is excluded and counted, **not replaced**: replacing would be a
choice the registration does not make. Patient-level rules are in item 11(p) and in
`gliostrata.evaluation.t4t5_cohort`.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from gliostrata.evaluation import t4t5_cohort
from gliostrata.evaluation.partitions import read_manifest
from gliostrata.evaluation.thresholds import evaluate as evaluate_threshold
from gliostrata.optimization.bayes_opt import gp_ei_optimize, random_search_optimize
from gliostrata.simulation import delivery
from gliostrata.simulation.parameters import ParameterSet, load_parameters

ROOT = Path(__file__).resolve().parents[1]
ANALYSIS = "t4t5-endtoend"
PARTITION = Path("data/partitions/cgga_external_v1.json")
CGGA_COUNTS = Path("data/raw/cgga/counts.parquet")
CGGA_CLINICAL = Path("data/raw/cgga/clinical_cohort.parquet")
TCGA_CLINICAL = Path("data/raw/tcga_gbm/clinical_cohort.parquet")
TCGA_CALLS = Path("data/processed/tcga_gbm/molecular_calls_joined.parquet")
UNIVERSE = Path("configs/t2_comparator/gene_universe.txt")
DRY_RUN_OUT = Path("docs/dry_runs/t4t5_evaluate_dry_run.json")
OUT = Path("data/results/cgga/t4t5_endtoend.json")
LEDGER = Path("data/access_ledger.jsonl")

BUDGET = 60                 # item 5: 60 objective evaluations per patient per method
N_T4 = 50                   # item 7: the first fifty by sorted patient id
N_BOOT = 1000               # section 3.1 default
SEED = 42                   # item 5
TOP_K = 5                   # "distinct configs in top-5"
SUCCESS_MONTHS = 3.0        # item 11(c)


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _controls():
    return _load("t4t5_controls", ROOT / "scripts" / "t4t5_controls.py")


def _validate():
    return _load("validate_cox_cgga", ROOT / "scripts" / "validate_cox_cgga.py")


def fit_survival_model(module):
    """Variant 2 on TCGA, exactly as T2 fitted it (item 11(g)). Reads TCGA only."""
    tcga = module.load_tcga(
        pd.read_parquet(TCGA_CLINICAL),
        pd.read_parquet(TCGA_CALLS, columns=["patient_id", *module.CALL_COLUMNS]))
    return module.fit_variant(tcga, module.VARIANT_2)


# --- the four metrics -------------------------------------------------------------------------

def _top_k_keys(result, distinctness, k: int = TOP_K) -> set[tuple[str, str, int]]:
    order = np.argsort(np.asarray(result.values, dtype=float))[::-1][:k]
    return {distinctness(result.configs[int(i)]) for i in order}


def run_t4(scorers: dict, patient_ids: list[str], *, progress: bool = True) -> dict:
    distinctness = _controls()._distinctness
    rows, regret_gp, regret_rs = [], [], []
    for index, pid in enumerate(patient_ids):
        if progress and index % 10 == 0:
            print(f"  T4 {index}/{len(patient_ids)}", flush=True)
        scorer = scorers[pid]
        gp = gp_ei_optimize(scorer.rmst, budget=BUDGET, seed=SEED + index)
        rand = random_search_optimize(scorer.rmst, budget=BUDGET, seed=SEED + index)
        best = max(gp.best_value, rand.best_value)
        regret_gp.append(best - gp.best_value)
        regret_rs.append(best - rand.best_value)
        rows.append({"patient_id": pid, "top5": sorted(_top_k_keys(gp, distinctness)),
                     "advantage_months": gp.best_value - rand.best_value})

    rng = np.random.default_rng(SEED)
    gp_arr, rs_arr = np.asarray(regret_gp), np.asarray(regret_rs)
    distinct = len({k for r in rows for k in map(tuple, r["top5"])})
    boot_distinct, boot_reduction = [], []
    n = len(patient_ids)
    for _ in range(N_BOOT):
        pick = rng.integers(0, n, n)
        boot_distinct.append(len({k for i in pick for k in map(tuple, rows[int(i)]["top5"])}))
        mean_gp, mean_rs = gp_arr[pick].mean(), rs_arr[pick].mean()
        boot_reduction.append(100.0 * (1.0 - mean_gp / mean_rs) if mean_rs > 0 else np.nan)

    mean_gp, mean_rs = float(gp_arr.mean()), float(rs_arr.mean())
    reduction = 100.0 * (1.0 - mean_gp / mean_rs) if mean_rs > 0 else float("nan")
    finite = np.asarray([b for b in boot_reduction if np.isfinite(b)])

    from scipy.stats import wilcoxon
    if np.allclose(gp_arr - rs_arr, 0.0):
        p_value = float("nan")
    else:
        p_value = float(wilcoxon(gp_arr, rs_arr, zero_method="wilcox").pvalue)
    n_tied = int(np.sum((gp_arr == 0) & (rs_arr == 0)))

    return {
        "n_patients": n,
        "distinct_configs_top5": distinct,
        "distinct_ci": [int(np.percentile(boot_distinct, 2.5)),
                        int(np.percentile(boot_distinct, 97.5))],
        "mean_regret_gp": mean_gp, "mean_regret_random": mean_rs,
        "regret_reduction_pct": reduction,
        "regret_reduction_ci": ([float(np.percentile(finite, 2.5)),
                                 float(np.percentile(finite, 97.5))]
                                if finite.size else [float("nan")] * 2),
        "regret_saturated": bool(mean_gp == 0.0),
        "gp_won_every_patient": bool(all(r["advantage_months"] >= 0 for r in rows)),
        "mean_advantage_months": float(np.mean([r["advantage_months"] for r in rows])),
        "wilcoxon_p": p_value,
        "n_tied_both_zero": n_tied,
        "tie_rule_breached": bool(n_tied > 20),
        "per_patient": rows,
    }


def run_t5(scorers: dict, patient_ids: list[str], *, progress: bool = True) -> dict:
    gains = []
    for index, pid in enumerate(patient_ids):
        if progress and index % 10 == 0:
            print(f"  T5 {index}/{len(patient_ids)}", flush=True)
        scorer = scorers[pid]
        gp = gp_ei_optimize(scorer.rmst, budget=BUDGET, seed=SEED + index)
        gains.append({"patient_id": pid, "gain_months": scorer.gain(gp.best_config),
                      "config": gp.best_config.to_dict()})

    values = np.asarray([g["gain_months"] for g in gains])
    rng = np.random.default_rng(SEED)
    n = values.size
    boot_success, boot_harm = [], []
    for _ in range(N_BOOT):
        pick = values[rng.integers(0, n, n)]
        boot_success.append(float(np.mean(pick >= SUCCESS_MONTHS)))
        boot_harm.append(float(np.mean(pick < 0.0)))
    return {
        "n_patients": int(n),
        "success_fraction": float(np.mean(values >= SUCCESS_MONTHS)),
        "success_ci": [float(np.percentile(boot_success, 2.5)),
                       float(np.percentile(boot_success, 97.5))],
        "harm_fraction": float(np.mean(values < 0.0)),
        "harm_ci": [float(np.percentile(boot_harm, 2.5)),
                    float(np.percentile(boot_harm, 97.5))],
        "mean_gain_months": float(values.mean()),
        "per_patient": gains,
    }


def verdicts(t4: dict, t5: dict) -> dict:
    out = {}
    out["T4_personalization_distinct_configs"] = evaluate_threshold(
        "T4_personalization_distinct_configs", float(t4["distinct_configs_top5"]),
        float(t4["distinct_ci"][0]), float(t4["distinct_ci"][1])).to_dict()
    # The registry refuses a PASS unless the auxiliary requirement is reported. Item 5's tie
    # rule overrides it: more than 20 patients tied under BOTH methods forces INCONCLUSIVE.
    p_value = t4["wilcoxon_p"]
    auxiliary = (False if t4["tie_rule_breached"] or not np.isfinite(p_value)
                 else bool(p_value < 0.01))
    out["T4_optimizer_regret_reduction_pct"] = evaluate_threshold(
        "T4_optimizer_regret_reduction_pct", t4["regret_reduction_pct"],
        t4["regret_reduction_ci"][0], t4["regret_reduction_ci"][1],
        auxiliary_satisfied=auxiliary).to_dict()
    out["T4_optimizer_regret_reduction_pct"]["auxiliary"] = {
        "requirement": "Wilcoxon signed-rank p < 0.01", "p_value": p_value,
        "satisfied": auxiliary, "n_tied_both_zero": t4["n_tied_both_zero"],
        "tie_rule_breached": t4["tie_rule_breached"]}
    out["T5_endtoend_rmst_success_fraction"] = evaluate_threshold(
        "T5_endtoend_rmst_success_fraction", t5["success_fraction"],
        t5["success_ci"][0], t5["success_ci"][1]).to_dict()
    out["T5_safety_predicted_harm_fraction"] = evaluate_threshold(
        "T5_safety_predicted_harm_fraction", t5["harm_fraction"],
        t5["harm_ci"][0], t5["harm_ci"][1]).to_dict()
    return out


# --- the one code path the dry run and the real read share ------------------------------------

def score_cohort(counts_path: Path, clinical_path: Path, patient_ids: list[str],
                 params: ParameterSet, module, fitted, *, synthetic: bool) -> dict:
    """Load the cohort through `t4t5_cohort`, run T4 and T5, and assemble the result."""
    controls = _controls()
    ids = sorted(str(p) for p in patient_ids)

    expression, expression_info = t4t5_cohort.read_counts_expression(
        counts_path, UNIVERSE, ids)
    scorers, provenance = t4t5_cohort.build_scorers(
        expression, pd.read_parquet(clinical_path), ids, params, module, fitted,
        controls.PatientScorer)
    scored = provenance["scored_patient_ids"]
    print(f"partition {len(ids)}, scored {len(scored)}; excluded for missing age or sex "
          f"{provenance['n_excluded_missing_age_or_sex']}, for an unseen category "
          f"{provenance['n_excluded_category_unseen_in_tcga']}", flush=True)

    first_fifty = ids[:N_T4]
    t4_ids = [p for p in first_fifty if p in scorers]
    t4 = run_t4(scorers, t4_ids)
    t4["n_registered_fifty"] = len(first_fifty)
    t4["n_of_the_fifty_unscorable_not_replaced"] = len(first_fifty) - len(t4_ids)
    t5 = run_t5(scorers, scored)

    thin = [p for p in ("CRAd", "prodrug_enzyme", "CAR")
            if (params.doc["response"]["emax"][p].get("n_studies") or 0) < 3]
    return {
        "what": "T4 and T5 end-to-end evaluation",
        "registered_under": "docs/preregistration.md 2.2 items 4, 5, 7 and 11",
        "run_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "synthetic": synthetic,
        "exercised_loader": True,
        "parameter_file": params.path.as_posix(),
        "parameter_sha256": params.sha256,
        "parameters_frozen": params.frozen,
        "budget_per_patient_per_method": BUDGET,
        "cohort": {**provenance, **expression_info},
        "t4": {k: v for k, v in t4.items() if k != "per_patient"},
        "t5": {k: v for k, v in t5.items() if k != "per_patient"},
        "t4_per_patient": t4["per_patient"],
        "t5_per_patient": t5["per_patient"],
        "verdicts": verdicts(t4, t5),
        "reported_with_the_verdicts": {
            "t5_scoring_set": (
                f"{len(scored)} of the partition's {len(ids)} patients were scored. A patient "
                "lacking age or sex cannot be given a baseline and is excluded and counted, "
                "never imputed (item 11(p))."),
            "t4_regret_saturates": (
                "Item 5, recorded 2026-11-28: regret is measured against the best value found "
                "by either method, so if GP-EI attains it for every patient its regret is "
                "identically zero, the metric is exactly 100% whatever the margin, its CI is "
                "degenerate, and the threshold cannot fail. The mean advantage in months is "
                "reported beside it."),
            "thin_emax_payloads": thin,
        },
    }


# --- synthetic cohort in the real formats ------------------------------------------------------

def write_synthetic_cohort(folder: Path, n: int, seed: int = 7) -> dict:
    """A CGGA-shaped cohort: the real column names, the real file formats, and the awkward
    cases on purpose. No CGGA file is read."""
    rng = np.random.default_rng(seed)
    folder.mkdir(parents=True, exist_ok=True)
    ids = [f"SYN_{i:04d}" for i in range(n)]
    clinical = pd.DataFrame({
        "patient_id": ids,
        "age": rng.normal(52, 12, n).round(1),
        "sex": rng.choice(["M", "F"], n),
        "kps": None, "extent_of_resection": None,
        "mgmt_methylated": pd.array([pd.NA] * n, dtype="Int64"),
        "idh_mutated": pd.array([pd.NA] * n, dtype="Int64"),
        "subtype": pd.array([pd.NA] * n, dtype="string"),
        "state_npc": None, "state_opc": None, "state_ac": None, "state_mes": None,
        "tme_immune": None, "tme_stromal": None, "tme_endothelial": None,
        "overall_survival_months": rng.exponential(16, n).round(2) + 0.5,
        "vital_status": pd.array(rng.binomial(1, 0.8, n), dtype="Int64"),
        "treatment_arm": rng.choice(["ChemoRadiation", "MonoTherapy", "NoAdjuvant"], n),
        "cgga_dataset": rng.choice(["mRNAseq_693", "mRNAseq_325"], n),
    })
    edge = {"missing_age": ids[1], "missing_sex": ids[2], "missing_outcome": ids[3],
            "id_in_two_batches": ids[4]}
    clinical.loc[1, "age"] = np.nan
    clinical.loc[2, "sex"] = None
    clinical.loc[3, "overall_survival_months"] = np.nan
    repeat = clinical.iloc[[4]].copy()
    repeat["age"] = float(clinical.loc[4, "age"]) + 20.0
    repeat["cgga_dataset"] = "mRNAseq_325"
    clinical = pd.concat([clinical, repeat], ignore_index=True)
    # Shuffle, but keep the ORIGINAL row of the repeated id ahead of its repeat, since the
    # registered rule is that the first row in stored order wins.
    order = [4, *[int(i) for i in rng.permutation(len(clinical)) if i != 4]]
    clinical = clinical.iloc[order].reset_index(drop=True)
    clinical.to_parquet(folder / "clinical_cohort.parquet", index=False)

    universe = [line.strip() for line in UNIVERSE.read_text(encoding="utf-8").splitlines()
                if line.strip()]
    lam = rng.gamma(1.0, 30.0, size=(len(universe), 1))
    counts = pd.DataFrame(rng.poisson(lam * rng.uniform(0.6, 1.6, (1, n))), columns=ids)
    counts.insert(0, "gene_name", universe)
    counts.to_parquet(folder / "counts.parquet", index=False)
    return {"clinical": folder / "clinical_cohort.parquet",
            "counts": folder / "counts.parquet", "ids": ids, "edge_cases": edge}


# --- the two entry points ----------------------------------------------------------------------

def dry_run(args) -> None:
    """The whole evaluation, loader included, on synthetic files in the real formats."""
    params = load_parameters(args.params)
    if params.pending():
        raise SystemExit(f"Emax still pending for {params.pending()}")
    module = _validate()
    fitted = fit_survival_model(module)
    print(f"synthetic dry run through the loader: {args.n_patients} patients, "
          f"budget {BUDGET} per method", flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        files = write_synthetic_cohort(Path(tmp), args.n_patients)
        document = score_cohort(files["counts"], files["clinical"], files["ids"], params,
                                module, fitted, synthetic=True)
    document["synthetic_edge_cases"] = files["edge_cases"]
    cohort = document["cohort"]
    checks = {
        "missing_age_excluded": files["edge_cases"]["missing_age"]
        in cohort["excluded_missing_age_or_sex"],
        "missing_sex_excluded": files["edge_cases"]["missing_sex"]
        in cohort["excluded_missing_age_or_sex"],
        "missing_outcome_still_scored": files["edge_cases"]["missing_outcome"]
        in cohort["scored_patient_ids"],
        "repeated_id_deduplicated": cohort["n_duplicate_rows_dropped_in_table"] == 1,
    }
    document["edge_case_checks"] = checks
    document["why_these_numbers_are_not_results"] = (
        "The synthetic counts are random and carry no signature structure, so the patients' "
        "standardised scores sit far outside the TCGA reference's range (see "
        "cohort.standardised_score_summary) and the modifier term suppresses every benefit. "
        "The verdicts printed here test that the script runs, not what it will find.")
    if not all(checks.values()):
        raise SystemExit(f"the loader mishandled a synthetic edge case: {checks}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(document, indent=1, default=str) + "\n",
                        encoding="utf-8", newline="\n")
    print(f"Synthetic dry run complete -> {args.out}")
    print(json.dumps({"scored": cohort["n_scored"], "edge_case_checks": checks,
                      "verdicts": {k: v["status"] for k, v in document["verdicts"].items()}},
                     indent=1))


def evaluate(args) -> None:
    """The one registered read. Every refusal names the clause it enforces."""
    from gliostrata.evaluation.read_guard import VALUES, Access, hash_inputs, record_access

    if not args.dry_run_out.exists():
        raise SystemExit(
            f"run the synthetic dry run first ({args.dry_run_out}); section 3.8 item 3.")
    if not json.loads(args.dry_run_out.read_text(encoding="utf-8")).get("exercised_loader"):
        raise SystemExit(
            f"{args.dry_run_out} did not exercise the cohort loader, so it does not satisfy "
            "section 3.8 item 3 for this script. Re-run `dry-run`.")
    params = load_parameters(args.params)
    params.require_frozen("the T4 and T5 read")              # item 11(e) and (m)
    if params.pending():
        raise SystemExit(f"Emax still pending for {params.pending()}")
    if args.out.exists():
        raise SystemExit(f"{args.out} exists; this row is read once (section 3.1).")

    # Everything that can fail without the cohort fails here, before the access is recorded.
    module = _validate()
    fitted = fit_survival_model(module)
    levels = [str(v) for v in fitted.categorical_levels.get("treatment_arm", [])]
    if params.stupp_arm_level not in levels:
        raise SystemExit(f"Stupp level {params.stupp_arm_level!r} is not among {levels}")
    reference = json.loads(delivery.DEFAULT_REFERENCE.read_text(encoding="utf-8"))
    if reference.get("scale") != t4t5_cohort.SCALE:
        raise SystemExit("the frozen reference is not on the loader's scale")
    delivery.load_tropism_reference()
    patient_ids = sorted(str(p) for p in read_manifest(args.manifest).test_ids)
    inputs = [args.counts, args.clinical, args.manifest, params.path,
              delivery.DEFAULT_REFERENCE, UNIVERSE]
    for path in inputs:
        if not Path(path).exists():
            raise SystemExit(f"{path} not found")

    entry = record_access(Access(
        cohort="cgga", kind=VALUES, analysis=ANALYSIS,
        purpose=("T4 and T5 end-to-end evaluation (pre-registration 2.2 items 4, 5, 7 and "
                 "11). Reads CGGA counts for the tropism score and the patient modifiers, "
                 f"and age and sex for the frozen survival model, for the {len(patient_ids)} "
                 "patients of the sealed external partition. Outcomes are not used. Every "
                 "patient-specific score is standardised against the frozen TCGA reference."),
        script="scripts/t4t5_evaluate.py", inputs=hash_inputs(inputs),
        scoring_rule=ANALYSIS,
    ), ledger_path=args.ledger)

    document = score_cohort(args.counts, args.clinical, patient_ids, params, module, fitted,
                            synthetic=False)
    document["ledger_seq"] = entry["seq"]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(document, indent=1, default=str) + "\n",
                        encoding="utf-8", newline="\n")
    print(f"\nWrote {args.out}")
    print(json.dumps({k: v["status"] for k, v in document["verdicts"].items()}, indent=1))


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="cmd", required=True)

    d = sub.add_parser("dry-run", help="the evaluation on synthetic files (section 3.8)")
    d.add_argument("--params", type=Path, default=Path("configs/response_surface_v1.yaml"))
    d.add_argument("--n-patients", type=int, default=14)
    d.add_argument("--out", type=Path, default=DRY_RUN_OUT)

    e = sub.add_parser("evaluate", help="the one registered read")
    e.add_argument("--params", type=Path, default=Path("configs/response_surface_v1.yaml"))
    e.add_argument("--counts", type=Path, default=CGGA_COUNTS)
    e.add_argument("--clinical", type=Path, default=CGGA_CLINICAL)
    e.add_argument("--manifest", type=Path, default=PARTITION)
    e.add_argument("--dry-run-out", type=Path, default=DRY_RUN_OUT)
    e.add_argument("--ledger", type=Path, default=LEDGER)
    e.add_argument("--out", type=Path, default=OUT)

    args = parser.parse_args(argv)
    {"dry-run": dry_run, "evaluate": evaluate}[args.cmd](args)


if __name__ == "__main__":
    main()
