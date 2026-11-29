"""The registered evaluation of T4 and T5 on the sealed external cohort.

This is **the evaluation script** that section 3.8 item 3 requires to be dry-run on synthetic
files in the formats of the real inputs before any real read.

``dry-run``   writes a synthetic cohort in the real formats (a clinical table with the
    cohort's column names, a counts table with a ``gene_name`` column and an eligibility
    table naming each patient's batch) and runs **the same function the real read runs**,
    loader included. The synthetic cohort deliberately contains the cases the loader must
    survive: patients who also have a record in the microarray batch (one of them with no
    age there, one with a different age), a patient with no age, one with no sex, one with
    no outcome, and rows in the ingest's stored order. It also puts the access declarations
    through the read guard's gates with a stand-in registration, because a declaration the
    guard refuses would otherwise be found only on the day of the read. An earlier dry run
    (kept as `docs/dry_runs/t4t5_metrics_dry_run_60.json`) built its patients in memory and
    never touched the loader.

``evaluate``  the one registered read. Before it records an access it refuses unless: the
    dry-run output exists, exercised the loader, and was made with **this** parameter file
    and **this** code (section 3.8); the parameter file says ``frozen: true`` (item 11(e),
    (m)); no Emax is pending; no result exists (read once); and everything that can fail
    WITHOUT the cohort has already succeeded -- the TCGA fit, the frozen reference and its
    recorded checksum, the Stupp arm level, the tropism genes' presence in the universe. A
    failure after the access is recorded would spend the registered read, so as much as
    possible is moved in front of it, per-patient results are written as they are produced,
    and the verdict step cannot discard them.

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
import hashlib
import importlib.util
import json
import math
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
from gliostrata.optimization.config_space import CELL_TYPES
from gliostrata.simulation import delivery
from gliostrata.simulation.parameters import ParameterSet, load_parameters

ROOT = Path(__file__).resolve().parents[1]
# One read serves the four registered metrics. The guard takes a registered metric key and
# the sealed partition; a label of this script's own invention is refused by it.
METRICS = ("T4_personalization_distinct_configs", "T4_optimizer_regret_reduction_pct",
           "T5_endtoend_rmst_success_fraction", "T5_safety_predicted_harm_fraction")
PARTITION = Path("data/partitions/cgga_external_v1.json")
CGGA_COUNTS = Path("data/raw/cgga/counts.parquet")
CGGA_CLINICAL = Path("data/raw/cgga/clinical_cohort.parquet")
CGGA_ELIGIBLE = Path("data/processed/cgga/cgga_external_eligible.parquet")
TCGA_CLINICAL = Path("data/raw/tcga_gbm/clinical_cohort.parquet")
TCGA_CALLS = Path("data/processed/tcga_gbm/molecular_calls_joined.parquet")
UNIVERSE = Path("configs/t2_comparator/gene_universe.txt")
DRY_RUN_OUT = Path("docs/dry_runs/t4t5_evaluate_dry_run.json")
CONTROLS_OUT = Path("docs/dry_runs/t4t5_controls.json")
OUT = Path("data/results/cgga/t4t5_endtoend.json")
LEDGER = Path("data/access_ledger.jsonl")
# The code the dry run must have exercised: this script, the loader and the scorer.
CODE = (Path("scripts/t4t5_evaluate.py"), Path("scripts/t4t5_controls.py"),
        Path("src/gliostrata/evaluation/t4t5_cohort.py"))
STAND_IN_DOI = "10.17605/OSF.IO/DRYRUN"   # dry run only; never written to any config

BUDGET = 60                 # item 5: 60 objective evaluations per patient per method
N_T4 = 50                   # item 7: the first fifty by sorted patient id
N_BOOT = 1000               # section 3.1 default
SEED = 42                   # item 5
TOP_K = 5                   # "distinct configs in top-5"
SUCCESS_MONTHS = 3.0        # item 11(c)
TIE_LIMIT = 20              # item 5: at most 20 patients tied under both methods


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


def code_fingerprint() -> dict[str, str]:
    """SHA-256 of the code a dry run exercises, with line endings normalised so that a
    checkout's CRLF conversion is not mistaken for a change."""
    return {path.as_posix(): hashlib.sha256(
        (ROOT / path).read_bytes().replace(b"\r\n", b"\n")).hexdigest() for path in CODE}


def _clean(node):
    """Non-finite floats become null: a result file must be strict JSON."""
    if isinstance(node, dict):
        return {key: _clean(value) for key, value in node.items()}
    if isinstance(node, (list, tuple)):
        return [_clean(value) for value in node]
    if isinstance(node, (bool, np.bool_)):
        return bool(node)
    if isinstance(node, (float, np.floating)):
        return float(node) if math.isfinite(float(node)) else None
    if isinstance(node, np.integer):
        return int(node)
    return node


def _write_json(path: Path, document: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_clean(document), indent=1, default=str) + "\n",
                    encoding="utf-8", newline="\n")


def _sink(path: Path | None):
    """Append one JSON line per finished patient, so an interrupted run leaves its work."""
    if path is None:
        return lambda record: None
    path.parent.mkdir(parents=True, exist_ok=True)

    def write(record: dict) -> None:
        with path.open("a", encoding="utf-8", newline="\n") as handle:
            handle.write(json.dumps(_clean(record), default=str) + "\n")
    return write


# --- the four metrics -------------------------------------------------------------------------

def _top_k_keys(result, distinctness, k: int = TOP_K) -> set[tuple[str, str, int]]:
    order = np.argsort(np.asarray(result.values, dtype=float))[::-1][:k]
    return {distinctness(result.configs[int(i)]) for i in order}


def run_t4(scorers: dict, patient_ids: list[str], *, progress: bool = True,
           sink=None) -> dict:
    sink = sink or (lambda record: None)
    distinctness = _controls()._distinctness
    rows, regret_gp, regret_rs, failures = [], [], [], 0
    for index, pid in enumerate(patient_ids):
        if progress and index % 10 == 0:
            print(f"  T4 {index}/{len(patient_ids)}", flush=True)
        scorer = scorers[pid]
        gp = gp_ei_optimize(scorer.rmst, budget=BUDGET, seed=SEED + index)
        rand = random_search_optimize(scorer.rmst, budget=BUDGET, seed=SEED + index)
        best = max(gp.best_value, rand.best_value)
        regret_gp.append(best - gp.best_value)
        regret_rs.append(best - rand.best_value)
        failures += int(getattr(gp, "n_surrogate_failures", 0))
        rows.append({"patient_id": pid, "top5": sorted(_top_k_keys(gp, distinctness)),
                     "best": list(distinctness(gp.best_config)),
                     "regret_gp": regret_gp[-1], "regret_random": regret_rs[-1],
                     "advantage_months": gp.best_value - rand.best_value})
        sink({"stage": "T4", **rows[-1]})

    n = len(patient_ids)
    gp_arr, rs_arr = np.asarray(regret_gp, dtype=float), np.asarray(regret_rs, dtype=float)
    distinct = len({k for r in rows for k in map(tuple, r["top5"])})
    if n == 0:
        nan = float("nan")
        return {"n_patients": 0, "distinct_configs_top5": 0, "distinct_ci": [0, 0],
                "distinct_best_only": 0, "mean_regret_gp": nan, "mean_regret_random": nan,
                "regret_reduction_pct": nan, "regret_reduction_ci": [nan, nan],
                "n_bootstrap_resamples_undefined": 0, "regret_saturated": False,
                "gp_won_every_patient": False, "mean_advantage_months": nan,
                "wilcoxon_p": nan, "n_tied_both_zero": 0, "tie_rule_breached": False,
                "n_surrogate_failures": failures, "per_patient": rows}

    rng = np.random.default_rng(SEED)
    boot_distinct, boot_reduction = [], []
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
        "distinct_best_only": len({tuple(r["best"]) for r in rows}),
        "mean_regret_gp": mean_gp, "mean_regret_random": mean_rs,
        "regret_reduction_pct": reduction,
        "regret_reduction_ci": ([float(np.percentile(finite, 2.5)),
                                 float(np.percentile(finite, 97.5))]
                                if finite.size else [float("nan")] * 2),
        "n_bootstrap_resamples_undefined": int(N_BOOT - finite.size),
        "regret_saturated": bool(mean_gp == 0.0),
        "gp_won_every_patient": bool(all(r["advantage_months"] >= 0 for r in rows)),
        "mean_advantage_months": float(np.mean([r["advantage_months"] for r in rows])),
        "wilcoxon_p": p_value,
        "n_tied_both_zero": n_tied,
        "tie_rule_breached": bool(n_tied > TIE_LIMIT),
        "n_surrogate_failures": failures,
        "per_patient": rows,
    }


def run_t5(scorers: dict, patient_ids: list[str], *, progress: bool = True,
           sink=None) -> dict:
    sink = sink or (lambda record: None)
    gains, failures = [], 0
    for index, pid in enumerate(patient_ids):
        if progress and index % 10 == 0:
            print(f"  T5 {index}/{len(patient_ids)}", flush=True)
        scorer = scorers[pid]
        gp = gp_ei_optimize(scorer.rmst, budget=BUDGET, seed=SEED + index)
        failures += int(getattr(gp, "n_surrogate_failures", 0))
        gains.append({"patient_id": pid, "gain_months": scorer.gain(gp.best_config),
                      "config": gp.best_config.to_dict()})
        sink({"stage": "T5", **gains[-1]})

    values = np.asarray([g["gain_months"] for g in gains], dtype=float)
    n = values.size
    if n == 0 or not np.isfinite(values).all():
        nan = float("nan")
        return {"n_patients": int(n), "success_fraction": nan, "success_ci": [nan, nan],
                "harm_fraction": nan, "harm_ci": [nan, nan], "mean_gain_months": nan,
                "n_surrogate_failures": failures, "per_patient": gains,
                "undefined_because": ("no patient was scored" if n == 0 else
                                      "a gain is not finite; it is never counted as "
                                      "neither a success nor a harm")}
    rng = np.random.default_rng(SEED)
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
        "n_surrogate_failures": failures,
        "per_patient": gains,
    }


def _registry(metric: str, point: float, lower: float, upper: float, **kwargs) -> dict:
    """The registry's verdict, or a record of why it gave none. Never raises.

    The registry refuses a non-finite number and an interval that does not contain its
    point estimate. Either can happen here (a bootstrap of a count can only lose
    configurations, so its upper percentile can fall below the point estimate), and by then
    the access is recorded. So a refusal is written down as the outcome and left to the
    project lead; no verdict is improvised and no computed number is lost.
    """
    try:
        return evaluate_threshold(metric, point, lower, upper, **kwargs).to_dict()
    except ValueError as exc:
        return {"metric_key": metric, "status": "REGISTRY_REFUSED",
                "point_estimate": point, "ci_lower": lower, "ci_upper": upper,
                "reason": f"the threshold registry gave no verdict: {exc}",
                "note": ("the numbers are as computed and are not altered to fit the "
                         "registry. Deciding how this metric is reported is the project "
                         "lead's, and is recorded in section 8.")}


def verdicts(t4: dict, t5: dict) -> dict:
    out = {}
    key = "T4_personalization_distinct_configs"
    point = float(t4["distinct_configs_top5"])
    lower, upper = float(t4["distinct_ci"][0]), float(t4["distinct_ci"][1])
    if lower <= point and upper < point:
        # Item 4, decided 2026-11-28 before the read. Resampling patients can only lose
        # configurations, so the bootstrap of this count is biased downward and its upper
        # percentile can sit below the count itself. Item 4 makes the LOWER bound decisive,
        # so the verdict is taken from it exactly as registered. The registry will not
        # accept an interval that excludes its point, so it is handed the point as the
        # upper bound, which its decision for this metric never consults; the interval
        # reported is the one computed.
        out[key] = _registry(key, point, lower, point)
        out[key]["ci_upper"] = upper
        out[key]["interval_note"] = (
            f"The bootstrap interval is {lower:g} to {upper:g} and lies below the count of "
            f"{point:g}: resampling patients can only lose configurations. The verdict is "
            "decided by the lower bound, the bound item 4 registers as decisive.")
    else:
        out[key] = _registry(key, point, lower, upper)

    key = "T4_optimizer_regret_reduction_pct"
    p_value = t4["wilcoxon_p"]
    if t4["tie_rule_breached"]:
        # Item 5: more than 20 patients tied under both methods makes this threshold
        # INCONCLUSIVE whatever its value. The registry is not asked, because an unmet
        # auxiliary requirement would come back from it as FAIL.
        out[key] = {
            "metric_key": key, "test_id": "T4", "status": "INCONCLUSIVE",
            "point_estimate": t4["regret_reduction_pct"],
            "ci_lower": t4["regret_reduction_ci"][0], "ci_upper": t4["regret_reduction_ci"][1],
            "reason": (f"INCONCLUSIVE: item 5's tie rule. {t4['n_tied_both_zero']} patients "
                       f"had zero regret under both methods, more than the {TIE_LIMIT} "
                       "tolerated, so this threshold is INCONCLUSIVE whatever its value. "
                       "The p-value is reported and decides nothing.")}
        auxiliary = None
    else:
        auxiliary = bool(np.isfinite(p_value) and p_value < 0.01)
        out[key] = _registry(key, t4["regret_reduction_pct"], t4["regret_reduction_ci"][0],
                             t4["regret_reduction_ci"][1], auxiliary_satisfied=auxiliary)
    out[key]["auxiliary"] = {
        "requirement": "Wilcoxon signed-rank p < 0.01, two-sided", "p_value": p_value,
        "satisfied": auxiliary, "n_tied_both_zero": t4["n_tied_both_zero"],
        "tie_rule_breached": t4["tie_rule_breached"]}

    out["T5_endtoend_rmst_success_fraction"] = _registry(
        "T5_endtoend_rmst_success_fraction", t5["success_fraction"],
        t5["success_ci"][0], t5["success_ci"][1])
    out["T5_safety_predicted_harm_fraction"] = _registry(
        "T5_safety_predicted_harm_fraction", t5["harm_fraction"],
        t5["harm_ci"][0], t5["harm_ci"][1])
    return out


def _null_value_of_t4_metric() -> dict:
    """What the registered T4 metric reads when nothing distinguishes the patients."""
    if not CONTROLS_OUT.exists():
        return {"available": False, "why": f"{CONTROLS_OUT} not found"}
    for control in json.loads(CONTROLS_OUT.read_text(encoding="utf-8")).get("controls", []):
        if control.get("control") == "no_modifier":
            null = control.get("registered_t4_metric_in_this_null_setting")
            if null:
                return {"available": True, "source": CONTROLS_OUT.as_posix(),
                        "n_patients_in_control": control.get("n_patients"), **null}
    return {"available": False, "why": "the no-modifier control has not recorded it"}


# --- the read guard ---------------------------------------------------------------------------

def declare_accesses(inputs: dict[str, str], n_patients: int, partition: Path,
                     repeat_reason: str | None = None) -> list:
    """One declaration per registered metric, all for the same read of the same files."""
    from gliostrata.evaluation.read_guard import VALUES, Access

    purpose = (
        "T4 and T5 end-to-end evaluation (pre-registration 2.2 items 4, 5, 7 and 11): one "
        f"read serving the four registered metrics {', '.join(METRICS)}. Reads CGGA counts "
        "for the tropism score and the patient modifiers, and age and sex for the frozen "
        f"survival model, for the {n_patients} patients of the sealed external partition. "
        "Outcomes are not used. Every patient-specific score is standardised against the "
        "frozen TCGA reference.")
    return [Access(cohort="cgga", kind=VALUES, analysis=metric, purpose=purpose,
                   script="scripts/t4t5_evaluate.py", inputs=dict(inputs),
                   partition=partition.as_posix(), repeat_reason=repeat_reason)
            for metric in METRICS]


def guard_refusals(accesses: list, *, ledger: list, registration: dict) -> list[str]:
    """Every reason the guard would refuse any of the declarations. Writes nothing."""
    from gliostrata.evaluation.read_guard import check_access

    reasons = []
    for access in accesses:
        reasons += [f"{access.analysis}: {reason}" for reason in check_access(
            access, ledger=ledger, registration=registration)]
    return reasons


# --- the one code path the dry run and the real read share ------------------------------------

def score_cohort(counts_path: Path, clinical_path: Path, eligible_path: Path,
                 patient_ids: list[str], params: ParameterSet, module, fitted, *,
                 synthetic: bool, progress_path: Path | None = None,
                 raw_path: Path | None = None) -> dict:
    """Load the cohort through `t4t5_cohort`, run T4 and T5, and assemble the result."""
    controls = _controls()
    ids = sorted(str(p) for p in patient_ids)

    eligible = pd.read_parquet(eligible_path, columns=["patient_id", "cgga_dataset"])
    eligible["patient_id"] = eligible["patient_id"].astype(str)
    if eligible["patient_id"].duplicated().any() or set(eligible["patient_id"]) != set(ids):
        raise ValueError("the eligibility table does not reproduce the sealed partition")
    batch_of = dict(zip(eligible["patient_id"], eligible["cgga_dataset"].astype(str)))

    expression, expression_info = t4t5_cohort.read_counts_expression(
        counts_path, UNIVERSE, ids)
    scorers, provenance = t4t5_cohort.build_scorers(
        expression, pd.read_parquet(clinical_path), ids, batch_of, params, module, fitted,
        controls.PatientScorer)
    scored = provenance["scored_patient_ids"]
    print(f"partition {len(ids)}, scored {len(scored)}; excluded for missing age or sex "
          f"{provenance['n_excluded_missing_age_or_sex']}, for an unseen category "
          f"{provenance['n_excluded_category_unseen_in_tcga']}", flush=True)

    sink = _sink(progress_path)
    first_fifty = ids[:N_T4]
    t4_ids = [p for p in first_fifty if p in scorers]
    t4 = run_t4(scorers, t4_ids, sink=sink)
    t4["n_registered_fifty"] = len(first_fifty)
    t4["n_of_the_fifty_unscorable_not_replaced"] = len(first_fifty) - len(t4_ids)
    t5 = run_t5(scorers, scored, sink=sink)

    thin = [p for p in ("CRAd", "prodrug_enzyme", "CAR")
            if (params.doc["response"]["emax"][p].get("n_studies") or 0) < 3]
    document = {
        "what": "T4 and T5 end-to-end evaluation",
        "registered_under": "docs/preregistration.md 2.2 items 4, 5, 7 and 11",
        "run_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "synthetic": synthetic,
        "exercised_loader": True,
        "parameter_file": params.path.as_posix(),
        "parameter_sha256": params.sha256,
        "parameters_frozen": params.frozen,
        "code_sha256": code_fingerprint(),
        "budget_per_patient_per_method": BUDGET,
        "cohort": {**provenance, **expression_info},
        "t4": {k: v for k, v in t4.items() if k != "per_patient"},
        "t5": {k: v for k, v in t5.items() if k != "per_patient"},
        "t4_per_patient": t4["per_patient"],
        "t5_per_patient": t5["per_patient"],
    }
    if raw_path is not None:
        # Everything computed is on disk before any verdict is attempted.
        _write_json(raw_path, document)

    document["verdicts"] = verdicts(t4, t5)
    document["reported_with_the_verdicts"] = {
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
        "t4_personalisation_null_value": {
            "why": ("Item 4, recorded 2026-11-28: the registered metric counts distinct "
                    "configurations across the patients' top fives, and one patient's own "
                    "top five already holds more than one. The count is therefore read "
                    "against its value when nothing distinguishes the patients, and beside "
                    "the count of distinct single best configurations."),
            "distinct_single_best_configurations": t4["distinct_best_only"],
            "null_setting": _null_value_of_t4_metric()},
        "gp_surrogate_failures": {
            "t4": t4["n_surrogate_failures"], "t5": t5["n_surrogate_failures"],
            "reading": ("iterations in which the surrogate could not be fitted and GP-EI "
                        "fell back to a uniform draw; zero means none did")},
        "thin_emax_payloads": thin,
    }
    return document


# --- synthetic cohort in the real formats ------------------------------------------------------

def write_synthetic_cohort(folder: Path, n: int, seed: int = 7) -> dict:
    """A CGGA-shaped cohort: the real column names, the real file formats, the ingest's
    stored order, and the awkward cases on purpose. No CGGA file is read."""
    if n < 8:
        raise ValueError("the synthetic cohort needs at least 8 patients for its edge cases")
    rng = np.random.default_rng(seed)
    folder.mkdir(parents=True, exist_ok=True)
    ids = [f"SYN_{i:04d}" for i in range(n)]
    clinical = pd.DataFrame({
        "patient_id": pd.array(ids, dtype="string"),
        "age": rng.normal(52, 12, n).round(1),
        "sex": pd.array(rng.choice(["M", "F"], n), dtype="string"),
        "kps": None, "extent_of_resection": None,
        "mgmt_methylated": pd.array([pd.NA] * n, dtype="Int64"),
        "idh_mutated": pd.array([pd.NA] * n, dtype="Int64"),
        "subtype": pd.array([pd.NA] * n, dtype="string"),
        "state_npc": None, "state_opc": None, "state_ac": None, "state_mes": None,
        "tme_immune": None, "tme_stromal": None, "tme_endothelial": None,
        "overall_survival_months": rng.exponential(16, n).round(2) + 0.5,
        "vital_status": pd.array(rng.binomial(1, 0.8, n), dtype="Int64"),
        "treatment_arm": pd.array(
            rng.choice(["ChemoRadiation", "MonoTherapy", "NoAdjuvant"], n), dtype="string"),
        "cgga_dataset": pd.array(rng.choice(["mRNAseq_693", "mRNAseq_325"], n),
                                 dtype="string"),
    })
    eligible = clinical[["patient_id", "cgga_dataset"]].copy()
    edge = {"missing_age": ids[1], "missing_sex": ids[2], "missing_outcome": ids[3],
            "also_in_microarray_with_another_age": ids[4],
            "also_in_microarray_with_no_age_there": ids[5],
            "also_in_microarray_with_another_sex": ids[6]}
    clinical.loc[1, "age"] = np.nan
    clinical.loc[2, "sex"] = pd.NA
    clinical.loc[3, "overall_survival_months"] = np.nan

    # The same ids again in the microarray batch, each record differing from the RNA-seq
    # one. The loader must take the RNA-seq record, the one that made the patient eligible.
    array_rows = clinical.iloc[[4, 5, 6]].copy()
    array_rows["cgga_dataset"] = "mRNA_array_301"
    array_rows.iloc[0, array_rows.columns.get_loc("age")] = float(clinical.loc[4, "age"]) + 20
    array_rows.iloc[1, array_rows.columns.get_loc("age")] = np.nan
    array_rows.iloc[2, array_rows.columns.get_loc("sex")] = (
        "F" if clinical.loc[6, "sex"] == "M" else "M")
    clinical = pd.concat([clinical, array_rows], ignore_index=True)
    # The ingest's stored order: by batch, then id. The microarray batch sorts first.
    clinical = clinical.sort_values(["cgga_dataset", "patient_id"], kind="mergesort")
    clinical.reset_index(drop=True).to_parquet(folder / "clinical_cohort.parquet", index=False)
    eligible.to_parquet(folder / "eligible.parquet", index=False)

    universe = [line.strip() for line in UNIVERSE.read_text(encoding="utf-8").splitlines()
                if line.strip()]
    lam = rng.gamma(1.0, 30.0, size=(len(universe), 1))
    counts = pd.DataFrame(rng.poisson(lam * rng.uniform(0.6, 1.6, (1, n))), columns=ids)
    counts.insert(0, "gene_name", universe)
    counts.to_parquet(folder / "counts.parquet", index=False)
    return {"clinical": folder / "clinical_cohort.parquet",
            "counts": folder / "counts.parquet", "eligible": folder / "eligible.parquet",
            "ids": ids, "edge_cases": edge}


# --- checks that need no cohort value ----------------------------------------------------------

def checks_without_the_cohort(params: ParameterSet, fitted) -> None:
    """Everything that can be wrong without opening the cohort, checked before the access."""
    levels = [str(v) for v in fitted.categorical_levels.get("treatment_arm", [])]
    if params.stupp_arm_level not in levels:
        raise SystemExit(f"Stupp level {params.stupp_arm_level!r} is not among {levels}")

    reference_doc = json.loads(delivery.DEFAULT_REFERENCE.read_text(encoding="utf-8"))
    if reference_doc.get("scale") != t4t5_cohort.SCALE:
        raise SystemExit("the frozen reference is not on the loader's scale")
    recorded = str(params.doc["delivery"]["tropism_reference"].get("sha256", "")).lower()
    actual = hashlib.sha256(delivery.DEFAULT_REFERENCE.read_bytes()).hexdigest()
    if recorded != actual:
        raise SystemExit(
            f"{delivery.DEFAULT_REFERENCE} does not hash to the checksum the parameter file "
            f"records for it (recorded {recorded[:12]}..., found {actual[:12]}...)")
    reference = delivery.load_tropism_reference()

    universe = {line.strip() for line in UNIVERSE.read_text(encoding="utf-8").splitlines()
                if line.strip()}
    for carrier in CELL_TYPES:
        for gene in params.tropism_genes(carrier):
            if gene not in universe or gene not in reference.mean:
                raise SystemExit(
                    f"{carrier}'s tropism gene {gene} is missing from the gene universe or "
                    "from the frozen reference, so its panel could not be scored whole")
    for slope in t4t5_cohort.MODIFIER_SIGNATURES:
        if slope not in (reference_doc.get("modifier_reference") or {}):
            raise SystemExit(f"the frozen reference has no entry for modifier {slope!r}")


# --- the two entry points ----------------------------------------------------------------------

def dry_run(args) -> None:
    """The whole evaluation, loader included, on synthetic files in the real formats."""
    from gliostrata.evaluation.read_guard import hash_inputs

    params = load_parameters(args.params)
    if params.pending():
        raise SystemExit(f"Emax still pending for {params.pending()}")
    module = _validate()
    fitted = fit_survival_model(module)
    checks_without_the_cohort(params, fitted)
    print(f"synthetic dry run through the loader: {args.n_patients} patients, "
          f"budget {BUDGET} per method", flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        files = write_synthetic_cohort(Path(tmp), args.n_patients)
        # The declarations the real read will make, put through every gate of the guard
        # with a stand-in registration. Nothing is written to the ledger.
        inputs = hash_inputs([files["counts"], files["clinical"], files["eligible"],
                              PARTITION, params.path, delivery.DEFAULT_REFERENCE, UNIVERSE])
        refusals = guard_refusals(
            declare_accesses(inputs, len(files["ids"]), PARTITION), ledger=[],
            registration={"osf_registration_doi": STAND_IN_DOI})
        document = score_cohort(
            files["counts"], files["clinical"], files["eligible"], files["ids"], params,
            module, fitted, synthetic=True, progress_path=Path(tmp) / "progress.jsonl",
            raw_path=Path(tmp) / "raw.json")
        n_progress = len((Path(tmp) / "progress.jsonl").read_text(
            encoding="utf-8").splitlines())
    document["guard_rehearsal"] = {
        "what": ("the four access declarations of the real read, checked against every "
                 "gate of the read guard with a stand-in registration and the synthetic "
                 "files as inputs; nothing was written to the ledger"),
        "metrics_declared": list(METRICS), "partition": PARTITION.as_posix(),
        "refusals": refusals, "passed": not refusals}
    document["synthetic_edge_cases"] = files["edge_cases"]
    cohort = document["cohort"]
    edge = files["edge_cases"]
    checks = {
        "missing_age_excluded": edge["missing_age"] in cohort["excluded_missing_age_or_sex"],
        "missing_sex_excluded": edge["missing_sex"] in cohort["excluded_missing_age_or_sex"],
        "missing_outcome_still_scored": edge["missing_outcome"]
        in cohort["scored_patient_ids"],
        "microarray_records_ignored": cohort["n_rows_from_another_batch_ignored"] == 3,
        "patient_with_no_age_in_microarray_still_scored":
            edge["also_in_microarray_with_no_age_there"] in cohort["scored_patient_ids"],
        "patient_with_another_sex_in_microarray_still_scored":
            edge["also_in_microarray_with_another_sex"] in cohort["scored_patient_ids"],
        "per_patient_results_written_as_produced":
            n_progress == document["t4"]["n_patients"] + document["t5"]["n_patients"],
        "guard_accepts_the_declarations": not refusals,
    }
    document["edge_case_checks"] = checks
    document["why_these_numbers_are_not_results"] = (
        "The synthetic counts are random and carry no signature structure, so the patients' "
        "standardised scores sit far outside the TCGA reference's range (see "
        "cohort.standardised_score_summary) and the modifier term suppresses every benefit. "
        "The verdicts printed here test that the script runs, not what it will find.")
    if not all(checks.values()):
        raise SystemExit(f"the dry run found a defect: {checks}; guard: {refusals}")
    _write_json(args.out, document)
    print(f"Synthetic dry run complete -> {args.out}")
    print(json.dumps({"scored": cohort["n_scored"], "edge_case_checks": checks,
                      "verdicts": {k: v["status"] for k, v in document["verdicts"].items()}},
                     indent=1))


def evaluate(args) -> None:
    """The one registered read. Every refusal names the clause it enforces."""
    from gliostrata.evaluation.read_guard import (
        hash_inputs,
        load_ledger,
        record_access,
        registration_state,
    )

    params = load_parameters(args.params)
    if not args.dry_run_out.exists():
        raise SystemExit(
            f"run the synthetic dry run first ({args.dry_run_out}); section 3.8 item 3.")
    rehearsal = json.loads(args.dry_run_out.read_text(encoding="utf-8"))
    if not rehearsal.get("exercised_loader"):
        raise SystemExit(
            f"{args.dry_run_out} did not exercise the cohort loader, so it does not satisfy "
            "section 3.8 item 3 for this script. Re-run `dry-run`.")
    if rehearsal.get("parameter_sha256") != params.sha256:
        raise SystemExit(
            f"{args.dry_run_out} was made with a different parameter file. Section 3.8 "
            "item 3 asks for a dry run of what will actually be run: re-run `dry-run`.")
    if rehearsal.get("code_sha256") != code_fingerprint():
        raise SystemExit(
            f"{args.dry_run_out} was made with different code. Re-run `dry-run`.")
    if not (rehearsal.get("guard_rehearsal") or {}).get("passed"):
        raise SystemExit(f"{args.dry_run_out} did not rehearse the read guard. Re-run it.")
    params.require_frozen("the T4 and T5 read")              # item 11(e) and (m)
    if params.pending():
        raise SystemExit(f"Emax still pending for {params.pending()}")
    if args.out.exists():
        raise SystemExit(f"{args.out} exists; this row is read once (section 3.1).")

    # Everything that can fail without the cohort fails here, before the access is recorded.
    module = _validate()
    fitted = fit_survival_model(module)
    checks_without_the_cohort(params, fitted)
    patient_ids = [str(p) for p in read_manifest(args.manifest).test_ids]
    if len(set(patient_ids)) != len(patient_ids):
        raise SystemExit(f"{args.manifest} lists a patient more than once")
    patient_ids = sorted(patient_ids)
    inputs = [args.counts, args.clinical, args.eligible, args.manifest, params.path,
              delivery.DEFAULT_REFERENCE, UNIVERSE]
    for path in inputs:
        if not Path(path).exists():
            raise SystemExit(f"{path} not found")

    # All four declarations are checked before any is recorded, so a refusal of one cannot
    # leave the ledger holding the others.
    accesses = declare_accesses(hash_inputs(inputs), len(patient_ids), Path(args.manifest),
                                repeat_reason=args.repeat_reason)
    refusals = guard_refusals(accesses, ledger=load_ledger(args.ledger),
                              registration=registration_state())
    if refusals:
        raise SystemExit("the read guard refuses this read:\n  - " + "\n  - ".join(refusals))
    entries = [record_access(access, ledger_path=args.ledger) for access in accesses]

    progress = args.out.with_name(args.out.stem + ".progress.jsonl")
    raw = args.out.with_name(args.out.stem + ".raw.json")
    document = score_cohort(
        args.counts, args.clinical, args.eligible, patient_ids, params, module, fitted,
        synthetic=False, progress_path=progress, raw_path=raw)
    document["ledger_seqs"] = [entry["seq"] for entry in entries]
    document["repeat_reason"] = args.repeat_reason
    _write_json(args.out, document)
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
    e.add_argument("--eligible", type=Path, default=CGGA_ELIGIBLE)
    e.add_argument("--manifest", type=Path, default=PARTITION)
    e.add_argument("--dry-run-out", type=Path, default=DRY_RUN_OUT)
    e.add_argument("--ledger", type=Path, default=LEDGER)
    e.add_argument("--out", type=Path, default=OUT)
    e.add_argument("--repeat-reason", default=None,
                   help="only for a declared repeat of an interrupted read; the guard "
                        "records it and refuses a second read without it")

    args = parser.parse_args(argv)
    {"dry-run": dry_run, "evaluate": evaluate}[args.cmd](args)


if __name__ == "__main__":
    main()
