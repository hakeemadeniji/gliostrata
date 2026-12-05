"""Sensitivity analyses of the T4/T5 model on TCGA development patients.

**Why TCGA and not the registered cohort.** The sensitivity plan
(`docs/t4t5_sensitivity_plan.md`) was written to run on the data of the registered T4/T5
read. That read (2026-11-29) saved each patient's chosen configuration and predicted gain,
but not the inputs the model needs to re-score a patient: the baseline curve, the tropism
scores and the modifier scores. Pre-registration section 3.6 says an exploratory analysis
that would need a further read of CGGA is not run. So these analyses are run on TCGA-GBM
patients instead, whose expression and covariates are development data and may be read
freely. Decided by the project lead on 2026-12-05 from written options that included a
declared repeat read.

**What that means for every number here.** These are TCGA patients, not the 218 of the
sealed partition. TCGA is the cohort the standardisation reference was built on, so its
standardised scores have mean 0 and SD 1 by construction, where the registered cohort's
did not (its mesenchymal-like scores averaged -0.73). Everything is exploratory under
section 3.6 and changes no verdict.

    primary   each patient's configuration under the frozen parameters (GP-EI, 60
              evaluations, seed 42 + position), with random search beside it
    tier1     re-scores those fixed configurations: tornado, 1000-draw Latin hypercube,
              break-even effect size, and the IDH and MGMT subgroups
    tier2     re-optimises the first fifty patients under each named setting

Tier 2 runs the settings that are a change of parameter value or seed. The plan's structural
variants that need a different functional form (a linear dose response, combination as
best-of-two, another coverage function, survival variant 3, a Weibull tail) are **not run**:
the frozen module has one form of each, and writing alternatives after the results are known
is not something this script does quietly.
"""

from __future__ import annotations

import argparse
import copy
import importlib.util
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from gliostrata.evaluation import t4t5_cohort
from gliostrata.optimization.bayes_opt import gp_ei_optimize, random_search_optimize
from gliostrata.optimization.config_space import Configuration
from gliostrata.simulation.parameters import ParameterSet, load_parameters

ROOT = Path(__file__).resolve().parents[1]
WORK = Path("data/results/tcga_sensitivity")          # per-patient checkpoints, not committed
OUT = Path("docs/sensitivity")
TCGA_CLINICAL = Path("data/raw/tcga_gbm/clinical_cohort.parquet")
TCGA_CALLS = Path("data/processed/tcga_gbm/molecular_calls_joined.parquet")
COHORT_LABEL = "TCGA-GBM"
BUDGET, SEED, N_BOOT, N_FIFTY, TOP_K = 60, 42, 1000, 50, 5
SUCCESS_MONTHS = 3.0
PAYLOADS = ("CRAd", "prodrug_enzyme", "CAR")
NOT_THE_REGISTERED_COHORT = (
    "TCGA-GBM development patients, not the sealed CGGA partition. Exploratory under "
    "pre-registration section 3.6; changes no verdict. The registered read saved no "
    "per-patient model inputs, and section 3.6 rules out a further read of CGGA.")


def _load(name: str, rel: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _append(path: Path, record: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(record, default=str) + "\n")


def _read(path: Path) -> list[dict]:
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()
            if line.strip()]


def _write_json(path: Path, document: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(document, indent=1, default=str) + "\n", encoding="utf-8",
                    newline="\n")


# --- the TCGA patients, through the same loader the registered read used ---------------------

def tcga_inputs(params: ParameterSet) -> tuple[list[str], dict, pd.DataFrame, dict]:
    """Each patient's baseline curve, tropism scores and modifier scores, by patient id."""
    ev = _load("t4t5_evaluate", "scripts/t4t5_evaluate.py")
    reference = _load("t4t5_tropism_reference", "scripts/t4t5_tropism_reference.py")
    module = ev._validate()
    fitted = ev.fit_survival_model(module)
    tcga = module.load_tcga(
        pd.read_parquet(TCGA_CLINICAL),
        pd.read_parquet(TCGA_CALLS, columns=["patient_id", *module.CALL_COLUMNS]))
    tcga["patient_id"] = tcga["patient_id"].astype(str)
    expression, _ = reference.tcga_expression()
    expression.columns = expression.columns.astype(str)
    ids = sorted(set(expression.columns) & set(tcga["patient_id"]))
    clinical = tcga[tcga["patient_id"].isin(ids)].copy()
    clinical["cgga_dataset"] = COHORT_LABEL     # the loader's batch column; one batch here

    def record(_params, baseline, tropism, modifiers):
        return {"baseline": baseline, "tropism": tropism, "modifiers": modifiers}

    inputs, provenance = t4t5_cohort.build_scorers(
        expression[ids], clinical, ids, dict.fromkeys(ids, COHORT_LABEL), params, module,
        fitted, record)
    scored = provenance["scored_patient_ids"]
    return scored, inputs, clinical.set_index("patient_id").loc[scored], provenance


def scorer_for(controls, params: ParameterSet, entry: dict):
    return controls.PatientScorer(params, entry["baseline"], entry["tropism"],
                                  entry["modifiers"])


def optimise(controls, scorer, seed: int) -> dict:
    """One patient under one setting: GP-EI and random search on the same budget and seed."""
    gp = gp_ei_optimize(scorer.rmst, budget=BUDGET, seed=seed)
    rand = random_search_optimize(scorer.rmst, budget=BUDGET, seed=seed)
    best = max(gp.best_value, rand.best_value)
    order = np.argsort(np.asarray(gp.values, dtype=float))[::-1][:TOP_K]
    return {
        "config": gp.best_config.to_dict(),
        "best": list(controls._distinctness(gp.best_config)),
        "top5": sorted({controls._distinctness(gp.configs[int(i)]) for i in order}),
        "gain_months": scorer.gain(gp.best_config),
        "baseline_rmst": scorer.baseline_rmst,
        "regret_gp": best - gp.best_value, "regret_random": best - rand.best_value,
        "advantage_months": gp.best_value - rand.best_value,
        "n_surrogate_failures": int(getattr(gp, "n_surrogate_failures", 0)),
    }


def run_setting(name: str, ids: list[str], inputs: dict, params: ParameterSet, controls,
                *, seed_base: int = SEED) -> list[dict]:
    """Optimise each patient under one setting, resuming from that setting's checkpoint."""
    path = WORK / f"{name}.jsonl"
    done = {r["patient_id"]: r for r in _read(path)}
    for index, pid in enumerate(ids):
        if pid in done:
            continue
        if index % 10 == 0:
            print(f"  {name} {index}/{len(ids)}", flush=True)
        record = {"patient_id": pid, "index": index, **optimise(
            controls, scorer_for(controls, params, inputs[pid]), seed_base + index)}
        _append(path, record)
        done[pid] = record
    return [done[pid] for pid in ids]


# --- metrics, as the registered evaluation defines them ---------------------------------------

def metrics(rows: list[dict]) -> dict:
    n = len(rows)
    gains = np.asarray([r["gain_months"] for r in rows], dtype=float)
    gp = np.asarray([r["regret_gp"] for r in rows], dtype=float)
    rs_ = np.asarray([r["regret_random"] for r in rows], dtype=float)
    rng = np.random.default_rng(SEED)
    boot = []
    for _ in range(N_BOOT):
        pick = rng.integers(0, n, n)
        boot.append(len({tuple(k) for i in pick for k in rows[int(i)]["top5"]}))
    mean_gp, mean_rs = float(gp.mean()), float(rs_.mean())
    return {
        "n_patients": n,
        "t5_success_fraction": float(np.mean(gains >= SUCCESS_MONTHS)),
        "t5_harm_fraction": float(np.mean(gains < 0.0)),
        "mean_gain_months": float(gains.mean()),
        "max_gain_months": float(gains.max()),
        "t4_distinct_configs_top5": len({tuple(k) for r in rows for k in r["top5"]}),
        "t4_distinct_ci": [int(np.percentile(boot, 2.5)), int(np.percentile(boot, 97.5))],
        "t4_distinct_best_only": len({tuple(r["best"]) for r in rows}),
        "t4_regret_reduction_pct": (100.0 * (1.0 - mean_gp / mean_rs) if mean_rs > 0
                                    else None),
        "t4_regret_saturated": bool(mean_gp == 0.0),
        "t4_mean_advantage_months": float(np.mean([r["advantage_months"] for r in rows])),
        "n_surrogate_failures": int(sum(r["n_surrogate_failures"] for r in rows)),
    }


def _with_values(params: ParameterSet, changes: list[tuple[list[str], float]]) -> ParameterSet:
    doc = copy.deepcopy(params.doc)
    for path, value in changes:
        node = doc
        for key in path[:-1]:
            node = node[key]
        if isinstance(node[path[-1]], dict):
            node[path[-1]]["value"] = value
        else:
            node[path[-1]] = value
    return ParameterSet(doc=doc, path=params.path, sha256=params.sha256)


def _emax_all(params: ParameterSet, value: float | None = None,
              multiplier: float | None = None) -> ParameterSet:
    changes = []
    for payload in PAYLOADS:
        current = float(params.doc["response"]["emax"][payload]["value"])
        changes.append((["response", "emax", payload],
                        value if value is not None else current * multiplier))
    return _with_values(params, changes)


# --- commands ---------------------------------------------------------------------------------

def primary(args) -> None:
    params = load_parameters(args.params)
    params.require_frozen("the sensitivity analyses")
    controls = _load("t4t5_controls", "scripts/t4t5_controls.py")
    ids, inputs, _, _ = tcga_inputs(params)
    print(f"primary: {len(ids)} TCGA patients under the frozen parameters", flush=True)
    rows = run_setting("primary", ids, inputs, params, controls)
    print(json.dumps(metrics(rows), indent=1))


def tier1(args) -> None:
    params = load_parameters(args.params)
    controls = _load("t4t5_controls", "scripts/t4t5_controls.py")
    sens = _load("t4t5_sensitivity", "scripts/t4t5_sensitivity.py")
    ids, inputs, clinical, provenance = tcga_inputs(params)
    rows = {r["patient_id"]: r for r in _read(WORK / "primary.jsonl")}
    missing = [p for p in ids if p not in rows]
    if missing:
        raise SystemExit(f"{len(missing)} patients have no primary configuration yet; "
                         "run `primary` to completion first")
    cases = [{"config": Configuration(**rows[pid]["config"]),
              "scorer_factory": (lambda p, entry=inputs[pid]: scorer_for(controls, p, entry))}
             for pid in ids]
    print(f"tier 1 on {len(cases)} TCGA patients", flush=True)
    tornado = sens.run_tornado(cases, params)
    print("  tornado done", flush=True)
    hypercube = sens.run_hypercube(cases, params, args.n_draws)
    print("  hypercube done", flush=True)
    breakeven = sens.run_breakeven(cases, params)
    if breakeven.get("reached"):
        breakeven["implied_hazard_ratio_by_payload"] = {
            payload: math.exp(-float(params.doc["response"]["emax"][payload]["value"])
                              * breakeven["multiplier"]) for payload in PAYLOADS}
    print("  break-even done", flush=True)

    gains = pd.Series({pid: rows[pid]["gain_months"] for pid in ids})

    def describe(mask: pd.Series) -> dict:
        values = gains[mask[mask].index]
        if values.empty:
            return {"n": 0}
        return {"n": int(values.size), "mean_gain_months": float(values.mean()),
                "median_gain_months": float(values.median()),
                "success_fraction": float((values >= SUCCESS_MONTHS).mean()),
                "harm_fraction": float((values < 0).mean())}

    subgroups = {}
    for column, labels in (("idh_mutated", {1.0: "IDH-mutant", 0.0: "IDH-wild-type"}),
                           ("mgmt_methylated", {1.0: "MGMT-methylated",
                                                0.0: "MGMT-unmethylated"})):
        call = pd.to_numeric(clinical[column], errors="coerce")
        subgroups[column] = {label: describe(call == value) for value, label in labels.items()}
        subgroups[column]["not called"] = describe(call.isna())

    primary_rows = [rows[pid] for pid in ids]
    document = {
        "what": "T4/T5 sensitivity, tier 1 (re-scoring), on TCGA development patients",
        "tier": 1, "exploratory": True, "changes_no_verdict": True,
        "cohort": NOT_THE_REGISTERED_COHORT,
        "plan": "docs/t4t5_sensitivity_plan.md",
        "run_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "parameter_sha256": params.sha256, "parameters_frozen": params.frozen,
        "n_patients": len(cases),
        "standardised_score_summary": provenance["standardised_score_summary"],
        "primary_under_frozen_parameters": metrics(primary_rows),
        "chosen_configurations": pd.Series(
            [f"{r['config']['cell_type']} / {r['config']['payload']}" for r in primary_rows]
        ).value_counts().to_dict(),
        "tornado": tornado, "hypercube": hypercube, "breakeven": breakeven,
        "subgroups": {
            "note": ("pre-registration section 3.6 item 3, on TCGA. The registered cohort's "
                     "IDH and MGMT subgroups were NOT run: the read did not record them. "
                     "The Verhaak-subtype subgroup is not run here either; this table has "
                     "no subtype call."),
            **subgroups},
    }
    _write_json(OUT / "t4t5_tcga_tier1.json", document)
    print(json.dumps({"central": tornado[0]["central"], "breakeven": breakeven,
                      "top_two_movers": hypercube["top_two_movers"],
                      "draws_meeting_t5": hypercube["fraction_of_draws_meeting_t5"]},
                     indent=1, default=str))


def tier2_settings(params: ParameterSet) -> dict:
    """name -> (parameters, optimiser seed base, description). Fixed before any of it runs,
    except the entries the plan itself makes depend on tier 1."""
    sens = _load("t4t5_sensitivity", "scripts/t4t5_sensitivity.py")
    settings = {
        "prior_moderate": (_emax_all(params, value=-math.log(0.80)), SEED,
                           "every payload's Emax set to a hazard ratio of 0.80"),
        "prior_optimistic": (_emax_all(params, value=-math.log(0.60)), SEED,
                             "every payload's Emax set to a hazard ratio of 0.60"),
        "modifiers_off": (_with_values(params, [
            (["response", "patient_modifier", "immune_tme_slope_per_sd"], 0.0),
            (["response", "patient_modifier", "mes_like_slope_per_sd"], 0.0)]), SEED,
            "both patient-modifier slopes set to zero"),
        "tropism_off": (_with_values(params, [
            (["delivery", "tropism_logit_slope_per_sd"], 0.0)]), SEED,
            "the tropism slope set to zero"),
        "seed_43": (params, 43, "frozen parameters, optimiser seeds from 43"),
        "seed_44": (params, 44, "frozen parameters, optimiser seeds from 44"),
    }
    tier1_path = OUT / "t4t5_tcga_tier1.json"
    if tier1_path.exists():
        tier1_doc = json.loads(tier1_path.read_text(encoding="utf-8"))
        if tier1_doc["breakeven"].get("reached"):
            m = float(tier1_doc["breakeven"]["multiplier"])
            settings["breakeven_confirmation"] = (
                _emax_all(params, multiplier=m), SEED,
                f"every Emax multiplied by the tier-1 break-even multiplier ({m:.3f})")
        for name in tier1_doc["hypercube"]["top_two_movers"]:
            path, low, high = sens.SWEPT[name]
            settings[f"{name}_low"] = (_with_values(params, [(path, low)]), SEED,
                                       f"{name} at the low end of its range ({low:g})")
            settings[f"{name}_high"] = (_with_values(params, [(path, high)]), SEED,
                                        f"{name} at the high end of its range ({high:g})")
    return settings


def tier2(args) -> None:
    params = load_parameters(args.params)
    controls = _load("t4t5_controls", "scripts/t4t5_controls.py")
    ids, inputs, _, _ = tcga_inputs(params)
    fifty = ids[:N_FIFTY]
    settings = tier2_settings(params)
    wanted = list(settings) if args.settings == "all" else args.settings.split(",")
    unknown = [name for name in wanted if name not in settings]
    if unknown:
        raise SystemExit(f"unknown or not yet available settings: {unknown}; "
                         f"available: {list(settings)}")
    for name in wanted:
        variant, seed_base, _ = settings[name]
        run_setting(f"tier2_{name}", fifty, inputs, variant, controls, seed_base=seed_base)

    # The central rows are the primary run's first fifty: same parameters, same seeds.
    central = {r["patient_id"]: r for r in _read(WORK / "primary.jsonl")}
    if any(pid not in central for pid in fifty):
        raise SystemExit("the primary run has not yet covered the first fifty patients")
    central_rows = [central[pid] for pid in fifty]
    table = {"central": {"description": "frozen parameters, optimiser seeds from 42",
                         **metrics(central_rows), "n_best_configuration_changed": 0}}
    for name, (_, _, description) in settings.items():
        rows = _read(WORK / f"tier2_{name}.jsonl")
        if len(rows) < len(fifty):
            continue
        by_id = {r["patient_id"]: r for r in rows}
        ordered = [by_id[pid] for pid in fifty]
        changed = sum(tuple(a["best"]) != tuple(b["best"])
                      for a, b in zip(ordered, central_rows))
        table[name] = {"description": description, **metrics(ordered),
                       "n_best_configuration_changed": int(changed)}
    document = {
        "what": "T4/T5 sensitivity, tier 2 (re-optimising), on TCGA development patients",
        "tier": 2, "exploratory": True, "changes_no_verdict": True,
        "cohort": NOT_THE_REGISTERED_COHORT,
        "patients": f"the first {len(fifty)} TCGA patients by sorted id",
        "plan": "docs/t4t5_sensitivity_plan.md",
        "run_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "parameter_sha256": params.sha256,
        "settings_completed": list(table),
        "not_run": ("the plan's structural variants that need another functional form: a "
                    "linear dose response, combination as best-of-two, an alternative "
                    "coverage function, survival variant 3 and a Weibull tail. The frozen "
                    "module implements one form of each."),
        "regret_metric_note": ("where the regret is saturated the percentage is 100 whatever "
                               "the margin (pre-registration item 5); read the mean "
                               "advantage instead"),
        "results": table,
    }
    _write_json(OUT / "t4t5_tcga_tier2.json", document)
    for name, row in table.items():
        print(f"{name:26s} success {row['t5_success_fraction']:.2f} harm "
              f"{row['t5_harm_fraction']:.2f} gain {row['mean_gain_months']:.2f} distinct "
              f"{row['t4_distinct_configs_top5']} best-changed "
              f"{row['n_best_configuration_changed']}")


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--params", type=Path, default=Path("configs/response_surface_v1.yaml"))
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("primary")
    one = sub.add_parser("tier1")
    one.add_argument("--n-draws", type=int, default=1000)
    two = sub.add_parser("tier2")
    two.add_argument("--settings", default="all",
                     help="comma-separated setting names, or 'all' that are available")
    args = parser.parse_args(argv)
    {"primary": primary, "tier1": tier1, "tier2": tier2}[args.cmd](args)


if __name__ == "__main__":
    main()
