"""Turn a cohort's own files into per-patient inputs for T4 and T5.

Library code, so it is tested without running an evaluation (`tests/test_t4t5_cohort.py`).
`scripts/t4t5_evaluate.py` is the only caller for a real cohort, and it reaches here only
after the read guard has allowed a ``values`` access. Its synthetic dry run goes through the
same functions on files in the same formats.

Everything patient-specific is declared in pre-registration item 11(p):

* **Expression** is read from the cohort's counts table as log2(CPM + 1) over the registered
  gene universe, the same reading T2's comparator uses. The universe was built to exist in
  both TCGA and CGGA, so every gene used is known to be present.
* **The tropism score and the two modifiers are standardised against the frozen TCGA
  reference**, never against the cohort being scored.
* **The modifiers are raw single-sample enrichment scores**, not the profiling layer's
  "fractions": the fraction step standardises across whatever cohort it is given, so a
  patient's fraction would depend on the other patients.
* **One row per patient**: where an id appears in more than one batch, the first row in
  stored order is kept, the rule T2 fixed.
* **Complete cases on age and sex.** A patient lacking either cannot be given a baseline and
  is excluded and counted, never imputed. The treatment arm is not required, because the
  Stupp baseline overwrites it (item 11(a)).
* **A sex level the TCGA fit never saw** is excluded and counted, never coded as the
  reference level.

Every exclusion is returned with its count and ids. Nothing here falls back silently: a
missing expression column, a missing tropism gene, a non-finite score or a modifier with no
frozen reference raises.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from gliostrata.optimization.config_space import CELL_TYPES
from gliostrata.prediction import response_surface as rs
from gliostrata.prediction.geneset_comparator import log2_cpm
from gliostrata.simulation import delivery
from gliostrata.simulation.parameters import ParameterSet

SCALE = "log2(CPM + 1)"
# slope name in the parameter file -> the signature whose raw enrichment score it multiplies
MODIFIER_SIGNATURES = {"mes_like_slope_per_sd": "MES-like",
                       "immune_tme_slope_per_sd": "immune"}
REQUIRED_COVARIATES = ("age", "sex")


def modifier_scores(expression: pd.DataFrame) -> pd.DataFrame:
    """Raw ssGSEA enrichment score per patient for each modifier. Patients x slopes.

    Raw scores, not fractions: each depends on that patient's own expression alone.
    """
    from gliostrata.profiling.deconvolve import state_score_matrix, tme_score_matrix

    states = state_score_matrix(expression).scores
    tme = tme_score_matrix(expression).scores
    sources = {"mes_like_slope_per_sd": states, "immune_tme_slope_per_sd": tme}
    out = {}
    for slope, signature in MODIFIER_SIGNATURES.items():
        if signature not in sources[slope].columns:
            raise ValueError(
                f"signature {signature!r} for modifier {slope!r} is not among "
                f"{list(sources[slope].columns)}")
        out[slope] = sources[slope][signature]
    frame = pd.DataFrame(out)
    frame.index = frame.index.astype(str)
    return frame


def _summary(values) -> dict:
    """Mean, SD and range of a set of standardised scores, for reporting only."""
    array = np.asarray(values, dtype=float)
    return {"n": int(array.size),
            "mean": float(array.mean()),
            "sd": float(array.std(ddof=1)) if array.size > 1 else float("nan"),
            "min": float(array.min()), "max": float(array.max()),
            "n_beyond_3_sd": int(np.sum(np.abs(array) > 3.0))}


def standardise(value: float, slope: str, reference_doc: dict) -> float:
    """z against the frozen TCGA reference. Refuses a modifier that has none."""
    entry = (reference_doc.get("modifier_reference") or {}).get(slope)
    if not entry:
        raise ValueError(
            f"no frozen reference for modifier {slope!r}. Standardising it on the cohort "
            "being scored would be the leakage the reference exists to prevent (item 11(h)).")
    return (float(value) - float(entry["mean"])) / float(entry["sd"])


def read_counts_expression(counts_path: Path, universe_path: Path,
                           patient_ids: list[str]) -> tuple[pd.DataFrame, dict]:
    """log2(CPM + 1), genes x patients, from a counts table with a ``gene_name`` column."""
    import pyarrow.parquet as pq

    available = set(pq.read_schema(counts_path).names)
    if "gene_name" not in available:
        raise ValueError(f"{counts_path} has no gene_name column")
    absent = [p for p in patient_ids if p not in available]
    if absent:
        raise ValueError(f"{len(absent)} patients have no column in {counts_path}")
    table = pq.read_table(counts_path, columns=["gene_name", *patient_ids]).to_pandas(
        ignore_metadata=True)
    table["gene_name"] = table["gene_name"].astype(str)
    n_duplicate = int(table["gene_name"].duplicated().sum())
    # Rows sharing a symbol are summed, the rule TCGA's symbol collapse uses.
    counts = table.groupby("gene_name", sort=False).sum()
    universe = [line.strip() for line in Path(universe_path).read_text(
        encoding="utf-8").splitlines() if line.strip()]
    expression = log2_cpm(counts, universe)       # raises if a universe gene is absent
    return expression, {"n_universe_genes": len(universe),
                        "n_duplicate_symbol_rows_summed": n_duplicate,
                        "scale": SCALE}


def scorable_frame(clinical: pd.DataFrame, patient_ids: list[str], module,
                   fitted, arm_level: str) -> tuple[pd.DataFrame, np.ndarray, dict]:
    """The patients who can be given a baseline, in sorted-id order, with their design rows.

    Returns (frame, X, flow). ``frame`` and ``X`` have one row per scored patient in the same
    order, which is asserted rather than assumed.
    """
    ids = sorted(str(p) for p in patient_ids)
    if len(set(ids)) != len(ids):
        raise ValueError("patient_ids contains duplicates")
    levels = [str(lvl) for lvl in fitted.categorical_levels.get("treatment_arm", [])]
    if arm_level not in levels:
        raise ValueError(
            f"the Stupp arm level {arm_level!r} is not a level of the fitted model {levels}; "
            "item 11(a) cannot be applied")

    table = clinical.copy()
    table["patient_id"] = table["patient_id"].astype(str)
    deduplicated, n_duplicate_rows = module.one_row_per_patient(table)
    frame = deduplicated[deduplicated["patient_id"].isin(ids)]
    absent = sorted(set(ids) - set(frame["patient_id"]))
    if absent:
        raise ValueError(f"{len(absent)} partition patients are absent from the clinical table")
    frame = frame.set_index("patient_id").loc[ids].reset_index()

    have = frame[list(REQUIRED_COVARIATES)].notna().all(axis=1).to_numpy()
    missing_covariate = frame.loc[~have, "patient_id"].tolist()
    frame = frame.loc[have].reset_index(drop=True)

    frame["treatment_arm"] = arm_level                     # item 11(a): the Stupp baseline
    design, unseen = module.design_external(frame, fitted)
    unseen_category = frame.loc[unseen, "patient_id"].tolist()
    frame = frame.loc[~unseen].reset_index(drop=True)
    design = design[~unseen]
    if design.shape[0] != len(frame):
        raise AssertionError("design rows and scored patients are out of step")

    flow = {
        "n_partition": len(ids),
        "n_scored": len(frame),
        "n_duplicate_rows_dropped_in_table": int(n_duplicate_rows),
        "n_excluded_missing_age_or_sex": len(missing_covariate),
        "excluded_missing_age_or_sex": missing_covariate,
        "n_excluded_category_unseen_in_tcga": len(unseen_category),
        "excluded_category_unseen_in_tcga": unseen_category,
        "rule": ("one row per patient, first in stored order; complete cases on age and sex, "
                 "nothing imputed; treatment arm overwritten with the Stupp level; a "
                 "categorical value unseen in the TCGA fit is excluded, never coded as the "
                 "reference level"),
    }
    return frame, design, flow


def build_scorers(expression: pd.DataFrame, clinical: pd.DataFrame, patient_ids: list[str],
                  params: ParameterSet, module, fitted, scorer_factory,
                  reference_path: Path | None = None) -> tuple[dict, dict]:
    """One scorer per scorable patient. Returns (scorers, provenance)."""
    reference_path = Path(reference_path or delivery.DEFAULT_REFERENCE)
    reference = delivery.load_tropism_reference(reference_path)
    reference_doc = json.loads(reference_path.read_text(encoding="utf-8"))
    if reference_doc.get("scale") != SCALE:
        raise ValueError(
            f"the frozen reference is on {reference_doc.get('scale')!r} but this loader reads "
            f"{SCALE!r}; standardising across scales would shift every patient's score")

    arm_level = params.stupp_arm_level
    frame, design, flow = scorable_frame(clinical, patient_ids, module, fitted, arm_level)
    scored = frame["patient_id"].tolist()

    expression = expression.copy()
    expression.columns = expression.columns.astype(str)
    if expression.columns.duplicated().any():
        raise ValueError("the expression matrix has duplicate patient columns")
    no_expression = [p for p in scored if p not in expression.columns]
    if no_expression:
        raise ValueError(f"{len(no_expression)} scored patients have no expression column")
    expression = expression[scored]

    log_hazard = fitted.model.predict_log_hazard(design)
    grid = rs.time_grid(params)
    cumhaz = fitted.model.baseline_cumulative_hazard(grid)
    lp_by_patient = dict(zip(scored, (float(v) for v in log_hazard)))

    tropism = {}
    for carrier in CELL_TYPES:
        score = delivery.tropism_score(expression, carrier, params, reference)
        registered = params.tropism_genes(carrier)
        if score.attrs["n_genes_used"] != len(registered):
            raise ValueError(
                f"{carrier}: only {score.attrs['genes_used']} of the registered tropism genes "
                f"{list(registered)} are available; a partial score is not the registered one")
        if not np.isfinite(score.to_numpy(dtype=float)).all():
            raise ValueError(f"{carrier}: a tropism score is not finite")
        tropism[carrier] = score

    raw = modifier_scores(expression)
    if not np.isfinite(raw.to_numpy(dtype=float)).all():
        raise ValueError("a modifier enrichment score is not finite")

    scorers = {}
    modifier_z: dict[str, list[float]] = {slope: [] for slope in MODIFIER_SIGNATURES}
    for pid in scored:
        baseline = np.clip(np.exp(-cumhaz * np.exp(lp_by_patient[pid])), 0.0, 1.0)
        modifiers = {slope: standardise(raw.loc[pid, slope], slope, reference_doc)
                     for slope in MODIFIER_SIGNATURES}
        for slope, value in modifiers.items():
            modifier_z[slope].append(value)
        scorers[pid] = scorer_factory(
            params, baseline,
            {carrier: float(tropism[carrier][pid]) for carrier in CELL_TYPES},
            modifiers)

    provenance = {
        **flow,
        "scored_patient_ids": scored,
        "expression_scale": SCALE,
        # Reported, never used: where the cohort's standardised scores sit relative to the
        # TCGA reference (mean 0, SD 1 there by construction). A cohort far from that range
        # is being extrapolated by the modifier and tropism terms, and a reader should know.
        "standardised_score_summary": {
            "tropism": {carrier: _summary(tropism[carrier].loc[scored])
                        for carrier in CELL_TYPES},
            "modifiers": {slope: _summary(values) for slope, values in modifier_z.items()},
            "reading": ("z against the frozen TCGA reference. Descriptive only: no score is "
                        "re-centred, clipped or rescaled on the cohort being scored."),
        },
        "modifier_rule": ("raw single-sample ssGSEA enrichment score of the MES-like and "
                          "immune signatures, z-scored against the frozen TCGA reference; "
                          "never a cohort-relative fraction"),
        "standardised_against": {
            "file": reference_path.as_posix(),
            "sha256": hashlib.sha256(reference_path.read_bytes()).hexdigest()},
        "survival_model": {"features": list(fitted.features), "n_fit": int(fitted.n_fit),
                           "internal_cindex": float(fitted.internal_cindex),
                           "stupp_arm_level": arm_level},
    }
    return scorers, provenance
