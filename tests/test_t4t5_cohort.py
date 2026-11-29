"""Tests for the T4/T5 cohort loader. Synthetic data only; no cohort file is read.

Each test exists because of a defect found in the first version of the loader on 2026-11-28:
a silent shift of baselines onto the wrong patients, modifiers that depended on the other
patients scored, a Stupp arm that was never applied, and several silent fallbacks.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from gliostrata.evaluation import t4t5_cohort as tc
from gliostrata.profiling import deconvolve as dc
from gliostrata.simulation.parameters import load_parameters

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location(
    "validate_cox_cgga", ROOT / "scripts" / "validate_cox_cgga.py")
vc = importlib.util.module_from_spec(_spec)
sys.modules["validate_cox_cgga"] = vc
_spec.loader.exec_module(vc)

TROPISM = ["CXCL12", "VEGFA", "PLAU", "CCL2", "TGFB1"]


@pytest.fixture(scope="module")
def params():
    return load_parameters(ROOT / "configs" / "response_surface_v1.yaml")


@pytest.fixture(scope="module")
def fitted():
    """Variant 2 fitted on a synthetic development cohort with the real level names."""
    rng = np.random.default_rng(0)
    n = 160
    age = rng.normal(58, 11, n).round(1)
    sex = rng.choice(["M", "F"], n)
    arm = rng.choice(["ChemoRadiation", "MonoTherapy"], n, p=[0.8, 0.2])
    hazard = np.exp(0.03 * (age - 58) + 0.4 * (arm == "MonoTherapy"))
    frame = pd.DataFrame({
        "patient_id": [f"T{i:03d}" for i in range(n)], "age": age, "sex": sex,
        "treatment_arm": arm,
        "overall_survival_months": (rng.exponential(14.0, n) / hazard).round(2) + 0.3,
        "vital_status": rng.binomial(1, 0.85, n)})
    return vc.fit_variant(frame, vc.VARIANT_2, n_boot=10)


@pytest.fixture(scope="module")
def genes():
    signature = {g for sig in (*dc.NEFTEL_SIGNATURES.values(), *dc.TME_SIGNATURES.values())
                 for g in sig}
    return sorted(signature | set(TROPISM)) + [f"FILL{i}" for i in range(300)]


@pytest.fixture
def reference(tmp_path, genes):
    doc = {
        "cohort": "TCGA-GBM (synthetic fixture)", "scale": tc.SCALE, "n_samples": 100,
        "reference": {g: {"mean": 5.0, "sd": 1.5} for g in TROPISM},
        "modifier_reference": {
            "mes_like_slope_per_sd": {"mean": 0.1, "sd": 0.05},
            "immune_tme_slope_per_sd": {"mean": 0.1, "sd": 0.05}},
    }
    path = tmp_path / "reference.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    return path


def _cohort(n: int, genes, seed: int = 1):
    rng = np.random.default_rng(seed)
    ids = [f"C{i:03d}" for i in range(n)]
    clinical = pd.DataFrame({
        "patient_id": ids, "age": rng.normal(52, 12, n).round(1),
        "sex": rng.choice(["M", "F"], n),
        "treatment_arm": rng.choice(["ChemoRadiation", "MonoTherapy", "NoAdjuvant"], n),
        "overall_survival_months": rng.exponential(15, n).round(2) + 0.5,
        "vital_status": rng.binomial(1, 0.8, n).astype(float),
        "cgga_dataset": rng.choice(["mRNAseq_325", "mRNAseq_693"], n)})
    expression = pd.DataFrame(rng.gamma(4.0, 1.5, (len(genes), n)), index=genes, columns=ids)
    return ids, clinical, expression


def _record(params, baseline, tropism, modifiers):
    return {"baseline": baseline, "tropism": tropism, "modifiers": modifiers}


def _batches(clinical) -> dict:
    """Each patient's eligible batch: their RNA-seq row's, as the sealed table records it."""
    rna = clinical[clinical["cgga_dataset"].astype(str).str.startswith("mRNAseq")]
    rna = rna.dropna(subset=["patient_id"])
    return dict(zip(rna["patient_id"].astype(str), rna["cgga_dataset"].astype(str)))


def _build(expression, clinical, ids, params, fitted, reference, batch_of=None):
    return tc.build_scorers(expression, clinical, ids, batch_of or _batches(clinical),
                            params, vc, fitted, _record, reference_path=reference)


def _alone(pid, expression, clinical, params, fitted, reference):
    """The same patient scored entirely on their own: the ground truth for alignment."""
    row = clinical[clinical["patient_id"] == pid].head(1)
    scorers, _ = _build(expression[[pid]], row, [pid], params, fitted, reference)
    return scorers[pid]


# --- alignment --------------------------------------------------------------------------

def test_each_patient_gets_their_own_baseline_whatever_the_table_order(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(12, genes)
    shuffled = clinical.sample(frac=1.0, random_state=3).reset_index(drop=True)
    scorers, flow = _build(expression, shuffled, ids, params, fitted, reference)
    assert flow["n_scored"] == 12
    for pid in ids:
        expected = _alone(pid, expression, clinical, params, fitted, reference)
        assert np.allclose(scorers[pid]["baseline"], expected["baseline"]), pid


def test_a_missing_outcome_neither_drops_nor_shifts_anyone(params, fitted, genes, reference):
    """The first loader encoded with a function that silently dropped rows lacking an
    outcome and then indexed by position, so every later patient got a neighbour's curve."""
    ids, clinical, expression = _cohort(10, genes)
    clinical.loc[3, "overall_survival_months"] = np.nan
    clinical.loc[6, "vital_status"] = np.nan
    scorers, flow = _build(expression, clinical, ids, params, fitted, reference)
    assert flow["n_scored"] == 10          # a baseline needs covariates, not an outcome
    for pid in ids:
        expected = _alone(pid, expression, clinical, params, fitted, reference)
        assert np.allclose(scorers[pid]["baseline"], expected["baseline"]), pid


def test_missing_age_or_sex_is_excluded_and_counted_and_the_rest_stay_aligned(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(10, genes)
    clinical.loc[2, "age"] = np.nan
    clinical.loc[7, "sex"] = None
    scorers, flow = _build(expression, clinical, ids, params, fitted, reference)
    assert flow["n_excluded_missing_age_or_sex"] == 2
    assert sorted(flow["excluded_missing_age_or_sex"]) == ["C002", "C007"]
    assert set(scorers) == set(ids) - {"C002", "C007"}
    for pid in scorers:
        expected = _alone(pid, expression, clinical, params, fitted, reference)
        assert np.allclose(scorers[pid]["baseline"], expected["baseline"]), pid


def _with_microarray_rows(clinical, positions, **changes):
    """The same ids again in the microarray batch, stored FIRST, as the ingest orders them."""
    rows = clinical.iloc[positions].copy()
    rows["cgga_dataset"] = "mRNA_array_301"
    for column, value in changes.items():
        rows[column] = value
    return pd.concat([rows, clinical], ignore_index=True)


def test_a_patient_also_in_the_microarray_batch_is_scored_from_their_rna_seq_record(
        params, fitted, genes, reference):
    """Item 11(p.4). The first loader took the first row in stored order, which for these
    patients is the other batch's record."""
    ids, clinical, expression = _cohort(6, genes)
    doubled = _with_microarray_rows(clinical, [1, 2], age=float(clinical["age"].max()) + 25.0)
    scorers, flow = _build(expression, doubled, ids, params, fitted, reference)
    assert flow["n_rows_from_another_batch_ignored"] == 2
    assert flow["n_patients_with_a_row_in_another_batch"] == 2
    for pid in ("C001", "C002"):
        expected = _alone(pid, expression, clinical, params, fitted, reference)
        assert np.allclose(scorers[pid]["baseline"], expected["baseline"]), pid


def test_an_incomplete_microarray_record_does_not_cost_a_patient(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(6, genes)
    doubled = _with_microarray_rows(clinical, [3], age=np.nan)
    scorers, flow = _build(expression, doubled, ids, params, fitted, reference)
    assert flow["n_scored"] == 6 and flow["n_excluded_missing_age_or_sex"] == 0
    assert "C003" in scorers


def test_a_patient_with_no_row_in_their_eligible_batch_is_an_error(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(5, genes)
    batches = _batches(clinical)
    clinical.loc[2, "cgga_dataset"] = "mRNA_array_301"     # only the other batch has them
    with pytest.raises(ValueError, match="batch that made them eligible"):
        _build(expression, clinical, ids, params, fitted, reference, batch_of=batches)


def test_a_patient_with_no_eligible_batch_recorded_is_an_error(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(5, genes)
    batches = _batches(clinical)
    del batches["C004"]
    with pytest.raises(ValueError, match="no eligible batch recorded"):
        _build(expression, clinical, ids, params, fitted, reference, batch_of=batches)


def test_a_repeated_row_within_the_eligible_batch_keeps_the_first(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(6, genes)
    second = clinical.iloc[[1]].copy()
    second["age"] = float(clinical.loc[1, "age"]) + 25.0
    doubled = pd.concat([clinical, second], ignore_index=True)
    scorers, flow = _build(expression, doubled, ids, params, fitted, reference)
    assert flow["n_repeated_rows_within_the_eligible_batch_dropped"] == 1
    expected = _alone("C001", expression, clinical, params, fitted, reference)
    assert np.allclose(scorers["C001"]["baseline"], expected["baseline"])


def test_an_age_that_is_not_finite_is_an_error_not_a_nan_baseline(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(5, genes)
    clinical.loc[0, "age"] = np.inf
    with pytest.raises(ValueError, match="not finite"):
        _build(expression, clinical, ids, params, fitted, reference)


def test_a_partition_listing_a_patient_twice_is_an_error(params, fitted, genes, reference):
    ids, clinical, expression = _cohort(4, genes)
    with pytest.raises(ValueError, match="duplicates"):
        _build(expression, clinical, [*ids, ids[0]], params, fitted, reference)


def test_a_sex_level_unseen_in_the_fit_is_excluded_not_coded_as_reference(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(6, genes)
    clinical.loc[4, "sex"] = "Unknown"
    scorers, flow = _build(expression, clinical, ids, params, fitted, reference)
    assert flow["excluded_category_unseen_in_tcga"] == ["C004"]
    assert "C004" not in scorers


def test_the_stupp_arm_replaces_each_patients_own_arm(params, fitted, genes, reference):
    """Item 11(a). Two patients alike in age and sex must share a baseline whatever arm they
    actually received; a rehearsal once left the arm un-overwritten without saying so."""
    ids, clinical, expression = _cohort(4, genes)
    clinical.loc[[0, 1], "age"] = 55.0
    clinical.loc[[0, 1], "sex"] = "F"
    clinical.loc[0, "treatment_arm"] = "ChemoRadiation"
    clinical.loc[1, "treatment_arm"] = "MonoTherapy"
    scorers, flow = _build(expression, clinical, ids, params, fitted, reference)
    assert np.allclose(scorers["C000"]["baseline"], scorers["C001"]["baseline"])
    assert flow["survival_model"]["stupp_arm_level"] == "ChemoRadiation"


def test_an_arm_level_the_model_does_not_have_is_an_error(params, fitted, genes, reference):
    ids, clinical, _ = _cohort(3, genes)
    with pytest.raises(ValueError, match="not a level of the fitted model"):
        tc.scorable_frame(clinical, ids, _batches(clinical), vc, fitted, "RT+TMZ")


# --- no dependence on the other patients ------------------------------------------------

def test_modifiers_and_tropism_do_not_depend_on_who_else_is_scored(
        params, fitted, genes, reference):
    """Item 11(p). The profiling layer's default 'fractions' fail this; raw scores pass."""
    ids, clinical, expression = _cohort(9, genes)
    together, _ = _build(expression, clinical, ids, params, fitted, reference)
    for pid in ids[:4]:
        alone = _alone(pid, expression, clinical, params, fitted, reference)
        for slope in tc.MODIFIER_SIGNATURES:
            assert together[pid]["modifiers"][slope] == pytest.approx(
                alone["modifiers"][slope], abs=1e-12), (pid, slope)
        for carrier, value in alone["tropism"].items():
            assert together[pid]["tropism"][carrier] == pytest.approx(value, abs=1e-12)


def test_the_default_fractions_would_have_depended_on_the_cohort(genes):
    """Why raw scores are used: the fraction step is cohort-relative by construction."""
    _, _, expression = _cohort(8, genes)
    full = dc.deconvolve_states_expression(expression).set_index("patient_id")
    half = dc.deconvolve_states_expression(expression.iloc[:, :4]).set_index("patient_id")
    assert not np.isclose(float(full.loc["C000", "state_mes"]),
                          float(half.loc["C000", "state_mes"]))


def test_modifiers_are_standardised_on_the_frozen_reference(params, fitted, genes, reference):
    ids, clinical, expression = _cohort(5, genes)
    scorers, _ = _build(expression, clinical, ids, params, fitted, reference)
    raw = tc.modifier_scores(expression)
    for pid in ids:
        for slope in tc.MODIFIER_SIGNATURES:
            assert scorers[pid]["modifiers"][slope] == pytest.approx(
                (raw.loc[pid, slope] - 0.1) / 0.05)


def test_the_reported_score_summary_describes_the_scores_actually_used(
        params, fitted, genes, reference):
    """The summary is what tells a reader the cohort sits outside the reference's range."""
    ids, clinical, expression = _cohort(6, genes)
    scorers, provenance = _build(expression, clinical, ids, params, fitted, reference)
    summary = provenance["standardised_score_summary"]
    for slope in tc.MODIFIER_SIGNATURES:
        used = np.array([scorers[pid]["modifiers"][slope] for pid in ids])
        assert summary["modifiers"][slope]["n"] == len(ids)
        assert summary["modifiers"][slope]["mean"] == pytest.approx(used.mean())
        assert summary["modifiers"][slope]["min"] == pytest.approx(used.min())
        assert summary["modifiers"][slope]["n_beyond_3_sd"] == int((np.abs(used) > 3).sum())
    for carrier, entry in summary["tropism"].items():
        used = np.array([scorers[pid]["tropism"][carrier] for pid in ids])
        assert entry["max"] == pytest.approx(used.max())


# --- nothing falls back silently ---------------------------------------------------------

def test_a_scored_patient_without_an_expression_column_is_an_error(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(5, genes)
    with pytest.raises(ValueError, match="no expression column"):
        _build(expression.drop(columns=["C002"]), clinical, ids, params, fitted, reference)


def test_a_missing_expression_value_is_an_error_not_a_partial_panel(
        params, fitted, genes, reference):
    """Item 11(p.3). A missing value would drop that gene from one patient's tropism panel
    and score the rest, without a word."""
    ids, clinical, expression = _cohort(5, genes)
    expression.loc["VEGFA", "C002"] = np.nan
    with pytest.raises(ValueError, match="missing or non-finite value"):
        _build(expression, clinical, ids, params, fitted, reference)


def test_two_expression_columns_for_one_patient_is_an_error(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(4, genes)
    doubled = pd.concat([expression, expression[["C001"]]], axis=1)
    with pytest.raises(ValueError, match="duplicate patient columns"):
        _build(doubled, clinical, ids, params, fitted, reference)


def test_a_missing_tropism_gene_is_an_error_not_a_partial_score(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(5, genes)
    with pytest.raises(ValueError, match="registered tropism genes"):
        _build(expression.drop(index="VEGFA"), clinical, ids, params, fitted, reference)


def test_a_reference_on_another_scale_is_refused(params, fitted, genes, reference):
    doc = json.loads(reference.read_text(encoding="utf-8"))
    doc["scale"] = "log2(FPKM + 1)"
    reference.write_text(json.dumps(doc), encoding="utf-8")
    ids, clinical, expression = _cohort(4, genes)
    with pytest.raises(ValueError, match="across scales"):
        _build(expression, clinical, ids, params, fitted, reference)


def test_a_modifier_with_no_frozen_reference_is_refused():
    with pytest.raises(ValueError, match="no frozen reference"):
        tc.standardise(0.2, "mes_like_slope_per_sd", {"modifier_reference": {}})


def test_a_partition_patient_absent_from_the_table_is_an_error(
        params, fitted, genes, reference):
    ids, clinical, expression = _cohort(5, genes)
    with pytest.raises(ValueError, match="absent from the clinical table"):
        _build(expression, clinical[clinical["patient_id"] != "C001"], ids, params, fitted,
               reference, batch_of=_batches(clinical))


# --- the counts reader -------------------------------------------------------------------

def _write_counts(path: Path, universe: list[str], ids: list[str], *, duplicate: str | None):
    rng = np.random.default_rng(5)
    names = list(universe) + ([duplicate] if duplicate else [])
    table = pd.DataFrame(rng.poisson(40, (len(names), len(ids))), columns=ids)
    table.insert(0, "gene_name", names)
    table.to_parquet(path, index=False)
    return table


def test_counts_are_read_as_log2_cpm_with_repeated_symbols_summed(tmp_path):
    universe = [f"G{i}" for i in range(50)]
    (tmp_path / "universe.txt").write_text("\n".join(universe), encoding="utf-8")
    ids = ["C0", "C1", "C2"]
    table = _write_counts(tmp_path / "counts.parquet", universe, ids, duplicate="G7")
    expression, info = tc.read_counts_expression(
        tmp_path / "counts.parquet", tmp_path / "universe.txt", ids)
    assert info["n_duplicate_symbol_rows_summed"] == 1
    assert expression.shape == (50, 3)
    summed = table.groupby("gene_name")[ids].sum()
    cpm = summed.loc["G7", "C0"] / summed.loc[universe, "C0"].sum() * 1e6
    assert expression.loc["G7", "C0"] == pytest.approx(np.log2(cpm + 1.0))


def test_a_patient_with_no_counts_column_is_an_error(tmp_path):
    universe = [f"G{i}" for i in range(10)]
    (tmp_path / "universe.txt").write_text("\n".join(universe), encoding="utf-8")
    _write_counts(tmp_path / "counts.parquet", universe, ["C0", "C1"], duplicate=None)
    with pytest.raises(ValueError, match="no column"):
        tc.read_counts_expression(tmp_path / "counts.parquet", tmp_path / "universe.txt",
                                  ["C0", "C9"])


def test_a_universe_gene_absent_from_the_counts_is_an_error(tmp_path):
    universe = [f"G{i}" for i in range(10)]
    (tmp_path / "universe.txt").write_text("\n".join([*universe, "NOT_THERE"]),
                                           encoding="utf-8")
    _write_counts(tmp_path / "counts.parquet", universe, ["C0", "C1"], duplicate=None)
    with pytest.raises(ValueError):
        tc.read_counts_expression(tmp_path / "counts.parquet", tmp_path / "universe.txt",
                                  ["C0", "C1"])


# --- the committed configuration ---------------------------------------------------------

def test_the_committed_reference_is_on_the_loaders_scale():
    doc = json.loads((ROOT / "configs" / "response_surface_v1_tropism_reference.json")
                     .read_text(encoding="utf-8"))
    assert doc["scale"] == tc.SCALE
    assert set(doc["modifier_reference"]) == set(tc.MODIFIER_SIGNATURES)
    for entry in doc["modifier_reference"].values():
        assert entry["quantity"] == "raw ssGSEA enrichment score"


def test_the_committed_stupp_level_is_an_exact_level_name(params):
    assert params.stupp_arm_level == "ChemoRadiation"


def test_a_missing_count_is_an_error_not_a_zero(tmp_path):
    """Summing rows that share a symbol skips a missing count and would report it as 0."""
    universe = [f"G{i}" for i in range(10)]
    (tmp_path / "universe.txt").write_text("\n".join(universe), encoding="utf-8")
    table = _write_counts(tmp_path / "counts.parquet", universe, ["C0", "C1"], duplicate=None)
    table["C1"] = table["C1"].astype(float)
    table.loc[3, "C1"] = np.nan
    table.to_parquet(tmp_path / "counts.parquet", index=False)
    with pytest.raises(ValueError, match="never read as zero"):
        tc.read_counts_expression(tmp_path / "counts.parquet", tmp_path / "universe.txt",
                                  ["C0", "C1"])


def test_a_counts_table_without_gene_names_is_an_error(tmp_path):
    (tmp_path / "universe.txt").write_text("G0", encoding="utf-8")
    pd.DataFrame({"symbol": ["G0"], "C0": [5]}).to_parquet(
        tmp_path / "counts.parquet", index=False)
    with pytest.raises(ValueError, match="no gene_name column"):
        tc.read_counts_expression(tmp_path / "counts.parquet", tmp_path / "universe.txt",
                                  ["C0"])


def test_only_the_boolean_true_freezes_the_parameters(tmp_path):
    """A quoted "false" is a non-empty string; read loosely it would pass as frozen."""
    import yaml

    doc = yaml.safe_load(
        (ROOT / "configs" / "response_surface_v1.yaml").read_text(encoding="utf-8"))
    cases = (("false", False), ("true", False), (1, False), (False, False), (True, True))
    for number, (value, expected) in enumerate(cases):
        doc["frozen"] = value
        path = tmp_path / f"parameters_{number}.yaml"
        path.write_text(yaml.safe_dump(doc), encoding="utf-8")
        assert load_parameters(path).frozen is expected, value
