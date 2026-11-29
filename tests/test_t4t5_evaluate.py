"""Tests for the parts of `scripts/t4t5_evaluate.py` that decide or protect the registered read.

Each exists because of a finding in `docs/reviews/secondary_review_2026-11-28.md`. Synthetic
inputs only: no cohort file is read, nothing is written to the access ledger, and the two
optimisers are replaced by stand-ins so that no test takes more than a moment.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from gliostrata.evaluation.read_guard import hash_inputs

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location(
    "t4t5_evaluate", ROOT / "scripts" / "t4t5_evaluate.py")
ev = importlib.util.module_from_spec(_spec)
sys.modules["t4t5_evaluate"] = ev
_spec.loader.exec_module(ev)

T5_FINE = {"success_fraction": 0.0, "success_ci": [0.0, 0.0],
           "harm_fraction": 0.0, "harm_ci": [0.0, 0.0]}


def _t4(**changes) -> dict:
    base = {"distinct_configs_top5": 6, "distinct_ci": [4, 6],
            "regret_reduction_pct": 80.0, "regret_reduction_ci": [60.0, 95.0],
            "wilcoxon_p": 0.0001, "n_tied_both_zero": 3, "tie_rule_breached": False}
    return {**base, **changes}


# --- F1: item 5's tie rule ---------------------------------------------------------------

@pytest.mark.parametrize("p_value", [0.0001, 0.20])
def test_more_than_twenty_ties_is_inconclusive_whatever_the_value(p_value):
    out = ev.verdicts(_t4(n_tied_both_zero=25, tie_rule_breached=True, wilcoxon_p=p_value),
                      T5_FINE)["T4_optimizer_regret_reduction_pct"]
    assert out["status"] == "INCONCLUSIVE"
    assert "tie rule" in out["reason"]
    assert out["auxiliary"]["p_value"] == p_value        # reported, and decides nothing


def test_within_the_tie_limit_the_registry_decides():
    passed = ev.verdicts(_t4(), T5_FINE)["T4_optimizer_regret_reduction_pct"]
    assert passed["status"] == "PASS"
    failed = ev.verdicts(_t4(wilcoxon_p=0.20), T5_FINE)["T4_optimizer_regret_reduction_pct"]
    assert failed["status"] == "FAIL"


# --- F4: the verdict step cannot lose the results -----------------------------------------

def test_a_count_whose_interval_sits_below_it_is_decided_by_the_lower_bound():
    """Item 4, decided before the read: the lower bound is decisive, and the interval is
    reported as computed even though it does not contain the count."""
    key = "T4_personalization_distinct_configs"
    clears = ev.verdicts(_t4(distinct_configs_top5=17, distinct_ci=[10, 16]), T5_FINE)[key]
    assert clears["status"] == "PASS"
    assert (clears["point_estimate"], clears["ci_lower"], clears["ci_upper"]) == (17, 10, 16)
    assert "lower bound" in clears["interval_note"]
    short = ev.verdicts(_t4(distinct_configs_top5=17, distinct_ci=[2, 16]), T5_FINE)[key]
    assert short["status"] != "PASS" and short["ci_upper"] == 16
    ordinary = ev.verdicts(_t4(distinct_configs_top5=6, distinct_ci=[4, 6]), T5_FINE)[key]
    assert ordinary["status"] == "PASS" and "interval_note" not in ordinary


def test_an_undefined_metric_is_recorded_not_raised():
    nan = float("nan")
    out = ev.verdicts(_t4(regret_reduction_pct=nan, regret_reduction_ci=[nan, nan],
                          wilcoxon_p=nan), T5_FINE)
    assert out["T4_optimizer_regret_reduction_pct"]["status"] == "REGISTRY_REFUSED"


def test_no_scored_patient_gives_a_result_not_a_crash():
    t4 = ev.run_t4({}, [], progress=False)
    t5 = ev.run_t5({}, [], progress=False)
    out = ev.verdicts(t4, t5)
    assert out["T5_endtoend_rmst_success_fraction"]["status"] == "REGISTRY_REFUSED"
    json.dumps(ev._clean({"t4": t4, "t5": t5, "verdicts": out}), allow_nan=False)


def test_a_gain_that_is_not_finite_is_never_counted_as_neither_success_nor_harm(monkeypatch):
    config = SimpleNamespace(to_dict=lambda: {})
    monkeypatch.setattr(ev, "gp_ei_optimize", lambda objective, budget, seed: SimpleNamespace(
        best_config=config, n_surrogate_failures=0))
    scorers = {"A": SimpleNamespace(rmst=None, gain=lambda c: 1.0),
               "B": SimpleNamespace(rmst=None, gain=lambda c: float("nan"))}
    t5 = ev.run_t5(scorers, ["A", "B"], progress=False)
    assert "undefined_because" in t5 and t5["harm_fraction"] != t5["harm_fraction"]


# --- F3: the guard accepts what the script declares ---------------------------------------

def _declarations(repeat_reason=None):
    # A non-sealed file stands in for the inputs; the real ones are hashed only on the day.
    inputs = hash_inputs([ROOT / "configs" / "response_surface_v1.yaml"])
    return ev.declare_accesses(inputs, 218, ROOT / ev.PARTITION, repeat_reason=repeat_reason)


def test_the_guard_accepts_every_declaration_once_a_doi_is_recorded():
    refusals = ev.guard_refusals(
        _declarations(), ledger=[], registration={"osf_registration_doi": ev.STAND_IN_DOI})
    assert refusals == []


def test_each_declaration_names_a_registered_metric_and_the_sealed_partition():
    declared = _declarations()
    assert [a.analysis for a in declared] == list(ev.METRICS)
    assert all(a.partition.endswith("cgga_external_v1.json") and not a.scoring_rule
               for a in declared)


def test_without_a_doi_every_declaration_is_refused():
    refusals = ev.guard_refusals(_declarations(), ledger=[],
                                 registration={"osf_registration_doi": None})
    assert len(refusals) == len(ev.METRICS)
    assert all("REGISTRATION GATE" in reason for reason in refusals)


def test_a_second_read_is_refused_unless_a_repeat_is_declared():
    earlier = [{"cohort": "cgga", "analysis": metric, "kind": "values", "date": "2026-12-01"}
               for metric in ev.METRICS]
    registration = {"osf_registration_doi": ev.STAND_IN_DOI}
    refused = ev.guard_refusals(_declarations(), ledger=earlier, registration=registration)
    assert len(refused) == len(ev.METRICS) and all("ONCE PER ANALYSIS" in r for r in refused)
    allowed = ev.guard_refusals(_declarations("interrupted at patient 140; no result written"),
                                ledger=earlier, registration=registration)
    assert allowed == []


# --- F5, F7: what is written, and what a dry run must match ---------------------------------

def test_each_finished_patient_is_written_before_the_next_starts(tmp_path, monkeypatch):
    seen_on_disk = []
    path = tmp_path / "progress.jsonl"
    config = SimpleNamespace(to_dict=lambda: {})

    def optimise(objective, budget, seed):
        seen_on_disk.append(len(path.read_text(encoding="utf-8").splitlines())
                            if path.exists() else 0)
        return SimpleNamespace(best_config=config, n_surrogate_failures=0)

    monkeypatch.setattr(ev, "gp_ei_optimize", optimise)
    scorers = {p: SimpleNamespace(rmst=None, gain=lambda c: 0.5) for p in ("A", "B", "C")}
    ev.run_t5(scorers, ["A", "B", "C"], progress=False, sink=ev._sink(path))
    assert seen_on_disk == [0, 1, 2]
    assert len(path.read_text(encoding="utf-8").splitlines()) == 3


def test_the_code_fingerprint_ignores_line_endings_and_sees_a_change(tmp_path, monkeypatch):
    before = ev.code_fingerprint()
    assert set(before) == {p.as_posix() for p in ev.CODE}
    for path in ev.CODE:
        target = tmp_path / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes((ROOT / path).read_bytes().replace(b"\r\n", b"\n")
                           .replace(b"\n", b"\r\n"))
    monkeypatch.setattr(ev, "ROOT", tmp_path)
    assert ev.code_fingerprint() == before                 # CRLF or LF: the same code
    changed = tmp_path / ev.CODE[0]
    changed.write_bytes(changed.read_bytes() + b"# edited\r\n")
    assert ev.code_fingerprint() != before


def test_the_synthetic_cohort_has_the_real_layout_and_its_edge_cases(tmp_path):
    import pandas as pd

    files = ev.write_synthetic_cohort(tmp_path, 10)
    clinical = pd.read_parquet(files["clinical"])
    schema = json.loads((ROOT / "docs" / "cgga_t4t5_schema.json").read_text(encoding="utf-8"))
    assert list(clinical.columns) == list(schema["clinical"]["columns"])
    # Stored as the ingest stores it: by batch, the microarray batch first.
    assert list(clinical["cgga_dataset"]) == sorted(clinical["cgga_dataset"])
    assert clinical["cgga_dataset"].iloc[0] == "mRNA_array_301"
    assert int(clinical["patient_id"].duplicated().sum()) == 3
    eligible = pd.read_parquet(files["eligible"])
    assert set(eligible["patient_id"]) == set(files["ids"])
    assert not eligible["cgga_dataset"].str.contains("array").any()
