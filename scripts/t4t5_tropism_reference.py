"""Freeze the TCGA reference that T4/T5's patient-specific terms are standardised against.

The response surface has two kinds of patient-specific input, and both are z-scored
(pre-registration item 11(h) and 11(p)):

* the **tropism score**, from each carrier's chemoattractant genes;
* the **patient modifiers**, a mesenchymal-like state score and an immune-microenvironment
  score, each the raw single-sample enrichment score of its signature.

Both are standardised against a **frozen TCGA mean and standard deviation, never a statistic
of the cohort being scored**. A per-cohort statistic would let the sealed external cohort into
its own transform.

Scale, fixed 2026-11-28: **log2(CPM + 1) from counts, over the 33,212-symbol universe of
`configs/t2_comparator/gene_universe.txt`**, on both sides. That universe was built to be
present in both TCGA and CGGA (access ledger entry 17) and is what T2's comparator already
reads CGGA with, so every gene used here is known to exist in the cohort that will be scored,
and the two sides share one normalisation. An earlier build used FPKM on the reasoning that
CGGA's release is FPKM; CGGA also publishes counts, and for the FPKM archives neither the gene
list nor the presence of the five tropism genes was ever established.

The modifier scores are **raw ssGSEA enrichment scores**, not the "fractions" the profiling
layer derives from them: the fraction step standardises each signature across whatever cohort
it is handed, so a patient's fraction changes with the other patients scored. The raw score
depends on that patient's own expression alone, which `tests/test_t4t5_cohort.py` asserts.

Only TCGA is read. The script refuses to overwrite an existing reference unless ``--force``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import yaml

from gliostrata.evaluation.t4t5_cohort import MODIFIER_SIGNATURES, modifier_scores
from gliostrata.prediction.geneset_comparator import collapse_to_symbols, log2_cpm

COUNTS = Path("data/raw/tcga_gbm/expression/counts.parquet")
ANNOTATION = Path("data/raw/tcga_gbm/expression/gene_annotation.parquet")
UNIVERSE = Path("configs/t2_comparator/gene_universe.txt")
OUT = Path("configs/response_surface_v1_tropism_reference.json")
PARAMS = Path("configs/response_surface_v1.yaml")
SCALE = "log2(CPM + 1)"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tcga_expression() -> tuple[pd.DataFrame, list[str]]:
    """TCGA log2(CPM + 1), symbols x samples, over the registered universe."""
    universe = [line.strip() for line in UNIVERSE.read_text(encoding="utf-8").splitlines()
                if line.strip()]
    by_symbol = collapse_to_symbols(pd.read_parquet(COUNTS), pd.read_parquet(ANNOTATION))
    return log2_cpm(by_symbol, universe), universe


def build(force: bool = False) -> None:
    if OUT.exists() and not force:
        raise SystemExit(
            f"{OUT} exists and a frozen reference is never overwritten. Pass --force only to "
            "rebuild one that has not yet been checksummed in section 8.")
    for path in (COUNTS, ANNOTATION, UNIVERSE, PARAMS):
        if not path.exists():
            raise SystemExit(f"{path} not found")
    if "cgga" in str(COUNTS).lower():
        raise SystemExit("the reference must be built from TCGA, never from CGGA")

    params = yaml.safe_load(PARAMS.read_text(encoding="utf-8"))
    genes_by_carrier = params["delivery"]["tropism_genes"]
    wanted = sorted({g for genes in genes_by_carrier.values() for g in genes})

    expression, universe = tcga_expression()
    print(f"TCGA {SCALE}: {expression.shape[0]:,} symbols x {expression.shape[1]} samples")
    absent = [g for g in wanted if g not in expression.index]
    if absent:
        raise SystemExit(f"tropism genes absent from the universe: {absent}")

    genes = {}
    for gene in wanted:
        values = expression.loc[gene].astype(float)
        sd = float(values.std(ddof=1))
        if not sd > 0:
            raise SystemExit(f"{gene} has a non-positive standard deviation on TCGA")
        genes[gene] = {"mean": float(values.mean()), "sd": sd,
                       "min": float(values.min()), "max": float(values.max())}
        print(f"  {gene:<8} mean {genes[gene]['mean']:7.4f}  sd {sd:6.4f}")

    scores = modifier_scores(expression)
    modifiers = {}
    for slope, signature in MODIFIER_SIGNATURES.items():
        values = scores[slope].astype(float)
        sd = float(values.std(ddof=1))
        if not sd > 0 or values.isna().any():
            raise SystemExit(f"modifier {slope} is degenerate on TCGA")
        modifiers[slope] = {"signature": signature, "quantity": "raw ssGSEA enrichment score",
                            "mean": float(values.mean()), "sd": sd, "n": int(values.size)}
        print(f"  {signature:<8} raw score mean {modifiers[slope]['mean']:8.5f}  sd {sd:7.5f}")

    document = {
        "what": ("The frozen TCGA reference the T4/T5 tropism score and patient modifiers are "
                 "standardised against (pre-registration item 11(h) and 11(p)). Never rebuilt "
                 "from a CGGA statistic."),
        "registered_under": "docs/preregistration.md section 2.2 item 11(h), 11(n), 11(p)",
        "built_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "cohort": "TCGA-GBM",
        "n_samples": int(expression.shape[1]),
        "scale": SCALE,
        "universe": {"file": UNIVERSE.as_posix(), "n_symbols": len(universe),
                     "sha256": _sha256(UNIVERSE)},
        "sources": {"counts": {"file": COUNTS.as_posix(), "sha256": _sha256(COUNTS)},
                    "annotation": {"file": ANNOTATION.as_posix(),
                                   "sha256": _sha256(ANNOTATION)}},
        "symbol_collapse": "counts of every Ensembl id sharing a GENCODE gene_name are summed",
        "genes_by_carrier": genes_by_carrier,
        "reference": genes,
        "modifier_reference": modifiers,
        "modifier_source": f"{COUNTS.as_posix()} (TCGA), scored per sample",
        "why_this_scale": (
            "Counts as log2(CPM + 1) over a gene universe known to exist in both cohorts, on "
            "both sides. The cohort to be scored is read the same way, so the reference and "
            "the scores share one normalisation and one gene list."),
        "why_raw_scores": (
            "The profiling layer's state and TME 'fractions' standardise each signature "
            "across the cohort they are given, so a patient's fraction depends on the other "
            "patients. The raw enrichment score depends on the patient alone."),
    }
    OUT.write_text(json.dumps(document, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"\nWrote {OUT}\n  sha256 {_sha256(OUT)}")
    print("Not yet registered: its checksum goes in section 8 at the freeze "
          "(item 11(e) and (m)).")


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("step", choices=("build",))
    parser.add_argument("--force", action="store_true",
                        help="rebuild a reference that has not yet been checksummed")
    args = parser.parse_args(argv)
    build(force=args.force)


if __name__ == "__main__":
    main()
