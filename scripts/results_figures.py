"""Figures for the registered results read after the deposit, and for the TCGA sensitivity runs.

    t1-subtype    confusion matrix of T1's subtype calls on the CGGA scoring set
    t2-improve    T2's improvement row: the difference in C-index against its threshold
    t5-gains      every patient's predicted gain under their chosen configuration (T5)
    t4-count      T4's distinct-configuration count beside its value with no personalisation
    tornado       tier-1 sensitivity on TCGA development patients (needs that run's output)

Each figure reads a committed result file and nothing else, states its verdict in its title,
and ships a CSV of its numbers. The T4/T5 figures say on their face that they show model
predictions, and the tornado says it is on development data.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from gliostrata.reporting.figures import (
    GRID,
    RING_W,
    SERIES,
    SURFACE,
    TEXT_PRIMARY,
    TEXT_SECONDARY,
    apply_style,
    caption,
    save,
    threshold_line,
)

OUT = Path("docs/figures")
T1 = Path("data/results/t1/subtype_accuracy.json")
T2 = Path("data/results/t2_comparator/improvement_row.json")
T4T5 = Path("data/results/cgga/t4t5_endtoend.json")
TIER1 = Path("docs/sensitivity/t4t5_tcga_tier1.json")
HUE = SERIES[0]
# One hue, light to dark: a count is a magnitude, so the ramp is sequential.
SEQUENTIAL = LinearSegmentedColormap.from_list("blue_sequential", ["#f3f7fd", "#9dc3f1", HUE,
                                                                   "#174f91"])
CARRIER_LABEL = {"iPSC-NSC": "iPSC-NSC", "MSC": "MSC", "HB1_F3_line": "HB1.F3"}
PAYLOAD_LABEL = {"CRAd": "CRAd", "prodrug_enzyme": "prodrug/enzyme", "CAR": "CAR",
                 "combo": "combination"}


def _load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


# --- T1 subtype ------------------------------------------------------------------------------

def figure_t1_subtype() -> None:
    result = _load(T1)
    conf = result["confusion_matrix"]
    classes = list(conf)
    matrix = np.array([[conf[ref][call] for call in classes] for ref in classes], dtype=float)
    row_total = matrix.sum(axis=1)

    fig, ax = plt.subplots(figsize=(5.4, 4.3))
    ax.imshow(matrix, cmap=SEQUENTIAL, vmin=0, vmax=matrix.max(), aspect="equal")
    ax.grid(False)
    table = []
    for i, ref in enumerate(classes):
        for j, call in enumerate(classes):
            value = int(matrix[i, j])
            dark = matrix[i, j] > 0.55 * matrix.max()
            ax.text(j, i, str(value), ha="center", va="center", fontsize=10,
                    fontweight="semibold" if i == j else "normal",
                    color=SURFACE if dark else TEXT_PRIMARY)
            table.append({"reference": ref, "called": call, "n": value})
        ax.text(len(classes) - 0.42, i, f"{int(matrix[i, i])} of {int(row_total[i])}",
                ha="left", va="center", fontsize=8, color=TEXT_SECONDARY)
    # A 2px surface gap between cells, so neighbouring fills never touch.
    for edge in np.arange(-0.5, len(classes), 1.0):
        ax.axhline(edge, color=SURFACE, linewidth=2.0)
        ax.axvline(edge, color=SURFACE, linewidth=2.0)
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels(classes)
    ax.set_yticks(range(len(classes)))
    ax.set_yticklabels(classes)
    ax.xaxis.tick_top()
    ax.xaxis.set_label_position("top")
    ax.set_xlabel("Called subtype")
    ax.set_ylabel("Reference label")
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.text(len(classes) - 0.42, -0.72, "correct", ha="left", va="center", fontsize=8,
            color=TEXT_SECONDARY)
    fig.suptitle(
        f"T1 subtype accuracy on CGGA: {result['n_correct']} of {result['n_scored']} "
        f"correct, FAIL", x=0.0, ha="left", fontsize=10.5, fontweight="semibold", y=1.04)
    caption(fig, (
        f"Accuracy {result['accuracy']:.3f}, exact 95% interval {result['ci_lower']:.3f} to "
        f"{result['ci_upper']:.3f}. The registered threshold is 0.88 on the interval's lower "
        "bound, so the row FAILS. Rows are the published reference labels of the "
        f"{result['n_scored']} labelled microarray patients; columns are the calls of a "
        "classifier trained on RNA-seq and applied to microarray, one sample at a time. "
        f"{result['n_genes_used_min']} of the {result['n_genes_frozen']} frozen genes were "
        "present. Read once, after the registration was deposited."))
    fig.tight_layout()
    saved = save(fig, OUT, "t1_subtype_confusion", table=table)
    print(f"  t1-subtype -> {saved.pdf.name}, {saved.png.name}, {saved.table.name}")


# --- T2 improvement --------------------------------------------------------------------------

def figure_t2_improvement() -> None:
    result = _load(T2)
    rows = [("Registered comparator\n(as published), decides the row", result["primary"]),
            ("Refitted gene set\n(descriptive, no verdict)", result["secondary_option_b"])]
    fig, ax = plt.subplots(figsize=(6.6, 2.9))
    table = []
    for index, (label, entry) in enumerate(rows):
        y = len(rows) - 1 - index
        decisive = index == 0
        ax.plot([entry["ci_low"], entry["ci_high"]], [y, y], color=HUE, linewidth=2.0,
                solid_capstyle="butt", zorder=4)
        ax.plot([entry["difference"]], [y], marker="s", markersize=7.5,
                color=HUE if decisive else SURFACE, markeredgecolor=HUE if not decisive
                else SURFACE, markeredgewidth=RING_W, linestyle="none", zorder=6)
        ax.annotate(
            f"ours {entry['cindex_ours']:.3f}   comparator {entry['cindex_comparator']:.3f}",
            xy=(entry["ci_high"], y), xytext=(8, 0), textcoords="offset points",
            ha="left", va="center", fontsize=7.6, color=TEXT_SECONDARY)
        table.append({"comparison": label.replace("\n", " "),
                      "cindex_ours": round(entry["cindex_ours"], 6),
                      "cindex_comparator": round(entry["cindex_comparator"], 6),
                      "difference": round(entry["difference"], 6),
                      "ci_low": round(entry["ci_low"], 6),
                      "ci_high": round(entry["ci_high"], 6), "threshold": 0.03,
                      "n": entry["n"]})
    ax.axvline(0.0, color=GRID, linewidth=1.0, zorder=0)
    threshold_line(ax, x=0.03, label="needs >= 0.03")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([label for label, _ in reversed(rows)], fontsize=7.8)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlim(-0.11, 0.21)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Difference in C-index, ours minus comparator (95% CI)")
    primary = result["primary"]
    fig.suptitle("T2 improvement over the 2024 baseline on CGGA: FAIL",
                 x=0.0, ha="left", fontsize=10.5, fontweight="semibold", y=1.05)
    caption(fig, (
        f"Batch-stratified C-index on {primary['n']} patients of the sealed partition "
        f"({primary['n_events']} deaths); paired bootstrap, 1000 resamples. The registered "
        "threshold is an improvement of at least 0.03 on the interval's lower bound. The "
        "filled marker is the registered comparison; the open one is descriptive only. All "
        "three models sit close to 0.5 on this cohort, so the row fails because nothing "
        "here discriminates well, the comparator included. Read once, after the deposit."))
    fig.tight_layout()
    saved = save(fig, OUT, "t2_improvement_row", table=table)
    print(f"  t2-improve -> {saved.pdf.name}, {saved.png.name}, {saved.table.name}")


# --- T5 gains --------------------------------------------------------------------------------

def figure_t5_gains() -> None:
    result = _load(T4T5)
    groups: dict[tuple[str, str], list[float]] = {}
    for row in result["t5_per_patient"]:
        key = (row["config"]["cell_type"], row["config"]["payload"])
        groups.setdefault(key, []).append(float(row["gain_months"]))
    ordered = sorted(groups.items(), key=lambda kv: -len(kv[1]))

    fig, ax = plt.subplots(figsize=(7.0, 1.3 + 0.78 * len(ordered)))
    rng = np.random.default_rng(3)
    table, labels = [], []
    for index, ((carrier, payload), gains) in enumerate(ordered):
        y = len(ordered) - 1 - index
        values = np.asarray(gains)
        # Jitter separates overlapping points and carries no meaning; its axis has no scale.
        ax.plot(values, y + rng.uniform(-0.2, 0.2, values.size), marker="o",
                linestyle="none", markersize=4.6, markerfacecolor=HUE,
                markeredgecolor=SURFACE, markeredgewidth=0.9, alpha=0.75, zorder=4)
        mean = float(values.mean())
        ax.plot([mean], [y], marker="|", markersize=24, markeredgewidth=2.2,
                color=TEXT_PRIMARY, zorder=6)
        labels.append(f"{CARRIER_LABEL[carrier]} with {PAYLOAD_LABEL[payload]}\n"
                      f"n = {values.size}, mean {mean:.2f}")
        for value in values:
            table.append({"carrier": carrier, "payload": payload,
                          "gain_months": round(float(value), 5)})
    threshold_line(ax, x=3.0, label="T5 success, 3 months")
    threshold_line(ax, x=0.0, label="harm below 0")
    ax.set_yticks(range(len(ordered)))
    ax.set_yticklabels(list(reversed(labels)), fontsize=7.8)
    ax.set_ylim(-0.6, len(ordered) - 0.4)
    ax.set_xlim(-0.35, 3.3)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Predicted gain in 24-month RMST over standard therapy (months)")
    t5 = result["t5"]
    all_gains = np.concatenate([np.asarray(g) for _, g in ordered])
    fig.suptitle(
        f"T5 on CGGA: no patient reaches a 3-month gain (FAIL); "
        f"{int((all_gains < 0).sum())} of {all_gains.size} predicted harmed (PASS)",
        x=0.0, ha="left", fontsize=10.5, fontweight="semibold", y=1.03)
    caption(fig, (
        "One point per patient of the sealed partition: the predicted gain of the "
        "configuration the optimiser chose for them, grouped by that configuration's "
        "carrier and payload. The vertical tick is the group mean. Success needs half the "
        f"patients at 3 months or more: the fraction is {t5['success_fraction']:.2f}. The "
        f"safety row allows at most 10% below zero: the fraction is "
        f"{t5['harm_fraction']:.3f}, 95% upper bound {t5['harm_ci'][1]:.3f}. These are "
        "predictions of a registered model whose survival component failed external "
        "validation and whose delivery layer is uncalibrated; they are not measurements "
        "of benefit."))
    fig.tight_layout()
    saved = save(fig, OUT, "t5_registered_gains", table=table)
    print(f"  t5-gains   -> {saved.pdf.name}, {saved.png.name}, {saved.table.name}")


# --- T4 personalisation count ----------------------------------------------------------------

def figure_t4_count() -> None:
    result = _load(T4T5)
    t4 = result["t4"]
    null = result["reported_with_the_verdicts"]["t4_personalisation_null_value"]
    setting = null["null_setting"]
    rows = [
        ("Distinct configurations\nin the top five\n(the registered metric)",
         t4["distinct_configs_top5"], t4["distinct_ci"],
         [setting["a_seed_per_patient_as_the_evaluation_uses"],
          setting["one_seed_for_every_patient"]]),
        ("Distinct single best\nconfigurations",
         null["distinct_single_best_configurations"], None, [1]),
    ]
    fig, ax = plt.subplots(figsize=(6.6, 2.9))
    table = []
    for index, (label, value, interval, nulls) in enumerate(rows):
        y = len(rows) - 1 - index
        if interval:
            ax.plot(interval, [y, y], color=HUE, linewidth=2.0, solid_capstyle="butt",
                    zorder=4)
        ax.plot([value], [y], marker="s", markersize=7.5, color=HUE,
                markeredgecolor=SURFACE, markeredgewidth=1.2, linestyle="none", zorder=6)
        ax.plot(nulls, [y] * len(nulls), marker="o", markersize=7, markerfacecolor=SURFACE,
                markeredgecolor=TEXT_SECONDARY, markeredgewidth=RING_W, linestyle="none",
                zorder=5)
        table.append({"quantity": label.replace("\n", " "), "registered_cohort": value,
                      "ci_lower": interval[0] if interval else None,
                      "ci_upper": interval[1] if interval else None,
                      "with_no_personalisation": "; ".join(str(n) for n in nulls)})
    # The threshold belongs to the registered metric only, so its line spans that row alone:
    # drawn through both rows it would read as a bar the second quantity has to clear.
    top = len(rows) - 1
    ax.plot([3.0, 3.0], [top - 0.42, top + 0.42], color=TEXT_SECONDARY, linewidth=1.0,
            linestyle=(0, (4, 3)), zorder=1)
    ax.annotate("needs >= 3 on the lower bound", xy=(3.0, top + 0.42), xytext=(0, 3),
                textcoords="offset points", ha="center", va="bottom", fontsize=7.5,
                color=TEXT_SECONDARY)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([label for label, *_ in reversed(rows)], fontsize=7.8)
    ax.set_ylim(-0.7, len(rows) - 0.1)
    ax.set_xlim(0, 10.5)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Count")
    ax.legend(handles=[
        plt.Line2D([], [], marker="s", color=HUE, markersize=7,
                   label="Sealed cohort, 50 patients (95% CI)"),
        plt.Line2D([], [], marker="o", linestyle="none", markerfacecolor=SURFACE,
                   markeredgecolor=TEXT_SECONDARY, markeredgewidth=RING_W, markersize=7,
                   label="No patient-specific term (control, 20 patients)")],
        loc="upper left", bbox_to_anchor=(0.0, -0.3), ncol=2, fontsize=7.5)
    fig.suptitle("T4 personalisation on CGGA: PASS, read against its null value",
                 x=0.0, ha="left", fontsize=10.5, fontweight="semibold", y=1.05)
    caption(fig, (
        "The registered metric counts distinct configurations across the patients' top "
        "fives, and one patient's own top five already holds more than one. So the count "
        "is shown beside what it reads when nothing distinguishes one patient from another "
        "(open markers: 3 with a seed per patient, 4 with one seed), and beside the count "
        "of distinct single best configurations, which reads 1 in that setting. The lower "
        f"bound of {t4['distinct_ci'][0]} clears the threshold and both null values, by a "
        "small margin. The null was measured on 20 synthetic patients, not 50."))
    fig.tight_layout()
    saved = save(fig, OUT, "t4_personalisation_count", table=table)
    print(f"  t4-count   -> {saved.pdf.name}, {saved.png.name}, {saved.table.name}")


# --- tier-1 tornado on TCGA ------------------------------------------------------------------

def figure_tornado(top: int = 12) -> None:
    if not TIER1.exists():
        print(f"  tornado    -> skipped, {TIER1} not found")
        return
    doc = _load(TIER1)
    central = doc["tornado"][0]["central"]["mean_gain_months"]
    rows = doc["tornado"][1:top + 1]
    fig, ax = plt.subplots(figsize=(7.0, 0.9 + 0.33 * len(rows)))
    table = []
    for index, row in enumerate(rows):
        y = len(rows) - 1 - index
        low, high = row["at_low"]["mean_gain_months"], row["at_high"]["mean_gain_months"]
        ax.plot([low, high], [y, y], color=HUE, linewidth=5.0, solid_capstyle="butt",
                zorder=4)
        for value, text in ((low, f"{row['low']:g}"), (high, f"{row['high']:g}")):
            left = value <= min(low, high) + 1e-12
            ax.annotate(text, xy=(value, y), xytext=(-4 if left else 4, 0),
                        textcoords="offset points", ha="right" if left else "left",
                        va="center", fontsize=7.2, color=TEXT_SECONDARY)
        table.append({"parameter": row["parameter"], "central_value": row["central_value"],
                      "low": row["low"], "high": row["high"],
                      "mean_gain_at_low": round(low, 5), "mean_gain_at_high": round(high, 5),
                      "swing_months": round(row["swing_mean_gain"], 5)})
    ax.axvline(central, color=TEXT_PRIMARY, linewidth=1.0, zorder=5)
    ax.annotate(f"frozen parameters\n{central:.2f} months", xy=(central, len(rows) - 0.45),
                xytext=(4, 0), textcoords="offset points", ha="left", va="bottom",
                fontsize=7.4, color=TEXT_PRIMARY)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([row["parameter"] for row in reversed(rows)], fontsize=7.8)
    ax.set_ylim(-0.6, len(rows) + 0.5)
    span = [v for r in rows for v in (r["at_low"]["mean_gain_months"],
                                      r["at_high"]["mean_gain_months"])]
    pad = 0.12 * (max(span) - min(span))
    ax.set_xlim(min(span) - pad, max(span) + pad)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Mean predicted gain (months), each patient's configuration held fixed")
    be = doc["breakeven"]
    headline = (f"the modelled effect would need to be {be['multiplier']:.1f} times larger "
                "for half the patients to reach 3 months" if be.get("reached")
                else "no multiplier tried brings half the patients to 3 months")
    fig.suptitle("Which assumptions move the predicted gain (TCGA, exploratory)",
                 x=0.0, ha="left", fontsize=10.5, fontweight="semibold", y=1.02)
    caption(fig, (
        f"Each bar moves one assumed parameter across its range, the others at their frozen "
        f"values; the numbers at its ends are the parameter's values there. "
        f"{doc['n_patients']} TCGA development patients, NOT the sealed cohort: the "
        "registered read saved no per-patient inputs and a further read is ruled out by "
        f"the registration. Exploratory; it changes no verdict. Break-even: {headline}."))
    fig.tight_layout()
    saved = save(fig, OUT, "t4t5_tcga_tornado", table=table)
    print(f"  tornado    -> {saved.pdf.name}, {saved.png.name}, {saved.table.name}")


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("which", nargs="?", default="all",
                        choices=("all", "t1-subtype", "t2-improve", "t5-gains", "t4-count",
                                 "tornado"))
    args = parser.parse_args(argv)
    apply_style()
    figures = {"t1-subtype": figure_t1_subtype, "t2-improve": figure_t2_improvement,
               "t5-gains": figure_t5_gains, "t4-count": figure_t4_count,
               "tornado": figure_tornado}
    print(f"writing figures to {OUT}/")
    for name, function in figures.items():
        if args.which in ("all", name):
            function()


if __name__ == "__main__":
    main()
