"""Build and render the GlioStrata explainer video.

The video is a canvas animation (`gliostrata-signal.html`) rendered frame by frame in headless
Chrome and encoded by ffmpeg, the pipeline the Harmonia videos use. This script injects the
registered results into the page, so that no number on screen is typed by hand, then calls
`render.mjs`.

    python scripts/video/build_video.py                 # the 16:9 video, no audio
    python scripts/video/build_video.py --stills 12,40  # PNG stills at those seconds
    python scripts/video/build_video.py --trailer --url youtube.com/@yourchannel
                                                        # the 30-second trailer
    python scripts/video/build_video.py --trailer --width 1080 --height 1920
                                                        # the same, vertical

Needs Node 22 or later, Google Chrome and ffmpeg. Output goes to docs/video/, which is not
committed. This writes the picture only; `make_audio.py` (the full video) and
`make_trailer_audio.py` (the trailer) add the narration and score as a second file beside it.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
OUT = ROOT / "docs" / "video"
BUILD = OUT / "build"


def _load(relative: str) -> dict:
    return json.loads((ROOT / relative).read_text(encoding="utf-8"))


CARRIER = {"MSC": "MSC", "iPSC-NSC": "iPSC-NSC", "HB1_F3_line": "HB1.F3"}
PAYLOAD = {"CRAd": "VIRUS", "prodrug_enzyme": "PRODRUG ENZYME", "CAR": "CAR"}


def _combo_pairs(node) -> dict:
    """The two payloads each carrier's "combo" stands for, from the frozen parameter file."""
    if isinstance(node, dict):
        if isinstance(node.get("combo"), dict) and "pairs" in node["combo"]:
            return node["combo"]["pairs"]
        for value in node.values():
            found = _combo_pairs(value)
            if found:
                return found
    return {}


def best_plans(per_patient: list[dict]) -> tuple[list[dict], list[int], str]:
    """Each T4 patient's best plan, as an index into the plans ordered by how many chose them.

    No patient identifier leaves the result file: the page gets the order and the plan only.
    """
    import yaml

    pairs = _combo_pairs(yaml.safe_load(
        (ROOT / "configs" / "response_surface_v1.yaml").read_text(encoding="utf-8")))

    def name(plan) -> str:
        cell, payload, sites = plan
        carried = (" + ".join(PAYLOAD[p] for p in pairs[cell]) if payload == "combo"
                   else PAYLOAD[payload])
        label = f"{CARRIER[cell]} · {carried}"
        return label if shared_sites else f"{label} · {sites} SITES"

    chosen = [tuple(row["best"]) for row in per_patient]
    shared_sites = len({plan[2] for plan in chosen}) == 1
    order = sorted(set(chosen), key=lambda plan: (-chosen.count(plan), plan))
    plans = [{"label": name(plan), "n": chosen.count(plan)} for plan in order]
    note = f"EVERY ONE AT {chosen[0][2]} INJECTION SITES" if shared_sites else ""
    return plans, [order.index(plan) for plan in chosen], note


def collect() -> dict:
    """Every number the video shows, from the committed result files."""
    endtoend = _load("data/results/cgga/t4t5_endtoend.json")
    subtype = _load("data/results/t1/subtype_accuracy.json")
    deconvolution = _load("data/results/t1/neftel_mixture_deconvolution.json")
    cox = _load("data/results/cgga/cox_external_validation.json")["variant_2_transferable"]
    brier = _load("data/results/cgga/brier18_external.json")
    brier = brier.get("variant_2_transferable", brier)
    improvement = _load("data/results/t2_comparator/improvement_row.json")["primary"]
    gains = [round(float(row["gain_months"]), 4) for row in endtoend["t5_per_patient"]]
    t4, t5 = endtoend["t4"], endtoend["t5"]
    null = endtoend["reported_with_the_verdicts"]["t4_personalisation_null_value"]["null_setting"]
    null_values = [null["a_seed_per_patient_as_the_evaluation_uses"],
                   null["one_seed_for_every_patient"]]
    verdicts = {key: value["status"] for key, value in endtoend["verdicts"].items()}
    expected = {"T4_personalization_distinct_configs": "PASS",
                "T4_optimizer_regret_reduction_pct": "PASS",
                "T5_endtoend_rmst_success_fraction": "FAIL",
                "T5_safety_predicted_harm_fraction": "PASS"}
    if verdicts != expected or subtype["verdict"]["status"] != "FAIL" \
            or improvement["verdict"]["status"] != "FAIL":
        raise SystemExit("a registered verdict differs from what the video's script states; "
                         "update gliostrata-signal.html before rendering")
    plans, best, sites_note = best_plans(endtoend["t4_per_patient"])
    if len(plans) != t4["distinct_best_only"]:
        raise SystemExit("the per-patient best plans disagree with the recorded best-only count")
    return {
        "gains": gains,
        "t1": {"decon_r": deconvolution["primary"]["mean_r"], "correct": subtype["n_correct"],
               "n": subtype["n_scored"], "acc": subtype["accuracy"], "lo": subtype["ci_lower"]},
        "t2": {"c_int": cox["internal_cindex"], "c_ext": cox["external_cindex"],
               "brier": brier["brier_18mo"], "diff": improvement["difference"]},
        "t4": {"n": t4["n_patients"], "count": t4["distinct_configs_top5"],
               "lo": t4["distinct_ci"][0], "hi": t4["distinct_ci"][1],
               "null_lo": min(null_values), "null_hi": max(null_values),
               "advantage": t4["mean_advantage_months"], "plans": plans, "best": best,
               "sites_note": sites_note},
        "t5": {"n": t5["n_patients"], "mean": t5["mean_gain_months"], "max": max(gains),
               "harmed": sum(g < 0 for g in gains), "harm_frac": t5["harm_fraction"]},
    }


def build_page(mode: str = "full", url: str = "", channel: str = "") -> Path:
    BUILD.mkdir(parents=True, exist_ok=True)
    template = (HERE / "gliostrata-signal.html").read_text(encoding="utf-8")
    marker, mode_marker = "var DATA=/*DATA*/null;", 'var MODE=/*MODE*/"full";'
    if template.count(marker) != 1 or template.count(mode_marker) != 1:
        raise SystemExit("the page's data or mode marker is missing or repeated")
    # Shown as typed apart from the scheme and "www.": a video id is case-sensitive.
    shown = url.strip().removeprefix("https://").removeprefix("http://").removeprefix("www.")
    data = collect() | {"url": shown, "channel": channel}
    page = BUILD / f"gliostrata-{'trailer' if mode == 'trailer' else 'signal'}.html"
    page.write_text(template.replace(marker, "var DATA=" + json.dumps(data) + ";")
                    .replace(mode_marker, "var MODE=" + json.dumps(mode) + ";"), encoding="utf-8")
    fonts = BUILD / "fonts"
    if fonts.exists():
        shutil.rmtree(fonts)
    shutil.copytree(HERE / "fonts", fonts)
    return page


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--stills", help="comma-separated seconds; writes PNG stills only")
    parser.add_argument("--width", type=int, default=1920)
    parser.add_argument("--height", type=int, default=1080)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--trailer", action="store_true", help="render the 30-second trailer")
    parser.add_argument("--url", default="", help="the link the trailer's last card shows")
    parser.add_argument("--channel", default="Healthcare with Dream",
                        help="shown on the trailer's last card when no --url is given")
    args = parser.parse_args(argv)
    name = "gliostrata_trailer.mp4" if args.trailer else "gliostrata_explainer.mp4"
    args.out = args.out or OUT / name

    page = build_page("trailer" if args.trailer else "full", args.url, args.channel)
    command = ["node", str(HERE / "render.mjs"), str(page)]
    if args.stills:
        command += [str(OUT / "stills"), str(args.width), str(args.height),
                    f"--stills={args.stills}"]
    else:
        command += [str(args.out), str(args.width), str(args.height)]
    subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
