"""Narration and score for the 30-second GlioStrata trailer.

    python scripts/video/build_video.py --trailer --url <link>   # the picture, first
    python scripts/video/make_trailer_audio.py                   # narration + score onto it
    python scripts/video/make_trailer_audio.py --video docs/video/gliostrata_trailer_vertical.mp4

The same narrator and the same instruments as the full video (`make_audio.py`), cut as a
trailer: a drone and a heartbeat, a ticking build, a hit on every picture cut, a stop before
the title. Original and synthesised here; there is no third-party audio in the file.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import make_audio as base
import numpy as np
from make_audio import SR, bp, euclid, hp, lp, mf, plink, syllable

# Seconds from the start, then the line. The narrator says where the link is; the picture
# shows it.
LINES = [
    (0.5, "Glioblastoma. The most common malignant tumor that starts in the adult brain."),
    (5.3, "Engineered stem cells could carry a therapy straight to it."),
    (9.2, "One model, to choose the plan. Five tests. Eleven thresholds, locked in advance."),
    (16.0, "It did not pass them all."),
    (18.3, "Every result is reported. Including the failures."),
    (23.6, "GlioStrata. Watch the full breakdown on YouTube. The link is below."),
]
CUTS = [0, 5, 9, 10, 11, 12, 13, 14, 18, 22.5, 23]      # the picture cuts this score is cut to
DURATION = 30.0

E_MIN, G_MAJ, C_MAJ, D_MAJ, B_MAJ = (([52, 55, 59, 64], 40), ([55, 59, 62, 67], 43),
                                     ([48, 55, 60, 64], 36), ([50, 57, 62, 66], 38),
                                     ([47, 54, 59, 63], 35))
HARMONY = [(0, E_MIN), (10, G_MAJ), (11, C_MAJ), (12, D_MAJ), (13, B_MAJ), (14, C_MAJ),
           (16, D_MAJ), (18, E_MIN), (20, C_MAJ), (21, D_MAJ), (22, B_MAJ), (23, E_MIN)]


def chord_at(time: float):
    return [chord for start, chord in HARMONY if start <= time + 1e-9][-1]


def page_cuts() -> tuple[float, list[float]]:
    page = (base.HERE / "gliostrata-signal.html").read_text(encoding="utf-8")
    found = re.search(r"var TR=\{dur:([\d.]+),cuts:\[([^\]]+)\]", page)
    if not found:
        raise SystemExit("the page has no trailer cut list")
    return float(found.group(1)), [float(x) for x in found.group(2).split(",")]


class Mixer:
    def __init__(self, seconds: float) -> None:
        self.n = int(seconds * SR)
        self.left, self.right = np.zeros(self.n), np.zeros(self.n)
        self.send_l, self.send_r = np.zeros(self.n), np.zeros(self.n)

    def add(self, sig, start, pan=0.0, send=0.0) -> None:
        i = int(round(start * SR))
        if i < 0:
            sig, i = sig[-i:], 0
        n = min(len(sig), self.n - i)
        if n <= 0:
            return
        gl, gr = np.cos((pan + 1) * np.pi / 4), np.sin((pan + 1) * np.pi / 4)
        self.left[i:i + n] += sig[:n] * gl
        self.right[i:i + n] += sig[:n] * gr
        if send:
            self.send_l[i:i + n] += sig[:n] * gl * send
            self.send_r[i:i + n] += sig[:n] * gr * send


def score() -> np.ndarray:
    """The trailer cut of the score: E minor, 120 beats a minute, a hit on every cut."""
    mix = Mixer(DURATION)
    rng = np.random.default_rng(23)
    step = 0.125
    t = np.arange(mix.n) / SR

    def times(seconds):
        return np.arange(int(seconds * SR)) / SR

    def kick(level, tail=0.15):
        tt = times(0.4)
        phase = 2 * np.pi * np.cumsum(52 + 100 * np.exp(-tt / 0.028)) / SR
        click = hp(rng.standard_normal(len(tt)), 2500) * np.exp(-tt / 0.004) * 0.25
        return (np.tanh(2.2 * np.sin(phase)) * 0.8 + click) * np.exp(-tt / tail) * level

    def drop(level):                                   # the low fall under an impact
        tt = times(1.6)
        phase = 2 * np.pi * np.cumsum(34 + 44 * np.exp(-tt / 0.22)) / SR
        boom = lp(rng.standard_normal(len(tt)), 1800) * np.exp(-tt / 0.22) * 0.35
        return (np.sin(phase) * np.exp(-tt / 0.40) + boom) * level

    def braam(root, seconds, level):                   # the long brass-like hit
        tt = times(seconds)
        stack = np.zeros(len(tt))
        for m, weight in ((root, 1.0), (root + 12, 0.8), (root + 19, 0.45), (root + 24, 0.3)):
            for cents in (-9, 0, 8):
                phase = mf(m) * 2 ** (cents / 1200) * tt + rng.random()
                stack += (2 * (phase % 1) - 1) * weight
        opening = np.exp(-tt / 0.35)
        shaped = lp(stack, 3400) * opening + lp(stack, 900) * (1 - opening)
        shaped = np.tanh(0.9 * shaped)
        env = np.minimum(tt / 0.025, 1) * np.exp(-tt / (seconds * 0.42))
        return shaped * env * np.clip((seconds - tt) / 0.15, 0, 1) * level

    def riser(seconds, level):
        tt = times(seconds)
        rise = tt / seconds
        air = bp(rng.standard_normal(len(tt)), 500, 7500) * rise ** 2.4
        glide = np.sin(2 * np.pi * np.cumsum(180 * 2 ** (3.2 * rise)) / SR) * rise ** 2 * 0.35
        return (air + glide) * np.clip((seconds - tt) / 0.012, 0, 1) * level

    def clap(level, tail=0.09):
        tt = times(0.45)
        return bp(rng.standard_normal(len(tt)), 900, 6500) * np.exp(-tt / tail) * level

    def hat(level, tail=0.008):
        tt = times(0.05)
        return hp(rng.standard_normal(len(tt)), 7500) * np.exp(-tt / tail) * level

    def tick(freq, level):
        tt = times(0.03)
        return np.sin(2 * np.pi * freq * tt) * np.exp(-tt / 0.006) * level

    def bass(m, hold, level):
        tt = times(hold + 0.06)
        f = mf(m)
        tone = np.tanh(2.4 * (np.sin(2 * np.pi * f * tt) + 0.6 * np.sin(4 * np.pi * f * tt)
                              + 0.4 * np.sin(6 * np.pi * f * tt)
                              + 0.25 * np.sin(8 * np.pi * f * tt)))
        return (tone * np.minimum(tt / 0.004, 1) * (0.5 + 0.5 * np.exp(-tt / 0.1))
                * np.clip((hold + 0.06 - tt) / 0.04, 0, 1) * level)

    def impact(when, root, size):
        mix.add(drop(0.21 * size), when)
        mix.add(braam(root - 12, 2.2 + 1.4 * size, 0.062 * size), when, send=0.35)
        mix.add(braam(root, 1.6 + 1.0 * size, 0.050 * size), when, send=0.35)
        mix.add(clap(0.14 * size, 0.14), when, send=0.8)

    def roll(start, end, level):                       # a snare roll that tightens and swells
        when, k = start, 0
        while when < end - 1e-6:
            along = (when - start) / (end - start)
            mix.add(clap(level * (0.35 + 0.65 * along), 0.03), when, 0.25 if k % 2 else -0.25,
                    send=0.3)
            when += step / 2 if along < 0.5 else step / 4
            k += 1

    # ---- drone: a low fifth that swells to the stop, then returns under the title ----
    drone = np.zeros(mix.n)
    for m, weight in ((28, 1.0), (40, 0.8), (47, 0.4)):
        for cents in (-7, 6):
            phase = mf(m) * 2 ** (cents / 1200) * t + rng.random()
            drone += (2 * (phase % 1) - 1) * weight
    swell = np.interp(t, [0, 2, 5, 9, 14, 15.5, 18, 22.4, 22.5, 23, 24, 28, 30],
                      [0, 0.55, 0.7, 0.55, 0.5, 0.75, 0.6, 0.85, 0, 0, 0.6, 0.45, 0])
    drone = lp(drone, 480) * swell * (1 + 0.12 * np.sin(2 * np.pi * 0.5 * t)) * 0.027
    mix.left += drone
    mix.right += drone
    mix.send_l += drone * 0.3
    mix.send_r += drone * 0.3

    # ---- 0 to 5: a hit, a heartbeat, a clock ----
    impact(0.0, 40, 0.8)
    for beat in (1.0, 2.0, 3.0, 4.0):
        mix.add(kick(0.26, 0.2), beat)
        mix.add(kick(0.16, 0.16), beat + 0.25)
    for k, when in enumerate(np.arange(1.0, 9.0, 0.5)):
        mix.add(tick(2400 if k % 2 else 1800, 0.022 + 0.002 * k), when, 0.5 if k % 2 else -0.5,
                send=0.4)
    mix.add(riser(1.5, 0.05), 3.5, send=0.3)

    # ---- 5 to 9: the pulse starts ----
    impact(5.0, 40, 0.7)
    for when in np.arange(5.0, 9.0, 0.5):
        mix.add(kick(0.22), when)
    for k, when in enumerate(np.arange(5.0, 9.0, 0.25)):
        mix.add(bass(40, 0.2, 0.07), when)
        if k % 2:
            mix.add(hat(0.03, 0.012), when, 0.3, send=0.1)
    for when, vowel, degree in ((6.25, "a", 2), (7.25, "o", 3), (8.25, "e", 1)):
        mix.add(syllable(sorted(E_MIN[0])[degree] + 12, vowel, 0.16, 0.03), when,
                0.5 if degree % 2 else -0.5, send=0.6)
    mix.add(riser(2.0, 0.07), 7.0, send=0.3)
    roll(8.5, 9.0, 0.06)

    # ---- plinks: the two interlocking lines of the full score, tighter ----
    for j, when in enumerate(np.arange(1.0, 22.5, step)):
        if when < 5:
            hits = (3, 2)
        elif when < 9:
            hits = (5, 3)
        elif 14 <= when < 15.5:
            hits = (2, 2)
        else:
            hits = (7, 5)
        section = int(np.searchsorted(CUTS, when, side="right"))
        tones = sorted(chord_at(when)[0])
        lift = 36 if when >= 18 and j % 3 == 0 else 24
        level = 0.062 if when < 9 else 0.078
        k = j % 16
        if euclid(hits[0], 16, section)[k]:
            mix.add(plink(tones[(j // 2 + section) % 4] + lift, 0.10, level), when, -0.85, send=0.4)
        if euclid(hits[1], 16, 3 + 2 * section)[k]:
            mix.add(plink(tones[(3 * j + section) % 4] + 24, 0.09, level * 0.85), when, 0.85,
                    send=0.4)

    # ---- 9 to 14: five tests, five cuts, a chord and a hit on each ----
    for cut in (9, 10, 11, 12, 13):
        tones, root = chord_at(cut)
        mix.add(drop(0.14), cut)
        mix.add(braam(root, 1.1, 0.062), cut, send=0.3)
        mix.add(clap(0.10, 0.12), cut, send=0.8)
        for which, m in enumerate(tones[1:3]):
            mix.add(syllable(m + 12, "a", 0.22, 0.036), cut, (-0.6, 0.6)[which], send=0.6)
    for k, when in enumerate(np.arange(9.0, 14.0, step)):
        root = chord_at(when)[1]
        if k % 4 == 0:
            mix.add(kick(0.27), when)
        if k % 8 == 4:
            mix.add(clap(0.07), when, 0.1, send=0.5)
        mix.add(hat(0.05 if k % 4 == 2 else 0.03, 0.016 if k % 4 == 2 else 0.007), when,
                0.45 if k % 2 else -0.45, send=0.1)
        mix.add(bass(root + (12 if k % 2 else 0), 0.10, 0.072), when)
    mix.add(riser(1.0, 0.07), 13.0, send=0.3)

    # ---- 14 to 18: the verdicts land one by one; the floor drops, then it climbs ----
    impact(14.0, 36, 1.0)
    for i in range(11):                                # the page shows a row every 0.247 s
        when = 14.0 + (0.7 + 0.42 * i) / 1.7
        stamp = clap(0.05, 0.02) + np.pad(tick(700 + 60 * i, 0.05), (0, int(0.45 * SR) - int(0.03 * SR)))
        mix.add(stamp, when, 0.6 if i % 2 else -0.6, send=0.5)
    for beat in (15.0, 15.5, 16.0, 16.5, 17.0, 17.25, 17.5, 17.625, 17.75, 17.875):
        mix.add(kick(0.24), beat)
    for when in np.arange(15.5, 18.0, 0.25):
        mix.add(bass(chord_at(when)[1], 0.2, 0.07), when)
    mix.add(riser(3.0, 0.10), 15.0, send=0.3)
    roll(17.0, 18.0, 0.07)

    # ---- 18 to 22.5: the heaviest bar, half time ----
    impact(18.0, 40, 1.15)
    calls = {2: "a", 6: "o", 11: "e", 14: "a"}
    for k, when in enumerate(np.arange(18.0, 22.5, step)):
        pos = k % 16
        tones, root = chord_at(when)
        if pos in (0, 3, 10):
            mix.add(kick(0.30, 0.18), when)
        if pos == 8:
            mix.add(clap(0.14, 0.16), when, send=0.9)
        mix.add(hat(0.055 if pos % 4 == 2 else 0.032, 0.016 if pos % 4 == 2 else 0.007), when,
                0.45 if k % 2 else -0.45, send=0.1)
        mix.add(bass(root + (12 if pos % 4 == 3 else 0), 0.10, 0.078), when)
        if pos in calls and when < 22.0:
            mix.add(syllable(tones[(k // 4) % 4] + 12, calls[pos], 0.14, 0.036), when,
                    0.55 if pos % 4 == 2 else -0.55, send=0.6)
    for cut in (20, 21, 22):
        mix.add(braam(chord_at(cut)[1], 1.0, 0.056), cut, send=0.3)
    mix.add(riser(1.5, 0.11), 21.0, send=0.3)
    roll(22.0, 22.5, 0.08)

    # ---- 22.5 to 23: the stop. 23 on: the title ----
    tt = times(0.3)
    mix.add(bp(rng.standard_normal(len(tt)), 600, 6000) * (tt / 0.3) ** 3 * 0.05, 22.7, send=0.2)
    impact(23.0, 40, 1.3)
    for which, m in enumerate((64, 71, 74, 78, 83)):
        mix.add(plink(m, 1.5, 0.045), 23.0 + 0.02 * which, (-0.7, -0.3, 0.0, 0.3, 0.7)[which],
                send=0.9)
    pad = np.zeros(mix.n)
    for m in (52, 55, 59, 62, 66):
        for cents in (-6, 6):
            phase = mf(m) * 2 ** (cents / 1200) * t + rng.random()
            pad += 2 * (phase % 1) - 1
    pad = lp(pad, 1500) * np.interp(t, [0, 23, 23.6, 27.5, 30], [0, 0, 1, 0.8, 0]) * 0.011
    mix.left += pad
    mix.right += pad
    mix.send_l += pad * 0.6
    mix.send_r += pad * 0.6
    for k, beat in enumerate((24.0, 25.0, 26.0, 27.0, 28.0)):
        mix.add(kick(0.22 - 0.035 * k, 0.2), beat)
        mix.add(kick(0.13 - 0.02 * k, 0.16), beat + 0.25)
    for k, (when, m) in enumerate(((24.5, 83), (25.25, 78), (26.0, 74), (26.75, 71),
                                   (27.5, 76), (28.5, 88))):
        mix.add(plink(m, 0.5, 0.04), when, -0.7 if k % 2 else 0.7, send=0.8)

    wet_l = base.convolve(mix.send_l, base.impulse(41, 3.0, 0.85, 5000)) * 0.55
    wet_r = base.convolve(mix.send_r, base.impulse(42, 3.0, 0.85, 5000)) * 0.55
    hush = np.interp(t, [0, 22.5, 22.55, 22.95, 23.0, 30], [1, 1, 0.25, 0.25, 1, 1])
    fade = np.interp(t, [0, 0.03, 28.2, DURATION], [0, 1, 1, 0]) * hush
    out = np.stack([hp((mix.left + wet_l) * fade, 32), hp((mix.right + wet_r) * fade, 32)], 1)
    out = np.tanh(out * 1.5) / np.tanh(1.5)
    return out * 0.89 / np.max(np.abs(out))


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--timings", action="store_true", help="speak and report the fit only")
    parser.add_argument("--rate", type=int, default=base.RATE)
    parser.add_argument("--robot", type=float, default=0.38)
    parser.add_argument("--music", type=float, default=0.62, help="score level against the voice")
    parser.add_argument("--video", type=Path, default=base.OUT / "gliostrata_trailer.mp4")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    args.out = args.out or args.video.with_name(args.video.stem + "_narrated.mp4")

    duration, cuts = page_cuts()
    if duration != DURATION or cuts != [float(c) for c in CUTS]:
        raise SystemExit("the page's trailer cuts differ from the ones this score is cut to")
    clips = base.speak([text for _, text in LINES], args.rate, tag="trailer_line")
    ends, late = [], []
    for (start, _), clip in zip(LINES, clips):
        ends.append(start + len(clip) / SR)
    for i, end in enumerate(ends):
        limit = LINES[i + 1][0] - 0.12 if i + 1 < len(LINES) else DURATION - 0.8
        print(f"  line {i + 1} from {LINES[i][0]:>5.2f}s to {end:>5.2f}s (must end by {limit:.2f}s)")
        if end > limit:
            late.append(str(i + 1))
    if late:
        raise SystemExit("these lines run into the next: " + ", ".join(late))
    if args.timings:
        return
    if not args.video.exists():
        raise SystemExit(f"{args.video} is missing; run build_video.py --trailer first")
    voice = base.voice_bus([(start, clip) for (start, _), clip in zip(LINES, clips)],
                           int(DURATION * SR), args.robot)
    base.mix_and_mux(voice, score(), args.music, 5.0, args.video, args.out, "trailer")


if __name__ == "__main__":
    main()
