"""Render the GlioStrata explainer video: what each computational test stands for physically.

Styled as a holographic medical display. One scene per test, in the order the framework
runs. Each scene animates the physical
counterpart of the computation, gives a short explanation, and shows the registered verdict
before the next scene starts. The T5 scene plots the 218 real predicted gains from the
committed result file; the schematic parts (the tumour, the cells, the search landscape) are
labelled as illustrations on screen. The music is synthesised here, so nothing is licensed.

    python scripts/make_explainer_video.py            # writes docs/video/gliostrata_explainer.mp4
    python scripts/make_explainer_video.py --preview  # one PNG per scene, no video

Needs ffmpeg on PATH. The video and audio files are not committed; this script is.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import wave
from pathlib import Path

import cv2
import numpy as np
from PIL import Image, ImageDraw, ImageFont

W, H, FPS = 1920, 1080, 30
OUT_DIR = Path("docs/video")
RESULT = Path("data/results/cgga/t4t5_endtoend.json")

# A holographic medical display: near-black blue, neon line work, glow. The look follows a
# reference image the project lead supplied; nothing from that image is used. The brain and
# the scan slices are generated here.
BG = (5, 9, 18)
PANEL = (9, 24, 42)
PANEL_EDGE = (60, 200, 230)
INK = (226, 246, 255)
MUTED = (124, 172, 198)
FAINT = (38, 78, 108)
BLUE, ORANGE, AQUA = (72, 160, 255), (255, 146, 72), (52, 238, 220)
PASS_C, FAIL_C, PEND_C = (46, 204, 128), (240, 70, 90), (245, 176, 50)
TUMOUR = (255, 76, 112)
ASSETS: dict[str, np.ndarray] = {}

FONT_FILES = {False: ["C:/Windows/Fonts/segoeui.ttf", "C:/Windows/Fonts/arial.ttf",
                      "DejaVuSans.ttf"],
              True: ["C:/Windows/Fonts/segoeuib.ttf", "C:/Windows/Fonts/arialbd.ttf",
                     "DejaVuSans-Bold.ttf"],
              "mono": ["C:/Windows/Fonts/consola.ttf", "C:/Windows/Fonts/cour.ttf",
                       "DejaVuSansMono.ttf"]}
_FONTS: dict[tuple, ImageFont.FreeTypeFont] = {}


def font(size: int, bold=False) -> ImageFont.FreeTypeFont:
    key = (size, bold)
    if key not in _FONTS:
        for name in FONT_FILES[bold]:
            try:
                _FONTS[key] = ImageFont.truetype(name, size)
                break
            except OSError:
                continue
        else:
            raise SystemExit("no usable TrueType font found")
    return _FONTS[key]


def mix(color, alpha: float, base=BG):
    a = max(0.0, min(1.0, alpha))
    return tuple(int(round(base[i] + (color[i] - base[i]) * a)) for i in range(3))


def ease(x: float) -> float:
    x = max(0.0, min(1.0, x))
    return x * x * (3 - 2 * x)


def ramp(t: float, start: float, length: float = 0.6) -> float:
    """0 before `start`, easing to 1 over `length` seconds."""
    return ease((t - start) / length)


def window(t: float, start: float, end: float, fade: float = 0.5) -> float:
    """1 between start and end, easing in and out."""
    return min(ramp(t, start, fade), 1.0 - ramp(t, end - fade, fade))


class Canvas:
    """Shapes go straight onto the frame with anti-aliasing; text is laid on top by PIL."""

    def __init__(self) -> None:
        self.img = np.empty((H, W, 3), dtype=np.uint8)
        self.texts: list[tuple] = []

    def clear(self) -> None:
        self.img[:] = ASSETS["background"]
        self.texts.clear()

    def blit(self, name: str, x: float, y: float, alpha: float = 1.0,
             scale: float = 1.0) -> None:
        """Add a pre-rendered glowing asset onto the frame (light adds, as on a display)."""
        if alpha <= 0.01:
            return
        key = f"{name}@{scale:.3f}"
        if key not in ASSETS:
            source = ASSETS[name]
            size = (int(source.shape[1] * scale), int(source.shape[0] * scale))
            ASSETS[key] = cv2.resize(source, size, interpolation=cv2.INTER_AREA)
        asset = ASSETS[key]
        x, y = int(round(x)), int(round(y))
        h, w = asset.shape[:2]
        x1, y1, x2, y2 = max(x, 0), max(y, 0), min(x + w, W), min(y + h, H)
        if x2 <= x1 or y2 <= y1:
            return
        part = asset[y1 - y:y2 - y, x1 - x:x2 - x]
        if alpha < 0.999:
            part = cv2.convertScaleAbs(part, alpha=float(alpha))
        region = self.img[y1:y2, x1:x2]
        cv2.add(region, part, dst=region)

    def circle(self, x, y, r, color, alpha=1.0, base=BG, width=0) -> None:
        if alpha <= 0.01 or r <= 0:
            return
        cv2.circle(self.img, (int(round(x)), int(round(y))), int(round(r)),
                   mix(color, alpha, base), -1 if width == 0 else width, cv2.LINE_AA)

    def line(self, p, q, color, width=2, alpha=1.0, base=BG) -> None:
        if alpha <= 0.01:
            return
        cv2.line(self.img, (int(round(p[0])), int(round(p[1]))),
                 (int(round(q[0])), int(round(q[1]))), mix(color, alpha, base), width,
                 cv2.LINE_AA)

    def polyline(self, points, color, width=3, alpha=1.0, base=BG, closed=False) -> None:
        if alpha <= 0.01 or len(points) < 2:
            return
        pts = np.round(np.asarray(points)).astype(np.int32).reshape(-1, 1, 2)
        cv2.polylines(self.img, [pts], closed, mix(color, alpha, base), width, cv2.LINE_AA)

    def polygon(self, points, color, alpha=1.0, base=BG) -> None:
        if alpha <= 0.01:
            return
        pts = np.round(np.asarray(points)).astype(np.int32).reshape(-1, 1, 2)
        cv2.fillPoly(self.img, [pts], mix(color, alpha, base), cv2.LINE_AA)

    def ellipse(self, x, y, rx, ry, color, alpha=1.0, base=BG, width=0) -> None:
        if alpha <= 0.01:
            return
        cv2.ellipse(self.img, (int(x), int(y)), (int(rx), int(ry)), 0, 0, 360,
                    mix(color, alpha, base), -1 if width == 0 else width, cv2.LINE_AA)

    def rect(self, x1, y1, x2, y2, color, alpha=1.0, base=BG, radius=0) -> None:
        if alpha <= 0.01 or x2 <= x1 or y2 <= y1:
            return
        c = mix(color, alpha, base)
        x1, y1, x2, y2, r = int(x1), int(y1), int(x2), int(y2), int(radius)
        if color == PANEL:
            # A display panel: a dark pane, a thin lit edge and brighter corner brackets.
            cv2.rectangle(self.img, (x1, y1), (x2, y2), c, -1)
            edge = mix(PANEL_EDGE, 0.38 * alpha, base)
            cv2.rectangle(self.img, (x1, y1), (x2, y2), edge, 1, cv2.LINE_AA)
            bright = mix(PANEL_EDGE, 0.95 * alpha, base)
            arm = max(8, min(18, (x2 - x1) // 6, (y2 - y1) // 3))
            for cx, cy, dx, dy in ((x1, y1, 1, 1), (x2, y1, -1, 1), (x1, y2, 1, -1),
                                   (x2, y2, -1, -1)):
                cv2.line(self.img, (cx, cy), (cx + arm * dx, cy), bright, 2, cv2.LINE_AA)
                cv2.line(self.img, (cx, cy), (cx, cy + arm * dy), bright, 2, cv2.LINE_AA)
            return
        r = max(0, min(r, (x2 - x1) // 2, (y2 - y1) // 2))
        if r == 0:
            cv2.rectangle(self.img, (x1, y1), (x2, y2), c, -1)
            return
        cv2.rectangle(self.img, (x1 + r, y1), (x2 - r, y2), c, -1)
        cv2.rectangle(self.img, (x1, y1 + r), (x2, y2 - r), c, -1)
        for cx, cy in ((x1 + r, y1 + r), (x2 - r, y1 + r), (x1 + r, y2 - r), (x2 - r, y2 - r)):
            cv2.circle(self.img, (cx, cy), r, c, -1, cv2.LINE_AA)

    def text(self, x, y, s, size=32, color=INK, bold=False, anchor="la", alpha=1.0,
             base=BG, max_width=None, gap=1.3) -> None:
        if alpha <= 0.01 or not s:
            return
        self.texts.append((x, y, s, size, mix(color, alpha, base), bold, anchor, max_width, gap))

    def render(self, fade: float = 1.0) -> bytes:
        # Glow: everything bright bleeds a little, which is most of the holographic look.
        small = cv2.resize(self.img, (W // 4, H // 4), interpolation=cv2.INTER_AREA)
        halo = cv2.resize(cv2.GaussianBlur(small, (0, 0), 7), (W, H),
                          interpolation=cv2.INTER_LINEAR)
        cv2.addWeighted(self.img, 1.0, halo, 0.55, 0, dst=self.img)
        image = Image.fromarray(self.img)
        draw = ImageDraw.Draw(image)
        for x, y, s, size, color, bold, anchor, max_width, gap in self.texts:
            f = font(size, bold)
            lines = wrap(s, f, max_width) if max_width else s.split("\n")
            for index, line_text in enumerate(lines):
                draw.text((x, y + index * size * gap), line_text, font=f, fill=color,
                          anchor=anchor)
        # Scanlines and a vignette, then the scene fade.
        frame = np.asarray(image).astype(np.float32) * ASSETS["screen"]
        if fade < 0.999:
            base = ASSETS["background"].astype(np.float32) * ASSETS["screen"]
            frame = base + (frame - base) * max(0.0, fade)
        return np.clip(frame, 0, 255).astype(np.uint8).tobytes()


def wrap(text: str, f: ImageFont.FreeTypeFont, max_width: float) -> list[str]:
    out = []
    for paragraph in text.split("\n"):
        words, line = paragraph.split(" "), ""
        for word in words:
            trial = f"{line} {word}".strip()
            if f.getlength(trial) <= max_width or not line:
                line = trial
            else:
                out.append(line)
                line = word
        out.append(line)
    return out


# --- shared furniture --------------------------------------------------------------------------

STEPS = ["The question", "T1 Read the tumour", "T2 Predict survival", "T3 Check the simulation",
         "T4 Choose the plan", "T5 End to end", "Results"]


def header(c: Canvas, step: int, title: str, physical: str, a: float) -> None:
    x = 120
    for index, name in enumerate(STEPS):
        active = index == step
        f = font(22, active)
        width = f.getlength(name)
        c.circle(x + 7, 64, 7, AQUA if active else FAINT, a)
        c.text(x + 24, 64, name, 22, INK if active else MUTED, active, "lm", a)
        x += int(width) + 70
    c.line((120, 100), (W - 120, 100), FAINT, 1, 0.7 * a)
    c.text(120, 132, title, 56, INK, True, "la", a)
    if physical:
        c.text(120, 208, physical, 30, AQUA, False, "la", a)


def caption(c: Canvas, s: str, a: float, y: int = 872) -> None:
    if a <= 0.01:
        return
    c.rect(120, y - 26, W - 120, y + 132, PANEL, a, radius=18)
    c.text(160, y, s, 34, INK, False, "la", a, base=mix(PANEL, a), max_width=W - 320)


def chip(c: Canvas, x: int, y: int, label: str, verdict: str, a: float, width: int = 760) -> None:
    if a <= 0.01:
        return
    colour = {"PASS": PASS_C, "FAIL": FAIL_C, "PENDING": PEND_C}[verdict]
    c.rect(x, y, x + width, y + 62, PANEL, a, radius=14)
    c.rect(x + width - 150, y + 9, x + width - 12, y + 53, colour, a, radius=10)
    base = mix(PANEL, a)
    c.text(x + width - 81, y + 31, verdict, 24, (6, 14, 26), True, "mm", a,
           base=mix(colour, a))
    c.text(x + 22, y + 31, label, 25, INK, False, "lm", a, base=base, max_width=width - 190)


def note(c: Canvas, s: str, a: float, x: int = 120, y: int = 820) -> None:
    c.text(x, y, s, 22, MUTED, False, "la", a)


def blob(cx, cy, r, phase, wobble=0.12, n=72):
    angles = np.linspace(0, 2 * math.pi, n, endpoint=False)
    radius = r * (1 + wobble * np.sin(3 * angles + phase) + 0.5 * wobble
                  * np.sin(5 * angles - 1.7 * phase))
    return np.column_stack([cx + radius * np.cos(angles), cy + radius * np.sin(angles)])


def holo_blob(c: Canvas, cx, cy, r, phase, a) -> None:
    """A tumour as the display would draw it: a dim fill, a bright edge, inner contours."""
    c.polygon(blob(cx, cy, r, phase), TUMOUR, 0.30 * a)
    for shrink, strength in ((1.0, 1.0), (0.72, 0.55), (0.44, 0.4)):
        c.polyline(blob(cx, cy, r * shrink, phase + shrink), TUMOUR, 2, strength * a,
                   closed=True)


BRAIN_SIZE = (1040, 820)        # the asset's width and height before scaling
BRAIN_TUMOUR = (0.585, 0.335)   # where the tumour sits, as a fraction of the asset
BRAIN_SITE = (0.30, 0.56)       # the injection site


def brain(c: Canvas, x, y, a, scale=0.74):
    """Draw the brain with its top-left corner at (x, y); return the tumour and site points."""
    c.blit("brain", x, y, a, scale)
    w, h = BRAIN_SIZE[0] * scale, BRAIN_SIZE[1] * scale
    return ((x + BRAIN_TUMOUR[0] * w, y + BRAIN_TUMOUR[1] * h),
            (x + BRAIN_SITE[0] * w, y + BRAIN_SITE[1] * h))


def callout(c: Canvas, x, y, lx, ly, label: str, a: float) -> None:
    """A label on a dark plate, tied by a leader line to the point it names."""
    if a <= 0.01:
        return
    width = font(22).getlength(label) + 28
    c.line((x, y), (lx, ly), INK, 2, 0.9 * a)
    c.rect(lx - width / 2, ly - 20, lx + width / 2, ly + 20, PANEL, a)
    c.text(lx, ly, label, 22, INK, False, "mm", a, base=mix(PANEL, a))


def viewport(c: Canvas, x1, y1, x2, y2, label: str, a: float, t: float) -> None:
    """A scan viewport: corner brackets, tick marks, a readout label and a sweeping line."""
    arm = 34
    for cx, cy, dx, dy in ((x1, y1, 1, 1), (x2, y1, -1, 1), (x1, y2, 1, -1), (x2, y2, -1, -1)):
        c.line((cx, cy), (cx + arm * dx, cy), AQUA, 2, 0.9 * a)
        c.line((cx, cy), (cx, cy + arm * dy), AQUA, 2, 0.9 * a)
    for k in range(1, 12):
        yy = y1 + (y2 - y1) * k / 12
        c.line((x1, yy), (x1 + (10 if k % 3 else 20), yy), AQUA, 1, 0.45 * a)
    c.text(x1 + 46, y1 + 12, label, 17, MUTED, "mono", "la", a)
    sweep = y1 + ((t * 0.16) % 1.0) * (y2 - y1)
    c.line((x1 + 6, sweep), (x2 - 6, sweep), AQUA, 1, 0.35 * a)


def slice_panel(c: Canvas, name: str, x, y, label: str, a: float) -> None:
    asset = ASSETS[name]
    h, w = asset.shape[:2]
    c.rect(x - 8, y - 8, x + w + 8, y + h + 26, PANEL, 0.7 * a)
    c.blit(name, x, y, a)
    c.text(x, y + h + 4, label, 15, MUTED, "mono", "la", a)


def person(c: Canvas, x, y, colour, a, size=1.0):
    c.circle(x, y - 26 * size, 13 * size, colour, a)
    c.rect(x - 17 * size, y - 9 * size, x + 17 * size, y + 30 * size, colour, a,
           radius=int(12 * size))


# --- scenes ------------------------------------------------------------------------------------

def scene_title(c: Canvas, t: float, total: float) -> None:
    a = window(t, 0.2, total, 0.8)
    c.blit("brain", (W - BRAIN_SIZE[0] * 1.15) / 2, 70, 0.22 * a, 1.15)
    c.text(W / 2, 400, "GlioStrata", 120, INK, True, "mm", a)
    c.text(W / 2, 520, "What the computation was testing, step by step", 46, AQUA, False,
           "mm", ramp(t, 1.0, 1.0) * a)
    c.text(W / 2, 640, "A pre-registered study in five tests and eleven pass/fail thresholds",
           32, INK, False, "mm", ramp(t, 2.0, 1.0) * a)
    c.text(W / 2, 700, "A computer model. No patient was treated.", 32, INK, False, "mm",
           ramp(t, 2.8, 1.0) * a)


def scene_question(c: Canvas, t: float, total: float) -> None:
    a = window(t, 0, total)
    header(c, 0, "The question", "", a)
    (tx, ty), (sx, sy) = brain(c, 200, 222, a)
    viewport(c, 150, 216, 1010, 826, "LATERAL VIEW  //  ILLUSTRATIVE RENDERING, NOT A PATIENT SCAN",
             a, t)
    for k, (name, label) in enumerate((("slice0", "AX-01"), ("slice1", "AX-02"),
                                       ("slice2", "AX-03"))):
        slice_panel(c, name, 1640, 262 + 188 * k, label, a * ramp(t, 0.6 + 0.3 * k))
    holo_blob(c, tx, ty, 50 + 4 * math.sin(t * 1.5), t * 0.8, a * ramp(t, 0.8))
    callout(c, tx, ty - 52, tx + 150, ty - 150, "tumour", a * ramp(t, 1.2))

    # Standard care, then the idea: cells injected at one site and drawn toward the tumour.
    for index, word in enumerate(("Surgery", "Radiotherapy", "Chemotherapy")):
        aa = a * window(t, 6.0 + 0.5 * index, 12.5)
        c.rect(1120, 330 + 96 * index, 1560, 400 + 96 * index, PANEL, aa, radius=14)
        c.text(1340, 365 + 96 * index, word, 30, INK, False, "mm", aa, base=mix(PANEL, aa))
    c.text(1340, 290, "Standard care (the Stupp protocol)", 26, MUTED, False, "mm",
           a * window(t, 6.0, 12.5))

    start = 13.0
    c.circle(sx, sy, 9, INK, a * window(t, start - 0.5, total), width=2)
    callout(c, sx, sy + 12, sx - 60, sy + 96, "injection site", a * window(t, start, total))
    rng = np.random.default_rng(4)
    for k in range(26):
        delay = start + 0.12 * k
        progress = ease((t - delay) / 5.0)
        if t < delay:
            continue
        angle = rng.uniform(0, 2 * math.pi)
        ex, ey = tx + 66 * math.cos(angle), ty + 66 * math.sin(angle)
        bend = rng.uniform(-60, 60)
        px = sx + (ex - sx) * progress + bend * math.sin(math.pi * progress) * 0.4
        py = sy + (ey - sy) * progress - bend * math.sin(math.pi * progress)
        c.circle(px, py, 6, AQUA, a)
    c.text(1340, 470, "Engineered stem cells\ncarrying a therapy", 30, AQUA, False, "ma",
           a * window(t, start + 0.5, total))

    lines = [
        (0.6, 6.0, "Glioblastoma is the most common malignant brain tumour that starts in "
                   "the adult brain."),
        (6.0, 12.6, "Standard care is surgery, then radiotherapy with chemotherapy. "
                    "Even so, typical survival is a little over a year."),
        (12.6, 18.4, "The idea: some stem cells travel toward tumours. Engineered ones could "
                     "carry a therapy to it."),
        (18.4, total, "GlioStrata asks: could a computer choose that therapy plan patient by "
                      "patient, and would it be predicted to help? Five tests check each step."),
    ]
    for start_, end_, s in lines:
        caption(c, s, a * window(t, start_, end_))


def scene_t1(c: Canvas, t: float, total: float) -> None:
    a = window(t, 0, total)
    header(c, 1, "Test 1: reading the tumour",
           "Physical version: a tissue sample is taken and its active genes are measured", a)
    holo_blob(c, 300, 520, 86, t * 0.7, a)
    c.text(300, 650, "tumour sample", 24, MUTED, False, "mm", a)

    # The sample travels to the sequencer.
    move = ease((t - 1.5) / 2.0)
    if 1.5 < t < 4.2:
        c.circle(300 + 300 * move, 520, 14, TUMOUR, a)
    c.rect(560, 430, 760, 610, PANEL, a * ramp(t, 1.0), radius=18)
    c.text(660, 520, "gene\nreadout", 28, INK, False, "mm", a * ramp(t, 1.0),
           base=mix(PANEL, a * ramp(t, 1.0)))
    c.line((400, 520), (548, 520), FAINT, 3, a * ramp(t, 1.0))
    c.line((772, 520), (850, 520), FAINT, 3, a * ramp(t, 3.6))

    rng = np.random.default_rng(8)
    heights = rng.uniform(0.2, 1.0, 34)
    for k, value in enumerate(heights):
        grow = ramp(t, 3.8 + 0.04 * k, 0.5)
        x = 870 + 18 * k
        c.rect(x, 610 - 170 * value * grow, x + 12, 610, BLUE, a * grow, radius=3)
    c.text(1176, 640, "gene activity (thousands of genes)", 22, MUTED, False, "mm",
           a * ramp(t, 4.4))

    # Two readouts: the tumour's type, and its mix of cell states.
    labels = ["Classical", "Mesenchymal", "Proneural", "Neural"]
    for k, name in enumerate(labels):
        aa = a * ramp(t, 7.0 + 0.2 * k)
        chosen = name == "Mesenchymal" and t > 9.0
        c.rect(1540, 310 + 70 * k, 1800, 366 + 70 * k, AQUA if chosen else PANEL, aa, radius=12)
        c.text(1670, 338 + 70 * k, name, 26, (6, 14, 26) if chosen else INK, chosen, "mm", aa,
               base=mix(AQUA if chosen else PANEL, aa))
    c.text(1670, 280, "which of four subtypes?", 24, MUTED, False, "mm", a * ramp(t, 7.0))

    c.text(1670, 620, "what mix of cell states?", 24, MUTED, False, "mm", a * ramp(t, 10.5))
    fractions = [("NPC", 0.18, BLUE), ("OPC", 0.22, ORANGE), ("AC", 0.25, AQUA),
                 ("MES", 0.35, TUMOUR)]
    x = 1540.0
    for name, fraction, colour in fractions:
        grow = ramp(t, 11.0, 1.2)
        width = 260 * fraction * grow
        c.rect(x, 650, x + width - 3, 700, colour, a * grow, radius=6)
        if grow > 0.9:
            c.text(x + width / 2, 730, name, 20, MUTED, False, "mm", a)
        x += width
    note(c, "Illustration. The bars are not data.", a * window(t, 3.8, 15.5))

    caption(c, "A tumour's gene activity says which of four known subtypes it is, and what "
               "mix of cell states it contains. Test 1 checks the software can read both.",
            a * window(t, 4.5, 15.5))
    caption(c, "Cell-state mix was recovered well. Subtype calls were right for 95 of 108 "
               "tumours measured on a different platform: close to the bar, but the bar was "
               "set on the cautious end of the estimate.",
            a * window(t, 15.5, total))
    chip(c, 120, 690, "Cell-state mix: r = 0.95, needed 0.75", "PASS", a * ramp(t, 16.2))
    chip(c, 120, 764, "Subtype: 0.88, cautious bound 0.80, needed 0.88", "FAIL",
         a * ramp(t, 17.2))


def scene_t2(c: Canvas, t: float, total: float) -> None:
    a = window(t, 0, total)
    header(c, 2, "Test 2: predicting survival",
           "Physical version: estimating, from age, sex and treatment, who is at higher risk", a)

    # Pairs of patients: does the model rank the pair the right way round?
    outcomes = [1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1, 0]
    for k, right in enumerate(outcomes):
        col, row = k % 6, k // 6
        x, y = 190 + 150 * col, 400 + 190 * row
        aa = a * ramp(t, 1.5 + 0.35 * k)
        c.rect(x - 62, y - 62, x + 62, y + 84, PANEL, aa, radius=14)
        base = mix(PANEL, aa)
        person(c, x - 26, y + 6, BLUE, aa, 0.8)
        person(c, x + 26, y + 6, ORANGE, aa, 0.8)
        mark = a * ramp(t, 2.3 + 0.35 * k, 0.3)
        colour = PASS_C if right else FAIL_C
        c.text(x, y + 60, "right" if right else "wrong", 20, colour, True, "mm", mark,
               base=base)
    c.text(565, 300, "For each pair of patients: does the model say correctly who lives longer?",
           26, MUTED, False, "mm", a * ramp(t, 1.0))

    # The gauge carries the real numbers.
    gx1, gx2, gy = 1130, 1790, 450
    aa = a * ramp(t, 7.5)
    c.text((gx1 + gx2) / 2, 300, "Share of pairs ranked correctly (C-index)", 26, MUTED,
           False, "mm", aa)
    c.rect(gx1, gy - 8, gx2, gy + 8, FAINT, aa, radius=8)

    def gauge_x(value: float) -> float:
        return gx1 + (value - 0.5) / 0.3 * (gx2 - gx1)

    for value, label in ((0.5, "0.50\ncoin flip"), (0.65, "0.65\nneeded"), (0.8, "0.80")):
        c.line((gauge_x(value), gy - 26), (gauge_x(value), gy + 26), MUTED, 2, aa)
        c.text(gauge_x(value), gy + 44, label, 22, MUTED, False, "ma", aa)
    sweep = ease((t - 9.0) / 2.0)
    c.circle(gauge_x(0.5 + (0.652 - 0.5) * sweep), gy - 70, 13, BLUE, a * ramp(t, 9.0))
    c.text(gauge_x(0.652), gy - 112, "0.65 where it was built (TCGA, US)", 22, BLUE,
           False, "mm", a * ramp(t, 10.6))
    sweep2 = ease((t - 12.0) / 2.0)
    c.circle(gauge_x(0.5 + (0.5385 - 0.5) * sweep2), gy, 15, ORANGE, a * ramp(t, 12.0))
    c.text(gx1, gy + 108, "0.54 on a sealed cohort from another country (CGGA)",
           22, ORANGE, False, "la", a * ramp(t, 13.6))

    caption(c, "A survival model is useful only if it ranks patients correctly in people it "
               "has never seen. It was built on one cohort and tested once on a sealed one.",
            a * window(t, 1.0, 14.5))
    caption(c, "On the new cohort the model was barely better than a coin flip. So was the "
               "one published 2024 model that could be re-run at all. All three thresholds "
               "were missed.", a * window(t, 14.5, total))
    chip(c, 1040, 612, "Ranking (C-index): 0.54, needed 0.65", "FAIL", a * ramp(t, 15.2))
    chip(c, 1040, 686, "Calibration (Brier): 0.26, needed 0.25 or less", "FAIL",
         a * ramp(t, 16.0))
    chip(c, 1040, 760, "Versus the 2024 model: -0.009, needed +0.03", "FAIL",
         a * ramp(t, 16.8))


def scene_t3(c: Canvas, t: float, total: float) -> None:
    a = window(t, 0, total)
    header(c, 3, "Test 3: checking the simulation",
           "Physical version: tumours grown and measured over weeks; labelled cells tracked "
           "as they move", a)
    # Left: a tumour growing, with its volume measured.
    growth = ease(t / 9.0)
    c.text(430, 300, "Tumour growth", 28, INK, True, "mm", a)
    holo_blob(c, 300, 520, 40 + 70 * growth, t * 0.6, a)
    ax1, ax2, ay1, ay2 = 500, 860, 640, 380
    c.line((ax1, ay1), (ax2, ay1), MUTED, 2, a)
    c.line((ax1, ay1), (ax1, ay2), MUTED, 2, a)
    c.text((ax1 + ax2) / 2, ay1 + 14, "weeks", 22, MUTED, False, "ma", a)
    c.text(ax1 - 12, ay2 - 8, "volume", 22, MUTED, False, "rs", a)
    points = []
    for k in range(9):
        u = k / 8
        if u > growth + 0.01:
            break
        px = ax1 + 30 + 310 * u
        py = ay1 - 20 - 220 * (math.exp(2.2 * u) - 1) / (math.exp(2.2) - 1)
        points.append((px, py))
        c.circle(px, py, 8, ORANGE, a)
    c.polyline(points, ORANGE, 3, a * 0.7)

    # Right: cells leaving an injection site and reaching the tumour.
    c.text(1380, 300, "Cell migration", 28, INK, True, "mm", a)
    tx, ty, sx, sy = 1620, 480, 1120, 600
    holo_blob(c, tx, ty, 70, t * 0.5, a)
    c.circle(sx, sy, 10, INK, a, width=2)
    c.text(sx, sy + 36, "injection site", 22, MUTED, False, "mm", a)
    rng = np.random.default_rng(11)
    for k in range(30):
        delay = 1.0 + 0.15 * k
        reach = rng.uniform(0.35, 1.0)
        progress = ease((t - delay) / 6.5) * reach
        if t < delay:
            continue
        bend = rng.uniform(-70, 70)
        ex, ey = tx + rng.uniform(-50, 50), ty + rng.uniform(-50, 50)
        px = sx + (ex - sx) * progress
        py = sy + (ey - sy) * progress - bend * math.sin(math.pi * progress)
        c.circle(px, py, 6, AQUA, a)
    note(c, "Illustration. No laboratory data has been obtained yet.", a, 1000, 724)

    caption(c, "The framework simulates how a tumour grows and how delivered cells spread. "
               "Test 3 checks those simulations against real laboratory measurements.",
            a * window(t, 0.8, 10.0))
    caption(c, "Those measurements belong to other research groups and are being requested. "
               "If none arrive by 8 January 2027, both thresholds are recorded as not evaluable.",
            a * window(t, 10.0, total))
    chip(c, 120, 690, "Tumour growth error: needs 15% or less", "PENDING", a * ramp(t, 10.8))
    chip(c, 120, 764, "Cell migration match: needs r of 0.65 or more", "PENDING",
         a * ramp(t, 11.6))


def _landscape(c: Canvas, x0: int, y0: int, size: int, a: float):
    c.rect(x0, y0, x0 + size, y0 + size, PANEL, a, radius=16)
    px, py = x0 + 0.58 * size, y0 + 0.40 * size
    for k, radius in enumerate((0.36, 0.28, 0.20, 0.13, 0.06)):
        c.ellipse(px, py, radius * size, radius * size * 0.8, AQUA, a * (0.10 + 0.07 * k),
                  base=mix(PANEL, a))
    return px, py


def scene_t4(c: Canvas, t: float, total: float) -> None:
    a = window(t, 0, total)
    header(c, 4, "Test 4: choosing the plan",
           "Physical version: deciding which cell, what it carries, how much, where and when", a)
    choices = [("Carrier cell", "3 types"), ("What it carries", "virus, prodrug enzyme, CAR, "
                                                              "or a pair"),
               ("Dose", "1 to 50 million cells"), ("Injection sites", "1 to 8"),
               ("Schedule", "once, or split in 2 or 3")]
    part1 = window(t, 0.5, 9.5)
    for k, (name, options) in enumerate(choices):
        aa = a * part1 * ramp(t, 0.8 + 0.5 * k)
        y = 300 + 96 * k
        c.rect(120, y, 1100, y + 76, PANEL, aa, radius=14)
        base = mix(PANEL, aa)
        c.text(150, y + 38, name, 30, INK, True, "lm", aa, base=base)
        c.text(470, y + 38, options, 28, MUTED, False, "lm", aa, base=base)
    c.text(1500, 480, "240 combinations\nplus a continuous dose", 36, AQUA, False, "mm",
           a * part1 * ramp(t, 4.0))
    c.text(1500, 610, "for every patient", 30, MUTED, False, "mm", a * part1 * ramp(t, 4.6))

    # Two ways to search the same landscape, each with the same number of tries.
    part2 = a * window(t, 9.5, total)
    size = 430
    rng = np.random.default_rng(21)
    for index, (label, colour) in enumerate((("Guided search", BLUE), ("Random search", ORANGE))):
        x0, y0 = 150 + 520 * index, 300
        px, py = _landscape(c, x0, y0, size, part2)
        c.text(x0 + size / 2, y0 - 26, label, 28, colour, True, "mm", part2)
        shown = int(max(0, (t - 10.5) * 4))
        best = None
        for k in range(min(shown, 40)):
            if index == 0 and k >= 10:
                shrink = max(0.06, 0.5 * 0.86 ** (k - 10))
                x = px + rng.normal(0, shrink * size * 0.4)
                y = py + rng.normal(0, shrink * size * 0.4)
            else:
                x, y = x0 + rng.uniform(0.06, 0.94) * size, y0 + rng.uniform(0.06, 0.94) * size
            x, y = min(max(x, x0 + 12), x0 + size - 12), min(max(y, y0 + 12), y0 + size - 12)
            distance = math.hypot(x - px, y - py)
            if best is None or distance < best[0]:
                best = (distance, x, y)
            c.circle(x, y, 6, colour, part2, base=mix(PANEL, part2))
        if best and shown > 3:
            c.circle(best[1], best[2], 13, INK, part2, width=3)
    c.text(630, 770, "ring = best plan found so far, in 60 tries each", 22, MUTED, False, "mm",
           part2)
    note(c, "Illustration of the search. The verdicts below are the registered results.",
         part2, 120, 806)

    caption(c, "A plan has five parts. Test 4 asks two things: does a guided search find "
               "better plans than trying at random, and do different patients end up with "
               "different plans?", a * window(t, 0.8, 19.0))
    caption(c, "Guided search won for all 50 patients, by an average of 0.21 months, and "
               "patients did get different plans. Both pass, with caveats recorded before "
               "the result was known.", a * window(t, 19.0, total))
    chip(c, 1180, 380, "Beats random search: 50 of 50", "PASS",
         a * ramp(t, 19.8), 620)
    c.text(1180, 456, "A weak test: this score reads 100% whenever\nguided search wins every "
                      "time.", 22, MUTED, False, "la", a * ramp(t, 20.4))
    chip(c, 1180, 560, "9 distinct plans, bound 5, needed 3", "PASS",
         a * ramp(t, 21.4), 620)
    c.text(1180, 636, "The same count reads 3 to 4 when patients\ndo not differ at all, so the "
                      "margin is small.", 22, MUTED, False, "la", a * ramp(t, 22.0))


def _curve_gain(target_months: float = 0.51):
    grid = np.linspace(0, 24, 241)
    base = np.exp(-0.055 * grid)

    def gain(log_hazard: float) -> float:
        treated = base ** math.exp(log_hazard)
        return float(np.trapezoid(treated - base, grid))

    low, high = -1.0, 0.0
    for _ in range(50):
        mid = 0.5 * (low + high)
        if gain(mid) > target_months:
            low = mid
        else:
            high = mid
    return grid, base, base ** math.exp(0.5 * (low + high))


def scene_t5(c: Canvas, t: float, total: float, gains: np.ndarray) -> None:
    a = window(t, 0, total)
    header(c, 5, "Test 5: end to end",
           "Physical version: would the chosen plan be predicted to add survival time?", a)
    grid, base, treated = _curve_gain(float(gains.mean()))
    x1, x2, y1, y2 = 170, 880, 690, 300
    part1 = a * window(t, 0.5, total)
    c.line((x1, y1), (x2, y1), MUTED, 2, part1)
    c.line((x1, y1), (x1, y2), MUTED, 2, part1)
    c.text((x1 + x2) / 2, y1 + 16, "months after diagnosis (0 to 24)", 22, MUTED, False, "ma",
           part1)
    c.text(x1 - 14, y2 - 10, "share alive", 22, MUTED, False, "ls", part1)

    def to_xy(curve, upto):
        n = max(2, int(len(grid) * upto))
        return [(x1 + (x2 - x1) * grid[k] / 24, y1 - (y1 - y2) * curve[k]) for k in range(n)]

    draw1, draw2 = ease((t - 1.0) / 2.5), ease((t - 4.0) / 2.5)
    if draw2 > 0.99:
        area = to_xy(treated, 1.0) + to_xy(base, 1.0)[::-1]
        c.polygon(area, AQUA, 0.55 * part1 * ramp(t, 6.6))
    c.polyline(to_xy(base, draw1), MUTED, 4, part1)
    if draw2 > 0:
        c.polyline(to_xy(treated, draw2), AQUA, 4, part1)
    for row, (label, colour, at) in enumerate((("standard care", MUTED, 3.0),
                                                ("with the chosen plan", AQUA, 6.0))):
        ly = 600 + 40 * row       # below the curves, where the chart is empty
        c.line((210, ly), (260, ly), colour, 4, part1 * ramp(t, at))
        c.text(274, ly, label, 24, colour, False, "lm", part1 * ramp(t, at))
    c.text(560, 330, f"average predicted gain:\n{gains.mean():.2f} months (about two weeks)",
           28, INK, True, "la", part1 * ramp(t, 7.2))

    # The 218 real predictions, one dot per patient.
    sx1, sx2, sy = 1010, 1800, 640
    part2 = a * window(t, 9.5, total)

    def gx(value: float) -> float:
        return sx1 + (value + 0.2) / 3.5 * (sx2 - sx1)

    c.line((sx1, sy), (sx2, sy), MUTED, 2, part2)
    for value in (0, 1, 2, 3):
        c.line((gx(value), sy), (gx(value), sy + 10), MUTED, 2, part2)
        c.text(gx(value), sy + 18, f"{value}", 22, MUTED, False, "ma", part2)
    c.text((sx1 + sx2) / 2, sy + 56, "predicted gain per patient (months)", 22, MUTED, False,
           "ma", part2)
    c.line((gx(3.0), sy - 300), (gx(3.0), sy), INK, 2, part2)
    c.text(gx(3.0) - 10, sy - 300, "the bar:\n3 months", 22, INK, False, "ra", part2)
    c.line((gx(0.0), sy - 300), (gx(0.0), sy), FAINT, 2, part2)
    rng = np.random.default_rng(5)
    jitter = rng.uniform(20, 260, gains.size)
    order = np.argsort(rng.random(gains.size))
    for rank, k in enumerate(order):
        delay = 10.2 + rank * 0.016
        fall = ease((t - delay) / 0.7)
        if t < delay:
            continue
        y = sy - 330 + (330 - jitter[k]) * fall
        colour = FAIL_C if gains[k] < 0 else BLUE
        c.circle(gx(float(gains[k])), y, 5, colour, part2)
    c.text((sx1 + sx2) / 2, 300, f"All {gains.size} patients of the sealed cohort", 26, MUTED,
           False, "mm", part2)
    note(c, "The dots are the registered predictions. The curves are drawn to the average gain.",
         part2, 1010, 724)

    caption(c, "For each patient the model predicts survival under standard care and under "
               "their chosen plan. The gain is the area between the two curves over 24 months.",
            a * window(t, 1.0, 9.5))
    caption(c, "The bar: at least half of patients gaining 3 months or more, and no more than "
               "10% predicted to do worse.", a * window(t, 9.5, 16.0))
    caption(c, f"No patient reached 3 months. The best was {gains.max():.2f} months. "
               f"{int((gains < 0).sum())} of {gains.size} were predicted to do slightly worse. "
               "The plan said in advance that this test was expected to fail.",
            a * window(t, 16.0, total))
    chip(c, 120, 766, f"3-month gain: 0 of {gains.size} patients, needed half", "FAIL",
         a * ramp(t, 16.8), 820)
    chip(c, 980, 766, f"Safety: {100 * (gains < 0).mean():.0f}% predicted worse, allowed 10%",
         "PASS", a * ramp(t, 17.8), 820)


SCOREBOARD = [
    ("T1", "Cell-state mix", "r 0.95, needed 0.75", "PASS"),
    ("T1", "Tumour subtype", "bound 0.80, needed 0.88", "FAIL"),
    ("T2", "Survival ranking", "0.54, needed 0.65", "FAIL"),
    ("T2", "Calibration", "0.26, needed 0.25 or less", "FAIL"),
    ("T2", "Better than a 2024 model", "-0.009, needed +0.03", "FAIL"),
    ("T3", "Tumour growth", "awaiting laboratory data", "PENDING"),
    ("T3", "Cell migration", "awaiting laboratory data", "PENDING"),
    ("T4", "Beats random search", "50 of 50, a weak test", "PASS"),
    ("T4", "Different plans per patient", "bound 5, needed 3", "PASS"),
    ("T5", "3-month gain for half", "0 of 218 patients", "FAIL"),
    ("T5", "Safety", "4% worse, allowed 10%", "PASS"),
]


def scene_results(c: Canvas, t: float, total: float) -> None:
    a = window(t, 0, total)
    header(c, 6, "All eleven thresholds", "Every one is reported, including the misses", a)
    for k, (test, name, detail, verdict) in enumerate(SCOREBOARD):
        col, row = k % 2, k // 2
        x, y = 120 + 860 * col, 286 + 84 * row
        aa = a * ramp(t, 0.8 + 0.45 * k)
        colour = {"PASS": PASS_C, "FAIL": FAIL_C, "PENDING": PEND_C}[verdict]
        c.rect(x, y, x + 820, y + 70, PANEL, aa, radius=14)
        base = mix(PANEL, aa)
        c.text(x + 24, y + 35, test, 26, AQUA, True, "lm", aa, base=base)
        c.text(x + 84, y + 23, name, 26, INK, True, "lm", aa, base=base)
        c.text(x + 84, y + 51, detail, 21, MUTED, False, "lm", aa, base=base)
        c.rect(x + 664, y + 13, x + 806, y + 57, colour, aa, radius=10)
        c.text(x + 735, y + 35, verdict, 22, (6, 14, 26), True, "mm", aa,
               base=mix(colour, aa))
    caption(c, "Four passed, five failed, two are waiting on data from other groups. "
               "Each threshold was fixed before its data were read.",
            a * window(t, 6.5, total), 884)


def scene_meaning(c: Canvas, t: float, total: float) -> None:
    a = window(t, 0, total, 0.9)
    c.text(W / 2, 190, "What this does and does not show", 60, INK, True, "mm", a)
    points = [
        "These are predictions of a computer model, not measurements of benefit in patients.",
        "The survival model did not carry over to a new cohort, which limits everything "
        "built on it.",
        "At the effect sizes the animal studies support, the modelled therapy does not reach "
        "the 3-month goal.",
        "The framework did run end to end, searched better than chance, and chose different "
        "plans for different patients.",
    ]
    for k, s in enumerate(points):
        aa = a * ramp(t, 1.0 + 2.2 * k, 0.8)
        y = 300 + 118 * k
        c.circle(210, y + 22, 8, AQUA, aa)
        c.text(250, y, s, 34, INK, False, "la", aa, max_width=1460)
    aa = a * ramp(t, 10.5, 1.0)
    c.text(W / 2, 830, "Registered on the Open Science Framework before the tests were run",
           30, MUTED, False, "mm", aa)
    c.text(W / 2, 884, "doi.org/10.17605/OSF.IO/H9YT3", 36, AQUA, True, "mm", aa)
    c.text(W / 2, 950, "Code: github.com/hakeemadeniji/gliostrata      Music synthesised for "
                       "this video", 24, MUTED, False, "mm", aa)


def build_scenes(gains: np.ndarray) -> list[tuple[str, float, object]]:
    return [
        ("title", 7.0, scene_title),
        ("question", 25.0, scene_question),
        ("t1", 27.0, scene_t1),
        ("t2", 27.0, scene_t2),
        ("t3", 20.0, scene_t3),
        ("t4", 32.0, scene_t4),
        ("t5", 28.0, lambda c, t, total: scene_t5(c, t, total, gains)),
        ("results", 17.0, scene_results),
        ("meaning", 18.0, scene_meaning),
    ]


# --- generated assets: background, brain, scan slices ---------------------------------------

def _smooth_noise(shape: tuple[int, int], cell: int, rng: np.random.Generator) -> np.ndarray:
    h, w = shape
    coarse = rng.random((h // cell + 3, w // cell + 3)).astype(np.float32)
    fine = cv2.resize(coarse, (w, h), interpolation=cv2.INTER_CUBIC)
    return cv2.GaussianBlur(fine, (0, 0), cell * 0.35)


def _closed_curve(points: list[tuple[float, float]], n: int = 720) -> np.ndarray:
    from scipy.interpolate import splev, splprep

    pts = np.asarray([*points, points[0]], dtype=float)
    tck, _ = splprep([pts[:, 0], pts[:, 1]], s=0, per=True)
    x, y = splev(np.linspace(0, 1, n, endpoint=False), tck)
    return np.column_stack([x, y])


def _ramp_colour(tone: np.ndarray, stops: list[tuple[float, tuple[int, int, int]]]) -> np.ndarray:
    xs = [s for s, _ in stops]
    return np.stack([np.interp(tone, xs, [c[k] for _, c in stops]) for k in range(3)],
                    axis=-1).astype(np.float32)


def _glow(image: np.ndarray, *sigmas_and_gains: tuple[float, float]) -> np.ndarray:
    out = image.copy()
    for sigma, gain in sigmas_and_gains:
        out += gain * cv2.GaussianBlur(image, (0, 0), sigma)
    return np.clip(out, 0, 255).astype(np.uint8)


def build_background() -> np.ndarray:
    yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
    r = np.hypot((xx - W / 2) / (W / 2), (yy - H / 2) / (H / 2))
    image = np.zeros((H, W, 3), np.float32) + np.array(BG, np.float32)
    image += (np.clip(1 - r, 0, 1) ** 1.6)[..., None] * np.array((5, 16, 30), np.float32)
    grid = np.zeros((H, W), np.float32)
    grid[:, ::60] = 1.0
    grid[::60, :] = 1.0
    image += grid[..., None] * np.array((6, 15, 22), np.float32)
    return np.clip(image, 0, 255).astype(np.uint8)


def build_screen() -> np.ndarray:
    """Per-pixel multiplier: faint scanlines and a vignette."""
    yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
    r = np.hypot((xx - W / 2) / (W / 2), (yy - H / 2) / (H / 2))
    vignette = 1.0 - 0.28 * np.clip(r - 0.55, 0, 1) ** 1.5
    lines = np.ones((H, 1), np.float32)
    lines[::3] = 0.90
    return (vignette * lines)[..., None].astype(np.float32)


def build_brain(seed: int = 7) -> np.ndarray:
    """A lateral view of a brain as glowing line work: folded contours inside a cerebrum
    outline, a striated cerebellum, a brainstem and a few inner arcs. Entirely generated."""
    width, height = BRAIN_SIZE
    rng = np.random.default_rng(seed)
    scale = np.array([width, height], dtype=float)
    cerebrum = _closed_curve([
        (0.06, 0.50), (0.09, 0.34), (0.19, 0.19), (0.34, 0.09), (0.52, 0.06), (0.70, 0.09),
        (0.85, 0.20), (0.94, 0.36), (0.95, 0.52), (0.89, 0.63), (0.76, 0.66), (0.63, 0.68),
        (0.54, 0.78), (0.40, 0.83), (0.28, 0.77), (0.25, 0.66), (0.16, 0.63), (0.09, 0.59),
    ]) * scale
    mask = np.zeros((height, width), np.uint8)
    cv2.fillPoly(mask, [np.round(cerebrum).astype(np.int32)], 255)

    # Folds: the zero crossings of a banded smooth field wind like sulci.
    field = (_smooth_noise((height, width), 52, rng)
             + 0.55 * _smooth_noise((height, width), 24, rng))
    band = np.sin(2 * np.pi * field * 3.1)
    lines = np.zeros((height, width), np.float32)
    for level, weight, thickness in ((0.0, 1.0, 2), (0.7, 0.32, 1), (-0.7, 0.32, 1)):
        binary = cv2.bitwise_and(((band > level) * 255).astype(np.uint8), mask)
        contours, _ = cv2.findContours(binary, cv2.RETR_LIST, cv2.CHAIN_APPROX_NONE)
        layer = np.zeros((height, width), np.uint8)
        cv2.drawContours(layer, contours, -1, 255, thickness, cv2.LINE_AA)
        lines = np.maximum(lines, layer.astype(np.float32) / 255.0 * weight)
    outline = np.zeros((height, width), np.uint8)
    cv2.polylines(outline, [np.round(cerebrum).astype(np.int32)], True, 255, 2, cv2.LINE_AA)
    lines = np.maximum(lines, outline.astype(np.float32) / 255.0)

    # Colour runs from red and amber at the core to green and cyan at the surface.
    yy, xx = np.mgrid[0:height, 0:width].astype(np.float32)
    radial = np.hypot((xx - 0.52 * width) / (0.46 * width), (yy - 0.50 * height) / (0.44 * height))
    tone = np.clip(0.72 * radial + 0.55 * (_smooth_noise((height, width), 110, rng) - 0.5), 0, 1)
    colour = _ramp_colour(tone, [(0.0, (255, 70, 96)), (0.34, (255, 170, 84)),
                                 (0.60, (70, 255, 176)), (1.0, (56, 214, 255))])
    image = lines[..., None] * colour

    # The cerebellum: its own region, striated.
    cb_centre, cb_axes = (0.745 * width, 0.775 * height), (0.150 * width, 0.105 * height)
    cb_mask = np.zeros((height, width), np.uint8)
    cv2.ellipse(cb_mask, (int(cb_centre[0]), int(cb_centre[1])),
                (int(cb_axes[0]), int(cb_axes[1])), -12, 0, 360, 255, -1)
    image[cb_mask > 0] *= 0.12
    folia = np.zeros((height, width), np.uint8)
    for k in range(17):
        v = -0.95 + 1.9 * k / 16
        xs = np.linspace(-1, 1, 60)
        pts = np.column_stack([cb_centre[0] + cb_axes[0] * xs,
                               cb_centre[1] + cb_axes[1] * (v + 0.30 * (1 - xs ** 2) * (0.4 - v))])
        cv2.polylines(folia, [np.round(pts).astype(np.int32)], False, 255, 1, cv2.LINE_AA)
    folia = cv2.bitwise_and(folia, cb_mask)
    cv2.ellipse(folia, (int(cb_centre[0]), int(cb_centre[1])),
                (int(cb_axes[0]), int(cb_axes[1])), -12, 0, 360, 255, 2, cv2.LINE_AA)
    image += (folia.astype(np.float32) / 255.0)[..., None] * np.array((255, 104, 132), np.float32)

    # The brainstem, and inner arcs seen through the surface.
    extra = np.zeros((height, width, 3), np.float32)
    for k in range(6):
        offset = (k - 2.5) * 0.011
        pts = np.array([(0.585 + offset, 0.70), (0.600 + offset, 0.80), (0.622 + offset, 0.90),
                        (0.640 + offset, 0.985)]) * scale
        layer = np.zeros((height, width), np.uint8)
        cv2.polylines(layer, [np.round(pts).astype(np.int32)], False, 255, 1, cv2.LINE_AA)
        extra += (layer.astype(np.float32) / 255.0)[..., None] * np.array((255, 150, 96))
    for points, tint, thickness in (
            ([(0.30, 0.52), (0.42, 0.36), (0.58, 0.33), (0.72, 0.42), (0.74, 0.54)],
             (255, 190, 214), 2),
            ([(0.34, 0.56), (0.45, 0.43), (0.58, 0.40), (0.68, 0.47), (0.69, 0.56)],
             (255, 150, 190), 1),
            ([(0.17, 0.62), (0.32, 0.60), (0.48, 0.55), (0.62, 0.47), (0.74, 0.44)],
             (236, 255, 255), 2)):
        from scipy.interpolate import splev, splprep

        pts = np.asarray(points, dtype=float)
        tck, _ = splprep([pts[:, 0], pts[:, 1]], s=0, k=3)
        x, y = splev(np.linspace(0, 1, 140), tck)
        layer = np.zeros((height, width), np.uint8)
        cv2.polylines(layer, [np.round(np.column_stack([x, y]) * scale).astype(np.int32)],
                      False, 255, thickness, cv2.LINE_AA)
        extra += (layer.astype(np.float32) / 255.0)[..., None] * np.array(tint, np.float32) * 0.8
    image += extra
    return _glow(image * 0.92, (3.0, 0.55), (10.0, 0.38), (26.0, 0.22))


def build_slice(seed: int, tint: tuple[int, int, int], size: tuple[int, int] = (150, 146)
                ) -> np.ndarray:
    """An axial slice in the style of a scan: folded tissue, ventricles, a bright rim."""
    w, h = size
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:h, 0:w].astype(np.float32)
    ex, ey = (xx - w / 2) / (w * 0.40), (yy - h / 2) / (h * 0.45)
    r = np.hypot(ex, ey)
    field = _smooth_noise((h, w), 15, rng) + 0.5 * _smooth_noise((h, w), 7, rng)
    folds = 0.5 + 0.5 * np.sin(2 * np.pi * field * 3.6)
    folds = 0.5 * (folds + folds[:, ::-1])            # roughly symmetric, as anatomy is
    tissue = np.where(r < 1.0, 0.10 + 0.62 * folds ** 1.6 * (0.45 + 0.55 * np.clip(r, 0, 1)), 0.0)
    ventricles = np.exp(-(((np.abs(ex) - 0.17) / 0.10) ** 2 + ((ey + 0.04) / 0.30) ** 2))
    tissue *= 1.0 - 0.92 * ventricles
    tissue *= 1.0 - 0.55 * np.exp(-(ex / 0.035) ** 2) * (np.abs(ey) > 0.18)
    rim = np.exp(-((r - 1.07) / 0.04) ** 2)
    image = (tissue[..., None] * np.array(tint, np.float32)
             + rim[..., None] * np.array((190, 232, 255), np.float32) * 0.6)
    return _glow(image, (2.0, 0.3), (7.0, 0.18))


def build_assets() -> None:
    ASSETS["background"] = build_background()
    ASSETS["screen"] = build_screen()
    ASSETS["brain"] = build_brain()
    for index, tint in enumerate(((84, 176, 255), (120, 214, 255), (255, 128, 96))):
        ASSETS[f"slice{index}"] = build_slice(30 + index, tint)


def hud(c: Canvas, seconds: float) -> None:
    """The display's own frame: corner brackets and two small readouts."""
    for x, y, dx, dy in ((40, 30, 1, 1), (W - 40, 30, -1, 1), (40, H - 30, 1, -1),
                         (W - 40, H - 30, -1, -1)):
        c.line((x, y), (x + 52 * dx, y), AQUA, 2, 0.75)
        c.line((x, y), (x, y + 52 * dy), AQUA, 2, 0.75)
    c.text(120, H - 44, "GLIOSTRATA  //  PRE-REGISTERED  //  DOI 10.17605/OSF.IO/H9YT3", 16,
           MUTED, "mono", "la", 0.8)
    c.text(W - 120, H - 44, f"MODEL OUTPUT  //  NO PATIENT TREATED  //  T+{int(seconds):03d}s",
           16, MUTED, "mono", "ra", 0.8)


# --- music ------------------------------------------------------------------------------------

def synthesise_music(seconds: float, path: Path, rate: int = 44100) -> None:
    """A slow ambient pad over four chords with a soft arpeggio. Generated, so unlicensed."""
    n = int(seconds * rate)
    t = np.arange(n) / rate
    left, right = np.zeros(n), np.zeros(n)
    # A minor, F major, C major, G major: root, third, fifth (Hz), eight seconds a chord.
    chords = [(110.00, 130.81, 164.81), (87.31, 110.00, 130.81),
              (130.81, 164.81, 196.00), (98.00, 123.47, 146.83)]
    bar = 8.0
    rng = np.random.default_rng(2)
    for index in range(int(seconds / bar) + 1):
        start = index * bar
        chord = chords[index % len(chords)]
        local = t - start
        active = (local >= -1.0) & (local < bar + 2.0)
        envelope = np.clip((local + 1.0) / 3.0, 0, 1) * np.clip((bar + 2.0 - local) / 3.0, 0, 1)
        envelope = np.where(active, envelope, 0.0)
        for note_hz in chord:
            for octave, gain in ((1, 0.20), (2, 0.14), (4, 0.05)):
                f = note_hz * octave
                left += gain * envelope * np.sin(2 * math.pi * f * 0.9985 * t)
                right += gain * envelope * np.sin(2 * math.pi * f * 1.0015 * t + 0.4)
        sub = 0.16 * envelope * np.sin(2 * math.pi * chord[0] * 0.5 * t)
        left += sub
        right += sub
        # A soft plucked note each second, wandering over the chord an octave or two up.
        for beat in range(int(bar)):
            onset = start + beat + 0.5
            if onset >= seconds - 1:
                continue
            f = chord[int(rng.integers(0, 3))] * (4 if rng.random() < 0.6 else 8)
            k0 = int(onset * rate)
            length = min(n - k0, int(2.4 * rate))
            tt = np.arange(length) / rate
            pluck = 0.10 * np.exp(-2.2 * tt) * np.sin(2 * math.pi * f * tt) * np.clip(tt / 0.02,
                                                                                    0, 1)
            pan = rng.uniform(0.25, 0.75)
            left[k0:k0 + length] += pluck * (1 - pan)
            right[k0:k0 + length] += pluck * pan
    master = np.clip(t / 3.0, 0, 1) * np.clip((seconds - t) / 5.0, 0, 1)
    stereo = np.column_stack([left, right]) * master[:, None]
    stereo = 0.5 * stereo / np.abs(stereo).max()
    path.parent.mkdir(parents=True, exist_ok=True)
    with wave.open(str(path), "wb") as handle:
        handle.setnchannels(2)
        handle.setsampwidth(2)
        handle.setframerate(rate)
        handle.writeframes((stereo * 32767).astype("<i2").tobytes())


# --- render -----------------------------------------------------------------------------------

def load_gains() -> np.ndarray:
    if not RESULT.exists():
        raise SystemExit(f"{RESULT} not found: the T5 scene plots the registered predictions")
    rows = json.loads(RESULT.read_text(encoding="utf-8"))["t5_per_patient"]
    return np.array([row["gain_months"] for row in rows], dtype=float)


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--preview", action="store_true",
                        help="write one PNG per scene (near its end) and stop")
    parser.add_argument("--out", type=Path, default=OUT_DIR / "gliostrata_explainer.mp4")
    args = parser.parse_args(argv)

    scenes = build_scenes(load_gains())
    build_assets()
    canvas = Canvas()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    if args.preview:
        for name, seconds, draw in scenes:
            for label, at in (("mid", 0.45), ("end", 0.9)):
                canvas.clear()
                hud(canvas, seconds * at)
                draw(canvas, seconds * at, seconds)
                frame = np.frombuffer(canvas.render(), dtype=np.uint8).reshape(H, W, 3)
                Image.fromarray(frame).save(OUT_DIR / f"preview_{name}_{label}.png")
        print(f"previews written to {OUT_DIR}/")
        return

    total = sum(seconds for _, seconds, _ in scenes)
    music = OUT_DIR / "gliostrata_explainer_music.wav"
    synthesise_music(total, music)
    silent = OUT_DIR / "gliostrata_explainer_silent.mp4"
    encoder = subprocess.Popen(
        ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
         "-s", f"{W}x{H}", "-r", str(FPS), "-i", "-", "-c:v", "libx264", "-preset", "medium",
         "-crf", "18", "-pix_fmt", "yuv420p", str(silent)], stdin=subprocess.PIPE)
    done = 0
    for name, seconds, draw in scenes:
        frames = int(round(seconds * FPS))
        for k in range(frames):
            canvas.clear()
            hud(canvas, done / FPS + k / FPS)
            draw(canvas, k / FPS, seconds)
            encoder.stdin.write(canvas.render())
        done += frames
        print(f"  {name:9s} {seconds:5.1f} s   ({done / FPS:6.1f} of {total:.1f} s)", flush=True)
    encoder.stdin.close()
    if encoder.wait() != 0:
        raise SystemExit("ffmpeg failed while encoding the video")
    subprocess.run(
        ["ffmpeg", "-y", "-loglevel", "error", "-i", str(silent), "-i", str(music),
         "-c:v", "copy", "-c:a", "aac", "-b:a", "192k", "-shortest", "-movflags",
         "+faststart", str(args.out)], check=True)
    silent.unlink()
    print(f"wrote {args.out} ({total:.0f} s, {W}x{H}, {FPS} fps)")


if __name__ == "__main__":
    main()
