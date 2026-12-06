"""Narration and score for the GlioStrata explainer video.

    python scripts/video/make_audio.py             # narrated video beside the silent one
    python scripts/video/make_audio.py --timings   # speak the lines, print how each fits its scene

The narrator is a voice installed on this machine (Windows speech synthesis), so no text is
sent anywhere, with a synthetic-voice treatment on top. The score is original and synthesised
here from oscillators and noise: there is no third-party audio in the file. Scene timings are
read from the page, so narration and music follow the picture if a scene's length changes.

Needs Windows (System.Speech), numpy, scipy and ffmpeg. Run build_video.py first.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import wave
from pathlib import Path

import numpy as np
from scipy.signal import istft, stft

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
OUT = ROOT / "docs" / "video"
WORK = OUT / "build" / "audio"
SR = 48000

NAME_IPA = "ɡlaɪoʊstrɑtə"       # "GLY-oh-STRAH-tuh"; change here if the name is said differently
VOICE = "Microsoft Zira Desktop"
RATE = 1                         # System.Speech rate, -10 to 10

# One entry per scene, in the page's order: seconds after the scene starts, then the line.
# Written for the ear; every claim is one the page also shows.
NARRATION = [
    (1.0, "GlioStrata. A pre-registered study. What the computation was testing, step by "
          "step."),
    (0.8, "Glioblastoma is the most common malignant tumor that starts in the adult brain. "
          "Some stem cells travel toward tumors, so engineered ones could carry a therapy "
          "there. Could a computer choose that plan, patient by patient? Five registered "
          "tests check each step."),
    (0.8, "Test one. Read the tumor. A tissue sample is taken, and its active genes are "
          "measured. From that readout alone, the software must name the tumor's subtype, "
          "and its mix of cell states. The cell state mix passed. The subtype call failed."),
    (0.8, "Test two. Predict survival. From age, sex and treatment, the model judges who is "
          "at higher risk. It was built on one cohort, and tested once on a sealed cohort "
          "from another country. There, it did little better than a coin flip. All three "
          "thresholds failed."),
    (0.8, "Test three. Check the simulation. Simulated tumor growth and cell migration must "
          "match laboratory measurements. That data has not been obtained yet, so both "
          "thresholds are pending."),
    (0.8, "Test four. Choose the plan. Which cell, what it carries, the dose, the injection "
          "sites, and the schedule. A guided search must beat random search, and patients "
          "must end up with different plans. Both thresholds passed, though the search test "
          "is a weak one."),
    (0.8, "Test five. Would the plan add survival time? For each sealed patient, the model "
          "predicts survival with standard care, and with the chosen plan. The bar was three "
          "more months for half the patients. The average predicted gain was about two "
          "weeks. That threshold failed. The safety threshold passed."),
    (0.8, "Four thresholds passed. Five failed. Two are waiting on data. Every threshold was "
          "fixed before its data were read, and every result is reported, including the "
          "misses."),
    (0.8, "These are predictions of a computer model, not measurements in patients. The "
          "survival model did not carry over to a new cohort, and that limits everything "
          "built on it. The framework did run end to end. And a registered plan makes a "
          "failed test as informative as a passed one."),
    (0.8, "GlioStrata. A computer model. No patient was treated. Registration and code are "
          "linked below."),
]

SPEAK_PS1 = r"""
param([string]$Json, [string]$Voice, [int]$Rate)
Add-Type -AssemblyName System.Speech
$lines = Get-Content -Raw -Encoding UTF8 $Json | ConvertFrom-Json
$bits = [System.Speech.AudioFormat.AudioBitsPerSample]::Sixteen
$mono = [System.Speech.AudioFormat.AudioChannel]::Mono
$fmt = New-Object System.Speech.AudioFormat.SpeechAudioFormatInfo(48000, $bits, $mono)
$culture = [System.Globalization.CultureInfo]'en-US'
foreach ($line in $lines) {
  $s = New-Object System.Speech.Synthesis.SpeechSynthesizer
  $s.SelectVoice($Voice)
  $s.Rate = $Rate
  $s.SetOutputToWaveFile($line.file, $fmt)
  $b = New-Object System.Speech.Synthesis.PromptBuilder($culture)
  foreach ($p in $line.parts) {
    if ($p.ipa) { $b.AppendTextWithPronunciation($p.text, $p.ipa) } else { $b.AppendText($p.text) }
  }
  $s.Speak($b)
  $s.Dispose()
}
"""


# ------------------------------------------------------------------------------- timings
def scenes() -> list[tuple[str, float, float]]:
    """(key, start, length) of every scene, from the page itself."""
    page = (HERE / "gliostrata-signal.html").read_text(encoding="utf-8")
    found = re.findall(r'\{k:"([^"]+)",d:(\d+(?:\.\d+)?)', page)
    if len(found) != len(NARRATION):
        raise SystemExit(f"the page has {len(found)} scenes and the narration {len(NARRATION)}")
    out, start = [], 0.0
    for key, length in found:
        out.append((key, start, float(length)))
        start += float(length)
    return out


# ------------------------------------------------------------------------------- wav i/o
def read_wav(path: Path) -> np.ndarray:
    with wave.open(str(path), "rb") as wf:
        if wf.getframerate() != SR or wf.getsampwidth() != 2:
            raise SystemExit(f"{path.name}: expected 16-bit {SR} Hz")
        data = np.frombuffer(wf.readframes(wf.getnframes()), "<i2").astype(np.float64) / 32768
        return data.reshape(-1, wf.getnchannels()).mean(axis=1)


def write_wav(path: Path, stereo: np.ndarray) -> None:
    with wave.open(str(path), "wb") as wf:
        wf.setnchannels(2)
        wf.setsampwidth(2)
        wf.setframerate(SR)
        wf.writeframes((np.clip(stereo, -1, 1) * 32767).astype("<i2").tobytes())


def rms(x: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.square(x)) + 1e-20))


def db(x: float) -> float:
    return 20 * np.log10(max(x, 1e-9))


# ------------------------------------------------------------------------------- filters
def _spec(x: np.ndarray, shape) -> np.ndarray:
    return np.fft.irfft(np.fft.rfft(x) * shape(np.fft.rfftfreq(len(x), 1 / SR)), len(x))


def lp(x, fc, order=2):
    return _spec(x, lambda f: 1 / np.sqrt(1 + (f / fc) ** (2 * order)))


def hp(x, fc, order=2):
    return _spec(x, lambda f: 1 / np.sqrt(1 + (fc / np.maximum(f, 1e-6)) ** (2 * order)))


def bp(x, lo, hi):
    return hp(lp(x, hi), lo)


def convolve(x: np.ndarray, h: np.ndarray) -> np.ndarray:
    m = len(x) + len(h) - 1
    size = 1 << (m - 1).bit_length()
    return np.fft.irfft(np.fft.rfft(x, size) * np.fft.rfft(h, size), size)[:len(x)]


def impulse(seed: int, seconds: float, decay: float, top: float) -> np.ndarray:
    n = int(seconds * SR)
    r = np.random.default_rng(seed).standard_normal(n) * np.exp(-np.arange(n) / SR / decay)
    r = lp(r, top)
    return r / np.sqrt(np.sum(r ** 2))


# ------------------------------------------------------------------------------- narrator
def speak(texts: list[str], rate: int, tag: str = "line") -> list[np.ndarray]:
    """Synthesise every line with the installed voice; returns trimmed mono clips."""
    WORK.mkdir(parents=True, exist_ok=True)
    lines = []
    for i, text in enumerate(texts):
        parts = []
        for k, piece in enumerate(text.split("GlioStrata")):
            if k:
                parts.append({"text": "GlioStrata", "ipa": NAME_IPA})
            if piece:
                parts.append({"text": piece})
        lines.append({"file": str(WORK / f"{tag}_{i:02d}.wav"), "parts": parts})
    (WORK / "lines.json").write_text(json.dumps(lines, ensure_ascii=False), encoding="utf-8")
    (WORK / "speak.ps1").write_text(SPEAK_PS1, encoding="ascii")
    subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
                    str(WORK / "speak.ps1"), str(WORK / "lines.json"), VOICE, str(rate)],
                   check=True)
    clips = []
    for line in lines:
        x = read_wav(Path(line["file"]))
        loud = np.flatnonzero(np.abs(x) > 0.004)
        if loud.size == 0:
            raise SystemExit(f"{Path(line['file']).name} is silent")
        clips.append(x[max(0, loud[0] - 480):loud[-1] + 2400])
    return clips


def synthetic_voice(x: np.ndarray, amount: float) -> np.ndarray:
    """A machine timbre over the speech, with the words left intact.

    A copy with every frame's phase removed has one fixed pitch (G3, in the score's key);
    `amount` of it is laid under the natural voice. A short swept delay then gives the
    slightly metallic doubling.
    """
    hop = 245                                   # 48000 / 245 = 195.9 Hz, G3
    frame = 4 * hop
    _, _, spectrum = stft(x, SR, window="hann", nperseg=frame, noverlap=frame - hop)
    centred = np.abs(spectrum) * ((-1.0) ** np.arange(spectrum.shape[0]))[:, None]
    _, flat = istft(centred, SR, window="hann", nperseg=frame, noverlap=frame - hop)
    flat = np.resize(flat, len(x)) if len(flat) >= len(x) else np.pad(flat, (0, len(x) - len(flat)))
    flat *= rms(x) / rms(flat)
    y = (1 - amount) * x + amount * flat
    t = np.arange(len(y)) / SR
    delay = (0.0042 + 0.0012 * np.sin(2 * np.pi * 0.31 * t)) * SR
    doubled = np.interp(np.arange(len(y)) - delay, np.arange(len(y)), y, left=0.0)
    y = y + 0.28 * doubled
    y = bp(y, 140, 8200)
    return np.tanh(1.4 * y / (np.max(np.abs(y)) + 1e-9)) / np.tanh(1.4)


def narration_bus(clips, layout, total: int, amount: float) -> tuple[np.ndarray, list[dict]]:
    """The narrator on a stereo bus, each line placed in its scene; and how each one fits."""
    report, placed = [], []
    for clip, (offset, _), (key, start, length) in zip(clips, NARRATION, layout):
        seconds = len(clip) / SR
        spare = length - offset - seconds
        report.append({"scene": key, "starts": round(start + offset, 2),
                       "speech_s": round(seconds, 2), "scene_s": length,
                       "spare_s": round(spare, 2)})
        placed.append((start + offset, clip))
    return voice_bus(placed, total, amount), report


def voice_bus(placed, total: int, amount: float) -> np.ndarray:
    """The narrator on a stereo bus: each clip at its time, treated, levelled, in a small room."""
    dry = np.zeros(total)
    for start, clip in placed:
        i = int(start * SR)
        voiced = synthetic_voice(clip, amount)
        n = min(len(voiced), total - i)
        dry[i:i + n] += voiced[:n]
    active = np.abs(dry) > 0.01
    dry *= 10 ** (-19 / 20) / rms(dry[active])
    echo = np.zeros(total)
    shift = int(0.085 * SR)
    echo[shift:] = dry[:-shift] * 0.13
    room_l = convolve(dry, impulse(31, 0.9, 0.22, 5200)) * 0.10
    room_r = convolve(dry, impulse(32, 0.9, 0.22, 5200)) * 0.10
    return np.stack([dry + echo * 0.6 + room_l, dry + echo + room_r], 1)


# ------------------------------------------------------------------------------- score
def mf(m: float) -> float:
    return 440.0 * 2 ** ((m - 69) / 12)


def euclid(hits: int, steps: int, turn: int = 0) -> list[int]:
    pattern = [(i * hits) % steps < hits for i in range(steps)]
    return [int(pattern[(i + turn) % steps]) for i in range(steps)]


VOWELS = {"a": ((800, 1150, 2900), (1.0, 0.5, 0.25)), "o": ((450, 800, 2830), (1.0, 0.45, 0.2)),
          "e": ((400, 1600, 2700), (1.0, 0.4, 0.3)), "i": ((350, 2000, 2800), (1.0, 0.3, 0.3))}


def plink(m, tau, level):
    """A glass note: a sine with two quick overtones."""
    seconds = min(6.0, tau * 7)
    tt = np.arange(int(seconds * SR)) / SR
    f = mf(m)
    tone = (np.sin(2 * np.pi * f * tt) + 0.30 * np.sin(4 * np.pi * f * tt) * np.exp(-tt / 0.03)
            + 0.10 * np.sin(2 * np.pi * 3.01 * f * tt) * np.exp(-tt / 0.02))
    return (tone * np.minimum(tt / 0.002, 1) * np.exp(-tt / tau)
            * np.clip((seconds - tt) / 0.02, 0, 1) * level)


def syllable(m, vowel, seconds, level):
    """A clipped, voice-like note: a buzz through three vowel resonances."""
    tt = np.arange(int(seconds * SR)) / SR
    f = mf(m) * (1 + 0.004 * np.sin(2 * np.pi * 5.5 * tt))
    phase = np.cumsum(f) / SR
    source = sum(np.sin(2 * np.pi * h * phase) / h for h in range(1, 28))
    centres, weights = VOWELS[vowel]
    shaped = _spec(source, lambda fr: sum(
        w * np.exp(-0.5 * ((fr - c) / (60 + 0.06 * c)) ** 2) for c, w in zip(centres, weights)))
    env = np.minimum(tt / 0.006, 1) * np.minimum((seconds - tt) / 0.03, 1)
    return shaped / (np.max(np.abs(shaped)) + 1e-9) * env * level


def score(layout, duration: float) -> np.ndarray:
    """An original electronic score: interlocking panned plinks, clipped voice-like syllables,
    a tight syncopated kit and soft pads, in E minor at 120 beats a minute, so that every
    whole second of the picture falls on a beat. Sections follow the scenes."""
    n_total = int(duration * SR)
    t = np.arange(n_total) / SR
    rng = np.random.default_rng(11)
    beat, step, bar = 0.5, 0.125, 2.0
    starts = [s for _, s, _ in layout]
    s_question, s_t1, s_t2, s_t3, s_t4, s_t5, s_results, s_meaning, s_outro = starts[1:]
    left, right = np.zeros(n_total), np.zeros(n_total)
    send_l, send_r = np.zeros(n_total), np.zeros(n_total)

    def add(sig, start, pan=0.0, send=0.0):
        i = int(round(start * SR))
        if i < 0:
            sig, i = sig[-i:], 0
        n = min(len(sig), n_total - i)
        if n <= 0:
            return
        gl, gr = np.cos((pan + 1) * np.pi / 4), np.sin((pan + 1) * np.pi / 4)
        left[i:i + n] += sig[:n] * gl
        right[i:i + n] += sig[:n] * gr
        if send:
            send_l[i:i + n] += sig[:n] * gl * send
            send_r[i:i + n] += sig[:n] * gr * send

    def curve(points, at):
        return float(np.interp(at, [p[0] for p in points], [p[1] for p in points]))

    # Em9 - Cmaj9 - Am7(add11) - Bm7, two bars each.
    chords = [([52, 55, 59, 62, 66], 40), ([48, 52, 55, 59, 62], 36),
              ([52, 55, 57, 60, 62], 45), ([54, 57, 59, 62, 66], 35)]

    def chord_at(time):
        return chords[0] if time >= s_outro else chords[int(time // (2 * bar)) % 4]

    grooves = [(s_t1, s_t3), (s_t4, s_results)]          # where the full kit plays

    def in_groove(time):
        return any(a <= time < b for a, b in grooves)

    # ---- pads: soft, and cut into sixteenths while the simulation test waits on data ----
    pad_l, pad_r = np.zeros(n_total), np.zeros(n_total)
    segment = 2 * bar
    for k, s in enumerate(np.arange(0, duration, segment)):
        notes = chord_at(s)[0]
        a0, a1 = s - 0.5, min(s + segment + 1.2, duration)
        i0, i1 = max(0, int(a0 * SR)), min(n_total, int(a1 * SR))
        tt = t[i0:i1]
        env = np.clip((tt - a0) / 0.8, 0, 1) * np.clip((a1 - tt) / 1.2, 0, 1)
        env = np.sin(env * np.pi / 2) ** 2
        for m in notes:
            for cents, gl, gr in ((-6, 0.8, 0.35), (0, 0.6, 0.6), (6, 0.35, 0.8)):
                phase = mf(m) * 2 ** (cents / 1200) * tt + rng.random()
                saw = 2 * (phase % 1) - 1
                pad_l[i0:i1] += saw * env * gl
                pad_r[i0:i1] += saw * env * gr
    pad_level = np.interp(t, [0, 3, 8, s_t1, s_t3, s_t4, s_results, s_outro, duration - 2.5,
                              duration], [0, 0.8, 0.9, 0.7, 1.0, 0.7, 1.0, 1.05, 0.9, 0])
    bright = np.interp(t, [0, 8, s_t1, s_t3, s_t4, s_t5, s_results, duration],
                       [0.05, 0.2, 0.4, 0.25, 0.55, 0.7, 0.3, 0.25])
    gate = np.ones(n_total)
    slices = [1, 0, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 1, 0]
    for j, s in enumerate(np.arange(s_t3, s_t4 - bar, step)):
        if not slices[j % 16]:
            i = int(s * SR)
            gate[i:i + int(step * SR)] = 0.18
    gate = lp(gate, 60)
    for bus, pad in ((0, pad_l), (1, pad_r)):
        shaped = (lp(pad, 600) * (1 - bright) + lp(pad, 2400) * bright) * pad_level * gate * 0.024
        if bus == 0:
            left += shaped
            send_l += shaped * 0.6
        else:
            right += shaped
            send_r += shaped * 0.6

    # ---- plinks: two interlocking lines, one hard left and one hard right ----
    plink_level = [(0, 0), (2, 0.5), (8, 0.8), (s_t1, 1.0), (s_t3, 0.75), (s_t4, 1.0),
                   (s_results, 0.6), (s_meaning, 0.8), (s_outro, 0.7), (duration, 0.5)]
    for j, s in enumerate(np.arange(2.0, duration - 1.0, step)):
        section = int(np.searchsorted(starts, s, side="right"))
        sparse = s < s_question or s_results <= s < s_meaning or s >= s_outro
        hits_l, hits_r = (3, 4) if sparse else ((5, 7) if section % 2 else (7, 5))
        pat_l = euclid(hits_l, 16, section)
        pat_r = euclid(hits_r, 16, 3 + 2 * section)
        tones = sorted(chord_at(s)[0])
        level = curve(plink_level, s) * 0.066
        k = j % 16
        if pat_l[k]:
            m = tones[(j // 2 + section) % 5] + 24
            add(plink(m, 0.10 if k % 4 else 0.16, level * (1.0 if k % 4 == 0 else 0.75)),
                s, -0.85, send=0.35)
        if pat_r[k]:
            m = tones[(3 * j + section) % 5] + (12 if (j // 4) % 3 else 24)
            add(plink(m, 0.09 if k % 4 else 0.14, level * (0.9 if k % 4 == 2 else 0.7)),
                s, 0.85, send=0.35)

    # ---- voice-like syllables: a clipped call and answer on the off-beats ----
    call = [(2, "a", 0), (5, "o", 2), (11, "e", 1), (14, "a", 3), (18, "i", 4), (22, "o", 2)]
    syllable_level = [(0, 0), (3.5, 0), (4, 0.9), (8, 0.5), (s_t1, 0.6), (s_t3, 0.0),
                      (s_t4 - 0.1, 0.0), (s_t4, 0.75), (s_results, 0.0), (s_meaning, 0.35),
                      (s_outro, 0.8), (duration, 0.6)]
    for phrase, s in enumerate(np.arange(4.0, duration - 2.0, 2 * bar)):
        for which, (at, vowel, degree) in enumerate(call):
            when = s + at * step
            level = curve(syllable_level, when) * 0.034
            if level <= 0 or when > duration - 1.5:
                continue
            tones = sorted(chord_at(when)[0])
            m = tones[(degree + phrase) % 5] + 12
            add(syllable(m, vowel, 0.11 if which % 2 else 0.17, level), when,
                -0.55 if which % 2 else 0.55, send=0.5)

    # ---- bass: round, syncopated ----
    bass_bars = ([0, 3, 10], [0, 6, 10, 13])
    for b, s in enumerate(np.arange(0, duration, bar)):
        full = in_groove(s) or s_meaning <= s < s_outro
        light = 16 <= s < s_t1
        if s_results <= s < s_meaning or (s_t3 <= s < s_t4):
            steps, hold = [0], 1.6
        elif full or light:
            steps, hold = bass_bars[b % 2], 0.30
        else:
            continue
        for k in steps:
            when = s + k * step
            f = mf(chord_at(when)[1])
            n = int((hold + 0.1) * SR)
            tt = np.arange(n) / SR
            tone = np.tanh(1.5 * (np.sin(2 * np.pi * f * tt) + 0.42 * np.sin(4 * np.pi * f * tt)
                                  + 0.16 * np.sin(6 * np.pi * f * tt)))
            tone *= np.minimum(tt / 0.004, 1) * (0.5 + 0.5 * np.exp(-tt / 0.14))
            tone *= np.clip((hold + 0.1 - tt) / 0.08, 0, 1)
            add(tone * (0.085 if full else 0.06), when)

    # ---- kit: kick, rim, hats, and a stuttered fill every fourth bar ----
    hats = euclid(11, 16, 2)
    for b, s in enumerate(np.arange(0, duration, bar)):
        full = in_groove(s)
        soft = s_meaning <= s < s_outro
        if full or soft:
            for k in ([0, 6, 10] if b % 2 == 0 else [0, 6, 11]):
                n = int(0.36 * SR)
                tt = np.arange(n) / SR
                phase = 2 * np.pi * np.cumsum(54 + 95 * np.exp(-tt / 0.028)) / SR
                thump = np.sin(phase) * np.exp(-tt / 0.15)
                add(thump * (0.23 if full else 0.14) * (1.0 if k == 0 else 0.8), s + k * step)
        if full:
            for k in (4, 12):
                n = int(0.12 * SR)
                tt = np.arange(n) / SR
                rim = (bp(rng.standard_normal(n), 1400, 6500) * np.exp(-tt / 0.022)
                       + 0.5 * np.sin(2 * np.pi * 1720 * tt) * np.exp(-tt / 0.012))
                add(rim * 0.090, s + k * step, 0.1, send=0.3)
        if full or 16 <= s < s_t1:
            for k in range(16):
                if not hats[k]:
                    continue
                n = int(0.05 * SR)
                tt = np.arange(n) / SR
                hat = hp(rng.standard_normal(n), 7500) * np.exp(-tt / (0.016 if k % 4 == 2 else 0.007))
                add(hat * (0.068 if k % 4 == 2 else 0.042) * (1.0 if full else 0.6), s + k * step,
                    0.45 if k % 2 else -0.45, send=0.1)
        if full and b % 4 == 3:
            for k in range(8):
                when = s + bar - beat + k * step / 2
                n = int(0.03 * SR)
                tt = np.arange(n) / SR
                blip = np.sign(np.sin(2 * np.pi * (900 + 260 * k) * tt)) * np.exp(-tt / 0.012)
                add(lp(blip, 6000) * 0.020, when, -0.7 if k % 2 else 0.7, send=0.25)

    # ---- scene changes: a breath in, a glass chord on the cut ----
    for cut in starts[1:]:
        n = int(0.7 * SR)
        tt = np.arange(n) / SR
        breath = bp(rng.standard_normal(n), 800, 6000)
        breath *= np.where(tt < 0.5, (tt / 0.5) ** 2, np.exp(-(tt - 0.5) / 0.07)) * 0.055
        add(breath, cut - 0.5, 0.0, send=0.4)
        for which, m in enumerate(sorted(chord_at(cut)[0])[1:4]):
            add(plink(m + 24, 0.5, 0.030), cut + 0.012 * which, (-0.6, 0.0, 0.6)[which], send=0.8)

    # ---- opening sweep and the closing chord ----
    n = int(2.0 * SR)
    tt = np.arange(n) / SR
    add(np.sin(2 * np.pi * np.cumsum(32 + 45 * tt / 2.0) / SR) * np.sin(np.pi * tt / 2.0) * 0.14, 0.2)
    for which, m in enumerate((64, 71, 74, 78, 83)):
        add(plink(m, 1.4, 0.034), s_outro + 0.02 * which, (-0.7, -0.3, 0.0, 0.3, 0.7)[which],
            send=0.9)

    left += convolve(send_l, impulse(21, 3.0, 0.85, 5000)) * 0.55
    right += convolve(send_r, impulse(22, 3.0, 0.85, 5000)) * 0.55
    fade = np.interp(t, [0, 0.05, duration - 2.5, duration], [0, 1, 1, 0])
    mix = np.stack([hp(left * fade, 28), hp(right * fade, 28)], 1)
    mix = np.tanh(mix * 1.1) / np.tanh(1.1)
    return mix * 0.89 / np.max(np.abs(mix))


# ------------------------------------------------------------------------------- mix
def duck_under(voice: np.ndarray, depth_db: float) -> np.ndarray:
    """A gain curve that lowers the score while the narrator is speaking."""
    level = lp(np.abs(voice).max(axis=1), 4.0, order=1)
    level = np.clip(level / (0.25 * np.percentile(level, 95) + 1e-9), 0, 1)
    return 10 ** (-depth_db * level / 20)


def loudness(path: Path) -> dict:
    done = subprocess.run(["ffmpeg", "-hide_banner", "-nostats", "-i", str(path), "-af",
                           "loudnorm=I=-14:TP=-1.5:LRA=11:print_format=json", "-f", "null", "-"],
                          capture_output=True, text=True, check=True)
    return json.loads(done.stderr[done.stderr.rindex("{"):done.stderr.rindex("}") + 1])


def mix_and_mux(voice, music, music_level: float, duck_db: float, video: Path, out: Path,
                tag: str) -> None:
    """Duck the score under the narrator, level the mix to about -14 LUFS, and add it to the
    picture as a new file."""
    bed = music * music_level * duck_under(voice, duck_db)[:, None]
    mix = voice + bed
    speaking = np.abs(voice).max(axis=1) > 0.01
    print(f"  voice {db(rms(voice[speaking])):.1f} dBFS while speaking; score under it "
          f"{db(rms(bed[speaking])):.1f} dBFS, between lines {db(rms(bed[~speaking])):.1f} dBFS")
    mix = mix / max(1.0, np.max(np.abs(mix)) / 0.98)
    write_wav(WORK / f"{tag}_raw.wav", mix)
    gain = 10 ** ((-14.0 - float(loudness(WORK / f"{tag}_raw.wav")["input_i"])) / 20)
    final = np.tanh(mix * gain)
    final *= min(1.0, 0.84 / np.max(np.abs(final)))
    write_wav(WORK / f"{tag}.wav", final)
    write_wav(WORK / f"{tag}_score.wav", music)
    write_wav(WORK / f"{tag}_narration.wav", voice / max(1.0, np.max(np.abs(voice))))
    after = loudness(WORK / f"{tag}.wav")
    print(f"  loudness {after['input_i']} LUFS, true peak {after['input_tp']} dBTP")
    subprocess.run(["ffmpeg", "-hide_banner", "-loglevel", "error", "-y", "-i", str(video),
                    "-i", str(WORK / f"{tag}.wav"), "-map", "0:v:0", "-map", "1:a:0", "-c:v", "copy",
                    "-c:a", "aac", "-b:a", "256k", "-shortest", "-movflags", "+faststart",
                    str(out)], check=True)
    print("wrote", out)


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--timings", action="store_true", help="speak and report the fit only")
    parser.add_argument("--rate", type=int, default=RATE, help="speech rate, -10 to 10")
    parser.add_argument("--robot", type=float, default=0.38,
                        help="how much of the fixed-pitch machine voice to lay in, 0 to 1")
    parser.add_argument("--music", type=float, default=0.42, help="score level against the voice")
    parser.add_argument("--video", type=Path, default=OUT / "gliostrata_explainer.mp4")
    parser.add_argument("--out", type=Path, default=OUT / "gliostrata_explainer_narrated.mp4")
    args = parser.parse_args(argv)

    layout = scenes()
    duration = sum(length for _, _, length in layout)
    total = int(duration * SR)
    clips = speak([text for _, text in NARRATION], args.rate)
    voice, report = narration_bus(clips, layout, total, args.robot)
    for row in report:
        print(f"  {row['scene']:<14} at {row['starts']:>6.2f}s  speech {row['speech_s']:>5.2f}s "
              f"of {row['scene_s']:>4.0f}s  spare {row['spare_s']:>5.2f}s")
    short = [row["scene"] for row in report if row["spare_s"] < 0.6]
    if short:
        raise SystemExit("narration runs past its scene in: " + ", ".join(short)
                         + ". Shorten the line or raise --rate.")
    if args.timings:
        return
    if not args.video.exists():
        raise SystemExit(f"{args.video} is missing; run build_video.py first")

    mix_and_mux(voice, score(layout, duration), args.music, 7.0, args.video, args.out, "mix")


if __name__ == "__main__":
    main()
