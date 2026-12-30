"""Letter a silent clip of shot 8 and give it its two voices.

What it is for: the clips of the site's film. A flat strip under the picture carries the energy along the route, the
number of turns and the words "Computed. A route through shapes, not a motion in time."; the picture above it is the
rendered one, untouched. The same picture is written twice, once with each reading. Under the academic one the strip
names its numbers by the paper's symbols, E - E_0, min |psi| and Lk, in the paper's face for mathematics.

What it reads: the silent clip that ``film/shot08_closing.py clip`` made, that script's shapes (from the paper's
results), and a folder with the spoken lines ``academic-1.wav`` ... ``plain-2.wav``, one for each entry of ``LINES``.
What it writes: ``closing-academic.mp4``, ``closing-plain.mp4`` and ``closing-poster.jpg`` in ``site/media/``.
How it is run: ``python film/finish.py SILENT.mp4 VOICES``. It needs ffmpeg and Nimbus Sans. It renders nothing.

``python film/finish.py voices MODEL VOICES_FILE OUT`` speaks the lines with the open Kokoro model (Apache 2.0), with
the packages ``kokoro-onnx`` and ``misaki`` (the pronouncing dictionary the model was trained on). One synthetic
British male voice reads both: the narrator James chose by ear for his film on multisystem flares, a blend of two of
the model's voices at the same pace. It is not the author's voice.
"""
from __future__ import annotations

import functools
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

import shot08_closing as shot

common, ROOT = shot.common, shot.ROOT
LINES = {                             # for each reading: whole sentences, and the second at which each one begins
    "academic": [("The energy passes its greatest value.", 1.0),
                 ("Just beyond, the field reaches zero, and the turn is gone.", 3.9)],
    "plain": [("The score passes its top.", 1.35),
              ("Just after that, the band closes to a point, and the turn is gone.", 3.3)],
}
VOICE, SPEED = {"bm_lewis": 0.6, "bm_george": 0.4}, 0.88
SENTENCE_PAUSE, CLAUSE_PAUSE = 0.62, 0.28
W, H, STRIP = *shot.SIZE, shot.STRIP
PANEL, LINE, SOFT, INK, BLUE, ORANGE = "#0e1622", "#2b3a4f", "#aebbcb", "#eef2f7", "#5aa2f2", "#f58a55"


MATHS = ROOT / "site" / "vendor" / "latinmodern-math.woff2"


def maths_face(size: int):
    """Latin Modern Math, the face the site draws its equations in, at a size."""
    import io

    from fontTools.ttLib import TTFont
    from PIL import ImageFont
    font, plain = TTFont(MATHS), io.BytesIO()
    font.flavor = None
    font.save(plain)
    return ImageFont.truetype(io.BytesIO(plain.getvalue()), size)


def strip(frame: int, states: list[dict], voice: str = "plain", faces: tuple = ()):
    """The strip under one frame, for one voice, drawn at twice its size and reduced, as an image."""
    from PIL import Image, ImageDraw, ImageFont
    face = common.lettering()
    big, small = ImageFont.truetype(face, 76), ImageFont.truetype(face, 52)
    im = Image.new("RGB", (2 * W, 2 * STRIP), PANEL)
    d = ImageDraw.Draw(im)
    at = [one["frame"] for one in states]
    energy = [one["excess"] for one in states]
    here = float(np.interp(frame, at, energy))
    left, right, floor, top = 120, 1240, 2 * STRIP - 40, 40
    x = lambda f: left + (right - left) * f / shot.LAST                      # noqa: E731
    y = lambda e: floor - (floor - top) * e / (1.08 * max(energy))           # noqa: E731
    d.line([(left, floor), (right, floor)], fill=SOFT, width=3)
    d.line([(x(f), y(e)) for f, e in zip(at, energy)], fill=BLUE, width=8, joint="curve")
    d.line([(x(frame), y(here)), (x(frame), floor)], fill=ORANGE, width=4)
    d.ellipse([x(frame) - 15, y(here) - 15, x(frame) + 15, y(here) + 15], fill=ORANGE)
    turns = "–" if frame == shot.CLOSED else "1" if frame < shot.CLOSED else "0"
    least = abs(float(np.interp(frame, at, [one["least"] for one in states])))
    if voice == "academic":                                  # each label as pieces: the letters, and whether they are a subscript
        shown = [(1340, [("𝐸 − 𝐸", 0), ("0", 1)], f"{here:.2f}"), (1660, [("min |𝜓|", 0)], f"{least:.2f}"), (2020, [("Lk", 0)], turns)]
        for where, pieces, value in shown:
            x0 = where
            for letters, low in pieces:
                d.text((x0, 98 + 14 * low), letters, font=faces[low], fill=SOFT, anchor="ls")
                x0 += d.textlength(letters, font=faces[low])
            d.text((where, 124), value, font=big, fill=INK)
        tag = 2240
    else:
        for where, name, value in ((1360, "Energy", f"{here:.2f}"), (1720, "Turns", turns)):
            d.text((where, 52), name, font=small, fill=SOFT)
            d.text((where, 124), value, font=big, fill=INK)
        tag = 2080
    d.text((tag, 60), "Computed. A route through shapes,", font=small, fill=INK)
    d.text((tag, 136), "not a motion in time.", font=small, fill=INK)
    return im.resize((W, STRIP), Image.LANCZOS)


def lay(folder: Path, voice: str, rate: int = 48000) -> np.ndarray:
    """A reading's sentences, each at its second, in ten seconds of silence. Stops if two would overlap."""
    import soundfile
    out, busy = np.zeros(rate * shot.LAST // shot.RATE), 0
    for k, (_, start) in enumerate(LINES[voice], 1):
        sound, given = soundfile.read(folder / f"{voice}-{k}.wav")
        n = int(len(sound) * rate / given)
        sound = np.interp(np.arange(n) * given / rate, np.arange(len(sound)), sound)
        a = int(start * rate)
        if a < busy or a + n > len(out):
            raise shot.FilmError(f"part {k} of the {voice} voice starts before the last one ends, or runs past the shot")
        out[a:a + n] = sound
        busy = a + n
    return 0.7 * out / max(1e-9, np.abs(out).max())


@functools.cache
def dictionary():
    """The British pronouncing dictionary the speech model was trained on, which marks a word it does not hold."""
    from misaki import en
    return en.G2P(trf=False, british=True, fallback=None, unk="?!")


# Words the dictionary does not hold, in its own alphabet (I = PRICE, W = MOUTH), with a plain respelling of each.
LEXICON = {"Möbius": "mˈɜːbiəs",                     # MUR-bee-us
           "semicontinuity": "sˌɛmikˌɒntɪnjˈuːɪti",   # semi-con-tin-YOO-i-ty
           "minimiser": "mˈɪnɪmˌIzə",                 # MIN-i-my-zer, from the dictionary's "minimise"
           "minimisers": "mˈɪnɪmˌIzəz"}


def sounds_of(words: str) -> str:
    """The phonemes of a line, from the British pronouncing dictionary; stops at a word the dictionary would guess at."""
    marked = re.sub("|".join(sorted(LEXICON, key=len, reverse=True)), lambda m: f"[{m[0]}](/{LEXICON[m[0]]}/)", words)
    said, tokens = dictionary()(marked)
    lost = [one.text for one in tokens if "?!" in (one.phonemes or "?!")]
    if lost:
        raise shot.FilmError(f"no checked pronunciation for {', '.join(lost)}")
    return said


def narrator(model: Path, voices: Path):
    """The speech model, and the narrator's voice as a blend of two of its voices."""
    from kokoro_onnx import Kokoro
    engine = Kokoro(str(model), str(voices))
    return engine, sum(share * engine.get_voice_style(one) for one, share in VOICE.items()).astype(np.float32)


def read_out(engine, style, phonemes: str) -> tuple:
    """The sound of a line and its sample rate, at the narrator's pace and with his pauses."""
    return engine.create(phonemes, voice=style, speed=SPEED, lang="en-gb", is_phonemes=True,
                         sentence_pause=SENTENCE_PAUSE, clause_pause=CLAUSE_PAUSE)


def speak(model: Path, voices: Path, out: Path) -> None:
    """Speak every line in the narrator's voice, a sentence at a time."""
    import soundfile
    said = {(name, k): sounds_of(words) for name, parts in LINES.items() for k, (words, _) in enumerate(parts, 1)}
    engine, style = narrator(model, voices)
    out.mkdir(parents=True, exist_ok=True)
    for (name, k), phonemes in said.items():
        sound, rate = read_out(engine, style, phonemes)
        soundfile.write(out / f"{name}-{k}.wav", sound, rate)
        print(name, k, round(len(sound) / rate, 2))


def finish(silent: Path, folder: Path, media: Path) -> None:
    """Letter the clip and write it with each voice, and a still of the closing for a poster."""
    import soundfile
    states, work = shot.shapes()["states"], ROOT / "build" / "film"
    work.mkdir(parents=True, exist_ok=True)
    media.mkdir(parents=True, exist_ok=True)
    sounds = {}
    for name in LINES:                                               # both readings are laid before anything is written
        sounds[name] = lay(folder, name)
    faces = maths_face(60), maths_face(42)
    for name, sound in sounds.items():
        wav, lettered = work / f"{name}.wav", work / f"lettered-{name}.mp4"
        soundfile.write(wav, sound, 48000)
        pipe = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-i", str(silent), "-f", "rawvideo", "-pix_fmt", "rgb24",
                                 "-s", f"{W}x{STRIP}", "-r", str(shot.RATE), "-i", "-", "-filter_complex",
                                 f"[0:v][1:v]overlay=0:{H - STRIP}", "-c:v", "libx264", "-crf", "19", "-preset", "slow",
                                 "-pix_fmt", "yuv420p", str(lettered)], stdin=subprocess.PIPE)
        for frame in range(1, shot.LAST + 1):
            pipe.stdin.write(strip(frame, states, name, faces).tobytes())
        pipe.stdin.close()
        if pipe.wait():
            raise shot.FilmError("ffmpeg could not letter the clip")
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(lettered), "-i", str(wav), "-c:v", "copy", "-c:a", "aac",
                        "-b:a", "128k", "-movflags", "+faststart", str(media / f"closing-{name}.mp4")], check=True)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-ss", str((shot.CLOSED - 0.5) / shot.RATE), "-i",
                    str(work / "lettered-plain.mp4"), "-frames:v", "1", "-q:v", "3", str(media / "closing-poster.jpg")], check=True)


if __name__ == "__main__":
    if len(sys.argv) == 5 and sys.argv[1] == "voices":
        speak(*map(Path, sys.argv[2:]))
    elif len(sys.argv) == 3:
        finish(Path(sys.argv[1]), Path(sys.argv[2]), ROOT / "site" / "media")
    else:
        raise SystemExit(__doc__)
