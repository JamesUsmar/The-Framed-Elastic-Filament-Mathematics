"""Letter the rendered shots and join them into the film, once for each reading.

What it is for: the two films of the explainer site, which share every picture. A flat strip under the picture carries what
the shot shows in numbers, the mathematics under the academic reading, and whether the shot is a schematic or computed.
Two shots are lettered in the picture itself, on its empty black: the counts inside the three rings, and the last title.

What it reads: frames from ``film/render.py``, the numbers of ``film/shots.py``, the equations and labels of
``film/narration.json``, and the spoken shots that ``film/narration.py time`` made.
What it writes, and how it is run (it needs ffmpeg, LaTeX and Nimbus Sans, and renders nothing in Blender):

* ``python film/letter.py pack FRAMES OUT [NUMBER ...]`` joins the frames of every shot, or of those named, into silent clips, ``OUT/shotNN.mp4``, so that they can
  travel, and ``python film/letter.py unpack OUT FRAMES`` takes them apart again.
* ``python film/letter.py shot FRAMES OUT NUMBER ...`` letters shots into ``OUT/NN-READING.mp4``, without sound. Several may
  run side by side.
* ``python film/letter.py join OUT SPOKEN`` joins them with each reading into ``OUT/film-academic.mp4`` and ``OUT/film-plain.mp4``.

Guards: a clip packed or unpacked with a frame missing; a frame that is missing at the start of a shot; an equation LaTeX cannot set or that does not fit its room; words
that do not fit theirs; and a joined film whose length is not that of its soundtrack.
"""
from __future__ import annotations

import functools
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

import finish
import shots

FilmError, narration, common = shots.FilmError, shots.narration, shots.closing.common
W, H, STRIP, RATE = *shots.SIZE, shots.STRIP, shots.RATE
PANEL, SOFT, INK, BLUE, ORANGE, TRACK = finish.PANEL, finish.SOFT, finish.INK, finish.BLUE, finish.ORANGE, "#27364a"
COSTS = ["Being long", "Bending", "Arrows that change", "Arrows of the wrong length", "Getting too close"]
FADE, OPEN, CLOSE = 9, 20, 40            # frames in which a shot comes and goes, the film opens, and the film ends
LEFT, MIDDLE, TAG, END = 60, 670, 1580, 1870                  # where the strip's three parts begin, and where it ends
MATHS = 3.5                              # pixels of the picture for a point of LaTeX: the equations' size


@functools.cache
def face(size: int):
    """Nimbus Sans at a size, for a strip drawn at twice its size."""
    return ImageFont.truetype(common.lettering(), 2 * size)


@functools.cache
def equation(source: str, room: int) -> Image.Image:
    """An equation set by LaTeX, as a mask at twice the strip's size. Stops if it cannot be set or does not fit the room."""
    with tempfile.TemporaryDirectory() as made:
        Path(made, "e.tex").write_text("\\documentclass[10pt,border=1pt]{standalone}\\usepackage{amsmath}\\begin{document}$\\displaystyle "
                                       + source + "$\\end{document}", encoding="utf-8")
        run = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "e.tex"], cwd=made, capture_output=True, text=True)
        if run.returncode:
            raise FilmError(f"LaTeX cannot set {source}: {run.stdout[-300:]}")
        subprocess.run(["pdftoppm", "-gray", "-r", str(round(72 * 2 * MATHS)), "-singlefile", "e.pdf", "e"], cwd=made, check=True)
        drawn = Image.open(Path(made, "e.pgm")).convert("L").point(lambda v: 255 - v)
    if drawn.height > 2 * (STRIP - 16):
        drawn = drawn.resize((drawn.width * 2 * (STRIP - 16) // drawn.height, 2 * (STRIP - 16)), Image.LANCZOS)
    if drawn.width > 2 * room:                                        # a long one is made smaller, but stays readable
        share = 2 * room / drawn.width
        if share < 0.7:
            raise FilmError(f"the equation is too long for its room: {source}")
        drawn = drawn.resize((2 * room, int(drawn.height * share)), Image.LANCZOS)
    return drawn


class Strip:
    """The strip under one frame, drawn at twice its size."""

    def __init__(self):
        """An empty strip."""
        self.im = Image.new("RGB", (2 * W, 2 * STRIP), PANEL)
        self.d = ImageDraw.Draw(self.im)

    def words(self, x: float, y: float, text: str, size: int = 26, fill: str = INK, end: float = END, anchor: str = "ls") -> None:
        """Words with their baseline at a height; stops if they would pass ``end``."""
        if anchor[0] == "l" and x + self.d.textlength(text, font=face(size)) / 2 > end:
            raise FilmError(f"the words do not fit the strip: {text}")
        self.d.text((2 * x, 2 * y), text, font=face(size), fill=fill, anchor=anchor)

    def value(self, x: float, name: str, value: str, end: float = END) -> None:
        """A number under its name."""
        self.words(x, 48, name, fill=SOFT, end=end)
        self.words(x, 102, value, size=38, end=end)

    def symbol(self, x: float, name: str, value: str) -> None:
        """A number under its symbol."""
        mask = equation(name, 200)
        self.im.paste(SOFT, (int(2 * x), 2 * 50 - mask.height + 12), mask)
        self.words(x, 102, value, size=38)

    def maths(self, source: str, start: float, end: float, shown: float = 1.0) -> None:
        """An equation in the middle of its room, faded in as far as ``shown``."""
        mask = equation(source, int(end - start))
        mask = mask.point(lambda v: int(v * shown)) if shown < 1 else mask
        self.im.paste(INK, (int(start + end) - mask.width // 2, STRIP - mask.height // 2), mask)

    def curve(self, line: list[tuple[float, float]], x: float, y: float, end: float = 610) -> None:
        """A curve in the left part, with a dot at a place on it."""
        xs, ys = np.array(line, dtype=float).T
        low, high = min(0.0, ys.min()) if ys.min() < 5 else ys.min(), max(ys.max(), 0.0)
        across = lambda v: 2 * (LEFT + (end - LEFT) * (v - xs[0]) / (xs[-1] - xs[0]))                    # noqa: E731
        up = lambda v: 2 * (112 - 84 * (v - low) / (high - low))                                        # noqa: E731
        zero = up(0.0) if low <= 0 else 2 * 116
        self.d.line([(2 * LEFT, zero), (2 * end, zero)], fill=SOFT, width=3)
        self.d.line([(across(a), up(b)) for a, b in line], fill=BLUE, width=8, joint="curve")
        self.d.ellipse([across(x) - 15, up(y) - 15, across(x) + 15, up(y) + 15], fill=ORANGE)


def signed(value: float) -> str:
    """A change of energy with its sign, and nought when it is nought."""
    return "0" if abs(value) < 5e-5 else f"{'+' if value > 0 else '−'}{abs(value):.4f}"


def tag(kind: str, one: shots.Shot, frame: int) -> str:
    """Whether the picture is a schematic or computed at a frame."""
    if "then" in kind:
        kind = kind.split(", then ")[frame >= one.extra["cut"]]
    return kind.capitalize() + "."


def strip(one: shots.Shot, frame: int, reading: str) -> Image.Image:
    """The strip of a shot at a frame under one reading, at its own size."""
    text, s, now = narration.shots()[one.number - 1], Strip(), one.shown(frame)
    academic = reading == "academic"
    source = shots.website.place(text["maths"], shots.website.numbers()) if academic else ""
    kind, k, middle = tag(text["label"], one, frame), one.number, MIDDLE
    route = k == 8 or (k == 7 and "steps" in now)
    if k == 1:
        cut = LEFT + 550 * now["twist"]
        s.d.rectangle([2 * LEFT, 140, 2 * cut, 200], fill=BLUE)
        s.d.rectangle([2 * cut, 140, 2 * (LEFT + 550), 200], fill=ORANGE)
        crossing = round(now["writhe"], 2)
        s.words(LEFT, 52, f"Twisting {1 - crossing:.2f}")
        s.words(LEFT + 550, 52, f"Crossing over {crossing:.2f}", anchor="rs")
    elif k == 3:
        middle, end = 440, 420 if academic else 1100
        wide = (end - LEFT - 4 * 10) / 5
        for j, full in enumerate(now["filled"]):
            x = LEFT + j * (wide + 10)
            s.d.rectangle([2 * x, 140, 2 * (x + wide), 200], fill=TRACK)
            if full > 0:
                s.d.rectangle([2 * x, 140, 2 * (x + wide * full), 200], fill=ORANGE)
        s.words(LEFT, 52, text["screen"] if now["now"] is None else COSTS[now["now"]])
    elif k in (6, 7) and "curve" in now:
        s.curve(now["curve"], now["at"], now["change"])
        s.value(MIDDLE, "Change in energy", signed(now["change"]))
        middle = 920
    elif k == 7:
        s.curve(list(enumerate(now["steps"])), now["place"] * (len(now["steps"]) - 1), now["energy"], end=560)
        writhe = round(now["writhe"], 2)
        if academic:
            for x, name, value in ((610, "F_C", now["energy"]), (740, "\\mathrm{Wr}", writhe), (850, "\\mathrm{Tw}", 2 - writhe)):
                s.symbol(x, name, f"{value:.2f}")
        else:
            for x, name, value in ((610, "Energy", now["energy"]), (750, "Crossing over", writhe), (960, "Twisting", 2 - writhe)):
                s.value(x, name, f"{value:.2f}")
        middle = 960
    elif k == 8:
        s.curve(now["line"], frame, now["energy"], end=620)
        turns, bounds = "–" if now["turns"] is None else str(now["turns"]), now["bounds"]
        if bounds < 0.5 and academic:
            for x, name, value in ((670, "E-E_0", f"{now['energy']:.2f}"), (830, "\\min|\\psi|", f"{now['least']:.2f}"), (1010, "\\mathrm{Lk}", turns)):
                s.symbol(x, name, value)
        elif bounds < 0.5:
            s.value(680, "Energy above no turn", f"{now['energy']:.2f}", end=960)
            s.value(980, "Turns", turns)
        elif not academic:
            known = shots.website.numbers()
            s.value(680, "Smallest possible climb", f"between {known['lower']} and {known['upper']}", end=1120)
    else:
        s.words(LEFT, 82, text["screen"], size=36, end=MIDDLE - 10)
    begin = 1130 if k == 8 else 1410 if route else TAG
    if academic and k != 8 and not (k == 9 and frame >= one.extra["cut"]):        # the equation is about the strands, not the ring
        parts = source.split(",\\qquad") if k == 7 else [source]
        s.maths(parts[-1] if route else parts[0].replace("\\;\\text{ fails}", "\\ \\text{ fails}"), middle, begin - 30)
    elif academic and k == 8 and now["bounds"] >= 0.5:
        s.maths(source, 660, 1100, 2 * now["bounds"] - 1)
    if route:
        s.words(begin, 60, f"{kind} A route through shapes,")
        s.words(begin, 98, "not a motion in time.")
    else:
        s.words(begin, 78, kind)
    return s.im.resize((W, STRIP), Image.LANCZOS)


def over(one: shots.Shot, frame: int, im: Image.Image) -> None:
    """The lettering in the picture itself, on its empty black: the counts, and the last title."""
    now, d = one.shown(frame), ImageDraw.Draw(im)
    grey = lambda full, share: tuple(int(share * int(full[i:i + 2], 16)) for i in (1, 3, 5))            # noqa: E731
    if one.number == 4:
        for k, (centre, share) in enumerate(zip(one.extra["centres"], now["counts"])):
            if share > 0:
                x, y = one.look(frame).seen(centre)[0]
                d.text((x, y), str(k), font=ImageFont.truetype(common.lettering(), 76), fill=grey(INK, share), anchor="mm")
    if one.number == 10 and now["words"] > 0:
        rows, line = [], ""
        big = ImageFont.truetype(common.lettering(), 50)
        for word in one.extra["title"].split():
            if d.textlength(f"{line} {word}", font=big) > 860:
                rows, line = [*rows, line], word
            else:
                line = f"{line} {word}".strip()
        y = 330
        for row in [*rows, line]:
            d.text((shots.WORDS, y), row, font=big, fill=grey(INK, now["words"]))
            y += 66
        for words in (one.extra["author"], one.extra["address"]):
            y += 26
            d.text((shots.WORDS, y), words, font=ImageFont.truetype(common.lettering(), 34), fill=grey(SOFT, now["words"]))
            y += 30


def light(one: shots.Shot, frame: int) -> float:
    """How bright the picture is: a shot comes out of the dark and goes back into it, and so it does where its camera changes."""
    first, last = OPEN if one.number == 1 else FADE, CLOSE if one.number == len(shots.SHOTS) else FADE
    cut = one.extra.get("cut")
    change = 1.0 if cut is None else max(1 - shots.ease(frame, cut - FADE - 1, cut - 1), shots.ease(frame, cut, cut + FADE))
    return shots.ease(frame, 0, first) * (1 - shots.ease(frame, one.frames - last, one.frames)) * change


def picture(one: shots.Shot, frame: int, folder: Path) -> Image.Image:
    """The rendered frame, or the last one before it where every second frame was rendered, with its lettering and its fade."""
    place = folder / f"shot{one.number:02d}"
    found = next((p for p in (place / f"{f:04d}.png" for f in range(frame, max(0, frame - 13), -1)) if p.exists()), None)
    if found is None:
        raise FilmError(f"shot {one.number} has no frame {frame}")
    im = Image.open(found).convert("RGB")
    im = im if im.size == (W, H) else im.resize((W, H), Image.BICUBIC)
    over(one, frame, im)
    share = light(one, frame)
    return im if share >= 1 else im.point(lambda v: int(v * share))


def encoder() -> str:
    """The ffmpeg of the Python environment, or else the machine's."""
    try:
        import imageio_ffmpeg
        return imageio_ffmpeg.get_ffmpeg_exe()
    except ImportError:
        return "ffmpeg"


def due(folder: Path) -> dict[int, list[int]]:
    """The frames each shot has in a folder rendered by ``film/render.py``, by the quality its record names."""
    import render
    step = render.QUALITY[json.loads((folder / "made_from.json").read_text())["quality"]]["step"]
    return {k: list(range(1, row["frames"] + 1, step)) for k, row in enumerate(narration.timeline(), 1)}


def pack(folder: Path, out: Path, numbers: list[int] | None = None) -> None:
    """Every shot's frames as a silent clip of high quality, one picture after another, beside the record of what made them."""
    asked = {k: rows for k, rows in due(folder).items() if not numbers or k in numbers}
    for k, rows in asked.items():
        lost = [f for f in rows if not (folder / f"shot{k:02d}" / f"{f:04d}.png").exists()]
        if lost:
            raise FilmError(f"shot {k} lacks {len(lost)} frames, the first of them {lost[0]}")
    out.mkdir(parents=True, exist_ok=True)
    for k, rows in asked.items():
        with tempfile.TemporaryDirectory() as made:
            listed = Path(made, "rows.txt")
            listed.write_text("".join(f"file '{(folder / f'shot{k:02d}' / f'{f:04d}.png').resolve().as_posix()}'\nduration {1 / RATE}\n" for f in rows))
            subprocess.run([encoder(), "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", str(listed), "-frames:v", str(len(rows)), "-fps_mode",
                            "passthrough", "-c:v", "libx264", "-crf", "16", "-preset", "slow", "-pix_fmt", "yuv420p", str(out / f"shot{k:02d}.mp4")], check=True)
    (out / "made_from.json").write_bytes((folder / "made_from.json").read_bytes())


def unpack(clips: Path, folder: Path) -> None:
    """The frames of the clips that are there, each under its own number."""
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "made_from.json").write_bytes((clips / "made_from.json").read_bytes())
    there = {k: rows for k, rows in due(folder).items() if (clips / f"shot{k:02d}.mp4").exists()}
    if not there:
        raise FilmError(f"{clips.name} holds no clip")
    for k, rows in there.items():
        with tempfile.TemporaryDirectory(dir=folder) as made:
            subprocess.run([encoder(), "-loglevel", "error", "-i", str(clips / f"shot{k:02d}.mp4"), "-fps_mode", "passthrough", str(Path(made, "%05d.png"))], check=True)
            found = sorted(Path(made).glob("*.png"))
            if len(found) != len(rows):
                raise FilmError(f"the clip of shot {k} holds {len(found)} frames in place of {len(rows)}")
            place = folder / f"shot{k:02d}"
            place.mkdir(exist_ok=True)
            for frame, picture_ in zip(rows, found):
                picture_.replace(place / f"{frame:04d}.png")


def shot(folder: Path, out: Path, number: int) -> None:
    """One shot lettered for each reading, without sound."""
    one = shots.shot(number)
    out.mkdir(parents=True, exist_ok=True)
    pipes = {r: subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}", "-r", str(RATE),
                                  "-i", "-", "-c:v", "libx264", "-crf", "18", "-preset", "medium", "-threads", "1", "-pix_fmt", "yuv420p",
                                  str(out / f"{number:02d}-{r}.mp4")], stdin=subprocess.PIPE) for r in narration.READINGS}
    for frame in range(1, one.frames + 1):
        im = picture(one, frame, folder)
        for r, pipe in pipes.items():
            im.paste(strip(one, frame, r), (0, H - STRIP))
            pipe.stdin.write(im.tobytes())
    for pipe in pipes.values():
        pipe.stdin.close()
        if pipe.wait():
            raise FilmError(f"ffmpeg could not write shot {number}")


def join(out: Path, spoken: Path) -> None:
    """The lettered shots end to end, with each reading's soundtrack."""
    for r in narration.READINGS:
        rows, sound = out / f"{r}.txt", out / f"{r}.wav"
        rows.write_text("".join(f"file '{k:02d}-{r}.mp4'\n" for k in range(1, len(shots.SHOTS) + 1)))
        narration.track(spoken, r, sound)
        film = out / f"film-{r}.mp4"
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-i", str(rows), "-i", str(sound), "-c:v", "copy", "-c:a", "aac",
                        "-b:a", "160k", "-movflags", "+faststart", str(film)], check=True)
        lasts = [float(subprocess.run(["ffprobe", "-v", "error", "-select_streams", kind, "-show_entries", "stream=duration", "-of", "csv=p=0", str(film)],
                                      capture_output=True, text=True, check=True).stdout) for kind in ("v:0", "a:0")]
        if abs(lasts[0] - lasts[1]) > 0.1:
            raise FilmError(f"the {r} film lasts {lasts[0]} s and its soundtrack {lasts[1]} s")
        print(film.name, round(lasts[0], 1), "s", flush=True)


if __name__ == "__main__":
    if len(sys.argv) >= 5 and sys.argv[1] == "shot":
        for given in sys.argv[4:]:
            shot(Path(sys.argv[2]), Path(sys.argv[3]), int(given))
    elif len(sys.argv) >= 4 and sys.argv[1] == "pack":
        pack(Path(sys.argv[2]), Path(sys.argv[3]), [int(k) for k in sys.argv[4:]])
    elif len(sys.argv) == 4 and sys.argv[1] == "unpack":
        unpack(Path(sys.argv[2]), Path(sys.argv[3]))
    elif len(sys.argv) == 4 and sys.argv[1] == "join":
        join(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        raise SystemExit(__doc__)
