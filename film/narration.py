"""The film's two readings, shot by shot: their words, the mathematics on the picture, and how long each shot lasts.

What it is for: the one source of the film's narration. The film is rendered once and read twice, so each shot lasts
as long as the longer of its two readings, with a pause before and after it.

What it reads: ``film/narration.json``, which holds the words, and the paper's results through
``filament.website.numbers``: a number is written there as ``{{name}}`` and is never typed.
What it writes, and how it is run: ``python film/narration.py time MODEL VOICES_FILE OUT`` has the narrator of
``film/finish.py`` read every shot into ``OUT`` and writes ``film/narration_times.json``, the seconds each reading takes.
``film/cues.json`` says where in each recording the words begin that go with an event of the picture; ``timeline`` lays both
readings so that an event comes at one moment of the picture for both, and gives each shot its length.
``python film/narration.py track OUT READING FILE.wav`` lays the spoken shots of one reading end to end at the film's
timing. ``python film/narration.py show`` prints the readings with their numbers in place. It renders nothing.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np

import finish
from finish import shot

HERE = Path(__file__).resolve().parent
SOURCE, TIMES, CUES = HERE / "narration.json", HERE / "narration_times.json", HERE / "cues.json"
READINGS = ("academic", "plain")
SENTENCE_GAP, MOST_ADDED = 0.4, 0.9       # a silence this long ends a sentence; the most one is lengthened, in seconds
BEFORE, AFTER = 0.8, 1.2                 # seconds of picture before a reading starts and after it ends
DIGITS = "nought one two three four five six seven eight nine".split()


def shots() -> list[dict]:
    """The shots with the paper's numbers in place. Stops at a typed number, an unknown name or a missing part."""
    known, out = shot.website.numbers(), []
    for one in json.loads(SOURCE.read_text(encoding="utf-8"))["shots"]:
        lost = [part for part in ("title", "screen", "picture", "label", *READINGS) if not one.get(part)]
        if lost:
            raise shot.FilmError(f"the shot {one.get('title')!r} has no {', '.join(lost)}")
        if one["label"] not in ("schematic", "computed", "schematic, then computed"):
            raise shot.FilmError(f"the shot {one['title']!r} does not say whether it is a schematic or computed")
        for reading in READINGS:
            if re.search(r"\d", re.sub(r"\{\{\w+\}\}", "", one[reading])):
                raise shot.FilmError(f"a number is typed in the {reading} reading of {one['title']!r}")
        out.append({**one, **{reading: shot.website.place(one[reading], known) for reading in READINGS}})
    return out


def aloud(words: str) -> str:
    """The words as they are said: a number digit by digit after its point, and the functional's name as two letters."""
    def number(found: re.Match) -> str:
        """One number in words."""
        whole, _, rest = found[0].partition(".")
        if len(whole) != 1:
            raise shot.FilmError(f"no way of saying {found[0]} is given")
        return DIGITS[int(whole)] + (" point " + " ".join(DIGITS[int(d)] for d in rest) if rest else "")
    return re.sub(r"\d+(\.\d+)?", number, words)


def fingerprint() -> str:
    """The hash of the words, by which the stored times know which words they were taken from."""
    return hashlib.sha256(json.dumps([[one[r] for r in READINGS] for one in shots()]).encode()).hexdigest()


def time_them(model: Path, voices: Path, out: Path) -> None:
    """Have every reading spoken, and store how long each takes."""
    import soundfile
    engine, style = finish.narrator(model, voices)
    listed = shots()
    said = [{r: finish.sounds_of(aloud(one[r])) for r in READINGS} for one in listed]        # every word is known first
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for k, (one, sounds) in enumerate(zip(listed, said), 1):
        seconds = {}
        for r in READINGS:
            sound, rate = finish.read_out(engine, style, sounds[r])
            soundfile.write(out / f"{k:02d}-{r}.wav", sound, rate)
            seconds[r] = round(len(sound) / rate, 2)
        rows.append({"title": one["title"], "readings": seconds})
        print(k, rows[-1], flush=True)
    TIMES.write_text(json.dumps({"words": fingerprint(), "voice": finish.VOICE, "speed": finish.SPEED, "shots": rows}, indent=1) + "\n", newline="\n")


def timeline() -> list[dict]:
    """For each shot: its frames, the second of each event of the picture, and the parts of each reading with their starts.

    A part of a reading runs from one cue to the next. An event comes when the longer reading has reached it, and the
    shorter one waits there. Stops if the times or the cues are those of other words, or if cues are out of order.
    """
    times, cued = json.loads(TIMES.read_text()), json.loads(CUES.read_text(encoding="utf-8"))
    if not times["words"] == cued["words"] == fingerprint():
        raise shot.FilmError("the stored times or cues are of other words: run narration.py time again and set the cues")
    out = []
    for row, marks in zip(times["shots"], cued["shots"], strict=True):
        cuts = {r: [0.0, *(one[r] for one in marks["cues"].values()), row["readings"][r]] for r in READINGS}
        if row["title"] != marks["title"] or any(np.diff(c).min() <= 0 for c in cuts.values()):
            raise shot.FilmError(f"the cues of {marks['title']!r} are not in the order of its words")
        at = [BEFORE]
        for k in range(len(marks["cues"]) + 1):
            at.append(at[-1] + max(cuts[r][k + 1] - cuts[r][k] for r in READINGS))
        frames = int(-(-(at[-1] + AFTER) * shot.RATE // 1))
        out.append({"title": row["title"], "frames": frames, "events": dict(zip(marks["cues"], at[1:])), "end": at[-1],
                    "starts": at[:-1], "rooms": np.diff(at).tolist(), "cuts": cuts})
    return out


def breathe(sound: np.ndarray, rate: int, spare: float) -> np.ndarray:
    """A reading with the shot's spare seconds shared out among the silences between its sentences."""
    step = rate // 50
    level = np.sqrt((sound[:len(sound) // step * step].reshape(-1, step) ** 2).mean(axis=1))
    edges = np.flatnonzero(np.diff(np.concatenate([[0], level < 0.0126 * level.max(), [0]]).astype(int))).reshape(-1, 2)
    gaps = [(a + b) // 2 * step for a, b in edges if (b - a) / 50 >= SENTENCE_GAP and a > 0 and b < len(level)]
    if not gaps or spare <= 0:
        return sound
    more = np.zeros(int(min(MOST_ADDED, spare / len(gaps)) * rate))
    pieces = np.split(sound, gaps)
    return np.concatenate([pieces[0], *(part for piece in pieces[1:] for part in (more, piece))])


def track(folder: Path, reading: str, out: Path) -> None:
    """Lay one reading's spoken shots end to end at the film's timing, each part at its event."""
    import soundfile
    parts = []
    for k, row in enumerate(timeline(), 1):
        sound, rate = soundfile.read(folder / f"{k:02d}-{reading}.wav")
        whole, cuts = np.zeros(row["frames"] * rate // shot.RATE), row["cuts"][reading]
        for start, room, a, b in zip(row["starts"], row["rooms"], cuts, cuts[1:]):
            piece = sound[int(a * rate):int(b * rate)]
            piece = breathe(piece, rate, room - len(piece) / rate)
            here = int(start * rate)
            whole[here:here + len(piece)] = piece[:len(whole) - here]
        parts.append(whole)
    whole = np.concatenate(parts)
    soundfile.write(out, 0.7 * whole / np.abs(whole).max(), rate)


if __name__ == "__main__":
    if len(sys.argv) == 5 and sys.argv[1] == "time":
        time_them(*map(Path, sys.argv[2:]))
    elif len(sys.argv) == 5 and sys.argv[1] == "track":
        track(Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4]))
    elif sys.argv[1:] == ["show"]:
        for one in shots():
            print(f"\n{one['title']}\n  {one['academic']}\n  {one['plain']}")
    else:
        raise SystemExit(__doc__)
