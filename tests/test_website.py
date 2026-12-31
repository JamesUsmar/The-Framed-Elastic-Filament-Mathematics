"""Tests of the explainer site: its numbers, its route, its words and its guards."""
import copy
import json
import re
import shutil
import subprocess

import numpy as np
import pytest

from filament import circle, models, params, website
from filament.circle import Coefficients
from filament.paths import ROOT, GuardError

PAGE = (ROOT / "site" / "index.html").read_text(encoding="utf-8")


@pytest.fixture(scope="module")
def recorded():
    """The recorded barrier."""
    return json.loads((ROOT / "results" / "barrier.json").read_text())


@pytest.fixture(scope="module")
def model():
    """The coefficients and lambda of the paper."""
    m = params.model()
    return Coefficients(m["alpha_T"], m["alpha_K"], m["alpha_theta"]), m["lambda"]


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """The site, built once."""
    return website.build(tmp_path_factory.mktemp("site"))


def test_the_route_is_the_recorded_one_and_closes_once(recorded, model):
    """The route climbs to the recorded top, loses its turn at the one state whose arrow is zero, and only there."""
    path = website.route(recorded, *model)
    assert max(one["excess"] for one in path) == pytest.approx(recorded["saddle"]["excess"], abs=1e-6)          # it starts just off the top
    zero = [one for one in path if one["turns"] is None]
    assert len(zero) == 1 and zero[0]["least"] == 0 and zero[0]["s"] > 0
    assert min(np.hypot(zero[0]["re"], zero[0]["im"])) == 0


def test_a_changed_record_stops_the_build(recorded, model):
    """A number of the record that the route does not give stops the build."""
    changed = copy.deepcopy(recorded)
    changed["descent"]["to_lk0"]["excess"][5] += 1e-3
    with pytest.raises(GuardError, match="differs"):
        website.route(changed, *model)


def test_a_wrong_winding_stops_the_build(recorded, model, monkeypatch):
    """A turn that is lost where no arrow is zero stops the build."""
    descent = website.barrier.descent

    def broken(*given, **more):
        """The descent, with the vanishing state moved past two steps of the other side."""
        run = descent(*given, **more)
        run["vanishing"]["arc"] = run["to_lk0"]["arc"][-3]
        return run
    monkeypatch.setattr(website.barrier, "descent", broken)
    with pytest.raises(GuardError, match="winding"):
        website.route(recorded, *model)


def test_typed_numbers_and_unknown_tokens_stop_the_build():
    """The page may print a number only by its name."""
    known = website.numbers()
    assert website.place("<p>It is {{top}}.</p>", known) == f"<p>It is {known['top']}.</p>"
    with pytest.raises(GuardError, match="typed"):
        website.place("<p>It is 5.02.</p>", known)
    with pytest.raises(GuardError, match="do not exist"):
        website.place("<p>{{nothing}}</p>", known)


def test_bounds_are_rounded_away_from_the_claim():
    """The printed bounds are no stronger than the theorem's."""
    b, known = json.loads((ROOT / "results" / "static_barrier.json").read_text())["barrier"], website.numbers()
    assert float(known["lower"]) <= b["lower"] and float(known["upper"]) >= b["upper"]


def test_the_built_page_is_whole(built):
    """No token is left, every file the page asks for is there, and nothing is loaded from another site."""
    page = (built / "index.html").read_text(encoding="utf-8")
    assert "{{" not in page
    for name in re.findall(r'<(?:link|script|img)[^>]*(?:href|src)="(?!data:)([^"]+)"', page):
        assert not name.startswith("http") and (built / name).exists(), name
    for name in ("site.css", "band.js", "story.js"):
        assert "http" not in (built / name).read_text(encoding="utf-8"), name


def test_the_page_keeps_its_boundary():
    """Both voices are given throughout, and the page says it is not a motion and names no law of motion."""
    assert "not a motion in time" in PAGE and "no law of motion" in PAGE
    assert PAGE.count('class="plain"') == PAGE.count('class="academic"')
    assert "Computed" in PAGE


def test_the_film_shows_only_when_it_is_there(built):
    """The film's part of the page is hidden unless all its files are there."""
    there = all((ROOT / "site" / "media" / name).exists() for name in website.MEDIA)
    assert ('<section id="film" class="solid" hidden' in (built / "index.html").read_text(encoding="utf-8")) is not there


def test_another_film_is_refused(tmp_path, monkeypatch):
    """A film that is not the recorded one stops the build, and one that is missing leaves the page without a film."""
    monkeypatch.setattr(website, "SITE", tmp_path)
    (tmp_path / "media").mkdir()
    assert website.films() is False
    for name in website.MEDIA:
        (tmp_path / "media" / name).write_bytes(b"another film")
    with pytest.raises(GuardError, match="is not the film recorded"):
        website.films()


def test_the_words_of_the_film_can_be_read(built):
    """Every shot's words are on the page in both readings, with the paper's numbers, and a page with no place for them is refused."""
    page = (built / "index.html").read_text(encoding="utf-8")
    part = page[page.index('id="film"'):page.index('id="explore"')]
    assert part.count('<p class="plain">') == part.count('<p class="academic">') == 11 and "{{" not in part
    with pytest.raises(GuardError, match="no one place"):
        website.spoken("", website.numbers())


def test_every_equation_of_the_page_is_read(built):
    """Each equation is drawn as MathML, only in the academic voice, and an unreadable one stops the build."""
    page = (built / "index.html").read_text(encoding="utf-8")
    assert page.count("<math") == len(website.MATHS.findall(PAGE)) > 90
    assert not re.search(r"\\\\[(\\[]", re.sub(r"<script.*?</script>", "", page, flags=re.S))
    for line in re.findall(r'<p class="plain">.*?</p>', PAGE):
        assert not website.MATHS.search(line), line
    with pytest.raises(GuardError, match="cannot be read"):
        website.maths(r"\(\nosuchsymbol x\)")


def test_the_terms_of_the_energy_add_up(recorded, model):
    """The four terms are the closed form's on the circle with one turn, and a wrong energy stops the build."""
    one = website.route(recorded, *model)[0]
    c, lam = model
    r, size = one["radius"], np.hypot(one["re"], one["im"]).mean()
    wanted = 2 * np.pi * np.array([c.alpha_T * r, c.alpha_K / r, c.alpha_theta * size ** 2 / r, lam * r / 4 * (size ** 2 - 1) ** 2])
    assert np.allclose(website.terms(one, c, lam), wanted, atol=1e-3)
    with pytest.raises(GuardError, match="add up"):
        website.terms({**one, "excess": one["excess"] + 0.01}, c, lam)


def test_the_page_names_the_paper_s_theorems():
    """The theorems the page names by number are the ones it means, by their place in the paper's sources."""
    for section, name, number in (("03-existence", "thm:existence", "3.1"), ("04-stability", "thm:eckhaus_michell", "4.1"),
                                  ("04-stability", "thm:barrier", "4.4"), ("03-existence", "cor:floors", "3.2"),
                                  ("04-stability", "prop:localmin", "4.5"), ("05-triadic", "prop:cage", "5.1")):
        text = (ROOT / "paper" / "sections" / f"{section}.tex").read_text(encoding="utf-8")
        before = text[:text.index("\\label{" + name + "}")]
        count = len(re.findall(r"\\begin\{(?:theorem|proposition|corollary|definition|remark)\}", before))
        assert f"{section[1]}.{count}" == number and re.search(rf"(Theorem|Corollary|Proposition) {re.escape(number)}\b", PAGE)


def test_a_changed_source_stops_the_stored_shapes(monkeypatch):
    """The stored shapes are made from the files as they stand, and one that has changed since stops the build."""
    website.stored()
    known = models.stamp()
    monkeypatch.setattr(website.models, "stamp", lambda: {**known, "params/model.json": "0"})
    with pytest.raises(GuardError, match="other versions of .*model.json"):
        website.stored()


def test_the_bent_ring_keeps_its_turn():
    """At every step of the bending, writhe and twist, each computed by itself, add to one, and writhe grows from zero."""
    bend = website.stored()["bend"]
    assert max(abs(one["Wr"] + one["Tw"] - 1) for one in bend) < models.LINKED
    assert abs(bend[0]["Wr"]) < 1e-3 and bend[-1]["Wr"] > 0.7


def test_the_nudged_rings_do_what_the_page_says():
    """Bending raises the energy of the ring with one turn and lowers that of the ring with two, by the curvature of the Hessian."""
    c, lam = website._coefficients(), params.model()["lambda"]
    for ring, rises in zip(website.stored()["nudges"], (True, False)):
        states = ring["states"]
        assert ring["passes"] is rises is (circle.michell_margin(c, ring["turns"], lam) > 0)
        assert all((one["change"] > 0) is rises for one in states if one["amount"])
        least = np.linalg.eigvalsh(models.hessian.mode_hessian(models.hessian.Grid(64), c, 2, ring["turns"], lam))[0]
        one = states[len(states) // 2 + 1]
        assert 2 * one["change"] / one["amount"] ** 2 == pytest.approx(least, rel=0.03)


def test_the_descent_is_checked():
    """The descent falls to the loop of Figure 12; one that rises, or ends elsewhere, stops the build."""
    run, end = json.loads(website.DESCENT.read_text()), json.loads((ROOT / "results" / "buckled_shape.json").read_text())
    path = website.descent(run, end, end["alpha_ex"])
    assert path[0]["Wr"] == pytest.approx(0, abs=1e-3) and path[-1]["energy"] == pytest.approx(end["energy"], abs=1e-3)
    risen = copy.deepcopy(run)
    risen["states"][5]["energy"] += 1
    with pytest.raises(GuardError, match="rises"):
        website.descent(risen, end, end["alpha_ex"])
    with pytest.raises(GuardError, match="does not end"):
        website.descent({**run, "states": run["states"][:-10]}, end, end["alpha_ex"])


def test_the_window_of_the_slider_is_the_paper_s():
    """The margins change sign where the paper's window begins and ends, and the slider starts where the ring exists."""
    edges = json.loads((ROOT / "results" / "static_barrier.json").read_text())["window"]
    for one in website.window(website._coefficients()):
        assert (one["arrow"] > 0) == (one["lam"] > edges["lk2_low"]) and (one["bend"] > 0) == (one["lam"] < edges["lk2_high"])
    assert website.SOFTEST > circle.existence_threshold(website._coefficients(), 2)


def test_cited_works_are_links():
    """Each cited work goes to its registered DOI, or to its scan, and one that is not registered stops the build."""
    assert website.cite("[[white1969|White]]") == '<a href="https://doi.org/10.2307/2373348">White</a>'
    assert "rcin.org.pl" in website.cite("[[michell1890|Michell]]")
    with pytest.raises(GuardError, match="not in the register"):
        website.cite("[[nobody1900|Nobody]]")


def test_every_screen_has_its_panel_and_its_place_in_the_contents():
    """The contents name only parts of the page that exist, and every slider and button the script drives is there."""
    for name in re.findall(r'<li><a href="#(\w+)">', PAGE):
        assert f'<section id="{name}"' in PAGE, name
    script = (ROOT / "site" / "story.js").read_text(encoding="utf-8")
    for name in set(re.findall(r"\$\('([\w-]+)'\)|put\('([\w-]+)'|slide\('([\w-]+)'", script)):
        assert f'id="{"".join(name)}"' in PAGE, name


STYLE, STORY = ((ROOT / "site" / name).read_text(encoding="utf-8") for name in ("site.css", "story.js"))


def _too_wide(style: str) -> list[int]:
    """The widths of the window, from 900 pixels up, at which the opening words reach into the loop's part of the stage."""
    words = re.search(r"\.lead \{ --words: min\((\d+)rem, (\d+)vw\)", style)
    left = re.search(r"\.start \{[^}]*padding: \d+px clamp\((\d+)px, (\d+)vw, (\d+)px\)", style)
    middle, share = (float(re.search(rf"{key}: wide \? ([\d.]+)", STORY).group(1)) for key in "xw")          # the loop's part, beside the words
    rem, part = (int(v) for v in words.groups())
    least, edge, most = (int(v) for v in left.groups())
    return [w for w in range(900, 2561) if min(max(least, edge * w / 100), most) + min(16 * rem, part * w / 100) > (0.5 + middle - share / 2) * w + 0.5]


def test_the_loop_is_never_behind_the_opening_words():
    """The opening words end where the loop's part of the stage begins, at every width that sets them side by side."""
    assert _too_wide(STYLE) == []
    assert 1024 in _too_wide(STYLE.replace("min(30rem, 36vw)", "min(30rem, 90vw)"))          # a column as wide as its words want to be
    assert ".lead p, .lead .maths { max-width: var(--words); }" in STYLE


def _fits(folder) -> dict:
    """What does not fit on a built page, as a browser lays it out (``tests/page_fits.js``)."""
    run = subprocess.run(["node", str(ROOT / "tests" / "page_fits.js"), str(folder)], capture_output=True, text=True, timeout=180)
    assert run.returncode == 0, run.stderr
    return json.loads(run.stdout)


@pytest.mark.skipif(not shutil.which("node") or subprocess.run(["node", "-e", "require('playwright')"], capture_output=True).returncode != 0,
                    reason="needs Node with Playwright")
def test_every_equation_fits_and_nothing_lies_over_the_words(built, tmp_path):
    """From a small phone to a large screen no equation is cut off, no button or panel lies over the words, and the panels hold their own. A page without the rules is caught."""
    seen = _fits(built)
    assert seen["equations"] > 40 and [seen[kind] for kind in ("cut", "covered", "behind", "spilt")] == [{}] * 4
    shutil.copytree(built, tmp_path / "site", ignore=shutil.ignore_patterns("*.mp4"))
    style = tmp_path / "site" / "site.css"
    without = re.sub(r"min\(([\d.]+)em, [\d.]+cqi\)", r"\1em", STYLE)
    for rule, old in (("padding-block: 136px 80px", "padding-block: 96px 40px"), ("100% - var(--from) - var(--cards) - var(--side) - 16px", "52vw"), ("#p-nudge dl div { display: grid; }", "")):
        assert without.count(rule) == 1
        without = without.replace(rule, old)
    style.write_text(without, encoding="utf-8")
    seen = _fits(tmp_path / "site")
    assert {"320", "360", "1024"} <= set(seen["cut"]) and "1024x600" in seen["covered"]
    assert {"academic 900", "academic 1024"} <= set(seen["behind"]) and "nudge" in seen["spilt"]["academic 900"]
