"""Tests of the explainer site: its numbers, its route, its words and its guards."""
import copy
import json
import re

import numpy as np
import pytest

from filament import params, website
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
    assert ('<section id="film" class="solid" hidden>' in (built / "index.html").read_text(encoding="utf-8")) is not there


def test_every_equation_of_the_page_is_read(built):
    """Each equation is drawn as MathML, only in the academic voice, and an unreadable one stops the build."""
    page = (built / "index.html").read_text(encoding="utf-8")
    assert page.count("<math") == len(website.MATHS.findall(PAGE)) > 40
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
                                  ("04-stability", "thm:barrier", "4.4")):
        text = (ROOT / "paper" / "sections" / f"{section}.tex").read_text(encoding="utf-8")
        before = text[:text.index("\\label{" + name + "}")]
        count = len(re.findall(r"\\begin\{(?:theorem|proposition|corollary|definition|remark)\}", before))
        assert f"{section[1]}.{count}" == number and f"Theorem {number}" in PAGE
