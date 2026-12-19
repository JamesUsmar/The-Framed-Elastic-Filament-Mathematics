"""Tests of the repository's own rules: documented code, tables in Markdown, figures and their scripts."""
import ast
import io
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TEXT = {".py", ".json", ".svg", ".tex", ".md", ".txt", ".cff", ".yml", ".yaml", ".toml", ".cfg", ".ini", ".sh",
        ".bib", ".sty", ".cls"}
TEXT_NAMES = {".gitattributes", ".gitignore"}


def test_every_module_function_and_class_is_documented():
    """Every module, function and class of filament/ and figures/ says what it does."""
    missing = []
    for path in list((ROOT / "filament").glob("*.py")) + list((ROOT / "figures").glob("*.py")):
        tree = ast.parse(path.read_text())
        if not ast.get_docstring(tree):
            missing.append(str(path))
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and not ast.get_docstring(node):
                missing.append(f"{path.name}:{node.name}")
    assert missing == []


def test_markdown_tables_are_square():
    """In every Markdown file, each row of a table has as many cells as its heading."""
    bad = []
    for path in ROOT.rglob("*.md"):
        if "source" in path.parts or ".git" in path.parts:
            continue
        lines = path.read_text().splitlines()
        for i, line in enumerate(lines):
            if i and re.match(r"^\|[-: |]+\|$", line):
                width = len(re.split(r"(?<!\\)\|", lines[i - 1])) - 2
                j = i + 1
                while j < len(lines) and lines[j].startswith("|"):
                    if len(re.split(r"(?<!\\)\|", lines[j])) - 2 != width:
                        bad.append(f"{path.name}:{j + 1}")
                    j += 1
    assert bad == []


def test_every_figure_has_its_three_files():
    """Each figure script has its files beside it: PNG, SVG and record, or JPEG, Blender file and record if rendered."""
    from filament import checks
    scripts = sorted((ROOT / "figures").glob("fig[0-9][0-9]_*.py"))
    assert scripts
    for script in scripts:
        suffixes = (".jpg", ".blend", ".json") if checks.is_rendered(script) else (".png", ".svg", ".json")
        for suffix in suffixes:
            assert script.with_suffix(suffix).exists(), f"{script.name} {suffix}"


def test_figure_numbers_are_used_once():
    """No two figure scripts carry the same number."""
    numbers = [script.name[3:5] for script in (ROOT / "figures").glob("fig[0-9][0-9]_*.py")]
    assert len(numbers) == len(set(numbers))


def test_no_stray_blender_backup_is_kept():
    """Blender's backup copies (.blend1) are not kept beside the figures."""
    assert list((ROOT / "figures").glob("*.blend1")) == []


def test_no_blender_file_keeps_a_path_of_a_machine():
    """No Blender file of a figure keeps a folder of the machine that made it: no home folder, no user's folder on
    Windows or macOS, no synchronised or application folder, and no folder where pictures were rendered."""
    zstandard = pytest.importorskip("zstandard")
    marks = re.compile(rb"[A-Za-z]:[\\/](?:Users|Documents and Settings)[\\/]|/home/|/root\b|/Users/|OneDrive|AppData"
                       rb"|build[\\/]render")
    kept = []
    for blend in sorted((ROOT / "figures").glob("*.blend")):
        data = blend.read_bytes()
        if data.startswith(b"\x28\xb5\x2f\xfd"):
            data = zstandard.ZstdDecompressor().stream_reader(io.BytesIO(data), read_across_frames=True).read()
        found = marks.search(data)
        if found:
            kept.append(f"{blend.name}: {found.group(0)!r}")
    assert kept == []


def test_text_files_end_their_lines_with_a_line_feed_alone():
    """Every text file of the repository ends its lines with a line feed alone, as the hashes of the records assume and
    as every system now writes them: its code, records, LaTeX, pictures in SVG, Markdown, scripts of the shell and
    settings, named by ``TEXT`` and ``TEXT_NAMES``. Tables (CSV) are left out, because their standard ends a row with a
    carriage return and a line feed. The frozen source, the build and git's own folder are not looked at."""
    skip = {ROOT / ".git", ROOT / "build", ROOT / "source"}
    found = []
    for path in sorted(ROOT.rglob("*")):
        if any(part in skip for part in path.parents) or not path.is_file():
            continue
        if path.suffix not in TEXT and path.name not in TEXT_NAMES:
            continue
        if "__pycache__" in path.parts or ".pytest_cache" in path.parts:
            continue
        if b"\r" in path.read_bytes():
            found.append(str(path.relative_to(ROOT)))
    assert found == []


def test_render_requirements_stay_out_of_the_build():
    """Blender's module is asked for by requirements-render.txt alone, so that the build does not need it."""
    assert "bpy" not in (ROOT / "requirements.txt").read_text()
    assert "bpy==" in (ROOT / "requirements-render.txt").read_text()


def test_no_workflow_runs_on_push_to_a_branch():
    """Actions run only on release tags or by hand."""
    for path in (ROOT / ".github" / "workflows").glob("*.yml"):
        text = path.read_text()
        assert "pull_request" not in text and "branches" not in text, path.name
