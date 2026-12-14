"""Tests of the repository's own rules: documented code, tables in Markdown, figures and their scripts."""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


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
    """Each figure script has its PNG, SVG and record beside it."""
    for script in (ROOT / "figures").glob("fig[0-9][0-9]_*.py"):
        for suffix in (".png", ".svg", ".json"):
            assert script.with_suffix(suffix).exists(), f"{script.name} {suffix}"


def test_no_workflow_runs_on_push_to_a_branch():
    """Actions run only on release tags or by hand."""
    for path in (ROOT / ".github" / "workflows").glob("*.yml"):
        text = path.read_text()
        assert "pull_request" not in text and "branches" not in text, path.name
