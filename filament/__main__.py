"""The command line of the build: ``python -m filament <command>``.

Commands:

* ``results`` writes ``results/`` from ``params/``; ``results --check`` recomputes and compares, writing nothing.
* ``figures`` runs the script of every drawn figure, ``figures/figNN_topic.py``, each on its own. The figures that are
  rendered as three-dimensional models take minutes each and need Blender's Python module
  (``requirements-render.txt``), so they are run only when asked: ``figures --rendered`` runs them too, and
  ``figures --only NAME`` runs the scripts whose names contain NAME, of either kind.
* ``check`` runs the checks of ``filament.checks`` and stops on the first list of problems.
* ``build`` runs the checks, assembles ``build/<basename>.tex`` and compiles the PDF.
* ``decisions`` prints the open decisions of ``registers/decisions.csv`` and the option the build uses for each.

Exit status 0 when everything passed, 1 otherwise.
"""
from __future__ import annotations

import argparse
import subprocess
import sys

from . import assemble, checks, latex, results
from .paths import FIGURES, ROOT, GuardError


def run_checks() -> bool:
    """Print the outcome of every check; True when all passed."""
    ok = True
    for name, problems in checks.run_all().items():
        print(f"{'ok' if not problems else 'FAIL':4} {name}")
        for problem in problems:
            print(f"     - {problem}")
        ok = ok and not problems
    return ok


def main(argv: list[str] | None = None) -> int:
    """Run one command."""
    parser = argparse.ArgumentParser(prog="python -m filament")
    sub = parser.add_subparsers(dest="command", required=True)
    r = sub.add_parser("results", help="write results/ from params/")
    r.add_argument("--check", action="store_true", help="recompute and compare; write nothing")
    f = sub.add_parser("figures", help="run the figures' scripts")
    f.add_argument("--rendered", action="store_true", help="also run the figures rendered with Blender")
    f.add_argument("--only", default=None, help="run only the scripts whose names contain this text")
    sub.add_parser("check", help="run the checks")
    sub.add_parser("build", help="run the checks and build the LaTeX and the PDF")
    sub.add_parser("decisions", help="list the open decisions")
    args = parser.parse_args(argv)
    try:
        if args.command == "results":
            if args.check:
                problems = results.check()
                for problem in problems:
                    print(f"- {problem}")
                print("results/ agrees with a fresh computation" if not problems else "results/ is out of date")
                return 1 if problems else 0
            for name, digest in results.write().items():
                print(f"wrote results/{name} {digest[:12]}")
            return 0
        if args.command == "figures":
            for script in sorted(FIGURES.glob("fig[0-9][0-9]_*.py")):
                if args.only is not None and args.only not in script.name:
                    continue
                if args.only is None and checks.is_rendered(script) and not args.rendered:
                    print(f"left as it is (rendered; use --rendered) {script.name}")
                    continue
                print(f"running {script.name}")
                subprocess.run([sys.executable, str(script)], cwd=ROOT, check=True)
            return 0
        if args.command == "check":
            return 0 if run_checks() else 1
        if args.command == "build":
            if not run_checks():
                return 1
            written = assemble.write()
            print(f"wrote {written['tex'].name} with {written['values']} placed values")
            record = latex.compile_pdf()
            print(f"wrote the PDF: {record['pages']} pages; open choices built with their defaults: "
                  f"{', '.join(record['open_choices']) or 'none'}")
            return 0
        if args.command == "decisions":
            chosen = assemble.selection()
            for key, row in assemble.decisions().items():
                print(f"{key:4} {row['status']:7} builds as {chosen[key]:8} {row['question']}")
            return 0
    except GuardError as error:
        print(f"stopped by a guard: {error}", file=sys.stderr)
        return 1
    return 1


if __name__ == "__main__":
    sys.exit(main())
