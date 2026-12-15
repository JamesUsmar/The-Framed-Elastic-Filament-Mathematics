#!/bin/sh
# Runs the four scripts of this directory and keeps their reports in run.txt.
# What for: the record behind note.md (obstruction 3, emergent Lorentzian geometry).
# Reads: what the scripts read (covariant.py here; params/model.json; filament/circle.py and filament/minimality.py).
# Writes: run.txt beside this file.
# How run: sh proofs/obstructions/3-lorentz/run_all.sh     (about three minutes)
# It stops at the first script that fails, and run.txt then ends with the failure.
set -e
here="$(cd "$(dirname "$0")" && pwd)"
{
  python "$here/a_static_reduction.py"
  echo
  python "$here/b_boosted_circle.py"
  echo
  python "$here/c_fluctuations.py"
  echo
  python "$here/d_moebius.py"
} > "$here/run.txt" 2>&1 || { echo "a script failed; see run.txt" >&2; exit 1; }
