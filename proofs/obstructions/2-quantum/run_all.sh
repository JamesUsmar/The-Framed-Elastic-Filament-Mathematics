#!/bin/sh
# Runs the two scripts of this directory and keeps their reports in run.txt.
# What for: the record behind note.md. Reads: what the scripts read. Writes: run.txt beside this file.
# How run: sh proofs/obstructions/2-quantum/run_all.sh     (about three minutes)
# It stops at the first script that fails, and run.txt then ends with the failure.
set -e
here="$(cd "$(dirname "$0")" && pwd)"
{
  python "$here/bell_ks.py"
  echo
  python "$here/quantise.py"
} > "$here/run.txt" 2>&1 || { echo "a script failed; see run.txt" >&2; exit 1; }
