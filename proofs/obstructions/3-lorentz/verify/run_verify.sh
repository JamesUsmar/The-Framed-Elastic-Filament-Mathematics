#!/bin/sh
# Runs the adversarial verifier's three scripts and keeps their reports beside them.
# What for: the independent checks of ../note.md (obstruction 3) listed in its section "Independent verification".
# Reads: what the scripts read (filament/circle.py, filament/minimality.py). Writes: v_independent.txt, v_balls.txt,
# v_misc.txt in this directory.
# How run: sh proofs/obstructions/3-lorentz/verify/run_verify.sh        (about two and a half minutes)
# It stops at the first script that fails.
set -e
here="$(cd "$(dirname "$0")" && pwd)"
python "$here/v_independent.py" > "$here/v_independent.txt" 2>&1
python "$here/v_balls.py" > "$here/v_balls.txt" 2>&1
python "$here/v_misc.py" > "$here/v_misc.txt" 2>&1
echo "verify: all three scripts passed"
