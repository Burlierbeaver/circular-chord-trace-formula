#!/usr/bin/env bash
# Re-run the main verification script and compare its output with the archived log.
set -euo pipefail
cd "$(dirname "$0")/code"
tmp="$(mktemp)"
echo "Running verify_chord.py (about 1 second) ..."
python3 verify_chord.py > "$tmp"
if diff -q "$tmp" "../results/verify_chord.txt" > /dev/null; then echo "OK        results/verify_chord.txt reproduced exactly"; rm -f "$tmp"
else echo "MISMATCH  results/verify_chord.txt differs from the archived log"; rm -f "$tmp"; exit 1; fi
