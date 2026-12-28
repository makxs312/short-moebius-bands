#!/bin/bash
# Draws the figures and builds the two Ukrainian texts.  Needs tectonic and the macOS fonts Menlo and Helvetica Neue.
set -e; cd "$(dirname "$0")"; python3 -B pictures_uk.py; python3 -B check_translation.py | tail -1; T=$(mktemp -d)
for d in paper_uk explanation_uk; do tectonic --keep-logs -o "$T" $d.tex > "$T/out.txt" 2>&1 || { cat "$T/out.txt"; exit 1; }; grep -E "LaTeX Warning|Overfull|Missing character|Output written" "$T/$d.log" | sort -u; cp "$T/$d.pdf" .; done; rm -r "$T"
