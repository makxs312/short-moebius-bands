#!/bin/bash
# Draws fig_floors.pdf and fig_step.pdf (TikZ) and builds paper.pdf.  Needs tectonic, or set PDFLATEX to use pdfLaTeX for the paper.
set -e; cd "$(dirname "$0")"; python3 -B draw.py; T=$(mktemp -d)
for f in fig_floors fig_step; do
{ echo '\documentclass[border=1pt]{standalone}\usepackage[T1]{fontenc}\usepackage{tikz,lmodern}\begin{document}'; cat $f.tex; echo '\end{document}'; } > "$T/$f.tex"
tectonic -o "$T" "$T/$f.tex" > "$T/out.txt" 2>&1 || { cat "$T/out.txt"; exit 1; }; cp "$T/$f.pdf" .; done
cp main.tex "$T"; cd "$T"
if [ -n "$PDFLATEX" ]; then for k in 1 2 3; do "$PDFLATEX" -interaction=nonstopmode -halt-on-error main.tex > out.txt || { grep -A6 '^!' out.txt; exit 1; }; done
else tectonic --keep-logs main.tex > out.txt 2>&1 || { grep -A6 -i error out.txt; exit 1; }; fi
grep -E "LaTeX Warning|Overfull|Missing character|Output written" main.log | sort -u || true
cd - > /dev/null; cp "$T/main.pdf" paper.pdf; rm -r "$T"
