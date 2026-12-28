#!/bin/bash
# Builds fig_tube.pdf (TikZ) and paper.pdf.  Needs tectonic, or set PDFLATEX to use pdfLaTeX for the paper.
set -e; cd "$(dirname "$0")"; python3 -B figure_tube.py; T=$(mktemp -d)
{ echo '\documentclass[border=1pt]{standalone}\usepackage{tikz,lmodern}\begin{document}'; cat fig_tube.tex; echo '\end{document}'; } > "$T/fig_tube.tex"
tectonic -o "$T" "$T/fig_tube.tex" > "$T/out.txt" 2>&1 || { cat "$T/out.txt"; exit 1; }
cp "$T/fig_tube.pdf" .; cp paper.tex "$T"; cd "$T"
if [ -n "$PDFLATEX" ]; then for k in 1 2 3; do "$PDFLATEX" -interaction=nonstopmode -halt-on-error paper.tex > out.txt || { grep -A6 '^!' out.txt; exit 1; }; done
else tectonic --keep-logs paper.tex > out.txt 2>&1 || { grep -A6 -i error out.txt; exit 1; }; fi
grep -E "LaTeX Warning|Overfull|Missing character|Output written" paper.log | sort -u || true
cd - > /dev/null; cp "$T/paper.pdf" .; rm -r "$T"; ls -l paper.pdf fig_tube.pdf
