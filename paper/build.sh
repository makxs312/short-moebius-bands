#!/bin/bash
# Builds paper.pdf and hexagon.zip (TeX source and figures only). Needs pdflatex with amsart, lmodern, booktabs, hyperref.
set -e; cd "$(dirname "$0")"
for k in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error paper.tex > build.txt || { grep -A6 '^!' build.txt; exit 1; }; done
grep -E "LaTeX Warning|Overfull|Output written" build.txt || true; rm -f paper.aux paper.out paper.log build.txt hexagon.zip
t=$(mktemp -d); mkdir "$t/figures"; cp paper.tex "$t"; for f in $(grep -o 'fig[1-5]_[a-z_]*' paper.tex | sort -u); do cp "../figures/$f.pdf" "$t/figures/"; done
(cd "$t"; zip -q -r out.zip paper.tex figures); mv "$t/out.zip" hexagon.zip; rm -r "$t"; ls -l paper.pdf hexagon.zip
