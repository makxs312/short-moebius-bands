#!/bin/bash
# Builds paper.pdf, the Ukrainian texts in ../docs and hexagon.zip (TeX source and figures only). Needs pdflatex and xelatex on a path without spaces:  TEXBIN=/path/to/bin ./build.sh
set -e; cd "$(dirname "$0")"; export PATH="${TEXBIN:-}:$PATH"; T=$(mktemp -d); mkdir "$T/figures"; cp paper.tex ../docs/explanation_uk.tex ../docs/paper_uk.tex "$T"; cp figures/*.pdf "$T/figures/"
( cd "$T"; for j in "pdflatex paper" "xelatex explanation_uk" "xelatex paper_uk"; do set -- $j; for k in 1 2 3; do $1 -interaction=nonstopmode -halt-on-error $2.tex > b.txt || { grep -A8 '^!' b.txt; exit 1; }; done; grep -E "LaTeX Warning|Overfull|Missing character|Output written" b.txt | sort -u; done
  mkdir z z/figures; cp paper.tex z; for f in $(grep -o 'fig[1-9]_[a-z_]*' paper.tex | sort -u); do cp "figures/$f.pdf" z/figures/; done; cd z; zip -q -r ../hexagon.zip . )
cp "$T/paper.pdf" "$T/hexagon.zip" .; cp "$T/explanation_uk.pdf" "$T/paper_uk.pdf" ../docs/; rm -r "$T"; ls -l paper.pdf hexagon.zip ../docs/*_uk.pdf
