"""Compares paper_uk.tex with ../paper/main.tex, paragraph by paragraph: formulas, numbers in the text, references,
citations, labels, environments and all other commands.  Also checks that figures_uk.tex and data_uk.tex
differ from the originals only in the labels.     python3 docs/check_translation.py"""
import collections
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
EN = (HERE.parent / "paper" / "main.tex").read_text()
UK = (HERE / "paper_uk.tex").read_text()
LAYOUT = {"clearpage"}  # page breaks may differ
ARG = r"\\(?:cite(?:\[[^\]]*\])?|ref|eqref|label|begin|end|texttt|url|source|bibitem)\{[^}]*\}"


def paragraphs(s):
    s = s[s.index(r"\begin{abstract}"):]
    s = re.sub(r"\\clearpage\s*", "", s)
    return [p for p in re.split(r"\n\s*\n", s) if p.strip()]


def items(p):
    p = re.sub(r"(?<![A-Za-z\\])A (?=[a-z])", "", p).replace('M\\"obius', "")  # English article, umlaut
    c = collections.Counter(re.findall(ARG, p))
    p = re.sub(ARG, " ", p)
    display = re.findall(r"\\\[(.*?)\\\]", p, re.S)
    p = re.sub(r"\\\[.*?\\\]", " ", p, flags=re.S)
    for m in display + re.findall(r"\$([^$]*)\$", p):
        m = re.sub(r"\\text\{[^{}]*\}", "", m)
        c["$" + re.sub(r"[,.:]$", "", re.sub(r"\s", "", m)) + "$"] += 1
    p = re.sub(r"\$[^$]*\$", " ", p)
    for m in re.findall(r"\\([A-Za-z]+)", p):
        if m not in LAYOUT:
            c["\\" + m] += 1
    p = re.sub(r"\\[A-Za-z]+", " ", p)
    for m in re.findall(r"(?<![\w.])\d+(?:\.\d+)?", p):
        c["number " + m] += 1
    for m in re.findall(r"(?<![\w-])(?:[A-Z]|PH|I{1,3})(?![\w-])", p):
        c["letter " + m] += 1
    return c


def labels_only(name):
    a = (HERE.parent / "paper" / f"{name}.tex").read_text().splitlines()
    b = (HERE / f"{name}_uk.tex").read_text().splitlines()
    cyr = [(x, y) for x, y in zip(a, b) if x != y]
    assert len(a) == len(b) and all(re.search("[а-яі]", y) for _, y in cyr)
    strip = lambda t: re.findall(r"\$[^$]*\$|[\d.]+|\\i\b", t)
    assert all(strip(x) == strip(y) for x, y in cyr), name
    return len(cyr)


A, B = paragraphs(EN), paragraphs(UK)
bad = total = 0
print("paragraphs", len(A), len(B))
for k, (a, b) in enumerate(zip(A, B)):
    x, y = items(a), items(b)
    total += sum(x.values())
    if x != y:
        bad += 1
        print(f"--- {k}: {a.strip()[:70]!r}\n    only original {dict(x - y)}\n    only translation {dict(y - x)}")
print("labels translated in figures and data:", labels_only("figures"), labels_only("data"))
print("items compared", total, "| paragraphs that differ", bad)
sys.exit(bad > 0 or len(A) != len(B))
