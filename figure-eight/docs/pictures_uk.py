"""Ukrainian labels for the figures of the paper, and pictures for explanation_uk.tex.
python3 docs/pictures_uk.py     Standard library only; needs tectonic for the PDF files.

figures_uk.tex and data_uk.tex are the files of ../paper with translated labels and nothing else changed.
The pictures use the layer order of ../code/examples.json."""
import json
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent / "paper"
SPREAD = [1, 18, 1, 57, 9, 59, 43, 1, 45, 35, 59, 35]
EXAMPLE = json.loads((HERE.parent / "code" / "examples.json").read_text())["4_1"]
HEAD = r"""\documentclass[border=2pt]{standalone}
\usepackage{fontspec}\setmainfont{STIXTwoText}[Extension=.otf,UprightFont=*-Regular,BoldFont=*-Bold,ItalicFont=*-Italic,BoldItalicFont=*-BoldItalic]
\usepackage{tikz}\definecolor{blau}{HTML}{1F6FB4}\definecolor{rot}{HTML}{B0201E}\definecolor{gelb}{HTML}{D29A00}\definecolor{grau}{HTML}{555555}\definecolor{gruen}{HTML}{1B7A4B}
\begin{document}
"""


def translate(name, changes):
    s = (PAPER / f"{name}.tex").read_text()
    for old, new, times in changes:
        assert s.count(old) == times, (name, old, s.count(old))
        s = s.replace(old, new)
    (HERE / f"{name}_uk.tex").write_text(s)


def save(name, lines, wrap=True, preamble=""):
    with tempfile.TemporaryDirectory() as t:
        src = Path(t) / f"{name}.tex"
        body = "\n".join(lines)
        if wrap:
            body = "\\begin{tikzpicture}[line join=round,line cap=round,font=\\small]\n" + body + "\n\\end{tikzpicture}"
        src.write_text(HEAD.replace(r"\begin{document}", preamble + r"\begin{document}") + body + "\n\\end{document}\n")
        r = subprocess.run(["tectonic", "-o", str(HERE), str(src)], capture_output=True, text=True)
        if r.returncode:
            sys.exit(r.stderr[-1500:])


def path(points):
    return " -- ".join("(%.4f,%.4f)" % (float(x), float(y)) for x, y in points)


def crossings(points, height):
    """crossings of a closed polyline as (upper segment, parameter on it, point); height(i, t) decides"""
    n, out = len(points), []
    for i in range(n):
        for j in range(i + 1, n):
            if j - i in (1, n - 1):
                continue
            (x1, y1), (x2, y2), (x3, y3), (x4, y4) = points[i], points[(i + 1) % n], points[j], points[(j + 1) % n]
            d = (x2 - x1) * (y4 - y3) - (y2 - y1) * (x4 - x3)
            if abs(d) < 1e-12:
                continue
            a = ((x3 - x1) * (y4 - y3) - (y3 - y1) * (x4 - x3)) / d
            b = ((x3 - x1) * (y2 - y1) - (y3 - y1) * (x2 - x1)) / d
            if 0 <= a < 1 and 0 <= b < 1:
                up, t = (i, a) if height(i, a) > height(j, b) else (j, b)
                out.append((up, t, i, j))
    return out


def knots():
    """trefoil and figure-eight knot as smooth curves"""
    n, o = 720, []
    T = [2 * math.pi * k / n for k in range(n)]
    curves = (
        (0.0, 3, "трилисник", lambda t: (0.44 * (math.sin(t) + 2 * math.sin(2 * t)), 0.44 * (math.cos(t) - 2 * math.cos(2 * t)), -math.sin(3 * t))),
        (4.6, 4, "вісімка", lambda t: (0.5 * (2 + math.cos(2 * t)) * math.cos(3 * t), 0.5 * (2 + math.cos(2 * t)) * math.sin(3 * t), math.sin(4 * t))),
    )
    for dx, want, label, f in curves:
        P = [f(t) for t in T]
        Q = [(dx + x, y) for x, y, _ in P]
        X = crossings(Q, lambda i, a: P[i][2])
        assert len(X) == want, (label, len(X))
        o.append(r"\draw[blau,line width=2.4pt] %s -- cycle;" % path(Q))
        for up, _, _, _ in X:
            seg = [Q[(up + q) % n] for q in range(-13, 15)]
            o.append(r"\draw[white,line width=6.5pt,line cap=butt] %s;\draw[blau,line width=2.4pt] %s;" % (path(seg[4:-4]), path(seg)))
        o.append(r"\node[grau] at (%.2f,-1.95) {%s: %d перетини};" % (dx, label, want))
    save("expl1_knots_uk", o)


def strip():
    """twelve panels on the strip in the limit s = 0, and the triangle they are folded onto"""
    h, a = 1.0, 1 / math.sqrt(3)  # width, half the side of the triangle
    o = []
    for k in range(12):
        x = k * a
        up = k % 2 == 0
        tri = [(x - a, h), (x + a, h), (x, 0)] if up else [(x - a, 0), (x + a, 0), (x, h)]
        o.append(r"\filldraw[fill=%s,draw=blau,line width=.8pt] %s -- cycle;" % ("blau!12" if up else "gelb!22", path(tri)))
        o.append(r"\node[grau] at (%.3f,%.3f) {%d};" % (x, h * (0.62 if up else 0.38), k + 1))
    o.append(r"\draw[<->,grau] (%.3f,-.28) -- node[below]{довжина $4\sqrt3\approx6{,}93$ ширини} (%.3f,-.28);" % (-0.5 * a, 11.5 * a))
    o.append(r"\draw[<->,grau] (%.3f,0) -- node[left]{1} (%.3f,1);" % (-a - 0.25, -a - 0.25))
    o.append(r"\draw[->,grau,line width=.9pt] (%.3f,.5) -- (%.3f,.5);" % (12 * a + 0.35, 12 * a + 1.0))
    c = 12 * a + 1.95
    for q in range(4):
        d = 0.05 * (3 - q)
        o.append(r"\filldraw[fill=%s,draw=blau,line width=.7pt] %s -- cycle;" % ("gelb!22" if q % 2 else "blau!12", path([(c - a + d, d), (c + a + d, d), (c + d, h + d)])))
    o.append(r"\node[grau] at (%.3f,-.45) {12 шарів};" % c)
    save("expl2_strip_uk", o)


def rules():
    """side views of the layers near one side of the triangle: two forbidden situations and the allowed one"""
    o = []

    def layer(dx, y, x, col):
        o.append(r"\draw[%s,line width=1.6pt] (%.2f,%.2f) -- (%.2f,%.2f);" % (col, dx, y, dx + x, y))

    def fold(dx, y1, y2, x, col):
        o.append(r"\draw[%s,line width=1.6pt] (%.2f,%.2f) -- (%.2f,%.2f);" % (col, dx + x, y1, dx + x, y2))

    H = [0, 0.4, 0.8, 1.2]
    # interleaved: 1-3 and 2-4
    for y, x, col in ((H[0], 1.5, "blau"), (H[2], 1.5, "blau"), (H[1], 2.0, "gelb"), (H[3], 2.0, "gelb")):
        layer(0, y, x, col)
    fold(0, H[0], H[2], 1.5, "blau")
    fold(0, H[1], H[3], 2.0, "gelb")
    o.append(r"\draw[rot,line width=1.2pt] (1.5,.4) circle (.17);")
    # nested but coincident: 1-4 and 2-3
    for y, col in ((H[0], "blau"), (H[3], "blau"), (H[1], "gelb"), (H[2], "gelb")):
        layer(3.9, y, 1.75, col)
    fold(3.9, H[0], H[3], 1.75, "blau")
    fold(3.9, H[1], H[2], 1.75, "gelb")
    o.append(r"\draw[rot,line width=1.2pt] (5.65,.6) ellipse (.17 and .36);")
    # nested and separated
    for y, x, col in ((H[0], 2.0, "blau"), (H[3], 2.0, "blau"), (H[1], 1.5, "gelb"), (H[2], 1.5, "gelb")):
        layer(7.8, y, x, col)
    fold(7.8, H[0], H[3], 2.0, "blau")
    fold(7.8, H[1], H[2], 1.5, "gelb")
    for x, col, a, b in ((1.0, "rot", "не можна:", "папір крізь папір"), (4.85, "rot", "не можна:", "складки збіглися"), (8.8, "gruen", "можна: зовнішня", "складка виступає далі")):
        o.append(r"\node[%s,align=center] at (%.2f,-.62) {%s\\%s};" % (col, x, a, b))
    save("expl3_rules_uk", o)


def stack():
    """the twelve layers in the order of the example; the displacements SPREAD are chosen so that the folds can be seen"""
    a, delta = SPREAD, Fr(1, 240)
    p = EXAMPLE["order"]
    n = len(p)
    rank = [p.index(i) for i in range(n)]
    d = [a[i] + a[i - 1] for i in range(n)]
    assert min(a) > 0 and 2 * delta * max(a) < 1
    for i in range(n):  # the three conditions of Lemma 2
        for k in range(i % 3, n, 3):
            if k != i:
                (l, r), (u, v) = (sorted((rank[m], rank[(m + 1) % n])) for m in (i, k))
                assert (l < u < r) == (l < v < r) and a[i] != a[k] and d[i] != d[k]
                assert not l < u < r or d[i] > d[k]
    E = [(1 / math.sqrt(3) * math.cos(2 * math.pi * i / 3), 1 / math.sqrt(3) * math.sin(2 * math.pi * i / 3)) for i in range(3)]
    r = [1 / 3 + float(delta) * v for v in a]
    C = [[r[i] * E[i % 3][c] - r[i - 1] * E[(i + 1) % 3][c] for c in (0, 1)] for i in range(n)]
    S = [[[C[i][c] + s * E[(i + 2) % 3][c] for c in (0, 1)] for s in (-1, 1)] for i in range(n)]
    o, k = [], 3.1
    for i in p:  # from bottom to top
        q = S[i - 1] + S[i]
        cx, cy = sum(x for x, _ in q) / 4, sum(y for _, y in q) / 4
        q.sort(key=lambda v: math.atan2(v[1] - cy, v[0] - cx))
        o.append(r"\filldraw[fill=%s,fill opacity=.08,draw=blau!80!black,line width=.7pt] %s -- cycle;" % ("gelb" if i % 2 else "blau", path([(k * x, k * y) for x, y in q])))
    save("expl4_stack_uk", o)
    print("picture 4: displacements enlarged, length %.2f" % ((n + 3 * float(delta) * sum(a)) / math.sqrt(3)))


def untangle():
    """the diagram of the centre line and its simplification, taken from figures.tex of the paper"""
    s = (PAPER / "figures.tex").read_text()
    s += r"\tikzset{labelink/.style={opacity=0},tag/.style={opacity=0}}"
    body = r"\raisebox{-.5\height}{\initialGrid}\quad\raisebox{-.5\height}{\begin{tikzpicture}\draw[->,ink,line width=1pt] (0,0)--(1.2,0);\node[text=grau,align=center,font=\small] at (.6,.5) {8 рухів};\end{tikzpicture}}\quad\raisebox{-.5\height}{\terminal}"
    save("expl5_untangle_uk", [body], wrap=False, preamble=s + "\n")


if __name__ == "__main__":
    translate("figures", [("{fold $i-1$}", "{складка $i-1$}", 1), ("{fold $i$}", "{складка $i$}", 1), ("{reflected direction}", "{напрямок після відбиття}", 1), ("{rank}", "{ранг}", 1), ("{side \\i}", "{сторона \\i}", 1)])
    translate("data", [("{Side $%d$}" % k, "{Сторона $%d$}" % k, 1) for k in range(3)])
    knots()
    strip()
    rules()
    stack()
    untangle()
