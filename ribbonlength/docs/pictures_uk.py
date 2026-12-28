"""Pictures for paper_uk.tex and explanation_uk.tex (TikZ, compiled with tectonic).
python3 docs/pictures_uk.py        Standard library only; needs tectonic for the PDF files."""
import itertools, math, os, subprocess, sys, tempfile
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
from folded import Ribbon, dot
HEAD = r'''\documentclass[border=1pt]{standalone}
\usepackage{fontspec}\setmainfont{STIXTwoText}[Extension=.otf,UprightFont=*-Regular,BoldFont=*-Bold,ItalicFont=*-Italic,BoldItalicFont=*-BoldItalic]
\usepackage{tikz}\definecolor{blau}{HTML}{1F6FB4}\definecolor{rot}{HTML}{B0201E}\definecolor{gelb}{HTML}{D29A00}\definecolor{grau}{HTML}{666666}
\begin{document}
'''


def save(name, body):
    with tempfile.TemporaryDirectory() as t:
        open(os.path.join(t, name + '.tex'), 'w').write(HEAD + body + '\n\\end{document}\n')
        r = subprocess.run(['tectonic', '-o', HERE, os.path.join(t, name + '.tex')], capture_output=True, text=True)
        if r.returncode: sys.exit(r.stderr[-1500:])


def path(P): return ' -- '.join('(%.3f,%.3f)' % p for p in P)


def tube():
    s = open(os.path.join(HERE, '..', 'paper', 'fig_tube.tex')).read()
    for a, b in (('{tube $', '{трубка $'), ('{turn}', '{поворот}')): assert a in s; s = s.replace(a, b)
    save('fig_tube_uk', s)
    # the same picture without formulas, for the explanation
    L = [l for l in s.split('\n') if not any(k in l for k in ('{$h$}', '{$g$}', '[->]'))]; s = '\n'.join(L)
    for a, b in (('{трубка $|g-h|\\le|F-x|$}', '{смуга: тут лінія може бути}'), ('{$F=x$}', '{тут місця немає}')): assert a in s, a; s = s.replace(a, b)
    save('expl4_tube_uk', s)


def bridges():
    """a wavy unknot with three tops, the same loop with one, a trefoil with two"""
    o = [r'\begin{tikzpicture}[line join=round,font=\small]']; T = [2 * math.pi * i / 720 for i in range(721)]
    def tops(P, dx):
        n = 0
        for i in range(720):
            if P[i][1] > P[i - 1 if i else 719][1] and P[i][1] >= P[i + 1][1]: o.append(r'\fill[rot] (%.3f,%.3f) circle (2.6pt);' % P[i]); n += 1
        return n
    # upper half: three bumps 1 + .38 cos(4 pi x) that vanish smoothly at the sides; lower half: an arc
    A = [(1.15 * x, .95 * (1 - x * x) ** .5 * (.62 + .38 * math.cos(3 * math.pi * x)) if math.cos(t) < 0 else -.75 * (1 - x * x) ** .5) for t in T for x in (max(-1., min(1., math.sin(t))),)]
    o.append(r'\draw[blau,line width=2.2pt] %s;' % path(A)); print('tops', tops(A, 0))
    B = [(4.3 + .95 * math.sin(t), -.95 * math.cos(t) * .9) for t in T]; o.append(r'\draw[blau,line width=2.2pt] %s;' % path(B)); print('tops', tops(B, 0))
    o.append(r'\draw[->,grau,line width=.8pt] (1.7,0) -- (2.8,0);')
    k = .42; C = [(8.9 + k * (math.sin(t) + 2 * math.sin(2 * t)), .2 + k * (math.cos(t) - 2 * math.cos(2 * t))) for t in T]; z = [-math.sin(3 * t) for t in T]
    o.append(r'\draw[blau,line width=2.2pt] %s;' % path(C))
    for i in range(0, 720):
        for j in range(i + 20, 720):
            (x1, y1), (x2, y2), (x3, y3), (x4, y4) = C[i], C[i + 1], C[j], C[j + 1]; d = (x2 - x1) * (y4 - y3) - (y2 - y1) * (x4 - x3)
            if abs(d) < 1e-12: continue
            a = ((x3 - x1) * (y4 - y3) - (y3 - y1) * (x4 - x3)) / d; b = ((x3 - x1) * (y2 - y1) - (y3 - y1) * (x2 - x1)) / d
            if 0 <= a < 1 and 0 <= b < 1:
                m = i if z[i] > z[j] else j; seg = [C[(m + q) % 720] for q in range(-15, 17)]
                o.append(r'\draw[white,line width=6pt] %s;\draw[blau,line width=2.2pt] %s;' % (path(seg), path(seg)))
    print('tops', tops(C, 0))
    for x, t in ((0, 'три вершини, але зайві'), (4.3, 'та сама петля: одна'), (8.9, 'трилисник: менше двох не буває')): o.append(r'\node[grau] at (%.2f,-1.75) {%s};' % (x, t))
    save('expl1_bridges_uk', '\n'.join(o) + '\n' + r'\end{tikzpicture}')


def side():
    """a corrugated strip, and the same strip seen from the side: bends are vertical segments"""
    o = [r'\begin{tikzpicture}[line join=round,font=\small]']; n = 180; L = 5.2
    X = [L * i / n for i in range(n + 1)]; h = [.42 * math.sin(2 * math.pi * 3 * x / L - math.pi / 2) for x in X]; e = (.3, .62)
    lo = [(x - e[0], y - e[1]) for x, y in zip(X, h)]; hi = [(x + e[0], y + e[1]) for x, y in zip(X, h)]
    for i in range(n):    # shading by slope
        s = (h[i + 1] - h[i]) * n / L; c = int(16 + 14 * s / 1.6)
        o.append(r'\fill[blau!%d] (%.3f,%.3f) -- (%.3f,%.3f) -- (%.3f,%.3f) -- (%.3f,%.3f) -- cycle;' % ((max(4, c),) + lo[i] + lo[i + 1] + hi[i + 1] + hi[i]))
    for i in range(0, n + 1, 9): o.append(r'\draw[blau!70,line width=.4pt] (%.3f,%.3f) -- (%.3f,%.3f);' % (lo[i] + hi[i]))
    o.append(r'\draw[blau,line width=.9pt] %s;\draw[blau,line width=.9pt] %s;' % (path(lo), path(hi)))
    o.append(r'\draw[black,dashed,line width=.9pt] %s;' % path(list(zip(X, h))))
    red = [(x - e[0] * y / e[1], 0.) for x, y in zip(X, h)]
    o.append(r'\draw[rot,line width=1.7pt] %s;' % path(red))
    x0 = 7.3; w = .62
    o.append(r'\fill[blau!14] %s -- cycle;' % path([(x0 + x, y + w) for x, y in zip(X, h)] + [(x0 + x, y - w) for x, y in reversed(list(zip(X, h)))]))
    for i in range(0, n + 1, 9): o.append(r'\draw[blau!70,line width=.4pt] (%.3f,%.3f) -- (%.3f,%.3f);' % (x0 + X[i], h[i] - w, x0 + X[i], h[i] + w))
    o.append(r'\draw[black,dashed,line width=.9pt] %s;' % path([(x0 + x, y) for x, y in zip(X, h)])); o.append(r'\draw[rot,line width=1.7pt] (%.2f,0) -- (%.2f,0);' % (x0, x0 + L))
    o.append(r'\node[grau] at (%.2f,-1.6) {гофрована смужка і її прямі лінії};\node[grau] at (%.2f,-1.6) {вона ж точно збоку};' % (L / 2, x0 + L / 2))
    save('expl2_side_uk', '\n'.join(o) + '\n' + r'\end{tikzpicture}')


def pentagon():
    """the flat trefoil: five layers over a pentagon; the core on the left, the ribbon on the right"""
    from knotinv import invariant
    V = [(math.sin(4 * math.pi * k / 5), math.cos(4 * math.pi * k / 5)) for k in range(5)]; f = 1.0005 * 5 / math.tan(math.pi / 5) / (10 * math.sin(2 * math.pi / 5)); R = Ribbon([(x * f, y * f) for x, y in V])
    for lev in itertools.permutations(range(5)):
        R.set_order([[0 if a == b else (1 if lev[a] > lev[b] else -1) for b in range(5)] for a in range(5)])
        if invariant(R.core3d(.05))[0][0] == 3: break
    else: sys.exit('no trefoil')
    print('trefoil, levels', lev, 'length', round(R.L, 3)); k = 1.55; o = [r'\begin{tikzpicture}[line join=round,font=\small]']; col = ['blau!16', 'gelb!26', 'blau!30', 'gelb!42', 'blau!44']
    for q, a in enumerate(sorted(range(5), key=lambda a: lev[a])):
        o.append(r'\filldraw[fill=%s,draw=black!75,line width=.7pt] %s -- cycle;' % (col[q], path([(5.2 + k * x, k * y) for x, y in R.face[a]])))
    E = [(R.V[a], R.V[(a + 1) % 5]) for a in range(5)]; o.append(r'\draw[blau,line width=2.2pt] %s -- cycle;' % path([(k * x, k * y) for x, y in R.V]))
    for a, b in itertools.combinations(range(5), 2):
        (p, q), (r, s) = E[a], E[b]; d = (q[0] - p[0]) * (s[1] - r[1]) - (q[1] - p[1]) * (s[0] - r[0])
        if abs(d) < 1e-9: continue
        t = ((r[0] - p[0]) * (s[1] - r[1]) - (r[1] - p[1]) * (s[0] - r[0])) / d; u = ((r[0] - p[0]) * (q[1] - p[1]) - (r[1] - p[1]) * (q[0] - p[0])) / d
        if .01 < t < .99 and .01 < u < .99:
            A, B, m = (p, q, t) if lev[a] > lev[b] else (r, s, u); g = [(k * (A[0] + (B[0] - A[0]) * c), k * (A[1] + (B[1] - A[1]) * c)) for c in (m - .075, m + .075)]
            o.append(r'\draw[white,line width=6pt] %s;\draw[blau,line width=2.2pt] %s;' % (path(g), path(g)))
    o.append(r'\node[grau] at (0,-1.75) {середня лінія};\node[grau] at (5.2,-1.75) {стрічка: п’ять шарів};')
    save('expl3_pentagon_uk', '\n'.join(o) + '\n' + r'\end{tikzpicture}')


if __name__ == '__main__': tube(); bridges(); side(); pentagon()
