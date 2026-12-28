"""Draws the two figures as TikZ code, from the same formulas as in the text.  Standard library only.
     python3 -B draw.py            writes fig_floors.tex, fig_step.tex
     python3 -B draw.py uk DIR     the same with Ukrainian labels, into the directory DIR"""
import math
import sys
from pathlib import Path

EN = dict(one="floor 1", two="floor 2", lift="step", plan="ground plan of floor 1", plan2="ground plan of floor 2", strip="the strip", folded="folded")
UK = dict(one="поверх 1", two="поверх 2", lift="сходинка", plan="план поверху 1", plan2="план поверху 2", strip="стрічка", folded="складена")
HEAD = r"""\definecolor{wa}{RGB}{33,102,172}\definecolor{wb}{RGB}{202,96,18}\definecolor{st}{RGB}{70,70,70}
"""


def P(p):
    return f"({p[0]:.3f},{p[1]:.3f})"


# ---------------------------------------------------------------- figure 1: the figure-eight knot K(5/2) on two floors
def plan(p, q):
    """Floor 1 as closed-form data: arcs as lists of points (x, h); ends lie on x = -1 (left) or x = 1 (right)."""
    left = {}
    right = {}
    for Y in range(1, p):
        left[Y], left[2 * p - Y] = 2 * p - Y, Y
    for Y in range(q):
        right[Y], right[2 * q - Y] = 2 * q - Y, Y
    for Y in range(q + p + 1, 2 * p):
        right[Y], right[2 * (q + p) - Y] = 2 * (q + p) - Y, Y
    arcs = []
    for start, side in ((0, 0), (p, 0)):
        h, pts = start, [(-1.0, start)]
        while True:
            side = 1 - side
            T = right if side else left
            if h not in T:
                pts.append((1.0 if side else -1.0, h))
                break
            g = T[h]
            d = 1.25 + .105 * abs(g - h)
            X = d if side else -d
            pts += [(X, h), (X, g)]
            h = g
        arcs.append(pts)
    ends = {"a": (-1.0, 0), "b": (-1.0, p), "c": (1.0, q), "d": (1.0, q + p)}
    ups = [[(-1.0, 0), (-1.55, 0), (-1.55, p), (-1.0, p)], [(1.0, q), (1.55, q), (1.55, q + p), (1.0, q + p)]]
    return arcs, ups, ends


def floors(t):
    arcs, ups, ends = plan(5, 2)
    o = [r"\begin{tikzpicture}[line join=round,line cap=round,font=\small]"]
    # ground plans
    k = .3
    for dx, A, c, name in ((0, arcs, "wa", t["plan"]), (4.7, ups, "wb", t["plan2"])):
        for a in A:
            o.append(rf"\draw[{c},line width=1.1pt,rounded corners=1.2pt] " + "--".join(P((dx + x * .95, h * k)) for x, h in a) + ";")
        for x, h in ends.values():
            o.append(rf"\fill[st] {P((dx + x * .95, h * k))} circle(1.7pt);")
        o.append(rf"\node[anchor=north] at {P((dx, -.75))} {{{name}}};")
    o.append(rf"\draw[->,st,thin] {P((-2.45, -.45))} -- ++(.7,0) node[right,inner sep=1.5pt] {{$x$}};")
    o.append(rf"\draw[->,st,thin] {P((-2.45, -.45))} -- ++(0,.7) node[above,inner sep=1.5pt] {{$h$}};")
    # the house: x to the right, h backwards, y up
    ox, oy, H, gap = 10.2, -.75, 1.25, .3

    def S(x, h, y):
        return (ox + 1.12 * x + .235 * h, oy + .165 * h + y)
    walls = []
    for A, c, y0 in ((arcs, "wa", 0), (ups, "wb", H + gap)):
        for a in A:
            for (x0, h0), (x1, h1) in zip(a, a[1:]):
                walls.append((y0, max(h0, h1) if h0 == h1 else (h0 + h1) / 2, c, (x0, h0), (x1, h1)))
    for y0 in (0, H + gap):
        c = "wa" if y0 == 0 else "wb"
        for _, _, _, a, b in sorted([w for w in walls if w[0] == y0], key=lambda w: (-w[1])):
            quad = [S(*a, y0), S(*b, y0), S(*b, y0 + H), S(*a, y0 + H)]
            o.append(rf"\filldraw[draw={c},fill={c}!18,fill opacity=.62,line width=.45pt] " + "--".join(map(P, quad)) + "--cycle;")
        if y0 == 0:
            for x, h in sorted(ends.values(), key=lambda e: -e[1]):
                w = .045
                q = [S(x - w, h, 0), S(x + w, h, 0), S(x + w, h, 2 * H + gap), S(x - w, h, 2 * H + gap)]
                o.append(r"\filldraw[draw=st,fill=st!45,line width=.4pt] " + "--".join(map(P, q)) + "--cycle;")
    o.append(rf"\node[wa,anchor=west] at {P((ox + 4.1, oy + 2.0))} {{{t['one']}}};")
    o.append(rf"\node[wb,anchor=west] at {P((ox + 4.1, oy + 3.6))} {{{t['two']}}};")
    X = S(-2.4, 0, 0)
    for a, b in ((0, H), (H + gap, 2 * H + gap)):
        o.append(rf"\draw[<->,st,thin] {P((X[0], X[1] + a))} -- node[left,inner sep=2pt] {{$1$}} {P((X[0], X[1] + b))};")
    o.append(r"\end{tikzpicture}")
    return "\n".join(o) + "\n"


# ---------------------------------------------------------------- figure 2: the step of Lemma 3 with N = 8 and a small w
def step(t, N=8, sigma=.012, w=.26, u=2.9):
    phi = math.pi / 3 / N
    folds = [(k * sigma, k * sigma + math.tan(k * phi)) for k in range(N + 1)]
    L = 2 * N * sigma + math.sqrt(3) + w
    folds += [(L - b, L - a) for a, b in reversed(folds)]
    m = len(folds)
    before, after = .42, .55
    xs = [(-before, -before)] + folds + [(L + after, L + after)]
    o = [r"\begin{tikzpicture}[line join=round,line cap=round,font=\small]"]
    shade = ["wa!14", "wb!20"]

    def flat(s, y):
        return ((s + before) * u, (y + .5) * u)
    for k in range(m + 1):
        (a, b), (c, d) = xs[k], xs[k + 1]
        o.append(rf"\fill[{shade[k % 2]}] " + "--".join(P(flat(*z)) for z in ((a, -.5), (c, -.5), (d, .5), (b, .5))) + "--cycle;")
    for y in (-.5, .5):
        o.append(rf"\draw[st,line width=.7pt] {P(flat(-before, y))} -- {P(flat(L + after, y))};")
    for k, (a, b) in enumerate(folds):
        big = k in (0, N, N + 1, m - 1)
        o.append(rf"\draw[st,line width={'1.1' if big else '.4'}pt] {P(flat(a, -.5))} -- {P(flat(b, .5))};")
    A, B = flat(folds[N][0], -.5), flat(folds[N][1], .5)
    o.append(rf"\node[fill=white,inner sep=1pt,rounded corners=1pt] at {P(((A[0] + B[0]) / 2, (A[1] + B[1]) / 2))} {{$2$}};")
    o.append(rf"\node[fill=white,inner sep=1pt] at {P(flat(0, 0))} {{$1$}};")
    y = -.24
    o.append(rf"\draw[<->,st,thin] {P((flat(0, 0)[0], y))} -- node[below] {{$\ell=\sqrt3+w+2N\sigma$}} {P((flat(L, 0)[0], y))};")
    z = flat(0, .5)[1] + .22
    o.append(rf"\draw[<->,st,thin] {P((flat(folds[N][1], 0)[0], z))} -- node[above] {{$w$}} {P((flat(folds[N + 1][1], 0)[0], z))};")
    o.append(rf"\node[anchor=north] at {P((flat(L / 2, 0)[0], -.95))} {{{t['strip']}}};")
    # the folded image: apply reflections
    M = (1, 0, 0, 1, 0, 0)

    def ap(M, p):
        return (M[0] * p[0] + M[1] * p[1] + M[4], M[2] * p[0] + M[3] * p[1] + M[5])
    ox, oy = 12.0, .5 * u

    def im(p):
        return (ox + p[0] * u, oy + p[1] * u)
    o.append(rf"\draw[wa!60,dashed,thin] {P(im((-.75, -.5)))} rectangle {P(im((.62, .5)))};")
    c_ = 1 + math.sqrt(3) / 2 * w + 2 * sum(sigma * math.sin(2 * ((k + 1) // 2) * phi) for k in range(N))
    o.append(rf"\draw[wb!70,dashed,thin] {P(im((-.75, c_ - .5)))} rectangle {P(im((.62, c_ + .5)))};")
    seg = {}
    for k in range(m + 1):
        (a, b), (c, d) = xs[k], xs[k + 1]
        quad = [im(ap(M, p)) for p in ((a, -.5), (c, -.5), (d, .5), (b, .5))]
        o.append(rf"\filldraw[draw=st,fill={shade[k % 2]},fill opacity=.85,line width=.35pt] " + "--".join(map(P, quad)) + "--cycle;")
        if k < m:
            p, r = ap(M, (c, -.5)), ap(M, (d, .5))
            seg[k] = (p, r)
            dx, dy = r[0] - p[0], r[1] - p[1]
            n = dx * dx + dy * dy
            C, S = (dx * dx - dy * dy) / n, 2 * dx * dy / n
            f = lambda q: (C * (q[0] - p[0]) + S * (q[1] - p[1]) + p[0], S * (q[0] - p[0]) - C * (q[1] - p[1]) + p[1])
            e0, e1, e2 = f(ap(M, (0, 0))), f(ap(M, (1, 0))), f(ap(M, (0, 1)))
            M = (e1[0] - e0[0], e2[0] - e0[0], e1[1] - e0[1], e2[1] - e0[1], e0[0], e0[1])
    assert abs(ap(M, (L, 0))[1] - c_) < 1e-9 and abs(M[0] - 1) < 1e-9
    p, r = seg[N]
    x = max(q[0] for q in (p, r)) + .13
    o.append(rf"\draw[<->,st,thin] {P(im((x, p[1])))} -- node[right,inner sep=2pt] {{$2$}} {P(im((x, r[1])))};")
    o.append(rf"\node[wa,anchor=east] at {P(im((-.8, 0)))} {{{t['one']}}};")
    o.append(rf"\node[wb,anchor=east] at {P(im((-.8, c_)))} {{{t['two']}}};")
    o.append(rf"\node[anchor=north] at {P((ox - .2, -.95))} {{{t['folded']}}};")
    o.append(r"\end{tikzpicture}")
    return "\n".join(o) + "\n"


if __name__ == "__main__":
    uk = len(sys.argv) > 1 and sys.argv[1] == "uk"
    out, t, tail = (Path(sys.argv[2]), UK, "_uk") if uk else (Path(__file__).resolve().parent, EN, "")
    (out / f"fig_floors{tail}.tex").write_text(HEAD + floors(t))
    (out / f"fig_step{tail}.tex").write_text(HEAD + step(t))
