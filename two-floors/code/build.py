"""Builds folded ribbon links on two floors from bridge presentations (Section 4 of the article), in rational numbers.

A floor is given by the order of its panels from bottom to top and by what happens at their left and right ends:
either ("fold", other panel) or ("end", name of a bridge end).  Heights are distinct numbers common to both floors.
"""
from fractions import Fraction as Q
from functools import cmp_to_key


# ------------------------------------------------------------------ the step from floor 1 to floor 2 (Lemma 3)
class Step:
    """Two fans of N = 2M folds each.  The even folds of the first fan have the angles 2 arctan(j/J), 0 <= j <= M, the odd
    ones bisect; consecutive folds are sigma apart at the narrow end; w is the width of the slab between the fans."""

    def __init__(self, J, M, w=None, sigma=None):
        w = Q(9, J) if w is None else w
        s0 = Q(1, 100 * J * J) if sigma is None else sigma
        D = lambda j: J * J + j * j
        tan, gap, up = [], [], Q(0)
        for k in range(2 * M + 1):
            i, j = k // 2, (k + 1) // 2  # tan(arctan(i/J) + arctan(j/J))
            tan.append(Q((i + j) * J, J * J - i * j))
            if k < 2 * M:
                gap.append(s0 * Q(D(j), J * J))
                up += s0 * Q(2 * j, J)
        b, x = Q(0), []
        for k in range(2 * M + 1):
            x.append((b, b + tan[k]))
            if k < 2 * M:
                b += gap[k]
        tot = x[-1][0] + x[-1][1] + w  # central symmetry: (b, t) -> (tot - t, tot - b)
        self.folds = x + [(tot - t, tot - b) for b, t in reversed(x)]
        self.length = tot
        cos, sin, sec = Q(J * J - M * M, D(M)), Q(2 * J * M, D(M)), Q(D(M), J * J - M * M)
        self.rise = sec - 1 + w * sin + 2 * up
        self.back = w * cos + 2 * s0 * Q(M * M, J * J)  # the last fold is this far behind the first one


# ------------------------------------------------------------------ bridge presentations
def two_bridge(p, q):
    """The presentation of K(p/q) with 2p panels.  Panels are named by their heights."""
    assert 0 < q < p
    A = {Y: [None, None] for Y in range(2 * p)}
    for Y in range(1, p):
        A[Y][0], A[2 * p - Y][0] = ("fold", 2 * p - Y), ("fold", Y)
    for Y in range(q):
        A[Y][1], A[2 * q - Y][1] = ("fold", 2 * q - Y), ("fold", Y)
    for Y in range(q + p + 1, 2 * p):
        Z = 2 * (q + p) - Y
        A[Y][1], A[Z][1] = ("fold", Z), ("fold", Y)
    A[0][0], A[p][0], A[q][1], A[q + p][1] = ("end", "a"), ("end", "b"), ("end", "c"), ("end", "d")
    return A, [(0, "a", "b"), (1, "c", "d")]


def half_twist(word, i, eps):
    """Image of a reduced word (a, side, I_1, ..., I_k, b) under a half twist of the points i, i+1 (1 <= i < n)."""
    a, side, cross, b = word
    up, down = i + 1, i - 1  # I_j is the interval between the points j and j+1
    out, s = [], side
    turn = (down, up) if eps > 0 else (up, down)  # met first and last by a strand from left to right

    def end(x, s):  # new end, its side, interval crossed in the collar (written away from the end)
        if x not in (i, i + 1):
            return x, s, []
        y, t = 2 * i + 1 - x, 1 - s
        return y, t, [turn[0] if s == 0 else turn[1]]
    a, side2, pre = end(a, side)
    out += pre
    for x in cross:
        out += ([turn[0], i, turn[1]] if s == 0 else [turn[1], i, turn[0]]) if x == i else [x]
        s = 1 - s
    b, _, post = end(b, s)
    out += post[::-1]
    return reduce_word((a, side2, tuple(out), b))


def reduce_word(word):
    a, side, cross, b = word
    c = []
    for x in cross:
        if c and c[-1] == x:
            c.pop()
        else:
            c.append(x)
    while c and c[0] in (a - 1, a):
        c.pop(0)
        side = 1 - side
    while c and c[-1] in (b - 1, b):
        c.pop()
    if not c and abs(a - b) == 1:
        side = 0  # neighbouring points: both half circles are isotopic
    return (a, side, tuple(c), b)


def plat(n, caps, braid):
    """Lower arcs: the image under the braid of n/2 disjoint half circles on the left that join the points in caps.
    Upper arcs: these half circles themselves.  Returns the lower floor in the form used by two_bridge."""
    words = [(a, 0, (), b) for a, b in caps]
    for g in braid:
        words = [half_twist(w, abs(g), 1 if g > 0 else -1) for w in words]
    # points of the arcs on the axis: (arc, position); position 0 and len+1 are the ends
    seq = [[("p", w[0])] + [("i", x) for x in w[2]] + [("p", w[3])] for w in words]
    side0 = [w[1] for w in words]

    def go(arc, k, side):
        """neighbour of the point k on this side"""
        after = (side0[arc] + k) % 2 == side  # the piece from k to k+1 is on the side side0 + k
        return k + 1 if after else k - 1

    def where(z):  # position on the axis: points at integers, intervals between them
        return 2 * z[1] if z[0] == "p" else 2 * z[1] + 1

    def cmp(u, v):
        (a, k), (b, l) = u, v
        if u == v:
            return 0
        x, y = where(seq[a][k]), where(seq[b][l])
        if x != y:
            return -1 if x < y else 1
        sign, side = 1, 1
        while True:
            k, l = go(a, k, side), go(b, l, side)
            y0, z0 = where(seq[a][k]), where(seq[b][l])
            if y0 != z0:
                key = lambda z: (0, -z) if z < x else (1, -z)
                return sign * (-1 if key(y0) < key(z0) else 1)
            sign, side, x = -sign, 1 - side, y0
    pts = sorted(((a, k) for a in range(len(seq)) for k in range(len(seq[a]))), key=cmp_to_key(cmp))
    height = {u: 2 * i for i, u in enumerate(pts)}
    A = {}
    for a, s in enumerate(seq):
        for k in range(len(s)):
            A[height[a, k]] = [None, None]
    for a, s in enumerate(seq):
        for k in range(len(s) - 1):
            side, h, h2 = (side0[a] + k) % 2, height[a, k], height[a, k + 1]
            A[h][side], A[h2][side] = ("fold", h2), ("fold", h)
        for k in (0, len(s) - 1):  # every end becomes the left end of a panel; if necessary turn once more
            h = height[a, k]
            if A[h][0] is not None:
                old = A[h][0][1]
                A[h + 1] = [("fold", old), ("fold", h)]
                A[old][0] = ("fold", h + 1)
                A[h] = [None, ("fold", h + 1)]
            A[h][0] = ("end", s[k][1])
    return A, [(0, a, b) for a, b in caps]


# ------------------------------------------------------------------ from a presentation to a ribbon
def ribbon(A, upper, step, spread=False):
    """A: lower floor; upper: list of (side, end, end), arcs of the upper floor that turn once on this side."""
    at = {A[h][s][1]: (h, s) for h in A for s in (0, 1) if A[h][s][0] == "end"}
    m, base, H = len(step.folds), {}, 0
    for h in sorted(A):  # heights: the panels of a step lie directly above the panel that enters it
        base[h] = H
        H += m + 2 if any(A[h][s][0] == "end" for s in (0, 1)) else 1
    folds = [(abs(base[h] - base[A[h][s][1]]), 0, s, min(h, A[h][s][1])) for h in A for s in (0, 1)
             if A[h][s][0] == "fold" and h < A[h][s][1]]
    folds += [(abs(base[at[a][0]] - base[at[b][0]]), 1, s, a) for s, a, b in upper]
    G = step.back
    tiny = G / (50 * len(folds))
    shift, count = {}, [0, 0]
    for e in sorted(at, key=str):
        s = at[e][1]
        shift[e] = count[s] * 2 * G if spread else 0
        count[s] += 1
    X0 = G * Q(11, 10) + max(shift.values()) if spread else G * Q(51, 100)
    sgn = (-1, 1)
    depth = {}
    for i, (_, fl, s, key) in enumerate(sorted(folds, key=lambda f: (f[0], f[1], f[2], str(f[3])))):
        depth[fl, s, key] = sgn[s] * (X0 + tiny * (i + 1))
    xend = {e: sgn[at[e][1]] * (X0 - shift[e]) for e in at}
    comps, todo, mate = [], set(at), {}
    for s, a, b in upper:
        mate[a], mate[b] = (b, s, a), (a, s, a)
    while todo:
        e0 = e = min(todo, key=str)
        folds, heights, s = [], [], Q(0)
        x = start = None
        while True:
            # up at the end e, coming from the panel of A that ends there
            todo.discard(e)
            h, side = at[e]
            if start is None:
                x = start = xend[e] - sgn[side] * G  # begin inside this panel
            s += abs(xend[e] - x)
            for k, (b, t) in enumerate(step.folds):
                heights.append(base[h] + k)
                folds.append((s + b, s + t))
            s += step.length
            x = xend[e] - sgn[side] * step.back
            heights.append(base[h] + m)
            f, us, key = mate[e]
            assert us == side
            X = depth[1, us, key]
            s += abs(X - x)
            folds.append((s, s))
            # down at the end f
            todo.discard(f)
            h, side = at[f]
            x = xend[f] - sgn[side] * step.back
            s += abs(X - x)
            for k, (b, t) in enumerate(reversed(step.folds)):
                heights.append(base[h] + m - k)
                folds.append((s + step.length - b, s + step.length - t))
            s += step.length
            x = xend[f]
            # along the lower floor to the next end
            side = 1 - side
            while A[h][side][0] == "fold":
                h2 = A[h][side][1]
                X = depth[0, side, min(h, h2)]
                s += abs(X - x)
                heights.append(base[h])
                folds.append((s, s))
                x, h, side = X, h2, 1 - side
            e = A[h][side][1]
            if e == e0:
                s += abs(start - x)
                break
        d = sgn[at[e0][1]]
        comps.append(dict(length=s, folds=folds, heights=heights, start=((d, 0), (0, 1), (start, 0))))
    return comps


def length(comps):
    return sum(c["length"] for c in comps)


# ------------------------------------------------------------------ plat closures as diagrams, for comparison
def plat_diagram(n, caps, braid):
    """Gauss code of the closed link: the caps, the braid drawn as a braid, the caps again.  Independent of plat()."""
    mate = {}
    for a, b in caps:
        mate[a], mate[b] = b, a
    seen, out, m = set(), [], len(braid)
    passages = {}
    for p0 in range(1, n + 1):
        if p0 in seen:
            continue
        p, g = p0, []
        while True:
            seen.add(p)  # down
            for j, x in enumerate(braid):
                i = abs(x)
                if p in (i, i + 1):
                    # generator i > 0: the strand from i to i+1 (going down) is under
                    over = (p == i) == (x < 0)
                    g.append((j, over, +1))
                    p = 2 * i + 1 - p
            p = mate[p]
            for j in range(m - 1, -1, -1):
                i = abs(braid[j])
                if p in (i, i + 1):
                    p = 2 * i + 1 - p
                    over = (p == i) == (braid[j] < 0)
                    g.append((j, over, -1))
            seen.add(p)
            p = mate[p]
            if p == p0:
                break
        out.append(g)
    dirs = {}
    for g in out:
        for j, o, d in g:
            dirs.setdefault(j, []).append(d)
    return [[(j, o, (-1 if braid[j] > 0 else 1) * dirs[j][0] * dirs[j][1]) for j, o, d in g] for g in out]
