"""Exact checker for folded ribbon links of width 1.  Python standard library only.

It knows nothing about how a ribbon was constructed.  A ribbon link is a list of closed strips.  A strip is
    length  L                      (the strip is [0, L] x [-1/2, 1/2], the ends are glued by the folding)
    folds   (b_0, t_0), ...        fold k joins (b_k, -1/2) to (t_k, 1/2)
    heights h_0, ..., h_{n-1}      panel k lies between fold k-1 and fold k
    start   (M, v)                 panel 0 is mapped by p -> M p + v
All numbers are rational.  check() verifies, with fractions and without rounding, that
 (F1) the folds are disjoint segments of the strip, in cyclic order;
 (C)  reflecting in fold after fold closes up after the length L;
 (H)  all panels of all strips have different heights;
 (F2) if the height of a panel is strictly between the heights of the two panels at a fold, then the image of the
      panel is disjoint from the image of the fold (both closed);
 (D)  optionally: the images of all folds are pairwise disjoint in the plane.
(F1) and (F2) are the conditions of the article.  They imply that the panels at their heights, joined by vertical
walls over the folds, are disjoint embedded bands in space.  diagram() reads the link of their core lines from an
exact projection.
"""
from fractions import Fraction as Q
from bisect import bisect_left

HALF = Q(1, 2)


class Reject(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Reject(why)


# ------------------------------------------------------------------ geometry
def apply(A, p):
    (a, b), (c, d), (e, f) = A
    return (a * p[0] + b * p[1] + e, c * p[0] + d * p[1] + f)


def reflect_after(A, P, R):
    """Reflection in the line PR, composed after A."""
    dx, dy = R[0] - P[0], R[1] - P[1]
    n = dx * dx + dy * dy
    c, s = (dx * dx - dy * dy) / n, 2 * dx * dy / n
    (a, b), (g, d), (e, f) = A
    e, f = e - P[0], f - P[1]
    return ((c * a + s * g, c * b + s * d), (s * a - c * g, s * b - c * d),
            (c * e + s * f + P[0], s * e - c * f + P[1]))


def unfold(strip):
    """Check (F1), (C); return images of folds and panels."""
    L, F, H = Q(strip["length"]), [(Q(b), Q(t)) for b, t in strip["folds"]], strip["heights"]
    n = len(F)
    need(n >= 2 and len(H) == n, "a closed strip needs as many panels as folds, at least two")
    for k in range(n - 1):
        need(F[k][0] < F[k + 1][0] and F[k][1] < F[k + 1][1], f"F1: folds {k} and {k + 1} meet in the strip")
    A = tuple(tuple(Q(x) for x in row) for row in strip["start"])
    (a, b), (c, d), _ = A
    need(a * a + c * c == 1 and b * b + d * d == 1 and a * b + c * d == 0, "start is not an isometry")
    maps, seg = [A], []
    for k in range(n):
        P, R = apply(A, (F[k][0], -HALF)), apply(A, (F[k][1], HALF))
        seg.append((P, R))
        A = reflect_after(A, P, R)
        maps.append(A)
    # closing: A_n(s + L, eps t) = A_0(s, t)
    kind = None
    for eps in (1, -1):
        if all(apply(A, (s + L, eps * t)) == apply(maps[0], (s, t)) for s, t in ((0, 0), (1, 0), (0, 1))):
            kind = eps
    need(kind is not None, "closing: the strip does not close up")
    b, t = F[0]
    nxt = (b + L, t + L) if kind == 1 else (t + L, b + L)
    need(F[-1][0] < nxt[0] and F[-1][1] < nxt[1], "F1: the last fold meets the first one")
    panels = [seg[k - 1] + seg[k] for k in range(n)]
    core = [apply(maps[k], ((F[k][0] + F[k][1]) / 2, Q(0))) for k in range(n)]
    return dict(kind=kind, seg=seg, panels=panels, core=core, L=L, heights=H)


def box(pts):
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    return (min(xs), max(xs), min(ys), max(ys))


def boxes_apart(a, b):
    return a[1] < b[0] or b[1] < a[0] or a[3] < b[2] or b[3] < a[2]


def hull4(p):
    """The panel p = (bottom, top of one fold, bottom, top of the next) as a convex quadrilateral in order."""
    return [p[0], p[1], p[3], p[2]]


def segment_meets_panel(s, p):
    """Closed segment against closed convex quadrilateral: separating lines parallel to a side of either set."""
    q = hull4(p)
    dirs = [(q[i][0] - q[i - 1][0], q[i][1] - q[i - 1][1]) for i in range(4)] + [(s[1][0] - s[0][0], s[1][1] - s[0][1])]
    for dx, dy in dirs:
        u = [dx * y - dy * x for x, y in q]
        v = [dx * y - dy * x for x, y in s]
        if max(u) < min(v) or max(v) < min(u):
            return False
    return True


def orient(a, b, c):
    x = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return (x > 0) - (x < 0)


def segments_meet(s, t):
    if boxes_apart(box(s), box(t)):
        return False
    a, b, c, d = orient(*s, t[0]), orient(*s, t[1]), orient(*t, s[0]), orient(*t, s[1])
    return a * b <= 0 and c * d <= 0


class Boxes:
    """Bounding boxes of the panels in the order of their heights, in a binary tree."""

    def __init__(self, items):
        n = 1
        while n < len(items):
            n *= 2
        self.n, self.items, self.t = n, items, [None] * (2 * n)
        for i, p in enumerate(items):
            self.t[n + i] = box(p)
        for i in range(n - 1, 0, -1):
            a, b = self.t[2 * i], self.t[2 * i + 1]
            self.t[i] = a if b is None else (min(a[0], b[0]), max(a[1], b[1]), min(a[2], b[2]), max(a[3], b[3]))

    def hit(self, s, lo, hi):
        """Index of a panel with lo < index < hi that meets the segment s, or None."""
        bs, tests, todo = box(s), 0, [(1, 0, self.n)]
        while todo:
            i, a, b = todo.pop()
            if a >= hi or b <= lo + 1 or self.t[i] is None:
                continue
            if boxes_apart(self.t[i], bs):
                continue
            if b - a == 1:
                if segment_meets_panel(s, self.items[a]):
                    return a
                continue
            m = (a + b) // 2
            todo += [(2 * i, a, m), (2 * i + 1, m, b)]
        return None


def all_disjoint(segs):
    """Are closed segments pairwise disjoint?  Shamos-Hoey sweep in the direction of the second coordinate."""
    S = []
    for p, r in segs:
        if p[1] == r[1]:  # not needed for our ribbons; fall back to all pairs
            return not any(segments_meet(segs[i], segs[j]) for i in range(len(segs)) for j in range(i))
        S.append((p, r) if p[1] < r[1] else (r, p))
    slope = [(r[0] - p[0]) / (r[1] - p[1]) for p, r in S]
    events = sorted([(p[1], 0, i) for i, (p, r) in enumerate(S)] + [(r[1], 1, i) for i, (p, r) in enumerate(S)])
    status = []

    def where(x, y):
        lo, hi = 0, len(status)
        while lo < hi:
            m = (lo + hi) // 2
            j = status[m]
            xj = S[j][0][0] + slope[j] * (y - S[j][0][1])
            if xj == x:
                return m, True
            lo, hi = (m + 1, hi) if xj < x else (lo, m)
        return lo, False

    for y, kind, i in events:
        if kind == 0:
            k, equal = where(S[i][0][0], y)
            if equal or (k and segments_meet(S[i], S[status[k - 1]])) or (k < len(status) and segments_meet(S[i], S[status[k]])):
                return False
            status.insert(k, i)
        else:
            k, _ = where(S[i][1][0], y)
            if k >= len(status) or status[k] != i:
                return False
            status.pop(k)
            if 0 < k < len(status) and segments_meet(S[status[k - 1]], S[status[k]]):
                return False
    return True


def check(ribbon, strong=False):
    comps = [unfold(s) for s in ribbon]
    order = sorted((h, c, k) for c, C in enumerate(comps) for k, h in enumerate(C["heights"]))
    need(all(a[0] != b[0] for a, b in zip(order, order[1:])), "heights: two panels have the same height")
    rank = {(c, k): i for i, (h, c, k) in enumerate(order)}
    tree = Boxes([comps[c]["panels"][k] for h, c, k in order])
    for c, C in enumerate(comps):
        n = len(C["heights"])
        for k in range(n):
            a, b = sorted((rank[c, k], rank[c, (k + 1) % n]))
            if b - a > 1:
                x = tree.hit(C["seg"][k], a, b)
                need(x is None, f"F2: a panel between the two panels at fold {k} of strip {c} meets the fold")
    if strong:
        need(all_disjoint([s for C in comps for s in C["seg"]]), "images: the images of two folds meet")
    return comps


# ------------------------------------------------------------------ the core link
def diagram(comps):
    """Project the core, a polygon in space with vertices (c_k, h_k), (c_k, h_{k+1}), along the direction (-kappa, 1, 0).
    The projection consists of horizontal segments (panels) and vertical ones (walls).  Returns, for every strip,
    the list of its passages (crossing, over?, sign)."""
    for kappa in (Q(0), Q(1, 1000003), Q(1, 999), Q(-1, 1009)):
        d = _diagram(comps, kappa)
        if d is not None:
            return d
    raise Reject("no regular projection found")


def _diagram(comps, kappa):
    hor, ver = [], []
    for c, C in enumerate(comps):
        n = len(C["heights"])
        X = [p[0] + kappa * p[1] for p in C["core"]]
        for k in range(n):
            hor.append((C["heights"][k], X[k - 1], X[k], C["core"][k - 1][1], C["core"][k][1], c, k))
            ver.append((X[k], C["heights"][k], C["heights"][(k + 1) % n], C["core"][k][1], c, k))
    hor.sort()
    hs = [h[0] for h in hor]
    visits = [[] for _ in comps]
    byx = {}
    for x, h0, h1, y, c, k in ver:
        lo, hi = min(h0, h1), max(h0, h1)
        for l2, h2 in byx.setdefault(x, []):
            if l2 <= hi and lo <= h2:
                return None
        byx[x].append((lo, hi))
        i = bisect_left(hs, lo) + 1
        while i < len(hor) and hs[i] < hi:
            h, xa, xb, ya, yb, c2, k2 = hor[i]
            i += 1
            if (xa < x) == (xb < x) and xa != x and xb != x:
                continue
            if xa == x or xb == x:
                return None
            y2 = ya + (yb - ya) * (x - xa) / (xb - xa)
            if y2 == y:
                raise Reject("the core line meets itself")
            # seen from y = -infinity: right-handed coordinates (x, h), the smaller y is on top
            over_is_wall = y < y2
            dw, dp = (1 if h1 > h0 else -1), (1 if xb > xa else -1)
            sign = -dp * dw if over_is_wall else dp * dw  # det(over direction, under direction)
            X = (c, k, c2, k2)
            visits[c].append((k, 1, abs(h - h0), X, over_is_wall, sign))
            visits[c2].append((k2, 0, abs(x - xa), X, not over_is_wall, sign))
    names, out = {}, []
    for v in visits:
        v.sort(key=lambda r: r[:3])
        out.append([(names.setdefault(r[3], len(names)), r[4], r[5]) for r in v])
    return out


# ------------------------------------------------------------------ invariants of a diagram (Gauss code with signs)
def padd(a, b, m=1):
    r = dict(a)
    for e, c in b.items():
        r[e] = r.get(e, 0) + m * c
        if not r[e]:
            del r[e]
    return r


def pmul(a, b):
    r = {}
    for e, c in a.items():
        for f, d in b.items():
            r[e + f] = r.get(e + f, 0) + c * d
    return {e: c for e, c in r.items() if c}


def pdiv(a, b):
    """Exact division of Laurent polynomials."""
    a, q, lb = dict(a), {}, max(b)
    while a:
        e = max(a)
        c, r = divmod(a[e], b[lb])
        assert r == 0
        q[e - lb] = c
        a = padd(a, pmul({e - lb: c}, b), -1)
    return q


def unit(p):
    """Normal form up to multiplication by +-t^k."""
    if not p:
        return ()
    lo = min(p)
    s = 1 if p[lo] > 0 else -1
    return tuple((e - lo, s * p[e]) for e in sorted(p))


def reverse(u):
    return unit({-e: c for e, c in u})


def pdet(M):
    """Determinant of a matrix of Laurent polynomials (Bareiss)."""
    M, n, sign, prev = [r[:] for r in M], len(M), 1, {0: 1}
    for k in range(n - 1):
        piv = next((i for i in range(k, n) if M[i][k]), None)
        if piv is None:
            return {}
        if piv != k:
            M[k], M[piv], sign = M[piv], M[k], -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                x = padd(pmul(M[i][j], M[k][k]), pmul(M[i][k], M[k][j]), -1)
                M[i][j] = pdiv(x, prev) if x else {}
        prev = M[k][k]
    return {e: sign * c for e, c in M[n - 1][n - 1].items()} if n else {0: 1}


def alexander(gauss):
    """Alexander polynomial (one variable) up to units.  The generators are the overpasses; an arc that goes under
    overpasses is expressed by them."""
    over_arc, arcs = {}, []  # arcs: component, passages between undercrossings
    for c, g in enumerate(gauss):
        if not any(not o for _, o, _ in g):
            return {} if len(gauss) > 1 or g else {0: 1}
        i0 = next(i for i, v in enumerate(g) if not v[1])
        cyc = g[i0 + 1:] + g[:i0 + 1]
        cur = []
        chain = []
        for v in cyc:
            if v[1]:
                cur.append(v[0])
            else:
                chain.append((cur, v))
                cur = []
        arcs.append(chain)
    gen = {}
    for c, chain in enumerate(arcs):
        for k, (ov, _) in enumerate(chain):
            if ov or not any(o for o, _ in chain) and k == 0:
                gen[c, k] = len(gen)
                for x in ov:
                    over_arc[x] = gen[c, k]
    n, rows = len(gen), []
    for c, chain in enumerate(arcs):
        m = len(chain)
        k0 = next(k for k in range(m) if (c, k) in gen)
        val = [{} for _ in range(n)]
        val[gen[c, k0]] = {0: 1}
        for i in range(m):
            k = (k0 + i) % m
            x, _, s = chain[k][1]
            o = over_arc[x]
            val = [pmul(v, {s: 1}) for v in val]
            val[o] = padd(val[o], {0: 1, s: -1})
            j = (k + 1) % m
            if (c, j) in gen:
                row = val[:]
                row[gen[c, j]] = padd(row[gen[c, j]], {0: 1}, -1)
                rows.append(row)
                val = [{} for _ in range(n)]
                val[gen[c, j]] = {0: 1}
    return pdet([r[:-1] for r in rows[:-1]])


def pd_code(gauss):
    """Planar diagram: at every crossing the four edges counterclockwise, beginning with the lower one that comes in."""
    ends, first = {}, 0
    for g in gauss:
        n = len(g)
        for i, (x, o, s) in enumerate(g):
            ends.setdefault(x, {})[o] = (first + i, first + (i + 1) % n, s)
        first += n
    X = []
    for v in ends.values():
        (ui, uo, s), (oi, oo, _) = v[False], v[True]
        X.append((ui, oo, uo, oi) if s > 0 else (ui, oi, uo, oo))
    return X


def bracket(gauss):
    """Kauffman bracket in the variable A, up to +-A^k (so orientations do not matter)."""
    X, loops = pd_code(gauss), sum(not g for g in gauss)
    delta = {2: -1, -2: -1}
    state, open_ends = {(): {0: 1}}, set()
    while X:
        x = max(X, key=lambda y: (sum(e in open_ends for e in y), -min(y)))
        X.remove(x)
        new = {}
        for pairs, p in state.items():
            for (a, b), (c, d), m in (((x[0], x[1]), (x[2], x[3]), 1), ((x[0], x[3]), (x[1], x[2]), -1)):
                link, q = {}, pmul(p, {m: 1})
                for u, w in pairs:
                    link[u], link[w] = w, u
                for u, w in ((a, b), (c, d)):
                    # join the ends u and w; an end that is already present is continued
                    if u == w:
                        q = pmul(q, delta)
                        continue
                    if u in link and link[u] == w:
                        del link[u], link[w]
                        q = pmul(q, delta)
                        continue
                    if u in link:
                        u2 = link.pop(u)
                        del link[u2]
                        u = u2
                    if w in link:
                        w2 = link.pop(w)
                        del link[w2]
                        w = w2
                    link[u], link[w] = w, u
                key = tuple(sorted((u, w) for u, w in link.items() if u < w))
                new[key] = padd(new.get(key, {}), q)
        state = {k: v for k, v in new.items() if v}
        open_ends ^= {e for e in x if x.count(e) == 1}
    (p,) = state.values()
    for _ in range(loops):
        p = pmul(p, delta)
    return pdiv(p, delta)


def same_up_to_mirror(p, q):
    return unit(p) in (unit(q), reverse(unit(q)))


def linking(gauss):
    m = len(gauss)
    where = {}
    for c, g in enumerate(gauss):
        for x, o, s in g:
            where.setdefault(x, []).append((c, s))
    L = {}
    for (a, s), (b, _) in where.values():
        if a != b:
            L[min(a, b), max(a, b)] = L.get((min(a, b), max(a, b)), 0) + s
    return sorted(abs(L.get((a, b), 0)) // 2 for b in range(m) for a in range(b))
