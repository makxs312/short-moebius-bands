"""Can a stack be folded from paper? In a stack all layers have the same shape and folds lie on top of each other; real folds must keep clear of the layers between them.
  python realise.py tri|right file [t]
For every line `M ...` of the file that is a Borromean stack the program varies directions, lengths and positions of the three strips to first order (linear programming) so that
 (0) both sides of every piece on the edges of the paper become positive,
 (a) every crease moves away from every layer whose height lies strictly between the two layers that it joins.
A positive margin means that the stack is a limit of flat foldings with ordered layers. Then it builds such a folding for a small t with full nonlinear geometry, tests (0) and (a)
again on the real polygons and asks SnapPy for the link of the centre lines. Control: neighbouring layers are exchanged so that two folds along one side
cross; such a stack does not exist, and the margin must not be positive. Floating point: this finds candidates and proves nothing."""
import collections, math, sys
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import linprog
from borromeo_start import link_from, is_borromean
from check_stacks import parse, bands, curves, identify

r3 = math.sqrt(3)
# corners of the polygon and, for every side, its two corners; outward normals follow from the opposite corner
SHAPE = {'tri': ([(0, 0), (2 / r3, 0), (1 / r3, 1)], [(0, 1), (1, 2), (2, 0)]), 'right': ([(0, 0), (0, 1), (1, 1)], [(0, 1), (0, 2), (1, 2)])}


def setup(kind, arcs, strict=True):
    V, side = SHAPE[kind]; V = np.array(V, float); mid = [(V[a] + V[b]) / 2 for a, b in side]; nor = []
    for a, b in side: e = V[b] - V[a]; n = np.array([e[1], -e[0]]) / np.hypot(*e); c = V[3 - a - b] - V[a]; nor.append(-n if n @ c > 0 else n)
    B = bands(kind, arcs, strict); th, L, base = [], [], []
    for c in B:
        w = [mid[p] for _, p in c]; d = [w[k] - w[k - 1] for k in range(len(c))]  # piece k runs from crease k-1 to crease k
        a = [math.atan2(*e[::-1]) for e in d]; th.append(a); L.append([math.hypot(*e) for e in d]); base.append(w[-1])
    x = np.concatenate([np.r_[p, a, l] for p, a, l in zip(base, th, L)]); return V, side, nor, B, x


def geometry(B, x):
    """per band: right and left ends of the crease after every piece, seen from that piece; closing error"""
    out, clo, o = [], [], 0
    for c in B:
        m = len(c); p0, th, L = x[o:o + 2], x[o + 2:o + 2 + m], x[o + 2 + m:o + 2 + 2 * m]; o += 2 + 2 * m
        d = np.c_[np.cos(th), np.sin(th)]; W = p0 + np.cumsum(d * L[:, None], 0); n = np.c_[-d[:, 1], d[:, 0]]; k = .5 / np.tan((np.roll(th, -1) - th) / 2)
        out.append((W - d * k[:, None] - n / 2, W + d * k[:, None] + n / 2, d)); clo.append(W[-1] - p0)
    return out, np.concatenate(clo)


def layers(B, g):
    """layer -> its four corners (start right, end right, end left, start left) and direction; crease -> (layer, layer, ends)"""
    P, C = {}, []
    for c, (r, l, d) in zip(B, g):
        for k in range(len(c)): P[c[k][0]] = (np.array([l[k - 1], r[k], l[k], r[k - 1]]), d[k]); C.append((c[k][0], c[(k + 1) % len(c)][0], c[k][1], np.array([r[k], l[k]])))
    return P, C


def rows(kind, arcs, V, side, nor, B, x):
    """all quantities that vanish in the limit and must become positive, and the closing error"""
    g, clo = geometry(B, x); P, C = layers(B, g); out = []
    for i, (q, d) in P.items():
        for a, b in ((q[0], q[1]), (q[3], q[2])): out.append((b - a) @ d)
    P0, C0 = rows.limit
    for (a, b, s, e), (_, _, _, e0) in zip(C, C0):
        for q in range(min(a, b) + 1, max(a, b)):
            for c in side[s]:
                E = e[np.argmin(np.hypot(*(e0 - V[c]).T))]
                for v, v0 in zip(P[q][0], P0[q][0]):
                    if np.hypot(*(v0 - V[c])) < 1e-6: out.append(nor[s] @ (E - v))
    return np.array(out), clo


def solve(kind, arcs, strict=True):
    V, side, nor, B, x = setup(kind, arcs, strict); g, clo = geometry(B, x); assert abs(clo).max() < 1e-9; rows.limit = layers(B, g); f, c = rows(kind, arcs, V, side, nor, B, x); h = 1e-6; J, K = [], []
    for k in range(len(x)): y = x.copy(); y[k] += h; z = x.copy(); z[k] -= h; f1, c1 = rows(kind, arcs, V, side, nor, B, y); f2, c2 = rows(kind, arcs, V, side, nor, B, z); J.append((f1 - f2) / (2 * h)); K.append((c1 - c2) / (2 * h))
    J, K = np.array(J).T, np.array(K).T; act = f < 1e-6; assert f.min() > -1e-9, 'the limit is not what it should be'
    res = linprog(np.r_[np.zeros(len(x)), -1], A_ub=np.c_[-J[act], np.ones(act.sum())], b_ub=np.zeros(act.sum()), A_eq=np.c_[K, np.zeros(len(K))], b_eq=np.zeros(len(K)), bounds=[(-1, 1)] * len(x) + [(None, 1)], method='highs')
    return res.x[-1], res.x[:-1], (V, side, nor, B, x, K)


def distance_sign(A, Q):
    """largest gap between a segment and a convex polygon over the normals of their sides; positive = disjoint"""
    best = -9
    for X in (A, Q):
        for k in range(len(X)):
            e = X[(k + 1) % len(X)] - X[k]; l = np.hypot(*e)
            if l > 1e-9: n = np.array([e[1], -e[0]]) / l; a, b = A @ n, Q @ n; best = max(best, b.min() - a.max(), a.min() - b.max())
    return best


def build(kind, arcs, dx, data, t):
    V, side, nor, B, x, K = data; y = x + t * dx
    for _ in range(8): _, c = geometry(B, y); y = y - np.linalg.pinv(K) @ c
    g, c = geometry(B, y); P, C = layers(B, g); low = min(min((q[1] - q[0]) @ d, (q[2] - q[3]) @ d) for q, d in P.values())
    for a, b, s, e in C:
        for q in range(min(a, b) + 1, max(a, b)): low = min(low, distance_sign(e, P[q][0]))
    o, lam, core = 0, 0, []
    for band, (r, l, d) in zip(B, g):
        m = len(band); lam += y[o + 2 + m:o + 2 + 2 * m].sum(); o += 2 + 2 * m; W = (r + l) / 2; pts = []
        for k in range(m): pts += [(*W[k - 1], band[k][0]), (*W[k], band[k][0])]
        core.append(pts)
    Q = np.linalg.qr(np.random.default_rng(5).normal(size=(3, 3)))[0]
    return low, abs(c).max(), lam, [[tuple(np.array(p) * (1, 1, .1) @ Q) for p in c] for c in core], y


if __name__ == '__main__':
    kind = sys.argv[1]; t = float(sys.argv[3]) if len(sys.argv) > 3 else .002; num = collections.Counter(); ctl = []
    for k, line in enumerate(l for l in open(sys.argv[2]) if l.startswith('M ')):
        arcs = parse(line)
        if not identify(curves(kind, arcs))[0]: num['not Borromean, skipped'] += 1; continue
        for i in range(0, len(arcs) - 1, 4):
            sw = {i: i + 1, i + 1: i}; new = [(p, sw.get(a, a), sw.get(b, b)) for p, a, b in arcs]
            try: bands(kind, new)
            except ValueError: ctl.append(solve(kind, new, False)[0])
        mar, dx, data = solve(kind, arcs)
        if mar < 1e-6: num['Borromean, no first-order solution'] += 1; print(f'{k}: margin {mar:.1e}'); continue
        low, clo, lam, core, _ = build(kind, arcs, dx, data, t); L, loose = link_from(core); L.simplify('global'); ok = low > 0 and clo < 1e-9 and not loose and is_borromean(L)
        num['Borromean, folded with small t' if ok else 'Borromean, folding failed'] += 1; print(f'{k}: margin {mar:.4f}, t = {t}: length {lam:.5f}, smallest gap {low:.2e}, Borromean from the real centre lines: {bool(ok)} |{line.split("|")[1].rstrip()}')
    print(dict(num)); print(f'control: {len(ctl)} impossible stacks, largest margin {max(ctl):.1e}')
