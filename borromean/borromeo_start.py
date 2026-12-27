"""Starting point for the search for short Borromean rings made of paper bands of width 1.
Floating point and SnapPy: this file proves nothing. Needs numpy and snappy (pip install snappy).

  python borromeo_start.py link     the construction of total length 2 + 2 + 8 = 12, its sublinks, one positive and three broken controls
  python borromeo_start.py stacks   all stacks of two or three optimal triangular Moebius bands (length sqrt 3 each) in one triangle

Construction. C is a strip of width 1 and length 8, folded by four creases across the strip into four layers t1, t2, t3, t4 over the
rectangle 0 < x < 1, 0 < y < 2; creases (t1,t2) and (t3,t4) at y = 2, (t2,t3) and (t4,t1) at y = 0. A and B are flattened rings of length 2
(two creases, along x = 0 and x = 1). A lies over 0 < y < 1 and surrounds t2, t1; B lies over 1 < y < 2 and surrounds t1, t4.
Order of the sheets from below: A, t2, B, t1, A, t4, B, t3. C runs through A and B as the commutator a b a^-1 b^-1."""
import collections, itertools, math, sys
import numpy as np
import snappy
from spherogram import Crossing, Link


def link_from(curves):
    """closed polygons (lists of (x, y, z)) -> spherogram link; crossings are read in the projection to (x, y)"""
    X, ev = [], collections.defaultdict(list)
    S = [(i, a, np.array(c[a], float), np.array(c[(a + 1) % len(c)], float)) for i, c in enumerate(curves) for a in range(len(c))]
    for (i, a, P, Q), (j, b, R, T) in itertools.combinations(S, 2):
        if i == j and abs(a - b) in (1, len(curves[i]) - 1): continue
        e, f, g = Q - P, T - R, R - P; D = e[0] * f[1] - e[1] * f[0]
        if abs(D) < 1e-12: continue  # parallel segments: keep them apart in the projection yourself
        s, t = (g[0] * f[1] - g[1] * f[0]) / D, (g[0] * e[1] - g[1] * e[0]) / D
        if 0 < s < 1 and 0 < t < 1:
            z = P[2] + s * e[2] - R[2] - t * f[2]; assert abs(z) > 1e-9, 'curves meet'
            ev[i].append((a + s, len(X), 0)); ev[j].append((b + t, len(X), 1)); X.append((D, z > 0))
    cs = [Crossing(str(k)) for k in range(len(X))]

    def slot(k, w):
        D, first_over = X[k]
        if (w == 0) != first_over: return 0, 2
        return (1, 3) if (D if not first_over else -D) > 0 else (3, 1)
    for L in map(sorted, ev.values()):
        for m, (_, k, w) in enumerate(L):
            _, k2, w2 = L[(m + 1) % len(L)]; cs[k][slot(k, w)[1]] = cs[k2][slot(k2, w2)[0]]
    return (Link(cs) if cs else None), len(curves) - len(ev)


def is_borromean(L):
    """isometry of the complements that carries meridians to meridians, so it is a statement about the link and not only about its complement"""
    if L is None or len(L.link_components) != 3: return False
    a, b = L.exterior(), snappy.Link('L6a4').exterior()
    for _ in range(20):
        try: return any(i.extends_to_link() for i in a.is_isometric_to(b, return_isometries=True))
        except RuntimeError: a.randomize(); b.randomize()
    return None


def report(name, curves):
    L, loose = link_from(curves)
    if L is None: print(f'{name}: no crossings, unlinked'); return
    M = [[int(t) for t in r] for r in L.linking_matrix()]; S = L.copy(); S.simplify('global')
    print(f'{name}: crossings {len(L.crossings)} -> {len(S.crossings)}, components that fall off {loose + S.unlinked_unknot_components}, linking {M}, Borromean: {is_borromean(S) if S.crossings else False}')


H = {'A1': 0, 't2': 1, 'B1': 2, 't1': 3, 'A2': 4, 't4': 5, 'B2': 6, 't3': 7}
OFF = {'t1': -.12, 't2': -.05, 't3': .06, 't4': .13}


def rings(h):
    def tube(y, lo, hi, d): return [(-.6, y - d, h[lo]), (.6, y - d, h[lo]), (.61, y + d, h[hi]), (-.61, y + d, h[hi])]
    # the outer crease (t2,t3) is drawn a little further out than the inner crease (t4,t1), otherwise their crossings are lost
    y = {('t1', 0): 0, ('t1', 1): 2, ('t2', 1): 2, ('t2', 0): -.1, ('t3', 0): -.1, ('t3', 1): 2, ('t4', 1): 2, ('t4', 0): 0}
    C = [(OFF[t], y[t, e], h[t]) for t, e in (('t1', 0), ('t1', 1), ('t2', 1), ('t2', 0), ('t3', 0), ('t3', 1), ('t4', 1), ('t4', 0))]
    return tube(.5, 'A1', 'A2', .04), tube(1.5, 'B1', 'B2', .05), C


def link():
    t = np.linspace(0, 2 * np.pi, 24, endpoint=False) + .1; o = 0 * t; Q = np.linalg.qr(np.random.default_rng(4).normal(size=(3, 3)))[0]
    report('control, three ellipses', [e @ Q for e in (np.stack([2 * np.cos(t), np.sin(t), o], 1), np.stack([o, 2 * np.cos(t), np.sin(t)], 1), np.stack([np.sin(t), o, 2 * np.cos(t)], 1))])
    A, B, C = rings(H)
    report('construction 2 + 2 + 8', [A, B, C]); report('  without A', [B, C]); report('  without B', [A, C]); report('  without C', [A, B])
    report('broken, A around t1 only', rings({**H, 'A1': 2.5})); report('broken, B around t2 too', rings({**H, 'B1': 1, 't2': 2}))
    # Three flattened rings, "each one passes through the next", with three separate crossing places: looks Borromean and falls apart.
    def loop(i, r=.8, l=3.2, d=.02):
        a = 2 * math.pi * i / 3; u, v = np.array([math.cos(a), math.sin(a)]), np.array([-math.sin(a), math.cos(a)]); c = -r * v; d *= 1 + .3 * i
        return [(*(c - u * l / 2), 0), (*(c + v * d), 1), (*(c + u * l / 2), 0), (*(c - v * d), -1)]
    P = [loop(i) for i in range(3)]; print('trap, pinwheel of three flattened rings:', end=' '); report('', pinwheel(P))


def pinwheel(P):
    """heights near the crossing of rings i and i+1 are set so that ring i surrounds ring i+1 there"""
    out = []
    for i, c in enumerate(P):
        c = [np.array(p, float) for p in c]; new = []
        for a in range(4):
            p, q = c[a], c[(a + 1) % 4]; top = 1 if a in (0, 1) else -1; new.append((*p[:2], 0)); cuts = []
            for j in ((i + 1) % 3, (i + 2) % 3):
                r, s = P[j][0], P[j][2]; e, f, g = q[:2] - p[:2], np.subtract(s, r)[:2], np.subtract(r, p)[:2]; D = e[0] * f[1] - e[1] * f[0]; t = (g[0] * f[1] - g[1] * f[0]) / D
                if 0 < t < 1: cuts.append((t, 2 if j == (i + 1) % 3 else 1))
            for t, z in sorted(cuts):
                for w in (t - .08, t + .08): new.append((*(p + w * (q - p))[:2], top * z))
        out.append(new)
    return out


PAIRS = [(0, 1), (1, 2), (0, 2)]


def stacks():
    """An optimal triangular band is three full sheets; its three pairs of sheets are joined along the three different sides. In a common stack a band is
    a set of three heights with a bijection sides -> pairs; along each side the folds of different bands must be nested or disjoint."""
    def bands(h):
        for p in itertools.permutations(PAIRS): yield tuple((h[a], h[b]) for a, b in p)

    def ok(p, q): return all(not (a < c < b < d or c < a < d < b) for (a, b), (c, d) in zip(p, q))
    V = [(0., 0.), (1., 0.), (.5, 3 ** .5 / 2)]

    def core(b, ts):
        P = [tuple((1 - t) * V[(s + 1) % 3][k] + t * V[(s + 2) % 3][k] for k in (0, 1)) for s, t in enumerate(ts)]; out = []
        for i, j in ((0, 1), (1, 2), (2, 0)): z = (set(b[i]) & set(b[j])).pop(); out += [(*P[i], z), (*P[j], z)]
        return out
    T = [(.50, .50, .50), (.37, .41, .45), (.66, .59, .55)]

    def lk(K, L):
        s = 0
        for a in range(0, 6, 2):
            for b in range(0, 6, 2):
                p, q, r, t = K[a], K[a + 1], L[b], L[b + 1]; e, f, g = np.subtract(q, p), np.subtract(t, r), np.subtract(r, p); D = e[0] * f[1] - e[1] * f[0]
                x, y = (g[0] * f[1] - g[1] * f[0]) / D, (g[0] * e[1] - g[1] * e[0]) / D
                if 0 < x < 1 and 0 < y < 1: s += (1 if D > 0 else -1) * (1 if p[2] > r[2] else -1)
        return abs(s) // 2
    two = collections.Counter(lk(core(a, T[0]), core(b, T[1])) for A in itertools.combinations(range(1, 6), 2) for a in bands((0, *A))
                              for b in bands([x for x in range(6) if x not in (0, *A)]) if ok(a, b))
    print('two bands: stacks', sum(two.values()), ', by linking number', dict(two)); res, hard = collections.Counter(), 0
    for A in itertools.combinations(range(1, 9), 2):
        A = (0, *A); r = [x for x in range(9) if x not in A]
        for B in itertools.combinations(r[1:], 2):
            B = (r[0], *B); C = [x for x in r if x not in B]
            for a in bands(A):
                for b in bands(B):
                    if not ok(a, b): continue
                    for c in bands(C):
                        if ok(a, c) and ok(b, c):
                            K = [core(x, t) for x, t in zip((a, b, c), T)]; k = tuple(sorted((lk(K[0], K[1]), lk(K[0], K[2]), lk(K[1], K[2])))); res[k] += 1
                            if k == (0, 0, 0):
                                # the vertical segments along the sides are single points in this projection: use the nine chords only
                                L, _ = link_from_chords(K)
                                if L is not None: L.simplify('global'); hard += len(L.crossings) > 0
    print('three bands: stacks', sum(res.values()), ', by the three linking numbers', dict(res)); print('stacks with all linking numbers 0 that do not simplify to the unlink:', hard)


def link_from_chords(K):
    e = 1e-3; out = []
    for c in K:
        g = np.mean([p[:2] for p in c], axis=0); new = []
        for k in range(0, 6, 2):
            p, q = np.array(c[k]), np.array(c[k + 1]); new += [tuple(p), tuple(q)]
            m = np.array([*(q[:2] + e * (q[:2] - g)), (q[2] + c[(k + 2) % 6][2]) / 2]); new.append(tuple(m))
        out.append(new)
    return link_from(out)


if __name__ == '__main__':
    {'link': link, 'stacks': stacks}.get(sys.argv[1] if len(sys.argv) > 1 else '', lambda: print(__doc__))()
