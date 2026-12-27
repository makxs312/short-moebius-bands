"""Shortens three folded strips together while the order of all layers stays fixed. Floating point; finds candidates, proves nothing.
State: for every band the heights of its pieces (a list of numbers, all different), the start point, the angles of the directions and the lengths.
Conditions as in SMOOTHING.md: (0) every piece has two positive sides, (a) every crease is disjoint from every piece whose height lies strictly between its two layers.
Every step is a linear program with a trust region, followed by Newton steps for the closing conditions."""
import math, os, sys
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
from scipy.optimize import linprog


class Link:
    def __init__(s, heights):
        s.H = [list(h) for h in heights]; s.m = [len(h) for h in s.H]; s.N = sum(s.m); s.off = np.cumsum([0] + s.m); z = np.array([v for h in s.H for v in h], float); s.z = z
        s.nxt = np.concatenate([o + (np.arange(m) + 1) % m for o, m in zip(s.off, s.m)]).astype(int); s.prv = np.argsort(s.nxt)
        lo, hi = np.minimum(z, z[s.nxt]), np.maximum(z, z[s.nxt]); s.a = np.array([(i, q) for i in range(s.N) for q in range(s.N) if lo[i] < z[q] < hi[i]]).reshape(-1, 2).astype(int)
        s.n = 2 * s.N + 2 * len(s.m); s.band = np.concatenate([[k] * m for k, m in enumerate(s.m)]).astype(int)  # x = angles, lengths, start points

    def geom(s, X):
        N = s.N; th, L, B = X[:, :N], X[:, N:2 * N], X[:, 2 * N:].reshape(len(X), -1, 2); D = np.stack([np.cos(th), np.sin(th)], -1); S = D * L[..., None]; E = np.empty_like(S); clo = []
        for k, (o, m) in enumerate(zip(s.off, s.m)): c = np.cumsum(S[:, o:o + m], 1); E[:, o:o + m] = B[:, k:k + 1] + c; clo.append(c[:, -1])
        n = np.stack([-D[..., 1], D[..., 0]], -1); k = .5 / np.tan((th[:, s.nxt] - th) / 2); A = E - S; kp = k[:, s.prv]
        P = np.stack([A + D * kp[..., None] - n / 2, E - D * k[..., None] - n / 2, E + D * k[..., None] + n / 2, A - D * kp[..., None] + n / 2], 2); return P, np.concatenate(clo, 1), L - k - kp, L + k + kp

    @staticmethod
    def sep(A, B):
        out = None
        for S in (A, B):
            E = np.roll(S, -1, -2) - S if S.shape[-2] > 2 else S[..., 1:, :] - S[..., :1, :]; l = np.hypot(E[..., 0], E[..., 1]); bad = l < 1e-7; M = np.stack([E[..., 1], -E[..., 0]], -1) / np.maximum(l, 1e-12)[..., None]
            pa, pb = np.einsum('...kd,...pd->...kp', M, A), np.einsum('...kd,...pd->...kp', M, B); g = np.maximum(pb.min(-1) - pa.max(-1), pa.min(-1) - pb.max(-1)); g = np.where(bad, -9, g).max(-1); out = g if out is None else np.maximum(out, g)
        return out

    def margins(s, X):
        P, clo, a, b = s.geom(X); c = [a, b]
        if len(s.a): c.append(s.sep(P[:, s.a[:, 0], 1:3], P[:, s.a[:, 1]]))
        return np.concatenate(c, 1), clo

    def length(s, x): return x[s.N:2 * s.N].sum()

    def closing(s, x):
        K = np.zeros((2 * len(s.m), s.n)); N = s.N
        for k, (o, m) in enumerate(zip(s.off, s.m)):
            t, L = x[o:o + m], x[N + o:N + o + m]; K[2 * k, o:o + m] = -np.sin(t) * L; K[2 * k + 1, o:o + m] = np.cos(t) * L; K[2 * k, N + o:N + o + m] = np.cos(t); K[2 * k + 1, N + o:N + o + m] = np.sin(t)
        return K

    def fix(s, x, it=4):
        for _ in range(it): K = s.closing(x); x = x - np.linalg.pinv(K) @ s.margins(x[None])[1][0]
        return x


def descend(x, F, g=1e-6, iters=200, r=.03, tol=1e-7, cost=None):
    """shorten with all margins >= g; returns the point, its length and its smallest margin"""
    N = F.N; n = F.n; w = np.zeros(n); w[N:2 * N] = 1; w = w if cost is None else cost; c, k = (v[0] for v in F.margins(x[None])); E = np.eye(n) * 1e-7; stall = 0; start = min(c.min(), g)
    gauge = np.zeros((3, n)); gauge[0, 0] = 1; gauge[1, 2 * N] = 1; gauge[2, 2 * N + 1] = 1  # no motion of the whole picture
    for _ in range(iters):
        act = np.where(c < g + 6 * r)[0]; J = ((F.margins(x + E)[0][:, act] - c[act]) / 1e-7).T; low = c.min()
        b = c[act] - g if low >= g else np.maximum(c[act] - g, 0)
        res = linprog(w, A_ub=-J, b_ub=b, A_eq=np.vstack([F.closing(x), gauge]), b_eq=np.r_[-k, np.zeros(3)], bounds=[(-r, r)] * n, method='highs')
        if res.status: r /= 2; stall += 1
        else:
            y = F.fix(x + res.x); cy, ky = (v[0] for v in F.margins(y[None])); gain = w @ x - w @ y
            if cy.min() >= min(low, .6 * g) and gain > tol / 10:  # never below 0.6 g, and never worse than before if it is already below
                x, c, k = y, cy, ky; r = min(r * 1.6, .06); stall = stall + 1 if gain < tol else 0
            else: r /= 2.5
        if r < 1e-8 or stall > 8: break
    return x, F.length(x), c.min()


def widen(x, F, cap, iters=60, r=.02):
    """largest margin with length <= cap"""
    N, n = F.N, F.n; c, k = (v[0] for v in F.margins(x[None])); E = np.eye(n) * 1e-7; gauge = np.zeros((3, n + 1)); gauge[0, 0] = gauge[1, 2 * N] = gauge[2, 2 * N + 1] = 1
    for _ in range(iters):
        act = np.where(c < c.min() + 6 * r)[0]; J = ((F.margins(x + E)[0][:, act] - c[act]) / 1e-7).T; w = np.zeros(n + 1); w[N:2 * N] = 1
        res = linprog(np.r_[np.zeros(n), -1], A_ub=np.vstack([np.c_[-J, np.ones(len(act))], w]), b_ub=np.r_[c[act], cap - F.length(x)], A_eq=np.vstack([np.c_[F.closing(x), np.zeros(2 * len(F.m))], gauge]), b_eq=np.r_[-k, np.zeros(3)], bounds=[(-r, r)] * n + [(None, None)], method='highs')
        if res.status: r /= 2
        else:
            y = F.fix(x + res.x[:-1]); cy, ky = (v[0] for v in F.margins(y[None]))
            if cy.min() > c.min() + 1e-9: x, c, k = y, cy, ky; r = min(r * 1.5, .05)
            else: r /= 2.5
        if r < 1e-7: break
    return x, F.length(x), c.min()


def from_stack(kind, line, t=.004):
    """a slightly opened folding of a stack of stacks/*.txt"""
    import realise as R
    arcs = R.parse(line); mar, dx, data = R.solve(kind, arcs); y = R.build(kind, arcs, dx, data, t)[4]; B = data[3]; o = 0; th, L, S = [], [], []
    for c in B: m = len(c); S += list(y[o:o + 2]); th += list(y[o + 2:o + 2 + m]); L += list(y[o + 2 + m:o + 2 + 2 * m]); o += 2 + 2 * m
    return np.array(th + L + S), Link([[i for i, _ in c] for c in B])


def core(x, F):
    """centre lines in space with vertical steps at the creases"""
    P = F.geom(x[None])[0][0]; W = (P[:, 1] + P[:, 2]) / 2; out = []
    for o, m in zip(F.off, F.m):
        c = []
        for i in range(o, o + m): c += [(*W[F.prv[i]], F.z[i]), (*W[i], F.z[i])]
        out.append(c)
    return out


def is_link(x, F, seed=5):
    from borromeo_start import link_from, is_borromean
    Q = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))[0]; L, loose = link_from([[tuple(np.array(p) * (1, 1, .1) @ Q) for p in c] for c in core(x, F)])
    if L is None or loose: return False
    L.simplify('global'); return bool(is_borromean(L))


GAPS = (.01, .005, .002, .001, .0004, .0001)


def polish(x, F, gaps=GAPS, iters=60, cap=None):
    """descent with smaller and smaller margins; returns the last point, its length, and the length extrapolated to margin 0. Stops early if the forecast stays above cap"""
    seq = []
    for g in gaps:
        x, l, m = descend(x, F, g=g, iters=iters)
        if m < g * .4: x, _, m = widen(x, F, l + 40 * g, iters=15); x, l, m = descend(x, F, g=g, iters=iters)
        seq.append((m, l))
        if cap is not None and len(seq) >= 3:
            (a, u), (b, v) = seq[-2:]
            if abs(a - b) > 1e-9 and v - b * (u - v) / (a - b) > cap: break
    (a, u), (b, v) = seq[-2:]; lim = v - b * (u - v) / (a - b) if a > b * 1.2 else v
    return x, seq[-1][1], lim, seq


def read(line):
    """a line `S ...` of anneal.cpp -> (x, Link)"""
    w = line.split('|'); m = list(map(int, w[1].split())); z = list(map(int, w[2].split())); v = np.array(w[3].split(), float).reshape(-1, 2); o = np.cumsum([0] + m); th, L, B, H = [], [], [], []
    for k, n in enumerate(m):
        p = v[o[k]:o[k + 1]]; e = np.roll(p, -1, 0) - p; a = np.arctan2(e[:, 1], e[:, 0])
        th += list(a); L += list(np.hypot(*e.T)); B += list(p[0]); H.append(z[o[k]:o[k + 1]])
    return np.array(th + L + B), Link(H)


def identify(x, F, seed=5):
    """(three components without loose parts, Borromean rings, numbers of crossings of the three sublinks) by SnapPy"""
    from borromeo_start import link_from, is_borromean
    Q = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))[0]; K = [[tuple(np.array(p) * (1, 1, .1) @ Q) for p in c] for c in core(x, F)]; L, loose = link_from(K)
    if L is None or loose: return False, False, None
    L.simplify('global'); sub = []
    for k in range(3):
        J, _ = link_from(K[:k] + K[k + 1:])
        if J is not None: J.simplify('global')
        sub.append(0 if J is None else len(J.crossings))
    return True, bool(is_borromean(L)), sub
