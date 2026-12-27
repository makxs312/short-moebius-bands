"""Finds the triangle moves for verify_moves.py and writes them into the link files.  python find_moves.py links/x.json [seconds]
Floating point (numpy) for the search. Only verify_moves.py decides whether the result is right."""
import json, multiprocessing, random, sys, time
sys.dont_write_bytecode = True
import numpy as np
from fractions import Fraction as Q
import verify_moves as vm


def free(K, c, k, eps=1e-7):
    """floating-point version of vm.removable"""
    P = K[c]; n = len(P); a, v, b = P[k - 1], P[k], P[(k + 1) % n]; A, B, own = [], [], []
    for l, R in enumerate(K):
        for j in range(len(R)):
            if l == c and j in ((k - 1) % n, k): continue
            x, y = R[j], R[(j + 1) % len(R)]
            if l == c and j == (k + 1) % n: x = x + 1e-5 * (y - x)
            if l == c and j == (k - 2) % n: y = y + 1e-5 * (x - y)
            A.append(x); B.append(y)
    A, B = np.array(A), np.array(B); T = np.array([a, v, b]); e = [v - a, b - v, a - b]; s = B - A; nn = np.cross(e[0], e[1]); m = len(A)
    C = [np.tile(nn, (m, 1)), s] + [np.tile(x, (m, 1)) for x in e] + [np.cross(x, s) for x in e] + [np.tile(np.cross(nn, x), (m, 1)) for x in e] + [np.cross(nn, s)]; ok = np.zeros(m, bool)
    for w in C:
        l = np.linalg.norm(w, axis=1); g = l > 1e-9; w = w / np.where(g, l, 1)[:, None]; t = w @ T.T; q = np.stack([(w * A).sum(1), (w * B).sum(1)], 1); ok |= g & ((t.max(1) < q.min(1) - eps) | (q.max(1) < t.min(1) - eps))
    return ok.all()


def shrink(K, rnd, least=3):
    K = [list(P) for P in K]; out = []
    while True:
        o = [(c, k) for c, P in enumerate(K) if len(P) > least for k in range(len(P))]; rnd.shuffle(o); hit = next(((c, k) for c, k in o if free(K, c, k)), None)
        if hit is None: return K, out
        out.append([*hit]); del K[hit[0]][hit[1]]


def ncross(K, w):
    F = [np.array([(p[0] - w[0] * p[2], p[1] - w[1] * p[2]) for p in P]) for P in K]; S = np.concatenate([np.c_[P, np.roll(P, -1, 0)] for P in F]); n = len(S); i, j = np.triu_indices(n, 1); p, q, r, s = S[i, :2], S[i, 2:], S[j, :2], S[j, 2:]
    d = lambda a, b: a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]; return int(((d(q - p, r - p) * d(q - p, s - p) < -1e-12) & (d(s - r, p - r) * d(s - r, q - r) < -1e-12)).sum())


def tighten(K, mv, rnd, rounds):
    """pull vertices towards their neighbours by legal moves (insert the new point, remove the old one), then remove vertices again"""
    for _ in range(rounds):
        c = rnd.randrange(len(K)); P = K[c]; n = len(P); k = rnd.randrange(n); v = P[k]; g = (P[k - 1] + P[(k + 1) % n]) / 2; s = rnd.uniform(.2, .95); x = np.round((v + s * (g - v) + np.array([rnd.gauss(0, .03), rnd.gauss(0, .03), rnd.gauss(0, .3)])) * 1000) / 1000
        L = [list(R) for R in K]; L[c].insert(k + 1, x)
        if not free(L, c, k + 1) or not free(L, c, k): continue
        del L[c][k]; K = L; mv = mv + [[c, k, [str(Q(round(a * 1000), 1000)) for a in x]], [c, k]]
        if sum(map(len, K)) > 3 * len(K): K, m = shrink(K, rnd); mv = mv + m
    return K, mv


def view(K, rnd, tries):
    """(crossings, direction) of a good projection; fewer than 6 crossings mean that the direction is degenerate"""
    best = (99, None)
    for _ in range(tries):
        r, a = 10 ** rnd.uniform(-2.3, 1), rnd.uniform(0, 2 * np.pi); w = [round(r * np.cos(a), 4), round(r * np.sin(a), 4)]; x = ncross(K, w)
        if 6 <= x < best[0]: best = (x, w)
    return best


def pair(job):
    """moves for two polygons without the third one, until two separated triangles are left"""
    (A, B), seed = job; rnd = random.Random(seed)
    for _ in range(60):
        L, mv = shrink([A, B], rnd)
        for _ in range(15):
            if len(L[0]) == len(L[1]) == 3 and vm.apart(*[[tuple(p) for p in P] for P in L]): return mv
            L, mv = tighten(L, mv, rnd, 20)
    return None


def wander(K, mv, rnd, limit, t0):
    """random legal displacements of vertices, also outwards; accepted if the best projection does not get much worse"""
    views = [view(K, rnd, 40)[1] or [.1, .1] for _ in range(4)]; count = lambda L: min(((x if x >= 6 else 99), w) for w in views + [view(L, rnd, 6)[1] or [.1, .1]] for x in [ncross(L, w)]); E, w = count(K); size = np.array([1, 1, max(p[2] for P in K for p in P) - min(p[2] for P in K for p in P)])
    while time.time() - t0 < limit:
        if rnd.random() < .1: L, m = shrink(K, rnd)
        else:
            c = rnd.randrange(len(K)); k = rnd.randrange(len(K[c])); x = np.round((K[c][k] + size * np.array([rnd.gauss(0, 1) for _ in range(3)]) * rnd.choice((.05, .2, .6))) * 1000) / 1000; L = [list(R) for R in K]; L[c].insert(k + 1, x)
            if not free(L, c, k + 1) or not free(L, c, k): continue
            del L[c][k]; m = [[c, k, [str(Q(round(a * 1000), 1000)) for a in x]], [c, k]]
        F, v = count(L)
        if F <= E or rnd.random() < np.exp((E - F) / .5): K, mv, E, w = L, mv + m, F, v; views[rnd.randrange(4)] = v
        if E == 6: break
    return E, len(mv), mv, w


def link(job):
    start, seed, limit = job; rnd = random.Random(seed); t0 = time.time(); best = (99, 99, None, None)
    while time.time() - t0 < limit:
        K, mv = shrink(start, rnd); low, idle = 99, 0
        while idle < 6 and time.time() - t0 < limit:
            x, w = view(K, rnd, 150); best = min(best, (x, len(mv), mv, w), key=lambda b: b[:2])
            if x == 6: return best
            idle = 0 if x < low else idle + 1; low = min(low, x); K, mv = tighten(K, mv, rnd, 40)
        best = min(best, wander(K, mv, rnd, min(limit, time.time() - t0 + 12), t0), key=lambda b: b[:2])
        if best[0] == 6: return best
    return best


if __name__ == '__main__':
    f = sys.argv[1]; data = json.load(open(f)); K = [vm.centre_line(b) for b in data['bands']]; start = [[np.array([float(a) for a in p]) for p in P] for P in K]
    with multiprocessing.Pool(6) as pool: res = sorted(pool.map(link, [(start, s, float(sys.argv[2]) if len(sys.argv) > 2 else 40) for s in range(6)]), key=lambda b: b[:2]); two = pool.map(pair, [((start[i], start[j]), 1) for i, j in ((0, 1), (0, 2), (1, 2))])
    M = {'pairs': dict(zip(('01', '02', '12'), two))}; print('moves for the pairs:', [m and len(m) for m in two])
    print('crossings, moves:', [b[:2] for b in res])
    for b in res:
        M['link'] = b[2]; M['view'] = [str(Q(v).limit_denominator(100000)) for v in b[3]]; data['moves'] = M
        try: print(vm.prove(data))
        except vm.Bad as e: print('refused:', e); continue
        json.dump(data, open(f, 'w'), indent=0); print('written'); break
