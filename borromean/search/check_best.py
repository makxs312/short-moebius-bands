"""Second look at foldings found by the search (search/best.jsonl), with other code than squeeze_link.py for the geometry, and SnapPy in three random projections. Floating point.
  python search/check_best.py [file]"""
import json, math, os, sys
sys.dont_write_bytecode = True
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [here, os.path.join(here, '..')]
import numpy as np
from borromeo_start import link_from, is_borromean


def layers(x, H):
    """corners of every piece, computed by reflecting the strip in its creases; returns {height: quadrilateral}, creases (height, height, end, end), centre lines, lengths"""
    m = [len(h) for h in H]; N = sum(m); o = 0; Q, C, K, L = {}, [], [], []
    for k, h in enumerate(H):
        n = m[k]; p = np.array(x[2 * N + 2 * k:2 * N + 2 * k + 2]); W = [p]; D = []
        for i in range(n): a, l = x[o + i], x[N + o + i]; D.append(np.array([math.cos(a), math.sin(a)])); W.append(W[-1] + l * D[-1])
        assert np.hypot(*(W[-1] - W[0])) < 1e-7, 'not closed'; ends = []
        for i in range(n):  # the crease lies on the line through W[i+1] that bisects the two strips; its ends are at distance 1/2 from the centre line
            d, e = D[i], D[(i + 1) % n]; u = np.array([-(d - e)[1], (d - e)[0]]); u /= np.hypot(*u); s = .5 / abs(d[0] * u[1] - d[1] * u[0]); ends.append((W[i + 1] - s * u, W[i + 1] + s * u)); C.append((h[i], h[(i + 1) % n], *ends[-1]))
        c = []
        for i in range(n):
            nl = np.array([-D[i][1], D[i][0]]); a, b = ends[i - 1], ends[i]; side = lambda q, v: (q - W[i]) @ v; lo = [min(a, key=lambda q: side(q, nl)), max(a, key=lambda q: side(q, nl))]; hi = [min(b, key=lambda q: side(q, nl)), max(b, key=lambda q: side(q, nl))]
            assert (hi[0] - lo[0]) @ D[i] > 0 and (hi[1] - lo[1]) @ D[i] > 0, 'a side is not positive'; Q[h[i]] = np.array([lo[0], hi[0], hi[1], lo[1]]); c += [(*W[i], h[i]), (*W[i + 1], h[i])]
        K.append(c); L.append(sum(x[N + o:N + o + n])); o += n
    return Q, C, K, L


def seg(p, a, b): t = min(1, max(0, (p - a) @ (b - a) / ((b - a) @ (b - a)))); return np.hypot(*(p - a - t * (b - a)))
def cross(a, b): return a[0] * b[1] - a[1] * b[0]


def distance(a, b, q):
    """distance between the segment ab and the convex quadrilateral q, 0 if they meet"""
    if any(all(cross(q[(i + 1) % 4] - q[i], p - q[i]) >= 0 for i in range(4)) for p in (a, b)): return 0
    best = 9
    for i in range(4):
        c, d = q[i], q[(i + 1) % 4]
        if cross(b - a, c - a) * cross(b - a, d - a) < 0 and cross(d - c, a - c) * cross(d - c, b - c) < 0: return 0
        best = min(best, seg(a, c, d), seg(b, c, d), seg(c, a, b), seg(d, a, b))
    return best


if __name__ == '__main__':
    for d in map(json.loads, open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, 'best.jsonl'))):
        Q, C, K, L = layers(d['x'], d['h']); gap = min(distance(a, b, Q[q]) for i, j, a, b in C for q in Q if min(i, j) < q < max(i, j)); ok = []
        for s in (1, 2, 3):
            R = np.linalg.qr(np.random.default_rng(s).normal(size=(3, 3)))[0]; M, loose = link_from([[tuple(np.array(p) * (1, 1, .07) @ R) for p in c] for c in K]); M.simplify('global'); ok.append(loose == 0 and bool(is_borromean(M)))
        print(f"{sum(len(h) % 2 for h in d['h'])} Moebius bands, pieces {[len(h) for h in d['h']]}: length {sum(L):.5f} = {' + '.join(f'{l:.3f}' for l in L)}, smallest gap {gap:.1e}, Borromean {ok}")
