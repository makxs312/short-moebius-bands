"""The step exactly as in Lemma 6 of the article (equal angles, w = 10 phi), in floating point: a test of the formulas
for a and c and of the claims (a)-(d).  The exact programs use a variant with small denominators.  python3 -B lemma_check.py"""
import math

from verify import segments_meet

EPS = 1e-8


def compose(M, p):
    return (M[0] * p[0] + M[1] * p[1] + M[4], M[2] * p[0] + M[3] * p[1] + M[5])


def reflect(M, p, r):
    dx, dy = r[0] - p[0], r[1] - p[1]
    n = dx * dx + dy * dy
    c, s = (dx * dx - dy * dy) / n, 2 * dx * dy / n

    def g(q):
        x, y = q[0] - p[0], q[1] - p[1]
        return (c * x + s * y + p[0], s * x - c * y + p[1])
    o, e, f = (g(compose(M, q)) for q in ((0, 0), (1, 0), (0, 1)))
    return (e[0] - o[0], f[0] - o[0], e[1] - o[1], f[1] - o[1], o[0], o[1])


for N in (2, 4, 6, 10, 40, 120):
    phi = math.pi / (3 * N)
    sigma, w = phi / N ** 2, 10 * phi
    ell = math.sqrt(3) + w + 2 * N * sigma
    folds = [(k * sigma, k * sigma + math.tan(k * phi)) for k in range(N + 1)]
    folds += [(ell - t, ell - b) for b, t in reversed(folds)]
    # (a)
    assert all(p[0] < q[0] and p[1] < q[1] for p, q in zip(folds, folds[1:]))
    assert abs(folds[-1][0] - ell) < EPS and abs(folds[-1][1] - ell) < EPS
    M, seg = (1, 0, 0, 1, 0, 0), []
    for b, t in folds:
        p, r = compose(M, (b, -.5)), compose(M, (t, .5))
        seg.append((p, r))
        M = reflect(M, p, r)
    e = sum(sigma * math.sin(2 * ((k + 1) // 2) * phi) for k in range(N))
    a, c = sigma + w / 2, 1 + 2 * e + math.sqrt(3) / 2 * w
    # (b)
    for s, t in ((ell, 0), (ell, .3), (ell + 1, -.5)):
        x, y = compose(M, (s, t))
        assert abs(x - (s - ell - a)) < EPS and abs(y - (c + t)) < EPS
    # (c), (d)
    assert all(-a - EPS <= x <= EPS and -.5 - EPS <= y <= c + .5 + EPS for z in seg for x, y in z)
    assert not any(segments_meet(seg[i], seg[j]) for i in range(len(seg)) for j in range(i))
    print(f"N={N:4d}  folds {len(folds):4d}  length {ell:.5f}  a {a:.5f}  c {c:.5f}  (a)-(d) hold")
