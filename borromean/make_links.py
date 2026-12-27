"""Writes ten.json (the integer table of the family of total length 10 + 64 t) and the polygonal links links/borromean_10.json, links/borromean_10_square.json and links/borromean_12.json, all for t = 1/1000.
Needs numpy, scipy, snappy. Nothing in the proofs depends on this file: family.py, verify_link.py and verify_moves.py check its output.   python make_links.py
Afterwards run find_moves.py on both links."""
import json, os, sys
sys.dont_write_bytecode = True
from fractions import Fraction as Q

H = Q(1, 2)


def table():
    import numpy as np
    from scipy.optimize import linprog
    from check_stacks import parse, bands
    from straight import system
    arcs = parse([l for l in open('stacks/right_20.txt') if l.startswith('M ')][33]); eq, pos, length = system(arcs); n = eq.shape[1]
    r = linprog(length, A_ub=-pos, b_ub=-np.ones(len(pos)), A_eq=eq, b_eq=np.zeros(len(eq)), bounds=[(None, None)] * n, method='highs'); x = [int(round(v)) for v in r.x]; assert np.allclose(r.x, x)
    B = [[[i, s] for i, s in c] for c in sorted(bands('right', arcs), key=len)]
    return dict(comment='layers 0..19 from below; bands: [layer, side of the crease to the next layer]; folds: [side, layer, layer, e]; reach: d of every layer', bands=B, folds=[[*a, x[k]] for k, a in enumerate(arcs)], reach=x[len(arcs):])


def lift(points, heights, w):
    """a band with horizontal layers in the four axis directions; points[k] = where the centre line meets the crease after layer k; every layer begins with a ramp of width w"""
    m = len(points); D, L = [], []
    for k in range(m): v = (points[k][0] - points[k - 1][0], points[k][1] - points[k - 1][1]); assert 0 in v; l = abs(v[0]) + abs(v[1]); D.append((v[0] / l, v[1] / l)); L.append(l)
    code = {(1, 0): ('0', False), (-1, 0): ('0', True), (0, 1): ('1', False), (0, -1): ('-1', False)}; cuts, h = [], []
    for k in range(m):
        p, q = D[k - 1], D[k]; x = H * (p[0] * q[1] - p[1] * q[0]); cuts.append([[str(x + w), str(-x + w)]]); h += [[str(heights[k])] * 2] * 2  # x = 0 after a perpendicular crease, +-1/2 after a crease at 45 degrees
    return dict(start=[str(v) for v in points[-1]], t=[code[d][0] for d in D], flip=[code[d][1] for d in D], L=[str(l) for l in L], cuts=cuts, h=h)


def ten(T, t, w):
    e = {}; d = [v * t for v in T['reach']]
    for s, a, b, v in T['folds']: e[a, s] = e[b, s] = v * t

    def middle(i, s):
        if s == 0: return (-e[i, 0], H + d[i])
        if s == 2: return (H - d[i], 1 + e[i, 2])
        return (H + d[i] + e[i, 1], H + d[i]) if (i, 0) in e else (H - d[i], H - d[i] - e[i, 1])
    return [lift([middle(i, s) for i, s in c], [i for i, _ in c], w) for c in T['bands']]


def twelve(t, w, a_low=Q(0)):
    """the construction 2 + 2 + 8 of borromeo_start.py; heights from below: A 0, layer 2 of C 1, B 2, layer 1 3, A 4, layer 4 5, B 6, layer 3 7. Total length 12 + 22 t.
    a_low = 5/2 puts the lower layer of A between B and layer 1, so that A surrounds only one layer of C"""
    A = lift([(-t, H), (1 + t, H)], [a_low, 4], w); B = lift([(-t, 1 + t + H), (1 + t, 1 + t + H)], [2, 6], w)
    C = lift([(H, 2 + 2 * t), (H, -2 * t), (H, 2 + 2 * t), (H, -t)], [3, 1, 7, 5], w); return [A, B, C]


def ten_layers(t, w):
    """2 + 2 + 6 with ten layers over the unit square and only ten creases, all orthogonal to the strips. Heights from below: C 0, B 1, C 2, C 3, B 4, C 5, A 6, C 7, C 8, A 9.
    C runs through the layers 0 2 7 5 3 8; its creases reach over the square y = 0 by e(0,8) = 3t, e(2,7) = 2t, e(3,5) = t and over y = 1 by e(0,2) = e(5,7) = t, e(3,8) = 2t; A and B reach over x = 0 and x = 1 by t"""
    ring = [(-t, H), (1 + t, H)]; up = lambda e: (H, 1 + e * t); down = lambda e: (H, -e * t)
    return [lift(ring, [6, 9], w), lift(ring, [1, 4], w), lift([up(1), down(2), up(1), down(1), up(2), down(3)], [0, 2, 7, 5, 3, 8], w)]


def write(path, **data): json.dump(data, open(path, 'w'), indent=0)


if __name__ == '__main__':
    T = table(); json.dump(T, open('ten.json', 'w')); t = Q(1, 1000); os.makedirs('links', exist_ok=True)
    write('links/borromean_10.json', name='2 + 2 + 6, t = 1/1000', bound='10.0641', bands=ten(T, t, t / 5)); write('links/borromean_10_square.json', name='2 + 2 + 6 over the unit square, t = 1/1000', bound='10.0281', bands=ten_layers(t, t / 5))
    write('links/borromean_12.json', name='2 + 2 + 8, t = 1/1000', bound='12.0221', bands=twelve(t, t / 5))
