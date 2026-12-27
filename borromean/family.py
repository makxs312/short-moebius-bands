"""Exact check, in integers, of the family of foldings of total length 10 + 64 t for all t > 0.  Python standard library.   python family.py

ten.json describes twenty layers over the triangle 0 <= x <= y <= 1. Side 0 is x = 0, side 1 is x = y, side 2 is y = 1. For t > 0 put
  layer i with creases on the sides 0 and 1 (type A):  the strip  d_i t <= y <= 1 + d_i t,   it runs horizontally
  layer i with creases on the sides 1 and 2 (type B):  the strip -d_i t <= x <= 1 - d_i t,   it runs vertically
  crease with number e on side 0, 1, 2:                the line x = -e t,  x - y = e t,  y = 1 + e t
Conditions (SMOOTHING.md, Section 2). They are linear and homogeneous in t, so they hold for all t > 0 if they hold for the integers e, d:
  reflection  layers joined on side 0 or 2 have equal d; layers joined on side 1 have d + d' = -e
  (0)         d + e + e' >= 1 for a layer with creases e, e'
  (a)         if layer q lies strictly between the two layers of a crease e on side s: e - e' >= 1 for the crease e' of q on side s, or e - d >= 1 if q has no crease there
Then it compares the table with links/borromean_10.json, which is the member t = 1/1000 with ramps of width t/5."""
import json, os, sys
from fractions import Fraction as Q
sys.dont_write_bytecode = True
import verify_link as vl


def need(ok, why):
    if not ok: raise SystemExit('REFUSED: ' + why)


def conditions(T):
    d, F = T['reach'], T['folds']; m = len(d); at = [{} for _ in range(m)]; low = []
    need(all(isinstance(v, int) for v in d) and all(isinstance(v, int) for f in F for v in f), 'integers expected')
    for s, a, b, e in F: need(0 <= a < b < m and s in (0, 1, 2) and s not in at[a] and s not in at[b], 'table of folds'); at[a][s] = at[b][s] = e
    need(all(set(x) in ({0, 1}, {1, 2}) for x in at), 'every layer needs side 1 and one other side'); join = {(i, s): b + a - i for s, a, b, _ in F for i in (a, b)}
    for s, a, b, e in F:
        need(d[a] + d[b] == -e if s == 1 else d[a] == d[b], f'reflection at the fold {a}-{b}')
        for q in range(a + 1, b): low.append(e - (at[q][s] if s in at[q] else d[q])); need(low[-1] >= 1, f'(a): layer {q} and the crease {a}-{b}')
    for i in range(m): low.append(d[i] + sum(at[i].values())); need(low[-1] >= 1, f'(0): layer {i}')
    used = [i for c in T['bands'] for i, _ in c]; need(sorted(used) == list(range(m)), 'every layer belongs to one band')
    for c in T['bands']:
        for (i, s), (j, r) in zip(c, c[1:] + c[:1]): need(join.get((i, s)) == j and r != s and set(at[j]) == {r, s}, 'order of the layers in a band')
    # centre line of a layer: 1/2 + d + e + e' (from side to side)
    return [(Q(len(c), 2), sum(d[i] + sum(at[i].values()) for i, _ in c)) for c in T['bands']], len(low), at


def compare(T, data, t, w):
    d, F = T['reach'], T['folds']; line = [lambda p: -p[0], lambda p: p[0] - p[1], lambda p: p[1] - 1]; e = {(i, s): v for s, a, b, v in F for i in (a, b)}
    for c, b in zip(T['bands'], data['bands']):
        P, _ = vl.parts_of(b); need(len(P) == 2 * len(c), 'two parts for every layer')
        for k, (i, s) in enumerate(c):
            ramp, flat = P[2 * k], P[2 * k + 1]; j, r = c[k - 1]  # the crease before layer i joins it to layer j on side r
            need(all(line[r](p) == e[i, r] * t and p[2] == j for p in (ramp[0], ramp[3])), 'start crease'); need(all(line[s](p) == e[i, s] * t and p[2] == i for p in flat[1:3]), 'end crease')
            need({abs(ramp[1][0] - ramp[0][0]) + abs(ramp[1][1] - ramp[0][1]), abs(ramp[2][0] - ramp[3][0]) + abs(ramp[2][1] - ramp[3][1])} == {w} and all(p[2] == i for p in (ramp[1], ramp[2])), 'ramp')
            u = {p[1] for p in flat} if 0 in (r, s) else {-p[0] for p in flat}; need(u == ({d[i] * t, 1 + d[i] * t} if 0 in (r, s) else {d[i] * t, d[i] * t - 1}), 'strip of the layer')


# The simpler folding over the unit square (SMOOTHING.md, Section 2a). Layers 0..9 from below. The rings A = (6, 9) and B = (1, 4) run horizontally in the strip 0 <= y <= 1 between
# creases on x = -t and x = 1 + t. C runs vertically in the strip 0 <= x <= 1 through the layers 0 2 7 5 3 8; the crease with number e lies on y = 1 + et (top) or y = -et (bottom).
RINGS = [(6, 9), (1, 4)]
CREASES = [('top', 0, 2, 1), ('bottom', 2, 7, 2), ('top', 7, 5, 1), ('bottom', 5, 3, 1), ('top', 3, 8, 2), ('bottom', 8, 0, 3)]


def square(rings, creases):
    """(0) and (a) with gap t for all t > 0; returns the coefficients of t in the lengths of A, B, C"""
    ring = {i for r in rings for i in r}; e = {}
    for (s, a, b, v), (r, c, _, _) in zip(creases, creases[1:] + creases[:1]): need(b == c and r != s and v >= 1, 'order of the creases'); e[a, s] = e[b, s] = v
    layers = {a for _, a, _, _ in creases}; need(ring | layers == set(range(10)) and len(ring) == 4 and len(layers) == 6 == len(creases), 'every height is used once')
    for s, a, b, v in creases:
        for q in range(min(a, b) + 1, max(a, b)): need(q in ring or e[q, s] <= v - 1, f'(a): layer {q} and the crease {a}-{b}')  # ring layers lie in 0 <= y <= 1, at distance vt >= t
    for a, b in rings: need(not any(q in ring for q in range(a + 1, b)), 'a ring layer inside a ring')  # layers of C lie in 0 <= x <= 1, at distance t
    return [4, 4, sum(e.values())]


def compare_square(data, t, w):
    A, B, C = [vl.parts_of(b)[0] for b in data['bands']]; H = {}
    for P in (A, B, C):
        for ramp, flat in zip(P[::2], P[1::2]): i = flat[1][2]; need(all(p[2] == i for p in flat), 'flat layer'); pts = ramp + flat; H[i] = ({p[0] for p in pts}, {p[1] for p in pts}, ramp[0][2])
    for a, b in RINGS:
        for i in (a, b): X, Y, before = H[i]; need(before == a + b - i and min(X) == -t and max(X) == 1 + t and Y == {0, 1}, 'ring')
    e = {(i, s): v for s, a, b, v in CREASES for i in (a, b)}
    for s, a, b, _ in CREASES: X, Y, before = H[b]; need(before == a and X == {0, 1} and min(Y) == -e[b, 'bottom'] * t and max(Y) == 1 + e[b, 'top'] * t, 'layer of C')


if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__)); T = json.load(open(os.path.join(here, 'ten.json'))); L, n, _ = conditions(T)
    print(f'{n} inequalities hold with integers >= 1; lengths of the bands', ', '.join(f'{a} + {b} t' for a, b in L), f'; total {sum(a for a, _ in L)} + {sum(b for _, b in L)} t for all t > 0')
    compare(T, json.load(open(os.path.join(here, 'links', 'borromean_10.json'))), Q(1, 1000), Q(1, 5000)); print('links/borromean_10.json is the member t = 1/1000 of the family with ramps of width t/5')
    k = square(RINGS, CREASES); print(f'square folding: conditions hold for all t > 0; lengths 2 + {k[0]} t, 2 + {k[1]} t, 6 + {k[2]} t; total 10 + {sum(k)} t')
    compare_square(json.load(open(os.path.join(here, 'links', 'borromean_10_square.json'))), Q(1, 1000), Q(1, 5000)); print('links/borromean_10_square.json is its member t = 1/1000')
