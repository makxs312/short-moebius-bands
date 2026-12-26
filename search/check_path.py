"""The path from the crisscross to our band (Section 7). Every folding in crisscross_path.json is rounded to fractions and passed to verify.py.
delta is the deviation of the turn between pieces 0 and 1 from 180 degrees. The crisscross itself (delta = 0) is degenerate in our model and is skipped.
  python3 search/check_path.py"""
import os, sys, json, math
from fractions import Fraction as Q
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path.insert(0, ROOT); os.chdir(ROOT)
import verify as v
path = sorted(json.load(open('search/crisscross_path.json')), key=lambda e: e['delta_deg']); rows = []
for e in path[1:]:
    V = e['V']; T = []; L = []
    for i in range(5): dx, dy = (V[(i+1) % 5][k]-V[i][k] for k in (0, 1)); l = math.hypot(dx, dy); T.append((Q(dy/l/(1+abs(dx/l))).limit_denominator(10**9), dx < 0)); L.append(Q(l).limit_denominator(10**12))
    c, s = v.direction(*T[0]); D = [v.direction(*t) for t in T]; D = [(x*c+y*s, y*c-x*s) for x, y in D]                # turn so that d_0 = (1, 0)
    a, b = max(((i, j) for i in range(5) for j in range(i)), key=lambda p: abs(v.det(D[p[0]], D[p[1]]))); r = (Q(0), Q(0))
    for i in range(5):
        if i not in (a, b): r = v.add(r, v.mul(L[i], D[i]))
    d = v.det(D[a], D[b]); L[a] = -v.det(r, D[b])/d; L[b] = -v.det(D[a], r)/d
    r = v.verify([y/(1+abs(x)) for x, y in D], [x < 0 for x, y in D], L, [3, 1, 2, 4, 0], [0]*7); v.need(abs(r['lk']) == 3, 'half-twists'); rows.append((e['delta_deg'], float(r['lam'])))
print(f'{len(rows)} foldings checked exactly: 3 half-twists, unknotted core'); best = min(rows, key=lambda r: r[1]); print(f'shortest: length {best[1]:.6f} at delta = {best[0]:.2f} degrees')
near = [r for r in rows if r[0] < .5]; print(f'slope near the crisscross: {(near[-1][1]-near[0][1])/math.radians(near[-1][0]-near[0][0]):.3f} per radian')
