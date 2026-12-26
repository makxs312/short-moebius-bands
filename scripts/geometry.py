"""Geometry shared by the drawing scripts: exact coordinates from verify.py, converted to float at the very end."""
import os, sys; ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path.insert(0, ROOT); os.chdir(ROOT)
import json, numpy as np, verify as v
from fractions import Fraction as Q
def load(file, name):
    b = next(b for b in json.load(open(file)) if b['name'] == name); r = v.verify(b['t'], b['flip'], b['L'], b['order'], b['moves'])
    d = [v.direction(Q(t), f) for t, f in zip(b['t'], b['flip'])]; L = [Q(x) for x in b['L']]; m = len(d); z = r['z']; V, c, P = v.fold(d, L)
    X = [sum(L[:i], Q(0)) for i in range(m + 1)]
    strip = []                                              # crease i in the strip: x on the lower edge (y=-1/2) and on the upper one
    for i in range(m):
        xs = {}
        for p in c[i]: q = v.sub(p, V[i]); xs[v.dot(q, v.left(d[i])) * (-1)**i] = X[i] + v.dot(q, d[i])
        strip.append((float(xs[-v.H]), float(xs[v.H])))
    # piece i shows its front when i is even; valley fold = the neighbour lies on the front side
    toward = [(z[(i+1) % m] > z[i]) == (i % 2 == 0) for i in range(m)]
    F = lambda pts: np.array([[float(x) for x in p] for p in pts])
    core, edges = v.curves(V, P, z)
    return dict(name=name, m=m, n=abs(r['lk']), lam=float(r['lam']), z=z, order=b['order'], V=F(V), P=[F(p) for p in P], c=[F(p) for p in c],
                strip=strip, toward=toward, core=F(core), edge=F(edges[0]), gap=float(r['gap2'])**.5, L=[float(x) for x in L], d=F(d))
