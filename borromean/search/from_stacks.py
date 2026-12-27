"""Shortens all Borromean stacks of stacks/*.txt.   python search/from_stacks.py
First column: the best first-order change of the length at the stack itself (0 = no direction shortens it to first order). Then the length for decreasing gaps and its limit."""
import multiprocessing, os, sys, time
sys.dont_write_bytecode = True
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')]
import numpy as np
from scipy.optimize import linprog
import realise as R, squeeze_link as S
from check_stacks import parse, curves, identify


def first_order(kind, arcs):
    V, side, nor, B, x = R.setup(kind, arcs); R.rows.limit = R.layers(B, R.geometry(B, x)[0]); f = lambda y: R.rows(kind, arcs, V, side, nor, B, y); f0, _ = f(x); h = 1e-6; J, K = [], []
    for k in range(len(x)): y, z = x.copy(), x.copy(); y[k] += h; z[k] -= h; (a, c), (b, d) = f(y), f(z); J.append((a - b) / (2 * h)); K.append((c - d) / (2 * h))
    J, K = np.array(J).T, np.array(K).T; act = f0 < 1e-6; w, o = np.zeros(len(x)), 0
    for c in B: m = len(c); w[o + 2 + m:o + 2 + 2 * m] = 1; o += 2 + 2 * m
    r = linprog(w, A_ub=-J[act], b_ub=np.zeros(act.sum()), A_eq=K, b_eq=np.zeros(len(K)), bounds=[(-1, 1)] * len(x), method='highs'); return r.fun


def job(a):
    kind, k, line = a; arcs = parse(line)
    if not identify(curves(kind, arcs))[0]: return None
    x, F = S.from_stack(kind, line, .03); y, l, lim, seq = S.polish(x, F); return kind, k, F.m, first_order(kind, arcs), l, lim, seq[-1][0], S.is_link(y, F), [round(v, 4) for _, v in seq]


if __name__ == '__main__':
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'stacks'); J = [(kind, k, l) for kind, f in (('right', 'right_20'), ('tri', 'tri_18')) for k, l in enumerate(q for q in open(f'{here}/{f}.txt') if q.startswith('M '))]
    with multiprocessing.Pool(7) as p: res = sorted((r for r in p.imap_unordered(job, J) if r), key=lambda r: r[5])
    for r in res: print(f'{r[0]} {r[1]}: {r[2]}, first order {r[3]:.1e}, length {r[4]:.5f}, limit {r[5]:.5f}, gap {r[6]:.1e}, Borromean {r[7]}, {r[8]}')
