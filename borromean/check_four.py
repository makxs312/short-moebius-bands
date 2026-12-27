"""All stacks of n = 1, 2, 3, 4 optimal triangular bands, enumerated from scratch (not with stacks.cpp).
  python check_four.py          about 20 seconds on 6 processes
Integers: the number of stacks, the number of partners of a band. SnapPy (no proof): the whole link is a split union of Hopf links and unknots."""
import collections, itertools, math, multiprocessing, sys
sys.dont_write_bytecode = True
import numpy as np
from borromeo_start import link_from


def cross(a, b, c, d): lo, hi = min(a, b), max(a, b); return (lo < c < hi) != (lo < d < hi)
def fits(X, Y): return not any(cross(X[k], X[(k + 1) % 3], Y[k], Y[(k + 1) % 3]) for k in range(3))   # fold along side k joins layers X[k], X[k+1]
def linked(X, Y): return cross(X[0], X[1], Y[1], Y[2])


def stacks(free, got=()):
    if not free: yield got; return
    a = free[0]
    for b, c in itertools.combinations(free[1:], 2):
        rest = [x for x in free if x not in (a, b, c)]
        for X in itertools.permutations((a, b, c)):
            if all(fits(X, Y) for Y in got): yield from stacks(rest, got + (X,))


Q = np.linalg.qr(np.random.default_rng(3).normal(size=(3, 3)))[0]; ANG = [math.radians(a) for a in (100, 200, 330)]
def look(st):
    n = len(st); part = [sum(linked(X, Y) for Y in st if Y != X) for X in st]; assert all(linked(X, Y) == linked(Y, X) for X, Y in itertools.combinations(st, 2)); pairs = sum(part) // 2; cs = []
    for X in st:
        c = []
        for k in range(3): a, b = X[k], X[(k + 1) % 3]; w = abs(a - b) / 2; c += [(0, 0, a), (w * math.cos(ANG[k]), w * math.sin(ANG[k]), (a + b) / 2)]
        cs.append([tuple(np.array(p) @ Q) for p in c])
    L, loose = link_from(cs); left = 0
    if L is not None: L.simplify('global'); left = len(L.crossings); loose += L.unlinked_unknot_components
    return n, max(part), pairs, left == 2 * pairs and loose == n - 2 * pairs


if __name__ == '__main__':
    with multiprocessing.Pool(6) as pool:
        for n in (1, 2, 3, 4):
            r = collections.Counter(pool.imap_unordered(look, stacks(list(range(3 * n))), 500)); print(f'{n} bands: {sum(r.values())} stacks')
            for (_, m, p, ok), k in sorted(r.items()): print(f'   {k}: at most {m} partner(s) for each band, {p} linked pair(s), split union of {p} Hopf link(s) and {n - 2 * p} unknot(s): {ok}')
