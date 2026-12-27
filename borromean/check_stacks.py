"""Second look at the stacks printed by stacks.cpp, written independently of it. Floating point and SnapPy for the link type: this proves nothing about the topology.
  python check_stacks.py tri|sq|right file
For every line `M mu | page:a-b ...` it checks in integers that every layer has two different sides, that folds along one side do not cross, and that every band meets
the sides in the order that the paper forces. Then it puts the folds as arcs into half-planes around an axis and asks SnapPy for the link and for its three sublinks.
Control: in every stack two neighbouring layers are exchanged; if the folds still do not cross, the new link is identified as well."""
import collections, itertools, math, sys
sys.dont_write_bytecode = True
import numpy as np
from borromeo_start import link_from, is_borromean

ANGLE = {'tri': (100, 200, 330), 'sq': (45, 135, 225, 315), 'right': (100, 200, 330)}


def parse(line): return [(int(w.split(':')[0]), *map(int, w.split(':')[1].split('-'))) for w in line.split('|')[1].split()]


def length(kind, layers): return layers / {'tri': math.sqrt(3), 'sq': 1, 'right': 2}[kind]


def bands(kind, arcs, strict=True):
    """closed bands as lists of (layer, side of the fold to the next layer); ValueError if this is not a stack of paper bands"""
    at = collections.defaultdict(dict)
    for p, a, b in arcs:
        if a == b or p in at[a] or p in at[b]: raise ValueError('a layer uses a side twice')
        at[a][p] = b; at[b][p] = a
    if sorted(at) != list(range(len(arcs))) or any(len(v) != 2 for v in at.values()): raise ValueError('a layer without two sides')
    for (p, a, b), (q, c, d) in itertools.combinations(arcs, 2):
        lo, hi = min(a, b), max(a, b)
        if strict and p == q and (lo < c < hi) != (lo < d < hi): raise ValueError('folds along one side cross')
    left, out = set(at), []
    while left:
        i = s = min(left); p = min(at[i]); c = []
        while i in left: left.discard(i); c.append((i, p)); i = at[i][p]; p = next(q for q in at[i] if q != p)
        assert i == s; out.append(c)
    for c in out:
        w = [p for _, p in c]; n = len(w)
        if kind == 'tri' and not (n % 3 == 0 and len({(w[(k + 1) % n] - w[k]) % 3 for k in range(n)}) == 1): raise ValueError('sides not in cyclic order')
        if kind == 'right' and not (n % 4 == 0 and all((w[k] == 1) != (w[(k + 1) % n] == 1) for k in range(n)) and all(w[k] == 1 or w[k] + w[(k + 2) % n] == 2 for k in range(n))): raise ValueError('sides not in the order 0 1 2 1')
    return out


def curves(kind, arcs):
    Q = np.linalg.qr(np.random.default_rng(11).normal(size=(3, 3)))[0]; out = []
    for c in bands(kind, arcs):
        pts = []
        for k, (i, p) in enumerate(c):
            j = c[(k + 1) % len(c)][0]; t = math.radians(ANGLE[kind][p]); w = abs(i - j) / 2; pts += [(0, 0, i), (w * math.cos(t), w * math.sin(t), (i + j) / 2)]
        out.append([tuple(np.array(v) @ Q) for v in pts])
    return out


def identify(cs):
    """(Borromean?, number of crossings left for each of the three sublinks)"""
    L, loose = link_from(cs)
    if L is None or loose: return False, None
    L.simplify('global'); sub = []
    for k in range(3):
        K, _ = link_from(cs[:k] + cs[k + 1:])
        if K is not None: K.simplify('global')
        sub.append(0 if K is None else len(K.crossings))
    return bool(is_borromean(L)), sub


if __name__ == '__main__':
    kind, res, ctl = sys.argv[1], collections.Counter(), collections.Counter()
    for line in open(sys.argv[2]):
        if not line.startswith('M '): continue
        arcs = parse(line); B = bands(kind, arcs); m = len(arcs); ok, sub = identify(curves(kind, arcs))
        res[f'length {length(kind, m):.4f}, layers', tuple(sorted(len(c) for c in B)), 'Borromean' if ok else 'NOT Borromean', f'crossings of the sublinks after simplification {sub}'] += 1
        for i in range(m - 1):
            sw = {i: i + 1, i + 1: i}; new = [(p, sw.get(a, a), sw.get(b, b)) for p, a, b in arcs]
            try: c = curves(kind, new)
            except ValueError as e: ctl[str(e)] += 1; continue
            ctl['still a stack, Borromean' if identify(c)[0] else 'still a stack, not Borromean'] += 1
    for k, v in sorted(res.items()): print(v, *k)
    print('control, neighbouring layers exchanged:', dict(ctl))
