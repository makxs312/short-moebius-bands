"""Shortens the lists of triangle moves in a link file: leaves out displacements (insert + remove) and merges two displacements of one vertex as long as everything still works.
  python prune_moves.py links/x.json [seconds]      Floating point for the trials, verify_moves.py (exact) decides at the end."""
import json, multiprocessing, random, sys, time
sys.dont_write_bytecode = True
import numpy as np
from fractions import Fraction as Q
import find_moves as f, verify_moves as vm


def units(mv):
    """displacements as pairs, removals alone"""
    out, i = [], 0
    while i < len(mv):
        if len(mv[i]) == 3: assert mv[i + 1][:2] == mv[i][:2] and len(mv[i + 1]) == 2; out.append(mv[i:i + 2]); i += 2
        else: out.append(mv[i:i + 1]); i += 1
    return out


def play(start, U, done):
    """floating-point replay; None if a move fails or the end is not good"""
    K = [list(P) for P in start]
    for u in U:
        for m in u:
            c, k = m[:2]
            if k >= len(K[c]) + (len(m) == 3): return None
            if len(m) == 3: K[c].insert(k + 1, np.array([float(Q(x)) for x in m[2]])); ok = f.free(K, c, k + 1)
            else: ok = len(K[c]) > 3 and f.free(K, c, k)
            if not ok: return None
            if len(m) == 2: del K[c][k]
    return K if done(K) else None


def shorten(job):
    start, mv, view, seed, limit = job; rnd = random.Random(seed); t0 = time.time(); U = units(mv)
    if view is None: done = lambda K: all(len(P) == 3 for P in K) and vm.apart(*[[tuple(p) for p in P] for P in K])
    else: done = lambda K: f.ncross(K, view) == 6
    if play(start, U, done) is None: return mv
    while time.time() - t0 < limit:
        D = [i for i, u in enumerate(U) if len(u) == 2]
        if not D: break
        n = min(len(D), rnd.choice((1, 1, 1, 2, 3, 6, 12))); s = rnd.randrange(len(D)); drop = set(D[s:s + n] if rnd.random() < .5 else rnd.sample(D, n)); V = [u for i, u in enumerate(U) if i not in drop]
        if rnd.random() < .3:  # move one of the remaining displacements a little
            E = [i for i, u in enumerate(V) if len(u) == 2]
            if E: i = rnd.choice(E); m = V[i][0]; x = [Q(a) + Q(round(rnd.gauss(0, g) * 1000), 1000) for a, g in zip(m[2], (.1, .1, .7))]; V[i] = [[m[0], m[1], [str(a) for a in x]], V[i][1]]
        if play(start, V, done) is not None: U = V
    return [m for u in U for m in u]


if __name__ == '__main__':
    fn = sys.argv[1]; lim = float(sys.argv[2]) if len(sys.argv) > 2 else 40; d = json.load(open(fn)); M = d['moves']; start = [[np.array([float(x) for x in p]) for p in vm.centre_line(b)] for b in d['bands']]; w = [float(Q(v)) for v in M['view']]
    J = [('link', (start, M['link'], w, s, lim)) for s in range(4)] + [(k, ([start[int(k[0])], start[int(k[1])]], M['pairs'][k], None, 9, lim)) for k in ('01', '02', '12')]
    with multiprocessing.Pool(7) as p: res = p.map(shorten, [j for _, j in J], chunksize=1)
    for (k, j), r in sorted(zip(J, res), key=lambda z: len(z[1])):
        N = json.loads(json.dumps(M)); (N if k == 'link' else N['pairs'])[k] = r
        if len(r) >= len(M['link'] if k == 'link' else M['pairs'][k]): continue
        try: vm.prove({**d, 'moves': N}); M = N
        except vm.Bad as e: print(k, 'refused:', e)
    d['moves'] = M; json.dump(d, open(fn, 'w'), indent=0); print('moves now', len(M['link']), {k: len(v) for k, v in M['pairs'].items()}, 'proved again:', vm.prove(d)[1])
