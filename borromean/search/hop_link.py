"""Jumps between local minima for three folded strips.   python search/hop_link.py IN.jsonl OUT.jsonl SECONDS [HOW_MANY_STARTS] [LARGEST_NUMBER_OF_PIECES] [PROCESSES]
IN.jsonl: lines {l, x, h} as written by scan.py; `stacks` instead of a file starts from stacks/*.txt. Moves: perturb; exchange layers; move a layer; insert a small pleat (two creases); remove two creases.
After every move squeeze_link.py repairs and shortens the folding; it counts only if all margins are positive and SnapPy still sees the Borromean rings. Floating point; proves nothing."""
import json, multiprocessing, os, random, sys, time
sys.dont_write_bytecode = True
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')]
import numpy as np
import squeeze_link as S

G = 3e-4


def ranks(H):
    f = {v: i for i, v in enumerate(sorted(v for h in H for v in h))}; return [[f[v] for v in h] for h in H]


def unpack(x, F): N = F.N; return [(x[2 * N + 2 * k:2 * N + 2 * k + 2], x[o:o + m], x[N + o:N + o + m]) for k, (o, m) in enumerate(zip(F.off, F.m))]
def pack(B): return np.concatenate([b[1] for b in B] + [b[2] for b in B] + [b[0] for b in B])


def pleat(x, F, rnd):
    B = unpack(x, F); H = [list(h) for h in F.H]; k = rnd.randrange(3); p, th, L = B[k]; m = len(th); i = rnd.randrange(m); g = .5 / np.tan((np.roll(th, -1) - th) / 2); gp = np.roll(g, 1)
    xr = gp[i] + rnd.uniform(.05, .95) * (L[i] - g[i] - gp[i]); xl = -gp[i] + rnd.uniform(.05, .95) * (L[i] + g[i] + gp[i]); D = 2 * np.arctan2(.5, (xl - xr) / 2); c = (xl + xr) / 2; w = rnd.choice((.01, .03, .08)); s = rnd.choice((1, -1))
    B[k] = (p, np.r_[th[:i + 1], th[i] + D, th[i] + 2 * np.pi, th[i + 1:] + 2 * np.pi], np.r_[L[:i], c, w, L[i] - c + w, L[i + 1:]]); z = H[k][i]; H[k][i:i + 1] = [z, z + .3 * s, z + .6 * s]; return pack(B), ranks(H)


def unpleat(x, F, rnd):
    """piece i and one neighbour disappear: the two pieces around are joined"""
    B = unpack(x, F); H = [list(h) for h in F.H]; c = [(k, i) for k in range(3) for i in range(F.m[k]) if F.m[k] >= 5 or (F.m[k] == 4 and rnd.random() < .3)]
    if not c: return x, F.H
    c.sort(key=lambda q: B[q[0]][2][q[1]] * rnd.uniform(.3, 1)); k, i = c[0]; p, th, L = B[k]; m = len(th); P = np.cumsum(np.c_[np.cos(th), np.sin(th)] * L[:, None], 0) + p  # ends of the pieces
    keep = [j for j in range(m) if j not in (i, (i + 1) % m)]; Q = P[[(j - 1) % m for j in keep]]; e = np.roll(Q, -1, 0) - Q; B[k] = (Q[0], np.arctan2(e[:, 1], e[:, 0]), np.hypot(*e.T)); H[k] = [H[k][j] for j in keep]; return pack(B), ranks(H)


def reorder(F, rnd):
    z = [v for h in F.H for v in h]; N = len(z)
    for _ in range(rnd.choice((1, 1, 2, 3))):
        if rnd.random() < .6: a = rnd.randrange(N - 1); z = [a + 1 if v == a else a if v == a + 1 else v for v in z]
        else:
            i, g = rnd.randrange(N), rnd.randrange(N); a = z[i]; z = [v - 1 if a < v <= g else v + 1 if g <= v < a else v for v in z]; z[i] = g
    return [z[o:o + m] for o, m in zip(F.off, F.m)]


def settle(x, H, cap):
    F = S.Link(H); x = F.fix(np.array(x))
    if F.margins(x[None])[0].min() < 2 * G: x, l, mg = S.widen(x, F, cap, iters=25)
    if F.margins(x[None])[0].min() < .5 * G: return None
    x, l, mg = S.descend(x, F, g=G, iters=70); return (l, x, F) if mg > .2 * G else None


def hop(a):
    x, H, seed, sec, big = a; rnd = random.Random(seed); t0 = time.time(); F = S.Link(ranks(H)); r = settle(x, F.H, F.length(x) + .2)
    if r is None: return None
    cur = best = r; n = [0, 0]
    while time.time() - t0 < sec:
        l, x, F = cur; u = rnd.random(); n[0] += 1; T = .02
        try:
            if u < .22 and F.N + 2 <= big: y, K = pleat(x, F, rnd)
            elif u < .40: y, K = unpleat(x, F, rnd)
            else: y, K = x + np.array([rnd.gauss(0, 1) for _ in x]) * rnd.choice((0, .003, .01, .03, .1)), (reorder(F, rnd) if u < .8 else F.H)
            r = settle(y, K, l + rnd.choice((.05, .15, .4)))
            if r is None or not S.identify(r[1], r[2])[1]: continue
        except (AssertionError, ValueError, np.linalg.LinAlgError): continue
        n[1] += 1
        if r[0] < cur[0] - 1e-6 or rnd.random() < np.exp((cur[0] - r[0]) / T): cur = r
        if r[0] < best[0] - 1e-6: best = r
    return best, n


if __name__ == '__main__':
    src, out, sec = sys.argv[1], sys.argv[2], float(sys.argv[3]); k = int(sys.argv[4]) if len(sys.argv) > 4 else 7; big = int(sys.argv[5]) if len(sys.argv) > 5 else 24; procs = int(sys.argv[6]) if len(sys.argv) > 6 else 7
    if src == 'stacks':
        from check_stacks import parse, curves, identify
        here = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'stacks'); D = []
        for kind, f in (('right', 'right_20'), ('tri', 'tri_18')):
            for l in open(f'{here}/{f}.txt'):
                if l.startswith('M ') and identify(curves(kind, parse(l)))[0]: x, F = S.from_stack(kind, l, .01); D.append((F.length(x), x, F.H))
    else: D = [(d['l'], np.array(d['x']), d['h']) for d in map(json.loads, open(src))]
    D.sort(key=lambda d: d[0]); D = D[:k]; seed = int(time.time()) % 10 ** 6; reps = max(1, procs // len(D))
    with multiprocessing.Pool(procs) as p, open(out, 'a') as f:
        for r in sorted((r for r in p.imap_unordered(hop, [(x, H, seed + 97 * i + j, sec, big) for i, (l, x, H) in enumerate(D) for j in range(reps)]) if r), key=lambda r: r[0][0]):
            (l, x, F), n = r; b = [float(x[F.N + o:F.N + o + m].sum()) for o, m in zip(F.off, F.m)]; print(f'{l:.5f} pieces {F.m} lengths {[round(v, 3) for v in b]} jumps {n}', flush=True); f.write(json.dumps(dict(l=float(l), margin=float(F.margins(x[None])[0].min()), x=list(map(float, x)), h=[list(map(int, h)) for h in F.H])) + '\n')
    print('starts', [round(float(d[0]), 4) for d in D])
