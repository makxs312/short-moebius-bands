"""The boundary simplified by exact triangle moves (verify.triangle_free) to a short polygon, and a good viewing direction for it.
  python3 scripts/simplify_edge.py THREE 1   prints the JSON that is stored in figures/edge_three.json (runs for 45 seconds)"""
import os, sys; ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path.insert(0, ROOT); os.chdir(ROOT)
import sys, json, time, random, numpy as np, verify as v
from fractions import Fraction as Q
def edge(name):
    b = next(b for b in json.load(open('bands.json')) if b['name'] == name); d = [v.direction(Q(t), f) for t, f in zip(b['t'], b['flip'])]; m = len(d); z = [0]*m
    for k, p in enumerate(b['order']): z[p] = m-1-k
    V, c, P = v.fold(d, [Q(x) for x in b['L']]); return [tuple(map(Q, p)) for p in v.curves(V, P, z)[1][0]]
def run(K, rnd):
    K = list(K); mv = []
    while len(K) > 3:
        ks = list(range(len(K))); rnd.shuffle(ks); k = next((k for k in ks if v.triangle_free(K, k)), None)
        if k is None: break
        mv.append(k); del K[k]
    return mv, K
def segd(p, q, r, s):
    best = 9.
    for a, b, c in ((p, r, s), (q, r, s), (r, p, q), (s, p, q)):
        e = c-b; t = np.clip(((a-b)@e)/max(e@e, 1e-15), 0, 1); best = min(best, np.hypot(*(a-b-t*e)))
    return best
def score(A, lim):
    n = len(A); X = []; m = 9.
    for i in range(n):
        for j in range(i+1, n):
            p, q, r, s = A[i], A[(i+1) % n], A[j], A[(j+1) % n]; d, e = q-p, s-r; D = d[0]*e[1]-d[1]*e[0]
            if j == i+1 or (i == 0 and j == n-1): m = min(m, .35*np.arccos(np.clip(-d@e/np.hypot(*d)/np.hypot(*e), -1, 1))*np.ptp(A, 0).max()/3); continue
            t = ((r-p)[0]*e[1]-(r-p)[1]*e[0])/D; u = ((r-p)[0]*d[1]-(r-p)[1]*d[0])/D
            if 0 < t < 1 and 0 < u < 1: x = p+t*d; X.append(x); m = min(m, *(np.hypot(*(x-w)) for w in (p, q, r, s)))
            else: m = min(m, segd(p, q, r, s))
        if len(X) > lim: return -1, 99
    for i in range(len(X)):
        for j in range(i): m = min(m, np.hypot(*(X[i]-X[j])))
    return m/np.ptp(A, 0).max(), len(X)
if __name__ == '__main__':
    name, seed = sys.argv[1], int(sys.argv[2]); n = dict(THREE=3, FIVE=5, SEVEN=7)[name]; K0 = edge(name); rnd = random.Random(seed); t0 = time.time(); best = (0, None); R = []
    while time.time()-t0 < 18: R.append(run(K0, rnd))
    lo = min(len(K) for _, K in R); R = [r for r in R if len(r[1]) == lo][:12]; rng = np.random.default_rng(seed)
    while time.time()-t0 < 45:
        mv, K = R[rng.integers(len(R))]; F = np.array([[float(x) for x in p] for p in K]); H = float(np.exp(rng.uniform(-2.5, 1.5))); G = F*[1, 1, H]
        B = np.linalg.qr(rng.normal(size=(3, 3)))[0]; B = B if np.linalg.det(B) > 0 else B*[[1], [1], [-1]]; s, N = score(G@B[:2].T, n)
        for _ in range(150 if s > max(.5*best[0], .01) else 0):
            H2 = H*np.exp(.1*rng.normal()); C = np.linalg.qr((B+.08*rng.normal(size=(3, 3))).T)[0].T; C = C*np.sign((C*B).sum(1))[:, None]; s2, N2 = score((F*[1, 1, H2])@C[:2].T, n)
            if s2 > s: s, N, H, B = s2, N2, H2, C
        if N == n and s > best[0]: best = (s, dict(name=name, moves=mv, H=H, view=B.tolist(), vertices=lo, crossings=N, score=float(s)))
    print(json.dumps(best[1]))
