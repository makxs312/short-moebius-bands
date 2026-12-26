"""Стрибки між локальними мінімумами: python stage3/hop.py ФАЙЛ.json СЕКУНД ЗЕРНО ВИХІД.json [m до якого додавати складки]
Ходи: розширити й стиснути; збурити; змінити порядок пари, що не накладається; вставити дрібну складку (два згини, півоберти не змінюються)."""
import os; os.environ.update(OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
import sys, json, time, random, signal; sys.path[:0] = ['.', 'stage3']
import numpy as np, squeeze as q, local, hunt2, cyc
def acyclic(U):
    U = np.array(U); left = list(range(len(U)))
    while left:
        t = next((a for a in left if all(U[b][a] <= 0 for b in left)), None)
        if t is None: return False
        left.remove(t)
    return True
def flip(x, up, rnd, keep):
    """міняє місцями кілька пар, що зараз не накладаються"""
    m = len(up); P = cyc.FamilyS([0]*m, range(m)).geom(x[None])[0][0]; U = [list(w) for w in up]; free = [(i, j) for i in range(m) for j in range(i+1, m) if q.Family.sep(P[i][None], P[j][None])[0] > 1e-3]; rnd.shuffle(free)
    for i, j in free[:rnd.choice((1, 2, 4, 8))]:
        old = U[i][j], U[j][i]; s = rnd.choice((1, -1)); U[i][j], U[j][i] = s, -s
        if keep and not acyclic(U): U[i][j], U[j][i] = old
    return U
def pleat(x, up, rnd):
    """вставляє складку завширшки w у випадковий шматок"""
    m = len(up); i = rnd.randrange(m); th, L = x[:m], x[m:]; k = .5/np.tan((np.roll(th, -1)-th)/2); kp = np.roll(k, 1); a, b = rnd.uniform(.05, .95), rnd.uniform(.05, .95); xr = kp[i]+a*(L[i]-k[i]-kp[i]); xl = -kp[i]+b*(L[i]+k[i]+kp[i]); kk, c = (xl-xr)/2, (xl+xr)/2; D = 2*np.arctan2(.5, kk); w = rnd.choice((.01, .03, .08)); s = rnd.choice((1, -1))
    y = np.r_[th[:i+1], th[i]+D, th[i]+2*np.pi, th[i+1:]+2*np.pi, L[:i], c, w, L[i]-c+w, L[i+1:]]; src = list(range(i+1))+[i, i]+list(range(i+1, m)); new = [i, i+1, i+2]; M = m+2; U = [[0 if a == b else (s if a > b else -s) if a in new and b in new else up[src[a]][src[b]] for b in range(M)] for a in range(M)]
    if i == 0: y = np.r_[y[:M]-y[0], y[M:]]
    return y, U
def settle(y, U, g, cap):
    F = local.Local(U); y = q.fix(np.array(y), F)
    y, l, mg = local.widen(y, F, cap)
    if mg < g*.6: return None
    y, l, mg = local.shorten(y, F, g if mg > g else mg*.8, iters=120); return (y, l, mg) if mg > 0 else None
def hop(x, up, rnd, sec, g=3e-4, keep=False, T=.003, grow=0):
    """повертає список (l, x, up) за спаданням якості"""
    r = settle(x, up, g, x[len(up):].sum()+.03)
    if r is None: return []
    cur = (r[1], r[0], up); H = [cur]; t0 = time.time()
    while time.time()-t0 < sec:
        l, x, U = cur; m = len(U); a = rnd.random(); y = x
        try:
            if grow and a < grow and m+2 <= 13: y, U = pleat(x, U, rnd); cap = l+rnd.choice((.04, .1, .2))
            else:
                if a > .45: U = flip(x, U, rnd, keep)
                y = x+np.array([rnd.gauss(0, 1) for _ in range(2*m)])*rnd.choice((0, .003, .01, .03, .08)); y[0] = x[0]; cap = l+rnd.choice((.01, .03, .08, .15))
            r = settle(y, U, g, cap)
        except Exception: continue
        if r is None: continue
        new = (r[1], r[0], U)
        if new[0] < cur[0]-1e-7 or rnd.random() < np.exp(-(new[0]-cur[0])/T)*(new[0] > cur[0]+1e-7): cur = new
        if new[0] < H[0][0]-1e-6: H.insert(0, new)
    return H
def _late(*a): raise TimeoutError
if __name__ == '__main__':
    signal.signal(signal.SIGALRM, _late)
    f, sec, seed, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; mm = int(sys.argv[5]) if len(sys.argv) > 5 else 0; R = json.load(open(f)); n = R['n']; rnd = random.Random(seed); S = [(b['x'], b['up'], b['l']) for b in R['best']]; c = R.get('cert')
    pool = []; k = min(len(S), 3)
    for x, up, l in S[:k]:
        keep = acyclic(up); pool += [(a, b, U, keep) for a, b, U in hop(np.array(x), up, rnd, sec*.4/k, keep=keep)[:2]]
    pool.sort(key=lambda a: a[0]); H = []
    if pool:
        a, x, U, keep = pool[0]
        if mm > len(U): x0 = [pleat(x, U, rnd) for _ in range(40)]; c2 = [(r[1], r[0], u) for y, u in x0 for r in [settle(y, u, 3e-4, a+.1)] if r]; c2.sort(key=lambda t: t[0]); a, x, U = c2[0] if c2 else (a, x, U)
        H = [(p, y, u, keep) for p, y, u in hop(x, U, rnd, sec*.6, keep=keep)]+pool; H.sort(key=lambda a: a[0])
    cert = None; t0 = time.time(); tried = 0
    for l, x, U, keep in H:
        if tried >= 4 or time.time()-t0 > sec*.6: break
        tried += 1; signal.alarm(70)                                        # дроби інколи ростуть до тисяч цифр
        try: c = hunt2.polish(x, U, n, rnd, gs=(3e-4, 1e-4, 3e-5) if keep else (3e-3, 1e-3, 3e-4), sec=8)
        except TimeoutError: c = None
        signal.alarm(0)
        if c and (cert is None or c[1]['lam'] < cert[1]['lam']): cert = c
        if cert: break
    b0 = R['best'][0]['l']; json.dump(dict(mode='H', n=n, m=len(H[0][2]) if H else R['m'], seed=seed, parent=f, best=[dict(l=float(l), x=x.tolist(), up=[list(map(int, w)) for w in U]) for l, x, U, _ in H[:8]], cert=cert and dict(kind=cert[0], band=cert[1], x=cert[2])), open(out, 'w'))
    print(f"n={n} {f.split('/')[-1]}: {b0:.5f} -> {H[0][0] if H else 0:.6f} (m={len(H[0][2]) if H else 0}), точно {cert[1]['lam'] if cert else 0:.6f} ({cert[0] if cert else '-'})", flush=True)
