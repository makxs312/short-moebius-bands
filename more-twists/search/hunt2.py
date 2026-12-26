"""python stage3/hunt2.py РЕЖИМ n m СЕКУНД ЗЕРНО ТЕКА   — пошук, спуск без вимоги порядку (local.py), точний сертифікат.
РЕЖИМ G: один порядок шарів у пошуку; C: будь-який. Сертифікат: спільний порядок (steps.py), а як його нема — нахили (tiltcert.py)."""
import os; os.environ.update(OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
import sys, json, time, random, subprocess; sys.path[:0] = ['.', 'stage3']
import numpy as np, squeeze as q, cyc, exact, local, tilt, tiltcert
def order_of(x, up):
    m = len(up); F = cyc.FamilyS([0]*m, range(m)); o, bad = cyc.sort_parts(cyc.above_matrix(F, np.asarray(x), up)); return o
def prune(best, x, up, sec, rnd):
    """прибирає розрізи, без яких нахили все одно існують: менше частин — швидша точна перевірка"""
    m = len(up); d0, X, cn, f = best; it = iter(X[2*m:]); C = [[(next(it), next(it)) for _ in range(k)] for k in cn]; t0 = time.time(); mk = lambda C: (np.r_[x, np.array([v for w in C for p in w for v in p])], [len(w) for w in C])
    for whole in (True, False):
        J = [(i, None) for i in range(m) if C[i]] if whole else [(i, p) for i in range(m) for p in C[i]]; rnd.shuffle(J)
        for i, p in J:
            if time.time()-t0 > sec: break
            D = [[] if (whole and j == i) else [r for r in C[j] if whole or j != i or r is not p] for j in range(m)]; X2, cn2 = mk(D); d, f = tilt.find(X2, cn2, up)
            if d > d0*.5: C = D; best = (d, X2, cn2, f)
    return best
def climb(best, x, up, sec, rnd, goal=.02):
    """зсуває розрізи так, щоб перевага верхньої частини над нижньою зростала"""
    m = len(up); d, X, cn, f = best; k = len(X)-2*m; t0 = time.time(); s = .05; miss = 0
    while k and time.time()-t0 < sec and d < goal:
        Y = np.array(X); j = [rnd.randrange(k) for _ in range(rnd.choice((1, 1, 2, 4)))]
        for i in j: Y[2*m+i] += rnd.gauss(0, s)
        P, own = tilt.parts_float(Y, cn); a = (P[:, 1]-P[:, 0]), (P[:, 2]-P[:, 3]); D = np.c_[np.cos(Y[:m]), np.sin(Y[:m])][own]
        if min((a[0]*D).sum(1).min(), (a[1]*D).sum(1).min()) < 1e-6: miss += 1
        else:
            e, g = tilt.find(Y, cn, up)
            if e > d*1.0001: d, X, f, miss = e, Y, g, 0
            else: miss += 1
        if miss > 25: s = s/3 if s > 1e-4 else .1; miss = 0
    return d, X, cn, f
def certificate(x, up, n, sec, rnd):
    """точний сертифікат для точки x із запасом: ('порядок'|'нахил', словник) або None"""
    m = len(up); o = order_of(x, up)
    if o:
        F = cyc.FamilyS([0]*m, o); g = F.margins(np.asarray(x)[None])[0][0].min()
        if g > 0:
            c = exact.certify(x, [0]*m, o, n)
            if c: return 'порядок', c
    t0 = time.time(); best = (1e-9, None, None, None); k = 0
    while time.time()-t0 < sec and best[0] < .02:
        if k == 0: K = 1; X = np.asarray(x)
        else: K = rnd.choice((2, 3, 4, 6, 8, 10)); X = tilt.fan(x, m, tilt.natural(x, m, up, K, rnd), K)
        d, f = tilt.find(X, [K-1]*m, up); k += 1
        if d > best[0]*1.3: best = (d, X, [K-1]*m, f)
    if best[1] is None: return None
    best = prune(best, x, up, sec, rnd); best = climb(best, x, up, sec, rnd)
    c = tiltcert.exactify(*best[1:], up, n); return ('нахил', c) if c else None
def polish(x, up, n, rnd, gs=(1e-3, 3e-4, 1e-4), sec=6):
    """та сама стрічка з меншим і меншим запасом; найкоротша, яку вдалося перевірити точно"""
    F = local.Local(up); l0 = x[len(up):].sum(); best = None
    for g in gs:
        y, l, mg = local.widen(x, F, l0+max(.04, 12*g))
        if mg < g: continue
        y, l, mg = local.shorten(y, F, g); c = certificate(y, up, n, sec, rnd)
        if c and (best is None or c[1]['lam'] < best[1]['lam']): best = c+(y.tolist(),)
    return best
if __name__ == '__main__':
    mode, n, m, sec, seed, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5], sys.argv[6]; rnd = random.Random(int(seed))
    env = dict(os.environ, TOL='0.0005'); env.pop('GLOB', None)
    if mode == 'G': env['GLOB'] = '1'
    r = subprocess.run(['stage3/search3', sec, seed, str(m), str(n)], env=env, capture_output=True, text=True).stdout.split('\n'); S = []; seen = set(); starts = sum(l.startswith('S ') for l in r)
    for l in sorted((q.parse(l) for l in r if l.startswith('S ')), key=lambda s: s[0]):
        if round(l[0], 3) not in seen: seen.add(round(l[0], 3)); S.append(l)
    R = []; t0 = time.time(); lim = max(20, float(sec)*.6)
    for L, V, U in S:
        if time.time()-t0 > lim or (R and L > min(a[0] for a in R)+.6): break
        try: x, l, g = local.shorten(q.from_points(V), local.Local(U), 1e-5)
        except Exception: continue
        if g > 0: R.append((l, g, x, U))
    R.sort(key=lambda a: a[0]); done = []; cert = None; t0 = time.time()
    for l, g, x, U in R:
        if any(abs(l-a) < 2e-4 for a in done): continue
        if len(done) >= 4 or time.time()-t0 > lim or (cert and l > cert[1]['lam']): break
        done.append(l); c = polish(x, U, n, rnd)
        if c and (cert is None or c[1]['lam'] < cert[1]['lam']): cert = c
    os.makedirs(out, exist_ok=True); json.dump(dict(mode=mode, n=n, m=m, sec=float(sec), seed=int(seed), starts=starts, distinct=len(S), squeezed=len(R), raw=S[0][0] if S else None, best=[dict(l=float(l), g=float(g), x=x.tolist(), up=[list(map(int, w)) for w in U]) for l, g, x, U in R[:8]], cert=cert and dict(kind=cert[0], band=cert[1], x=cert[2])), open(f'{out}/{mode}_{n}_{m}_{seed}.json', 'w'))
    print(f"{mode} n={n} m={m}: стартів {starts}, різних {len(S)}, стиснуто {len(R)}; пошук {S[0][0] if S else 0:.5f}, спуск {R[0][0] if R else 0:.6f}, точно {cert[1]['lam'] if cert else 0:.6f} ({cert[0] if cert else '-'})", flush=True)
