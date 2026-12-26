"""Складання з будь-яким порядком шарів: пошук сходинок, що розривають кола, і спуск довжини разом із положенням сходинок."""
import sys, math, random; sys.path[:0] = ['.', 'stage3']
import numpy as np
from scipy.optimize import linprog
import squeeze as q
class FamilyS:
    """змінні: кути, довжини, розрізи (x0, x1). cuts_n[i] — скільки розрізів у шматку i; order — порядок частин згори донизу"""
    def __init__(s, cuts_n, order):
        s.m = m = len(cuts_n); s.cn = list(cuts_n); s.K = sum(cuts_n); s.n = m; s.N = N = m+s.K; s.order = list(order); z = np.empty(N, int); z[list(order)] = np.arange(N)[::-1]; s.z = z
        s.own = np.concatenate([[i]*(c+1) for i, c in enumerate(cuts_n)]).astype(int); I = [sorted((z[i], z[(i+1) % N])) for i in range(N)]
        s.a = np.array([(i, r) for i in range(N) for r in range(N) if I[i][0] < z[r] < I[i][1]]).reshape(-1, 2).astype(int)
        s.b = np.array([(i, j) for i in range(N) for j in range(i+1, N) if max(I[i][0], I[j][0]) <= min(I[i][1], I[j][1])]).reshape(-1, 2).astype(int)
    def geom(s, X):
        m = s.m; th, L, c = X[:, :m], X[:, m:2*m], X[:, 2*m:].reshape(len(X), s.K, 2); D = np.stack([np.cos(th), np.sin(th)], -1); V = np.concatenate([np.zeros((len(X), 1, 2)), np.cumsum(D*L[..., None], 1)], 1)
        Nn = np.stack([-D[..., 1], D[..., 0]], -1); k = .5/np.tan((np.roll(th, -1, 1)-th)/2); kp = np.roll(k, 1, 1); S = []; E = []; j = 0
        for i in range(m):
            lines = [np.stack([kp[:, i], -kp[:, i]], -1)]+[c[:, j+t] for t in range(s.cn[i])]+[np.stack([L[:, i]-k[:, i], L[:, i]+k[:, i]], -1)]; j += s.cn[i]; S += lines[:-1]; E += lines[1:]
        S, E = np.stack(S, 1), np.stack(E, 1); o = s.own; at = lambda x, y: V[:, o]+D[:, o]*x[..., None]+Nn[:, o]*y
        return np.stack([at(S[..., 0], -.5), at(E[..., 0], -.5), at(E[..., 1], .5), at(S[..., 1], .5)], 2), V[:, -1], E[..., 0]-S[..., 0], E[..., 1]-S[..., 1]
    def margins(s, X):
        P, clo, s1, s2 = s.geom(X); W = P[:, :, 1:3]; c = [s1, s2]
        if len(s.a): c.append(q.Family.sep(W[:, s.a[:, 0]], P[:, s.a[:, 1]]))
        if len(s.b): c.append(q.Family.sep(W[:, s.b[:, 0]], W[:, s.b[:, 1]]))
        return np.concatenate(c, 1), clo
    def closing(s, x): m = s.m; K = np.zeros((2, len(x))); K[:, :2*m] = q.closing(x[:2*m], m); return K
    def fix(s, x, it=4):
        for _ in range(it): K = s.closing(x); K[:, 0] = 0; K[:, 2*s.m:] = 0; x = x-np.linalg.pinv(K)@s.margins(x[None])[1][0]
        return x
def shorten(x, F, g, iters=300, r=.03, tol=1e-9):
    m, d = F.m, len(x); c, k = (v[0] for v in F.margins(x[None])); E = np.eye(d)*1e-7; stall = 0; cost = np.r_[np.zeros(m), np.ones(m), np.zeros(d-2*m)]
    for _ in range(iters):
        J = (F.margins(x+E)[0]-c).T/1e-7; act = c < g+8*r
        res = linprog(cost, A_ub=-J[act], b_ub=np.maximum((c-g)[act], 0) if c.min() < g else (c-g)[act], A_eq=np.vstack([F.closing(x), np.eye(1, d)]), b_eq=np.r_[-k, 0], bounds=[(-r, r)]*d, method='highs')
        if res.status: r /= 2; stall += 1
        else:
            y = F.fix(x+res.x); cy, ky = (v[0] for v in F.margins(y[None])); gain = cost@(x-y)
            if cy.min() >= g*.5 and gain > tol: x, c, k = y, cy, ky; r = min(r*1.5, .05); stall = stall+1 if gain < 1e-7 else 0
            else: r /= 2.5
        if r < 1e-9 or stall > 12: break
    return x, cost@x, c.min()
def widen(x, F, cap, iters=150, r=.02):
    m, d = F.m, len(x); c, k = (v[0] for v in F.margins(x[None])); E = np.eye(d)*1e-7; cost = np.r_[np.zeros(m), np.ones(m), np.zeros(d-2*m)]
    for _ in range(iters):
        J = (F.margins(x+E)[0]-c).T/1e-7
        res = linprog(np.r_[np.zeros(d), -1], A_ub=np.vstack([np.c_[-J, np.ones(len(c))], np.r_[cost, 0][None]]), b_ub=np.r_[c, cap-cost@x], A_eq=np.c_[np.vstack([F.closing(x), np.eye(1, d)]), np.zeros(3)], b_eq=np.r_[-k, 0], bounds=[(-r, r)]*d+[(None, None)], method='highs')
        if res.status: r /= 2
        else:
            y = F.fix(x+res.x[:-1]); cy, ky = (v[0] for v in F.margins(y[None]))
            if cy.min() > c.min()+1e-10: x, c, k = y, cy, ky; r = min(r*1.5, .04)
            else: r /= 2.5
        if r < 1e-8: break
    return x, cost@x, c.min()
# ---------- пошук сходинок ----------
def clip(A, B):
    out = [tuple(p) for p in A]
    for k in range(len(B)):
        a, b = B[k], B[(k+1) % len(B)]; ex, ey = b[0]-a[0], b[1]-a[1]; inp = out; out = []; f = lambda p: ex*(p[1]-a[1])-ey*(p[0]-a[0])
        for i in range(len(inp)):
            p, r = inp[i], inp[(i+1) % len(inp)]; u, w = f(p), f(r)
            if u >= 0: out.append(p)
            if u*w < 0: t = u/(u-w); out.append((p[0]+t*(r[0]-p[0]), p[1]+t*(r[1]-p[1])))
        if not out: return []
    return out
def area(P): return abs(sum(P[i][0]*P[(i+1) % len(P)][1]-P[(i+1) % len(P)][0]*P[i][1] for i in range(len(P))))/2 if len(P) > 2 else 0
def find_steps(V, up, rnd, maxcuts=6, eps=1e-7):
    """повертає (кількість розрізів у шматках, x, порядок частин) або None"""
    x = q.from_points(V); m = len(up); cuts = [[] for _ in range(m)]
    F0 = FamilyS([0]*m, range(m)); P0 = F0.geom(x[None])[0][0]
    Vv = np.vstack([[0, 0], np.cumsum(np.c_[np.cos(x[:m]), np.sin(x[:m])]*x[m:, None], 0)]); D = np.c_[np.cos(x[:m]), np.sin(x[:m])]; Nn = np.c_[-D[:, 1], D[:, 0]]
    loc = lambda i, p: ((np.asarray(p)-Vv[i])@D[i], (np.asarray(p)-Vv[i])@Nn[i])
    for _ in range(maxcuts+1):
        cn = [len(c) for c in cuts]; F = FamilyS(cn, range(m+sum(cn))); X = np.r_[x, np.array([v for c in cuts for v in c]).ravel()]; P = F.geom(X[None])[0][0]; N = F.N; own = F.own
        ov = {(a, b): clip(P[a], P[b]) for a in range(N) for b in range(N) if a != b and own[a] != own[b]}; above = {(a, b) for (a, b), I in ov.items() if area(I) > eps and up[own[a]][own[b]] > 0}
        # топологічне сортування
        left = set(range(N)); o = []
        while left:
            top = [a for a in left if not any((b, a) in above for b in left)]
            if not top: break
            a = rnd.choice(top); o.append(a); left.remove(a)
        if not left: return cn, X, o
        if sum(cn) >= maxcuts: return None
        # найкоротше коло серед решти
        best = None
        for s0 in left:
            dist = {s0: None}; fr = [s0]; hit = None
            while fr and hit is None:
                nx = []
                for a in fr:
                    for b in left:
                        if (a, b) in above:
                            if b == s0: hit = a; break
                            if b not in dist: dist[b] = a; nx.append(b)
                    if hit is not None: break
                fr = nx
            if hit is not None:
                c = [hit]
                while dist[c[-1]] is not None: c.append(dist[c[-1]])
                c = c[::-1]
                if best is None or len(c) < len(best): best = c
        c = best; cand = []
        for j, a in enumerate(c):
            U, Dn = c[j-1], c[(j+1) % len(c)]; i = own[a]; S1 = [loc(i, p) for p in ov[a, U]]; S2 = [loc(i, p) for p in ov[a, Dn]]; Pa = [loc(i, p) for p in P[a]]; (r0, l0), (r1, l1) = (Pa[0][0], Pa[3][0]), (Pa[1][0], Pa[2][0])
            for A, B in ((S1, S2), (S2, S1)):          # A ліворуч від розрізу, B праворуч; x = u + t*y
                Aub = [[-1, -y, 1] for xx, y in A]+[[1, y, 1] for xx, y in B]+[[-1, .5, 1], [-1, -.5, 1], [1, -.5, 1], [1, .5, 1]]; bub = [-xx for xx, y in A]+[xx for xx, y in B]+[-r0, -l0, r1, l1]
                res = linprog([0, 0, -1], A_ub=Aub, b_ub=bub, bounds=[(None, None)]*3, method='highs')
                if res.status == 0 and res.x[2] > 1e-6: cand.append((res.x[2], i, a, (res.x[0]-res.x[1]/2, res.x[0]+res.x[1]/2)))
        if not cand: return None
        cand.sort(reverse=True); w, i, a, cut = cand[0] if rnd.random() < .7 else rnd.choice(cand); cuts[i] = sorted(cuts[i]+[cut], key=lambda t: t[0]+t[1])
    return None
# ---------- другий спосіб: віяло дрібних розрізів, потім прибираємо зайві ----------
def above_matrix(F, X, up, tol=2e-5):
    """above[a][b]: частина a має бути вище за b (шматки накладаються або ближчі за tol)"""
    P = F.geom(X[None])[0][0]; N = F.N; ii, jj = np.triu_indices(N, 1); own = F.own; U = np.array(up); keep = own[ii] != own[jj]; ii, jj = ii[keep], jj[keep]
    near = q.Family.sep(P[ii], P[jj]) < tol; s = U[own[ii], own[jj]]; A = np.zeros((N, N), bool); k = near & (s != 0); A[ii[k & (s > 0)], jj[k & (s > 0)]] = True; A[jj[k & (s < 0)], ii[k & (s < 0)]] = True; return A
def sort_parts(A, rnd=None):
    N = len(A); left = np.ones(N, bool); deg = A.sum(0).astype(int); o = []
    while len(o) < N:
        top = np.where(left & (deg == 0))[0]
        if not len(top): return None, np.where(left)[0]
        a = int(rnd.choice(list(top))) if rnd else int(top[0]); o.append(a); left[a] = False; deg -= A[a]
    return o, None
def fan_steps(V, up, rnd, Ks=(2, 3, 4, 6, 8, 12), maxparts=140):
    x = q.from_points(V); m = len(up); F0 = FamilyS([0]*m, range(m)); th, L = x[:m], x[m:]; k = .5/np.tan((np.roll(th, -1)-th)/2); kp = np.roll(k, 1); line = lambda i, s: (kp[i]+s*(L[i]-k[i]-kp[i]), -kp[i]+s*(L[i]+k[i]+kp[i]))
    def test(S):
        cn = [len(s) for s in S]; F = FamilyS(cn, range(m+sum(cn))); X = np.r_[x, np.array([line(i, s) for i in range(m) for s in S[i]]).ravel()]; return F, X, cn, *sort_parts(above_matrix(F, X, up), rnd)
    F, X, cn, o, bad = test([[] for _ in range(m)])
    if o: return cn, X, o
    inv = sorted(set(int(F.own[b]) for b in bad))
    for K in Ks:
        if len(inv)*(K-1)+m > maxparts: return None
        S = [[j/K for j in range(1, K)] if i in inv else [] for i in range(m)]; F, X, cn, o, bad = test(S)
        if o: break
    else: return None
    cand = [(i, s) for i in range(m) for s in S[i]]; rnd.shuffle(cand)                 # прибираємо зайві розрізи
    for i, s in cand:
        T = [[t for t in S[j] if not (j == i and t == s)] for j in range(m)]; r = test(T)
        if r[3]: S = T; F, X, cn, o, bad = r
    return cn, X, o
