"""Спуск довжини за фіксованого порядку шарів. Усе векторизовано: одна матриця похідних рахується за мілісекунди.
Числа з плаваючою комою лише пропонують; кожну стрічку далі перевіряє verify.py у дробах."""
import math, itertools, random, numpy as np
from scipy.optimize import linprog
class Family:
    """порядок шарів order згори донизу; умови (0), (a), (b) як у статті"""
    def __init__(s, order):
        s.n = n = len(order); s.order = list(order); z = np.empty(n, int); z[list(order)] = np.arange(n)[::-1]; s.z = z; I = [sorted((z[i], z[(i+1) % n])) for i in range(n)]
        s.a = np.array([(i, q) for i in range(n) for q in range(n) if I[i][0] < z[q] < I[i][1]]).reshape(-1, 2).astype(int)
        s.b = np.array([(i, j) for i in range(n) for j in range(i+1, n) if max(I[i][0], I[j][0]) <= min(I[i][1], I[j][1])]).reshape(-1, 2).astype(int)
    def geom(s, X):
        n = s.n; th, L = X[:, :n], X[:, n:]; D = np.stack([np.cos(th), np.sin(th)], -1); V = np.concatenate([np.zeros((len(X), 1, 2)), np.cumsum(D*L[..., None], 1)], 1)
        N = np.stack([-D[..., 1], D[..., 0]], -1); k = .5/np.tan((np.roll(th, -1, 1)-th)/2); kp = np.roll(k, 1, 1); a, b = V[:, :-1], V[:, 1:]
        P = np.stack([a+D*kp[..., None]-N/2, b-D*k[..., None]-N/2, b+D*k[..., None]+N/2, a-D*kp[..., None]+N/2], 2); return P, V[:, -1], L-k-kp, L+k+kp
    @staticmethod
    def sep(A, B):
        """нижня оцінка відстані між опуклими множинами A (..., p, 2) і B (..., q, 2), від'ємна при перетині"""
        out = None
        for S in (A, B):
            E = np.roll(S, -1, -2)-S if S.shape[-2] > 2 else S[..., 1:, :]-S[..., :1, :]; l = np.maximum(np.hypot(E[..., 0], E[..., 1]), 1e-12)[..., None]; M = np.stack([E[..., 1], -E[..., 0]], -1)/l; bad = (l[..., 0] < 1e-7)
            pa, pb = np.einsum('...kd,...pd->...kp', M, A), np.einsum('...kd,...pd->...kp', M, B); g = np.maximum(pb.min(-1)-pa.max(-1), pa.min(-1)-pb.max(-1)); g = np.where(bad, -9, g).max(-1); out = g if out is None else np.maximum(out, g)
        return out
    def margins(s, X):
        P, clo, s1, s2 = s.geom(X); W = P[:, :, 1:3]; c = [s1, s2]
        if len(s.a): c.append(s.sep(W[:, s.a[:, 0]], P[:, s.a[:, 1]]))
        if len(s.b): c.append(s.sep(W[:, s.b[:, 0]], W[:, s.b[:, 1]]))
        return np.concatenate(c, 1), clo
def closing(x, n): D = np.c_[np.cos(x[:n]), np.sin(x[:n])]; K = np.zeros((2, 2*n)); K[:, n:] = D.T; K[:, :n] = (np.c_[-D[:, 1], D[:, 0]]*x[n:, None]).T; return K
def fix(x, F, it=4):
    for _ in range(it): K = closing(x, F.n); K[:, 0] = 0; x = x-np.linalg.pinv(K)@F.margins(x[None])[1][0]
    return x
def shorten(x, F, g, iters=250, r=.03, tol=1e-9):
    n = F.n; c, k = (v[0] for v in F.margins(x[None])); E = np.eye(2*n)*1e-7; low = min(c.min(), g); stall = 0
    for _ in range(iters):
        J = (F.margins(x+E)[0]-c).T/1e-7; act = c < g+8*r
        res = linprog(np.r_[np.zeros(n), np.ones(n)], A_ub=-J[act], b_ub=np.maximum((c-g)[act], 0) if low < g else (c-g)[act], A_eq=np.vstack([closing(x, n), np.eye(1, 2*n)]), b_eq=np.r_[-k, 0], bounds=[(-r, r)]*(2*n), method='highs')
        if res.status: r /= 2; stall += 1
        else:
            y = fix(x+res.x, F); cy, ky = (v[0] for v in F.margins(y[None])); gain = x[n:].sum()-y[n:].sum()
            if cy.min() >= g*.5 and gain > tol: x, c, k = y, cy, ky; r = min(r*1.5, .05); stall = stall+1 if gain < 1e-7 else 0
            else: r /= 2.5
        if r < 1e-9 or stall > 12: break
    return x, x[n:].sum(), c.min()
def widen(x, F, cap, iters=120, r=.02):
    """найбільший запас за довжини <= cap"""
    n = F.n; c, k = (v[0] for v in F.margins(x[None])); E = np.eye(2*n)*1e-7
    for _ in range(iters):
        J = (F.margins(x+E)[0]-c).T/1e-7; A = np.vstack([np.c_[-J, np.ones(len(c))], np.r_[np.zeros(n), np.ones(n), 0][None]])
        res = linprog(np.r_[np.zeros(2*n), -1], A_ub=A, b_ub=np.r_[c, cap-x[n:].sum()], A_eq=np.c_[np.vstack([closing(x, n), np.eye(1, 2*n)]), np.zeros(3)], b_eq=np.r_[-k, 0], bounds=[(-r, r)]*(2*n)+[(None, None)], method='highs')
        if res.status: r /= 2
        else:
            y = fix(x+res.x[:-1], F); cy, ky = (v[0] for v in F.margins(y[None]))
            if cy.min() > c.min()+1e-10: x, c, k = y, cy, ky; r = min(r*1.5, .04)
            else: r /= 2.5
        if r < 1e-8: break
    return x, x[n:].sum(), c.min()
def from_points(V): V = np.asarray(V, float); e = np.roll(V, -1, 0)-V; th = np.unwrap(np.arctan2(e[:, 1], e[:, 0])); return np.r_[th-th[0], np.hypot(*e.T)]
def orders(up, k, rnd):
    """k випадкових порядків згори донизу, сумісних із матрицею up (+1: рядок над стовпцем); [] якщо шари йдуть по колу"""
    n = len(up); out = set()
    for _ in range(k*4):
        left = set(range(n)); o = []
        while left:
            top = [a for a in left if all(up[b][a] <= 0 for b in left if b != a)]
            if not top: return []
            a = rnd.choice(top); o.append(a); left.remove(a)
        out.add(tuple(o))
        if len(out) >= k: break
    return list(out)
def parse(line):
    w = line.split(); L = float(w[1]); u = w[-1]; n = int(round(len(u)**.5)); V = np.array(w[2:-1], float).reshape(n, 2); return L, V, [[1 if c == '+' else -1 if c == '-' else 0 for c in u[i*n:i*n+n]] for i in range(n)]
