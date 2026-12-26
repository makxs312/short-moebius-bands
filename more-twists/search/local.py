"""Спуск довжини за заданої матриці up (хто над ким), без вимоги спільного порядку.
Умови: сторони шматків додатні; згин не зачіпає шматка, що лежить між з'єднаними; три шматки, що йдуть по колу, не мають спільної точки; пари без порядку не накладаються."""
import sys, itertools; sys.path[:0] = ['.', 'stage3']
import numpy as np
from scipy.optimize import linprog
import squeeze as q
TRI = np.array(list(itertools.combinations(range(12), 3)))
class Local:
    def __init__(s, up):
        s.up = U = np.array(up); s.n = s.m = n = len(U); r = range(n)
        s.a = np.array([(i, k) for i in r for k in r if k not in (i, (i+1) % n) and U[k][i]*U[k][(i+1) % n] < 0]).reshape(-1, 2).astype(int)
        s.z = np.array([(i, j) for i in r for j in range(i+1, n) if U[i][j] == 0]).reshape(-1, 2).astype(int)
        s.t = np.array([(i, j, k) for i in r for j in range(i+1, n) for k in range(j+1, n) if U[i][j]*U[j][k] > 0 and U[j][k]*U[k][i] > 0]).reshape(-1, 3).astype(int)
        s.F = q.Family(range(n))
    def triple(s, P):
        """запас порожнечі спільного перетину трьох чотирикутників: найкраща двоїста комбінація трьох сторін"""
        A = np.concatenate([P[:, s.t[:, k]] for k in range(3)], 2); B = np.concatenate([np.roll(P[:, s.t[:, k]], -1, 2) for k in range(3)], 2); E = B-A; l = np.hypot(E[..., 0], E[..., 1]); ok = l > 1e-7; l = np.maximum(l, 1e-12)
        nx, ny = E[..., 1]/l, -E[..., 0]/l; h = nx*A[..., 0]+ny*A[..., 1]                       # зовнішні нормалі: всередині n·x <= h
        i, j, k = TRI.T; cr = lambda a, b: nx[..., a]*ny[..., b]-ny[..., a]*nx[..., b]; w1, w2, w3 = cr(j, k), cr(k, i), cr(i, j); sg = np.sign(w1); w1, w2, w3 = w1*sg, w2*sg, w3*sg; tot = w1+w2+w3
        good = (w1 > 1e-9) & (w2 > 1e-9) & (w3 > 1e-9) & ok[..., i] & ok[..., j] & ok[..., k]; val = -(w1*h[..., i]+w2*h[..., j]+w3*h[..., k])/np.where(good, tot, 1); return np.where(good, val, -9).max(-1)
    def margins(s, X):
        P, clo, s1, s2 = s.F.geom(X); W = P[:, :, 1:3]; c = [s1, s2]
        if len(s.a): c.append(s.F.sep(W[:, s.a[:, 0]], P[:, s.a[:, 1]]))
        if len(s.z): c.append(s.F.sep(P[:, s.z[:, 0]], P[:, s.z[:, 1]]))
        if len(s.t): c.append(s.triple(P))
        return np.concatenate(c, 1), clo
def shorten(x, F, g, iters=250, r=.03, tol=1e-9):
    n = F.n; c, k = (v[0] for v in F.margins(x[None])); E = np.eye(2*n)*1e-7; stall = 0
    for _ in range(iters):
        J = (F.margins(x+E)[0]-c).T/1e-7; act = c < g+8*r
        res = linprog(np.r_[np.zeros(n), np.ones(n)], A_ub=-J[act], b_ub=np.maximum((c-g)[act], 0), A_eq=np.vstack([q.closing(x, n), np.eye(1, 2*n)]), b_eq=np.r_[-k, 0], bounds=[(-r, r)]*(2*n), method='highs')
        if res.status: r /= 2; stall += 1
        else:
            y = q.fix(x+res.x, F); cy, ky = (v[0] for v in F.margins(y[None])); gain = x[n:].sum()-y[n:].sum()
            if cy.min() >= min(g*.5, c.min()) and gain > tol: x, c, k = y, cy, ky; r = min(r*1.5, .05); stall = stall+1 if gain < 1e-7 else 0
            else: r /= 2.5
        if r < 1e-9 or stall > 12: break
    return x, float(x[n:].sum()), float(c.min())
def widen(x, F, cap, iters=80, r=.02):
    n = F.n; c, k = (v[0] for v in F.margins(x[None])); E = np.eye(2*n)*1e-7
    for _ in range(iters):
        J = (F.margins(x+E)[0]-c).T/1e-7; res = linprog(np.r_[np.zeros(2*n), -1], A_ub=np.vstack([np.c_[-J, np.ones(len(c))], np.r_[np.zeros(n), np.ones(n), 0][None]]), b_ub=np.r_[c, cap-x[n:].sum()], A_eq=np.c_[np.vstack([q.closing(x, n), np.eye(1, 2*n)]), np.zeros(3)], b_eq=np.r_[-k, 0], bounds=[(-r, r)]*(2*n)+[(None, None)], method='highs')
        if res.status: r /= 2
        else:
            y = q.fix(x+res.x[:-1], F); cy, ky = (v[0] for v in F.margins(y[None]))
            if cy.min() > c.min()+1e-10: x, c, k = y, cy, ky; r = min(r*1.5, .04)
            else: r /= 2.5
        if r < 1e-8: break
    return x, float(x[n:].sum()), float(c.min())
