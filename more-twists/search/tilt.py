"""Нахилені шматки: на кожній частині висота — лінійна функція f(x,y); сусідні частини збігаються вздовж спільного згину або розрізу.
Якщо для кожної пари, що накладається, верхня частина строго вище за нижню (крім спільного згину), то складання справді існує в просторі й згладжується.
find(...) — лінійне програмування (числа), certify(...) — точна перевірка в дробах."""
import sys, math; sys.path[:0] = ['.', 'stage3']
from fractions import Fraction as Q
import numpy as np, verify as v, steps, cyc, squeeze as q, exact
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
def parts_float(x, cn): F = cyc.FamilyS(cn, range(len(cn)+sum(cn))); return F.geom(np.asarray(x)[None])[0][0], F.own
def find(x, cn, up, eps=1e-9):
    """максимізує найменшу перевагу d; повертає (d, f) з f[частина] = (a, b, c), висота a + b*x + c*y"""
    P, own = parts_float(x, cn); N = len(P); rows = []; eq = []
    for i in range(N):
        for p in P[i][1:3]: r = np.zeros(3*N); r[3*i:3*i+3] = [1, *p]; j = (i+1) % N; r[3*j:3*j+3] -= [1, *p]; eq.append(r)
    for i in range(N):
        for j in range(i+1, N):
            s = up[own[i]][own[j]] if own[i] != own[j] else 0
            if s == 0: continue
            I = cyc.clip(P[i], P[j])
            if cyc.area(I) < eps: continue
            adj = P[i][1:3] if j == i+1 else P[j][1:3] if (i == 0 and j == N-1) else None
            for p in I:
                w = 1.
                if adj is not None: u = adj[1]-adj[0]; w = abs(u[0]*(p[1]-adj[0][1])-u[1]*(p[0]-adj[0][0]))/np.hypot(*u); 
                if w < 1e-7: continue
                r = np.zeros(3*N+1); r[3*i:3*i+3] = [-s, -s*p[0], -s*p[1]]; r[3*j:3*j+3] = [s, s*p[0], s*p[1]]; r[-1] = w; rows.append(r)
    A = np.array(rows); E = np.c_[np.array(eq), np.zeros(len(eq))]; res = linprog(np.r_[np.zeros(3*N), -1], A_ub=A, b_ub=np.zeros(len(A)), A_eq=E, b_eq=np.zeros(len(E)), bounds=[(-1000, 1000)]*(3*N)+[(None, 1)], method='highs')
    return (float(res.x[-1]), res.x[:-1].reshape(N, 3)) if res.status == 0 else (-1., None)
def find_with_cuts(x0, m, up, Ks=(1, 2, 3)):
    """без розрізів, далі з рівномірними розрізами кожного шматка на K частин"""
    th, L = x0[:m], x0[m:2*m]; k = .5/np.tan((np.roll(th, -1)-th)/2); kp = np.roll(k, 1); best = (-1., None, None, None)
    for K in Ks:
        cn = [K-1]*m; X = np.r_[x0[:2*m], np.array([(kp[i]+j/K*(L[i]-k[i]-kp[i]), -kp[i]+j/K*(L[i]+k[i]+kp[i])) for i in range(m) for j in range(1, K)]).ravel()]; d, f = find(X, cn, up)
        if d > best[0]: best = (d, f, cn, X)
        if d > 1e-3: break
    return best
def fan(x0, m, warp, K):
    """розрізи з довільним монотонним розподілом на кожному краю: warp[i] = (s на правому краю, s на лівому краю), по K-1 чисел"""
    th, L = x0[:m], x0[m:2*m]; k = .5/np.tan((np.roll(th, -1)-th)/2); kp = np.roll(k, 1)
    return np.r_[x0[:2*m], np.array([(kp[i]+a*(L[i]-k[i]-kp[i]), -kp[i]+b*(L[i]+k[i]+kp[i])) for i in range(m) for a, b in zip(*warp[i])]).ravel()]
def natural(x0, m, up, K, rnd):
    """розрізи крізь вершини накладань: пара точок (на правому й лівому краю), що ділить шматок там, де змінюється сусідство"""
    P, own = parts_float(x0[:2*m], [0]*m); th, L = x0[:m], x0[m:2*m]; k = .5/np.tan((np.roll(th, -1)-th)/2); kp = np.roll(k, 1); W = []
    V = np.vstack([[0, 0], np.cumsum(np.c_[np.cos(th), np.sin(th)]*L[:, None], 0)]); D = np.c_[np.cos(th), np.sin(th)]; N = np.c_[-D[:, 1], D[:, 0]]
    for i in range(m):
        S = []
        for j in range(m):
            if j == i: continue
            for p in cyc.clip(P[i], P[j]):
                u = np.array(p)-V[i]; X, y = u@D[i], u@N[i]; r0, l0, r1, l1 = kp[i], -kp[i], L[i]-k[i], L[i]+k[i]; lo = r0*(.5-y)+l0*(.5+y); hi = r1*(.5-y)+l1*(.5+y); s = (X-lo)/max(hi-lo, 1e-9)
                if 1e-3 < s < 1-1e-3: S.append(s)
        S = sorted(set(np.round(S, 4))); S = [s+rnd.uniform(-3e-4, 3e-4) for s in S]
        if len(S) > K-1: S = sorted(rnd.sample(S, K-1))
        while len(S) < K-1: S = sorted(S+[rnd.uniform(.02, .98)])
        t = [min(max(s+rnd.gauss(0, .02), 1e-3), 1-1e-3) for s in S]; sp = lambda A: [.98*a+.02*(k+1)/K for k, a in enumerate(sorted(A))]; W.append((sp(S), sp(t)))   # розрізи не збігаються на краю
    return W
