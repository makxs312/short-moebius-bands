"""Local descent used for the foldings of Section 6: same order of layers, shorter length, smallest gap kept above g.
Floating point only proposes; every printed folding has passed the exact checks of verify.py.
  python3 search/descent.py THREE|FIVE|SEVEN  g      (for example: python3 search/descent.py SEVEN 5e-5)
Needs numpy and scipy, runs for about 40 seconds."""
import os, sys, json, math, time, numpy as np
from fractions import Fraction as Q
from scipy.optimize import linprog
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path.insert(0, ROOT); os.chdir(ROOT)
import verify as v

def separation(A, B):
    """lower bound for the distance of two convex sets, negative if they meet"""
    best = -9.
    for X in (A, B):
        for i in range(len(X) if len(X) > 2 else 1):
            ex, ey = X[(i+1) % len(X)] - X[i]; l = math.hypot(ex, ey)
            if l < 1e-9: continue
            n = np.array([ey, -ex])/l; a, b = A@n, B@n; best = max(best, b.min()-a.max(), a.min()-b.max())
    return best
class Family:
    """all foldings with a fixed order of layers; variables: angles and lengths"""
    def __init__(s, order):
        s.n = n = len(order); z = {p: n-1-k for k, p in enumerate(order)}; I = [sorted((z[i], z[(i+1) % n])) for i in range(n)]
        s.a = [(i, q) for i in range(n) for q in range(n) if I[i][0] < z[q] < I[i][1]]
        s.b = [(i, j) for i in range(n) for j in range(i+1, n) if max(I[i][0], I[j][0]) <= min(I[i][1], I[j][1])]
    def margins(s, x):
        """margins of conditions (0), (a), (b), and the closing error"""
        n = s.n; th, L = x[:n], x[n:]; D = np.c_[np.cos(th), np.sin(th)]; V = np.vstack([[0, 0], np.cumsum(D*L[:, None], 0)]); N = np.c_[-D[:, 1], D[:, 0]]
        k = np.array([.5/math.tan((th[(i+1) % n]-th[i])/2) for i in range(n)]); P = []; c = []
        for i in range(n):
            a = V[i]; b = a+D[i]*L[i]; P.append(np.array([a+D[i]*k[i-1]-N[i]*.5, b-D[i]*k[i]-N[i]*.5, b+D[i]*k[i]+N[i]*.5, a-D[i]*k[i-1]+N[i]*.5])); c += [L[i]-k[i]-k[i-1], L[i]+k[i]+k[i-1]]
        W = [p[1:3] for p in P]; return np.array(c+[separation(W[i], P[q]) for i, q in s.a]+[separation(W[i], W[j]) for i, j in s.b]), V[n]
def closing(x, n):
    D = np.c_[np.cos(x[:n]), np.sin(x[:n])]; K = np.zeros((2, 2*n)); K[:, n:] = D.T; K[:, :n] = (np.c_[-D[:, 1], D[:, 0]]*x[n:, None]).T; return K
def shorten(x, F, g, seconds):
    """sequential linear programming: minimise the length subject to all margins >= g"""
    n = F.n; t0 = time.time(); r = .01; c, k = F.margins(x)
    while time.time()-t0 < seconds and r > 1e-8:
        J = np.zeros((len(c), 2*n))
        for i in range(2*n): y = x.copy(); y[i] += 1e-7; J[:, i] = (F.margins(y)[0]-c)/1e-7
        res = linprog(np.r_[np.zeros(n), np.ones(n)], A_ub=-J, b_ub=c-g, A_eq=np.vstack([closing(x, n), np.eye(1, 2*n)]), b_eq=np.r_[-k, 0], bounds=[(-r, r)]*(2*n), method='highs')
        if res.status: r /= 2; continue
        y = x+res.x
        for _ in range(3): K = closing(y, n); K[:, 0] = 0; y = y-np.linalg.pinv(K)@F.margins(y)[1]
        cy, ky = F.margins(y)
        if cy.min() >= g*.5 and y[n:].sum() < x[n:].sum()-1e-10: x, c, k = y, cy, ky; r = min(r*1.3, .02)
        else: r /= 2.5
    return x, c.min()
def rational(x, n, q, lq):
    """nearby folding with small fractions; two lengths come from the closing condition"""
    T = []; D = []
    for a in x[:n]-x[0]: c, s = math.cos(a), math.sin(a); t = Q(s/(1+abs(c))).limit_denominator(q); T.append((t, c < 0)); D.append(v.direction(t, c < 0))
    L = [Q(l).limit_denominator(lq) for l in x[n:]]; a, b = max(((i, j) for i in range(n) for j in range(i)), key=lambda p: abs(v.det(D[p[0]], D[p[1]]))); r = (Q(0), Q(0))
    for i in range(n):
        if i not in (a, b): r = v.add(r, v.mul(L[i], D[i]))
    d = v.det(D[a], D[b]); L[a] = -v.det(r, D[b])/d; L[b] = -v.det(D[a], r)/d; return T, L
if __name__ == '__main__':
    name, g = sys.argv[1], float(sys.argv[2]); B = next(b for b in json.load(open('bands.json')) if b['name'] == name); order = B['order']; n = len(order)
    d = [v.direction(Q(t), f) for t, f in zip(B['t'], B['flip'])]; x = np.r_[np.unwrap([math.atan2(float(a[1]), float(a[0])) for a in d]), [float(Q(l)) for l in B['L']]]
    x, m = shorten(x, Family(order), g, 38); print(f'{name}: length {x[n:].sum():.6f}, margin {m:.2e} (floating point)'); out = []
    for q in (100, 200, 300, 400, 800, 2000):
        for lq in (100, 200, 400, 800, 3000):
            T, L = rational(x, n, q, lq)
            try: r = v.verify([t for t, _ in T], [f for _, f in T], L, order)
            except v.Bad: continue
            if abs(r['lk']) == n-2: out.append((q*lq, float(r['lam']), float(r['gap2'])**.5, [('~' if f else '')+str(t) for t, f in T], [str(l) for l in L]))
    for o in sorted(out)[:2]: print(f'exact: length {o[1]:.6f}, gap {o[2]:.2e}\n  t = {o[3]}\n  L = {o[4]}')
