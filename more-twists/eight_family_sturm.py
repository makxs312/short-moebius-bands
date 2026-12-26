"""lambda_8 <= 4: an explicit family of polygonal bands with 8 half-twists, lambda(t) = 4(1+2t-t^2)/(1-t), 0 < t <= 1/200.
All coordinates are rational functions of t with rational coefficients. For every pair of the 16 parts a separating plane is exhibited whose
coefficients are rational functions of t; that it separates for ALL t in (0, 1/200] is proved with Sturm sequences (sympy, integers only).
The half-twists and the unknotted core of one member (t = 1/1000) are checked by verify_bands.py; the family is a continuous motion through embedded bands.
Needs sympy.   Usage: python eight_family_sturm.py"""
import sys, itertools
import sympy as sp
t = sp.symbols('t'); T = sp.Rational(1, 200); q = sp.Rational; field = sp.QQ.frac_field(t); K = lambda e: field.from_sympy(sp.together(sp.sympify(e)))
def data():
    """vertices (x, y, z) of the 16 parts over Q(t); the centre of symmetry is the origin, part j+4 is part j turned by -90 degrees"""
    tt = K(t); one = K(1); half = one/2; c2, s2 = (one-tt**2)/(one+tt**2), 2*tt/(one+tt**2); L = (one+tt**2)/(2*(one-tt))+tt; k0, k1 = (one+tt)/(2*(one-tt)), -tt/2
    at = lambda V, d, x, y: (V[0]+d[0]*x-d[1]*y, V[1]+d[1]*x+d[0]*y); d0, d1 = (one, K(0)), (s2, c2); V0, V1 = (K(0), K(0)), (L, K(0)); V2 = (L*(one+s2), L*c2)
    # V2 - c = R(V0 - c), R(x, y) = (y, -x):  X-cx = -cy, Y-cy = cx
    cx = (V2[0]+V2[1])/2; cy = (V2[1]-V2[0])/2; assert V2[0]-cx == V0[1]-cy and V2[1]-cy == -(V0[0]-cx); C = lambda p: (p[0]-cx, p[1]-cy)
    short, long = L-k0-k1, L+k0+k1; lines = [(k0, -k0), (k0+short/4, -k0+tt/4), (k0+short/2, -k0+long-2*tt), (L-k1, L+k1)]
    P0 = [C(at(V0, d0, k1, -half)), C(at(V0, d0, L-k0, -half)), C(at(V0, d0, L+k0, half)), C(at(V0, d0, -k1, half))]; W = [(C(at(V1, d1, a, -half)), C(at(V1, d1, b, half))) for a, b in lines]
    assert (P0[1], P0[2]) == (W[0][1], W[0][0]) or (P0[1], P0[2]) == W[0]
    P = [P0]+[[W[j][0], W[j+1][0], W[j+1][1], W[j][1]] for j in range(3)]; b, g = -half+2*tt, -3*half-4*tt; f0 = (K(0), b, g); f4 = (K(0), g, -b)      # f4 = f0 after the turn
    ln = [(lambda n: (-(n[0]*a[0]+n[1]*a[1]), n[0], n[1]))((-(e[1]-a[1]), e[0]-a[0])) for a, e in W]; det = lambda a, b_, c: a[0]*(b_[1]*c[2]-b_[2]*c[1])-a[1]*(b_[0]*c[2]-b_[2]*c[0])+a[2]*(b_[0]*c[1]-b_[1]*c[0])
    r = [f4[k]-f0[k]-ln[3][k]/tt for k in range(3)]; D = det(*ln[:3]); mu = [det(r, ln[1], ln[2])/D, det(ln[0], r, ln[2])/D, det(ln[0], ln[1], r)/D]; f = [f0]
    for j in range(3): f.append(tuple(f[j][k]+mu[j]*ln[j][k] for k in range(3)))
    assert all(f[3][k]+ln[3][k]/tt == f4[k] for k in range(3)); Q = [[(p[0], p[1], f[j][0]+f[j][1]*p[0]+f[j][2]*p[1]) for p in P[j]] for j in range(4)]
    for j in range(4, 16): Q.append([(p[1], -p[0], p[2]) for p in Q[j-4]])
    return Q, 8*L
sub = lambda a, b: tuple(x-y for x, y in zip(a, b)); dot = lambda a, b: sum((x*y for x, y in zip(a, b)), K(0)); cross = lambda a, b: (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
val = lambda e, x: e.numer.evaluate(0, x)/e.denom.evaluate(0, x)
cache = {}
def positive(e):
    """e(t) > 0 for all t in (0, T]: numerator and denominator have no roots there (Sturm), sign at T"""
    if e in cache: return cache[e]
    def noroot(p):
        p = sp.Poly(p.as_expr(), t)
        if p.is_zero: return False
        while p.eval(0) == 0: p = sp.Poly(sp.quo(p, sp.Poly(t, t)), t)
        return p.count_roots(0, T) == 0
    r = noroot(e.numer) and noroot(e.denom) and val(e, sp.QQ(1, 200)) > 0; cache[e] = r; return r
def main():
    Q, lam = data(); print('lambda(t) =', sp.factor(lam.as_expr())); S = [sp.QQ(1, 200), sp.QQ(1, 3000), sp.QQ(1, 10**6)]; assert positive(K(1)/200) and not positive(K(t)-K(q(1, 300)))
    for x in Q: assert dot(cross(sub(x[1], x[0]), sub(x[2], x[0])), sub(x[3], x[0])) == 0                                                      # the parts are flat
    for j in range(16): a, b = Q[j], Q[(j+1) % 16]; assert {a[1], a[2]} == {b[0], b[3]}                                                       # consecutive parts share a side
    kinds = {'consecutive': 0, 'other': 0}
    for i in range(4):
        for j in range(16):
            if j <= i and j < 4 and i-j != 0 or i == j: continue
            A, B = Q[i], Q[j]; near = A[1:3] if j == (i+1) % 16 else [A[0], A[3]] if i == (j+1) % 16 else []; E = [sub(X[(k+1) % 4], X[k]) for X in (A, B) for k in range(4)]; N = [cross(E[0], E[1]), cross(E[4], E[5])]; up = (K(0), K(0), K(1))
            cand = N+[cross(a, b) for a in E[:4] for b in E[4:]]+[cross(e, up) for e in E]
            if near: e = sub(near[1], near[0]); cand = [tuple(x+y*K(s) for x, y in zip(*N)) for s in (1, -1, 2, -2, q(1, 2), -q(1, 2))]+[cross(e, sub(a, near[0])) for a in A+B if a not in near]+[cross(e, tuple(x+y for x, y in zip(sub(a, near[0]), sub(b, near[0])))) for a in A for b in B if a not in near and b not in near]+[cross(e, up)]
            done = False
            for n in cand:
                for s in (1, -1):
                    n_ = tuple(x*s for x in n); hi = [dot(n_, p) for p in A if p not in near]; lo = [dot(n_, p) for p in B if p not in near]
                    if near: c = dot(n_, near[0]); D = [c-x for x in hi]+[x-c for x in lo]; ok0 = dot(n_, near[1]) == c
                    else: D = [y-x for x in hi for y in lo]; ok0 = True
                    if ok0 and all(d != 0 and val(d, x) > 0 for x in S for d in D) and all(positive(d) for d in D): done = True; break
                if done: break
            assert done, f'parts {i}, {j}: no separation found'; kinds['consecutive' if near else 'other'] += 1
    print('embedded for every t in (0, 1/200]; pairs up to rotation:', kinds, '| polynomials certified:', len(cache)); return Q
if __name__ == '__main__': main()
