"""Two one-parameter families:   lambda_8 <= 4   and   lambda_10 <= 2 + 2 sqrt 2.
Every number is a series in t with coefficients in Q(sqrt 2), kept exactly up to a fixed order. Every condition is a STRICT inequality. It holds for all
sufficiently small t > 0 as soon as the first nonzero coefficient is positive, and this is what is checked. Floating point only suggests separating
directions. Python standard library only.   Usage: python families.py"""
import math, itertools
from fractions import Fraction as Q
K = 24                                                         # number of coefficients kept
class R:
    """a + b sqrt 2"""
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a, s.b = Q(a), Q(b)
    def __add__(s, o): return R(s.a+o.a, s.b+o.b)
    def __sub__(s, o): return R(s.a-o.a, s.b-o.b)
    def __mul__(s, o): return R(s.a*o.a+2*s.b*o.b, s.a*o.b+s.b*o.a)
    def inv(s): n = s.a*s.a-2*s.b*s.b; return R(s.a/n, -s.b/n)
    def zero(s): return s.a == 0 and s.b == 0
    def sign(s):
        a, b = s.a, s.b; sg = lambda x: (x > 0)-(x < 0)
        return sg(a) if b == 0 else sg(b) if a == 0 or sg(a) == sg(b) else sg(a) if a*a > 2*b*b else sg(b)
    def __float__(s): return float(s.a)+math.sqrt(2)*float(s.b)
    def __str__(s): return f'{s.a}' if s.b == 0 else f'{s.b}*sqrt2' if s.a == 0 else f'({s.a}{"+" if s.b > 0 else "-"}{abs(s.b)}*sqrt2)'
class S:
    """t^v (c_0 + c_1 t + ...), known modulo t^(v+len(c))"""
    __slots__ = ('v', 'c')
    def __init__(s, v, c): s.v, s.c = v, c
    @staticmethod
    def of(x): return x if isinstance(x, S) else S(0, [x if isinstance(x, R) else R(x)]+[R(0)]*(K-1))
    def __add__(s, o):
        o = S.of(o); v = min(s.v, o.v); p = min(s.v+len(s.c), o.v+len(o.c)); g = lambda x, n: x.c[n-x.v] if n >= x.v else R(0); return S(v, [g(s, n)+g(o, n) for n in range(v, p)])
    __radd__ = __add__
    def __neg__(s): return S(s.v, [R(0)-a for a in s.c])
    def __sub__(s, o): return s+(-S.of(o))
    def __rsub__(s, o): return S.of(o)-s
    def __mul__(s, o):
        o = S.of(o); n = min(len(s.c), len(o.c)); r = [R(0)]*n
        for i in range(n):
            if not s.c[i].zero():
                for j in range(n-i):
                    if not o.c[j].zero(): r[i+j] = r[i+j]+s.c[i]*o.c[j]
        return S(s.v+o.v, r)
    __rmul__ = __mul__
    def lead(s):
        for i, a in enumerate(s.c):
            if not a.zero(): return i
        raise ArithmeticError('zero up to the kept order: undecided')
    def inv(s):
        i = s.lead(); c = s.c[i:]; u = c[0].inv(); r = [u]
        for n in range(1, len(c)):
            x = R(0)
            for j in range(1, n+1): x = x+c[j]*r[n-j]
            r.append(R(0)-x*u)
        return S(-s.v-i, r)
    def __truediv__(s, o): return s*S.of(o).inv()
    def __rtruediv__(s, o): return S.of(o)*s.inv()
    def sign(s): return s.c[s.lead()].sign()
    def at(s, x): return sum(float(a)*x**(s.v+i) for i, a in enumerate(s.c))
t = S(1, [R(1)]+[R(0)]*(K-1)); half = Q(1, 2)
pos = lambda x: x.sign() > 0; add = lambda p, q: tuple(a+b for a, b in zip(p, q)); sub = lambda p, q: tuple(a-b for a, b in zip(p, q)); mul = lambda k, p: tuple(k*a for a in p)
dot = lambda p, q: sum((a*b for a, b in zip(p, q)), S.of(0)); left = lambda p: (-p[1], p[0]); det = lambda p, q: p[0]*q[1]-p[1]*q[0]; cross = lambda a, b: (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def below(A, B, shared, cand, x0):
    """a direction n with n.a < n.b (a in A, b in B; for shared points n.a < n.s < n.b), valid for all small t > 0"""
    f = lambda p: [x.at(x0) for x in p]; A_ = [p for p in A if not any(p is s for s in shared)]; B_ = [p for p in B if not any(p is s for s in shared)]; a, b = [f(p) for p in A_], [f(p) for p in B_]; c = f(shared[0]) if shared else None; R_ = []
    for n in cand:
        g = f(n); l = math.sqrt(sum(x*x for x in g))
        if l < 1e-30: continue
        d = lambda p: sum(x*y for x, y in zip(g, p))/l
        for s in (1, -1):
            hi, lo = max(s*d(p) for p in a), min(s*d(p) for p in b); R_.append((min(s*d(c)-hi, lo-s*d(c)) if shared else lo-hi, s, n))
    for m, s, n in sorted(R_, key=lambda r: -r[0])[:12]:
        if m <= 0: break
        n = mul(s, n)
        try:
            if (all(pos(dot(n, sub(shared[0], p))) for p in A_) and all(pos(dot(n, sub(p, shared[0]))) for p in B_)) if shared else all(pos(dot(n, sub(q, p))) for p in A_ for q in B_): return True
        except ArithmeticError: pass
    return False
def halftwists(w, over):
    """fold signs plus twice the crossing signs of the closed polygon w (one vertex on every crease); over(i, j): piece i lies above piece j"""
    m = len(w); e = [sub(w[(i+1) % m], w[i]) for i in range(m)]; n = 0
    for i in range(m): j = (i+1) % m; n += det(e[i], e[j]).sign()*(1 if over(i, j) else -1)
    for i in range(m):
        for j in range(i+2, m):
            if i == 0 and j == m-1: continue
            a, b = det(e[i], sub(w[j], w[i])), det(e[i], sub(w[(j+1) % m], w[i])); c, d = det(e[j], sub(w[i], w[j])), det(e[j], sub(w[(i+1) % m], w[j]))
            if a.sign() != b.sign() and c.sign() != d.sign(): n += 2*det(e[i], e[j]).sign()*(1 if over(i, j) else -1)
    return n
def unknotted(K_, x0):
    """triangle moves; every separation is strict"""
    def free(P, k):
        M = len(P); T = [P[k-1], P[k], P[(k+1) % M]]; e = [sub(T[1], T[0]), sub(T[2], T[1]), sub(T[0], T[2])]; n = cross(e[0], e[1])
        for j in range(2, M):
            a, b = P[(k+j-1) % M], P[(k+j) % M]; s = sub(b, a); C = [n]+[cross(x, s) for x in e]+[cross(n, x) for x in e+[s]]; f = lambda p: [x.at(x0) for x in p]
            unit = [mul(1/Q(max(1e-300, max(map(abs, f(c))))).limit_denominator(10**9) if max(map(abs, f(c))) > 1e-9 else Q(1), c) for c in C]; C = C+[add(x, mul(s_, y)) for x, y in itertools.combinations(unit, 2) for s_ in (1, -1)]
            if not below(T, [a, b], [a] if a is T[2] else [b] if b is T[0] else [], C, x0): return False
        return True
    P = list(K_); moves = []
    while len(P) > 3:
        k = next((k for k in range(len(P)) if free(P, k)), None); assert k is not None, 'the core was not reduced'; moves.append(k); P = P[:k]+P[k+1:]
    return len(moves)
# ------------------------------------------------------------------ eight half-twists: tilted parts, square symmetry
def eight():
    k0, k1 = (1+t)/(2*(1-t)), Q(-1, 2)*t; L = (1+t*t)/(2*(1-t))+t; n = 1/(1+t*t); d0, d1 = (S.of(1), S.of(0)), (2*t*n, (1-t*t)*n); V0, V1 = (S.of(0),)*2, (L, S.of(0)); V2 = add(V1, mul(L, d1)); c = (half*(V2[0]+V2[1]), half*(V2[1]-V2[0]))
    at = lambda V, d, x, y: sub(add(V, add(mul(x, d), mul(S.of(y), left(d)))), c); sh, lo = L-k0-k1, L+k0+k1; h = half
    walls = [(at(V1, d1, a, -h), at(V1, d1, b, h)) for a, b in ((k0, -k0), (k0+Q(1, 4)*sh, -k0+Q(1, 4)*t), (k0+Q(1, 2)*sh, -k0+lo-2*t), (L-k1, L+k1))]
    # crease 0 seen from piece 0 has its right end on the left edge of piece 1; piece 0 starts at the turned last crease
    turn = lambda p: (p[1], -p[0], *p[2:]); back = lambda p: (-p[1], p[0], *p[2:]); f0 = (S.of(0), 2*t-h, Q(-3, 2)-4*t); f4 = (S.of(0), f0[2], -f0[1])
    lin = lambda w: (lambda v: (-(v[0]*w[0][0]+v[1]*w[0][1]), v[0], v[1]))(left(sub(w[1], w[0]))); l = [lin(w) for w in walls]; D3 = lambda a, b, e: a[0]*(b[1]*e[2]-b[2]*e[1])-a[1]*(b[0]*e[2]-b[2]*e[0])+a[2]*(b[0]*e[1]-b[1]*e[0])
    r = tuple(f4[k]-f0[k]-l[3][k]/t for k in range(3)); D = D3(*l[:3]); mu = [D3(r, l[1], l[2])/D, D3(l[0], r, l[2])/D, D3(l[0], l[1], r)/D]; f = [f0]
    for j in range(3): f.append(tuple(f[j][k]+mu[j]*l[j][k] for k in range(3)))
    up = lambda p, g: (p[0], p[1], g[0]+g[1]*p[0]+g[2]*p[1]); W = [[up(p, f[j]) for p in walls[j]] for j in range(4)]                       # W[j]: lifted wall after part j, ends as seen from piece 1
    for _ in range(3): W += [[turn(p) for p in w] for w in W[-4:]]
    parts = []
    for j in range(16):
        a, b = W[j-1], W[j]
        # piece 0 (parts 0, 4, ...) starts at a crease seen from the piece before and ends at a crease seen from the piece after: swap both
        parts.append([a[1], b[1], b[0], a[0]] if j % 4 == 0 else [a[0], b[0], b[1], a[1]])
    dirs = [d0, d1]
    for _ in range(3): dirs += [turn(dirs[-2]), turn(dirs[-1])]
    for j in range(16): q = parts[j]; d = dirs[2*(j//4)+(j % 4 > 0)]; assert pos(dot(sub(q[1], q[0])[:2], d)) and pos(dot(sub(q[2], q[3])[:2], d)), 'a side is not positive'
    x0 = 1e-3; pairs = 0
    for i in range(4):
        for j in range(16):
            if i == j or (j < i): continue
            A, B = parts[i], parts[j]; sh_ = [p for p in A if any(p is q for q in B)]; E = [sub(X[(k+1) % 4], X[k]) for X in (A, B) for k in range(4)]; z = (S.of(0), S.of(0), S.of(1)); N = [cross(E[0], E[1]), cross(E[4], E[5])]
            if sh_:
                assert len(sh_) == 2 and (j == i+1 or (i, j) == (0, 15)); e = sub(sh_[1], sh_[0]); o = [sub(p, sh_[0]) for p in A+B if not any(p is s for s in sh_)]; C = [cross(e, v) for v in o+[add(x, y) for x, y in itertools.combinations(o, 2)]+[sub(x, y) for x, y in itertools.combinations(o, 2)]+[z]]
            else: assert not (j == i+1 or (i, j) == (0, 15)); C = N+[cross(x, z) for x in E]+[cross(x, y) for x in E[:4] for y in E[4:]]
            assert below(A, B, sh_, C, x0), ('parts not separated', i, j); pairs += 1
    core = [mul(S.of(half), add(*W[j])) for j in range(16)]
    # half-twists: linking number of the core with one boundary curve, from a generic projection
    edge = [[], []]
    for s0 in (0, 1):
        s = s0
        for j in range(16):
            edge[s0].append(parts[j][1] if s == 0 else parts[j][2]); s = 1-s if j % 4 in (0, 3) else s
    lk = [linking(core, g) for g in edge]; return 8*L, pairs, lk, unknotted(core, x0)
def linking(A, B, u=(Q(3, 1009), Q(5, 2003))):
    A, B = ([(p[0]-u[0]*p[2], p[1]-u[1]*p[2], p[2]) for p in X] for X in (A, B)); s = 0
    for i, p in enumerate(A):
        q = A[(i+1) % len(A)]
        for j, r in enumerate(B):
            v = B[(j+1) % len(B)]; d, e = sub(q, p), sub(v, r); x, y = det(d, sub(r, p)), det(d, sub(v, p))
            if x.sign() == y.sign(): continue
            X, Y = det(e, sub(p, r)), det(e, sub(q, r))
            if X.sign() == Y.sign(): continue
            z = p[2]+(q[2]-p[2])*(X/(X-Y))-r[2]-(v[2]-r[2])*(x/(x-y)); s += det(d, e).sign()*z.sign()
    assert s % 2 == 0; return s//2
# ------------------------------------------------------------------ ten half-twists: one order of layers
J = [1, 6, 3, 4, 5, 2, 7, 2, 5, 4, 3, 6]                       # crease i makes the angle J[i]*22.5 degrees with the direction of piece i when t = 0
TURN = [0, 1, -1, 1, 1, 1, 1, 1, 0, 1, 0, 1]                   # direction i is turned by 2 arctan(TURN[i]*t/2)
GROW = [None, None, 2, 2, 1, 1, 1, 1, 1, 1, 1, 2]              # length i grows by GROW[i]*t; lengths 0 and 1 follow from closing up
LAYERS = [3, 5, 11, 9, 7, 6, 4, 2, 8, 10, 0, 1]                # from top to bottom
def ten(J=J, TURN=TURN, GROW=GROW, LAYERS=LAYERS):
    global K, t
    K = 8; t = S(1, [R(1)]+[R(0)]*(K-1))                       # fewer coefficients are enough here
    m = len(J); r = R(0, half); c8 = [R(1), r, R(0), R(0)-r, R(-1), R(0)-r, R(0), r]; cot = {1: R(1, 1), 2: R(1), 3: R(-1, 1), 4: R(0), 5: R(1, -1), 6: R(-1), 7: R(-1, -1)}; a = 0; d = []; L = []
    for i in range(m): u = Q(TURN[i], 2)*t; n = 1/(1+u*u); c, s = (1-u*u)*n, 2*u*n; x, y = c8[a % 8], c8[(a-2) % 8]; d.append((c*x-s*y, s*x+c*y)); a += J[i]
    assert a % 8 == 0
    for i in range(m): k = cot[J[i]]+cot[J[i-1]]; L.append(S.of((k if k.sign() >= 0 else R(0)-k)*R(half))+Q(GROW[i] or 0)*t)
    rest = (S.of(0), S.of(0)); base = [L[0].c[0], L[1].c[0]]
    for i in range(2, m): rest = add(rest, mul(L[i], d[i]))
    D = det(d[0], d[1]); L[0] = -det(rest, d[1])/D; L[1] = -det(d[0], rest)/D; assert all((L[k].c[0]-base[k]).zero() and L[k].v == 0 for k in (0, 1)); V = [(S.of(0), S.of(0))]
    for i in range(m-1): V.append(add(V[i], mul(L[i], d[i])))
    c = []
    for i in range(m): e = left(sub(d[i], d[(i+1) % m])); h = mul(1/(2*dot(e, left(d[i]))), e); v = V[(i+1) % m]; c.append((sub(v, h), add(v, h)))
    P = [[c[i-1][1], c[i][0], c[i][1], c[i-1][0]] for i in range(m)]; z = {p: m-1-k for k, p in enumerate(LAYERS)}
    for i in range(m): assert pos(L[i]) and pos(dot(sub(P[i][1], P[i][0]), d[i])) and pos(dot(sub(P[i][2], P[i][3]), d[i])), '(0)'
    A = [(i, q) for i in range(m) for q in range(m) if min(z[i], z[(i+1) % m]) < z[q] < max(z[i], z[(i+1) % m])]; x0 = 1e-4
    for i, q in A: C = [g(sub(X[(k+1) % len(X)], X[k])) for X in (c[i], P[q]) for k in range(len(X)) for g in (left, tuple)]; assert below(list(c[i]), P[q], [], C, x0), ('(a)', i, q)
    w = [add(V[(i+1) % m], mul(S.of(Q(3*i*i+5*i+2, 1009)), sub(c[i][1], c[i][0]))) for i in range(m)]; w = [w[i-1] for i in range(m)]                              # a vertex on every crease, in general position
    n = halftwists(w, lambda i, j: z[i] > z[j]); core = []
    for i in range(m): core += [(*w[i], S.of(z[i])), (*w[(i+1) % m], S.of(z[i]))]
    # the two boundary curves for ramps of width 0: sides of the pieces at their heights, joined by vertical segments; the sides change places at every crease
    edges = [[(*P[i][k], S.of(z[i])) for i in range(m) for k in ((0, 1) if (i+s0) % 2 == 0 else (3, 2))] for s0 in (0, 1)]; lk = [linking(core, e) for e in edges]
    return sum(L, S.of(0)), len(A), n, lk, unknotted(core, x0)
show = lambda s: ' + '.join(f'{a}'+('' if s.v+i == 0 else f' t^{s.v+i}') for i, a in enumerate(s.c[:3]) if not a.zero())+' + ...'
if __name__ == '__main__':
    lam, p, lk, mv = eight(); print('eight: aspect ratio', show(lam), '|', p, 'pairs of parts separated | linking numbers', lk, '|', mv, 'triangle moves', flush=True); assert abs(sum(lk)) == 8 and lk[0] == lk[1]
    lam, p, n, lk, mv = ten(); print('ten:   aspect ratio', show(lam), '|', p, 'pairs in condition (a) | linking numbers', lk, '| signs give', n, '|', mv, 'triangle moves', flush=True); assert abs(n) == 10 and lk[0] == lk[1] and abs(sum(lk)) == 10
    for name, kw in (('layers 3 and 5 exchanged', dict(LAYERS=[5, 3]+LAYERS[2:])), ('no turning', dict(TURN=[0]*12)), ('all turns reversed', dict(TURN=[-x for x in TURN]))):
        try: ten(**kw); raise SystemExit(f'CONTROL FAILED: accepted: {name}')
        except (AssertionError, ArithmeticError) as e: print('control, rejected:', name, '-', e)
    print('ALL CHECKS PASSED')
