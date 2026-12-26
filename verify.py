"""Self-contained checker for the article. Integers and fractions only; every conclusion is the sign of a fraction (no assert, so python -O switches nothing off).
  python3 verify.py           controls, then the bands in bands.json, bands_original.json, bands_short.json, bands_paper.json
  python3 verify.py -v        the same, and the list of all separating lines
Notation as in the article: m pieces, d[i] directions, V[i] vertices, c[i] crease between pieces i and i+1, z[i] height of piece i."""
import json, sys
from fractions import Fraction as Q
from itertools import permutations
H = Q(1, 2)
class Bad(Exception): pass
def need(cond, msg):
    if not cond: raise Bad(msg)
def add(a, b): return tuple(x + y for x, y in zip(a, b))
def sub(a, b): return tuple(x - y for x, y in zip(a, b))
def mul(t, a): return tuple(t * x for x in a)
def dot(a, b): return sum(x * y for x, y in zip(a, b))
def det(a, b): return a[0] * b[1] - a[1] * b[0]
def cross(a, b): return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])
def left(d): return (-d[1], d[0])

# --- 1. the folding from t and L ------------------------------------------------
def direction(t, flip): x = (1 - t*t) / (1 + t*t); return (-x if flip else x, 2*t / (1 + t*t))
def fold(d, L):
    """vertices, creases (end on the right edge of piece i, end on the left edge), pieces; condition (0)"""
    m = len(d); V = [(Q(0), Q(0))]
    for i in range(m): V.append(add(V[i], mul(L[i], d[i])))
    need(V[m] == V[0], 'the polygon does not close'); V.pop()
    need(all(l > 0 for l in L) and all(dot(e, e) == 1 for e in d), 'lengths or directions')
    c = []
    for i in range(m):
        s = add(d[i], d[(i+1) % m]); k = dot(s, left(d[i])); need(k != 0, 'turn by 0 or 180 degrees')
        u = mul(H / k, s); v = V[(i+1) % m]; c.append((sub(v, u), add(v, u)))
    P = []
    for i in range(m):
        (a, b), (r, l) = c[i-1], c[i]                 # at a crease the right and left edges change places
        for p, side in ((b, -H), (r, -H), (l, H), (a, H)): need(dot(sub(p, V[i]), left(d[i])) == side, 'width is not 1')
        need(dot(sub(r, b), d[i]) > 0 and dot(sub(l, a), d[i]) > 0, f'(0): piece {i} is not a trapezoid')
        P.append((b, r, l, a))
    return V, c, P

# --- 2. conditions (a), (b): separating lines ---------------------------------------
def separate(A, B):
    """a vector n with max n·A < min n·B; returns (n, squared gap) with the largest gap, or None"""
    best = None
    for X in (A, B):
        for i in range(len(X)):
            e = sub(X[(i+1) % len(X)], X[i])
            for n in (left(e), mul(-1, left(e)), e, mul(-1, e)):
                g = min(dot(n, p) for p in B) - max(dot(n, p) for p in A)
                if g > 0 and (best is None or g*g / dot(n, n) > best[1]): best = (n, g*g / dot(n, n))
    return best
def embedded(c, P, z, show=False):
    m = len(P); I = [sorted((z[i], z[(i+1) % m])) for i in range(m)]; gaps = []
    jobs = [('a', i, q, P[q]) for i in range(m) for q in range(m) if I[i][0] < z[q] < I[i][1]]
    jobs += [('b', i, j, c[j]) for i in range(m) for j in range(i) if max(I[i][0], I[j][0]) <= min(I[i][1], I[j][1])]
    for kind, i, q, X in jobs:
        s = separate(c[i], X); need(s, f'({kind}): crease {i} touches ' + ('piece' if kind == 'a' else 'crease') + f' {q}')
        gaps.append(s[1])
        if show: print(f'    ({kind}) crease {i} | {"piece" if kind == "a" else "crease"} {q}: n = ({s[0][0]}, {s[0][1]}), gap {float(s[1])**.5:.6f}')
    return min(gaps, default=None), [k for k, *_ in jobs]

# --- 3. the curves in space, linking number -------------------------------
def curves(V, P, z):
    m = len(P); core = []; edges = []
    for j in range(m): core += [(*V[j], z[j]), (*V[(j+1) % m], z[j])]
    for start in ((0, 0),) if m % 2 else ((0, 0), (0, 1)):   # m odd: one boundary curve
        i, side = start; e = []
        while not e or (i, side) != start:                   # walk along the right (0) or left (1) side
            b, r, l, a = P[i]; p, q = (b, r) if side == 0 else (a, l); e += [(*p, z[i]), (*q, z[i])]; i, side = (i+1) % m, 1 - side
        edges.append(e)
    return core, edges
def linking(A, B, w):
    """half the sum of the crossing signs of A and B projected along (w0, w1, 1); common points and tangencies -> Bad"""
    pr = lambda C: [((p[0] - w[0]*p[2], p[1] - w[1]*p[2]), p[2]) for p in C]; A, B = pr(A), pr(B); total = 0
    for i in range(len(A)):
        (p, hp), (q, hq) = A[i-1], A[i]
        for j in range(len(B)):
            (r, hr), (s, hs) = B[j-1], B[j]; d, e = sub(q, p), sub(s, r)
            x, y, X, Y = det(d, sub(r, p)), det(d, sub(s, p)), det(e, sub(p, r)), det(e, sub(q, r))
            if max(x, y) < 0 or min(x, y) > 0 or max(X, Y) < 0 or min(X, Y) > 0: continue
            need(0 not in (x, y, X, Y), 'projection is not generic')
            h = hp + (hq - hp) * X / (X - Y) - hr - (hs - hr) * x / (x - y); need(h != 0, 'the curves meet')
            total += (1 if det(d, e) > 0 else -1) * (1 if h > 0 else -1)
    need(total % 2 == 0, 'odd sum'); return total // 2

# --- 4. triangle moves -----------------------------------------------------------
def triangle_free(K, k):
    """may vertex K[k] be removed: the triangle (neighbour, vertex, neighbour) has no other common point with the rest of the polygon"""
    N = len(K); a, b, c = K[k-1], K[k], K[(k+1) % N]; T = (a, b, c); E = (sub(b, a), sub(c, b), sub(a, c)); nT = cross(E[0], E[1])
    if not any(nT): return dot(sub(a, b), sub(c, b)) < 0          # b lies on the segment ac
    for j in range(N):
        if j in ((k-1) % N, k): continue
        p, q = K[j], K[(j+1) % N]; s = sub(q, p); ok = False
        for n in [nT] + [cross(e, s) for e in E] + [cross(nT, e) for e in E] + [cross(nT, s)]:
            for n in (n, mul(-1, n)):
                top = max(dot(n, t) for t in T); np, nq = dot(n, p), dot(n, q)
                if j == (k+1) % N: ok |= np == top and nq > top      # p = c is the common vertex
                elif j == (k-2) % N: ok |= nq == top and np > top    # q = a is the common vertex
                else: ok |= min(np, nq) > top
        if not ok: return False
    return True
def untangle(core, moves):
    K = list(core)
    for k in moves: need(len(K) > 3 and triangle_free(K, k), f'triangle move {k} is not allowed'); del K[k]
    need(len(K) == 3 and any(cross(sub(K[1], K[0]), sub(K[2], K[0]))), 'the end is not a triangle')

# --- together ------------------------------------------------------------------------
def verify(t, flip, L, order, moves=None, show=False):
    d = [direction(Q(x), f) for x, f in zip(t, flip)]; L = [Q(x) for x in L]; m = len(d)
    need(sorted(order) == list(range(m)), 'order of layers'); z = [0]*m
    for k, p in enumerate(order): z[p] = m - 1 - k
    V, c, P = fold(d, L); gap2, jobs = embedded(c, P, z, show); core, edges = curves(V, P, z)
    lk = {sum(linking(core, e, w) for e in edges) for w in ((Q(3, 1009), Q(5, 2003)), (Q(17, 101), Q(-29, 103)))}
    need(len(lk) == 1, 'projections give different linking numbers')
    if moves is not None: untangle(core, moves)
    return dict(lam=sum(L), gap2=gap2, jobs=jobs, lk=lk.pop(), core=core, z=z)

def controls():
    def bad(name, *a):
        try: verify(*a)
        except Bad as e: print(f'  rejected, as it should be: {name} [{e}]'); return
        sys.exit(f'!!! NOT REJECTED: {name}')
    r3 = Q(18817, 10864); need(0 < r3*r3 - 3 < Q(1, 10**7), 'control failed')       # r3 is close to tan 60 degrees
    def tri(side):                                                 # almost equilateral triangle with base side
        x = -direction(r3, False)[0]; return ['0', r3, -r3], [False]*3, [side, side/(2*x), side/(2*x)]
    eps = Q(1, 10**6)
    r = verify(*tri(r3/3*(1 + eps)), [2, 0, 1]); need(abs(r['lk']) == 1, 'control failed'); print(f"  √3: λ = {float(r['lam']):.7f} accepted, 1 half-twist")
    bad('triangle shorter than √3', *tri(r3/3*(1 - eps)), [2, 0, 1])
    C = json.load(open('bands_control.json')); r = verify(C['t'], C['flip'], C['L'], C['order']); need(abs(r['lk']) == 2, 'control failed')
    print(f"  2: λ = {float(r['lam']):.7f} accepted, 2 half-twists (both boundary curves together)")
    bad('2 half-twists, shrunk by 1%', C['t'], C['flip'], [Q(x)*Q(99, 100) for x in C['L']], C['order'])
    for f in (1 + eps, 1 - eps):                                   # 3√3: do the three pieces have a common point
        t, fl, L = tri(r3*f); V, c, P = fold([direction(Q(x), g) for x, g in zip(t, fl)], [Q(x) for x in L])
        area2 = abs(det(sub(V[1], V[0]), sub(V[2], V[0]))); empty = area2 > sum(L)/2; need(empty == (f > 1), 'control failed')
        print(f"  3√3: λ = {float(sum(L)):.7f}: common point of the three pieces: {'none, accepted' if empty else 'yes, rejected'}")
    lks = [abs(verify(*tri(r3*(1 + eps)), list(o))['lk']) for o in permutations(range(3))]; need(set(lks) == {1}, 'control failed')
    print('  3√3 with one global order of layers: 1 half-twist in all six orders, not 3')
    B = next(b for b in json.load(open('bands.json')) if b['name'] == 'THREE'); t, f, L, o, mv = (B[k] for k in ('t', 'flip', 'L', 'order', 'moves'))
    bad('THREE, shrunk by 1%', t, f, [Q(x)*Q(99, 100) for x in L], o, mv)
    bad('THREE, layers 3,4,2,1,0', t, f, L, [3, 4, 2, 1, 0], mv)
    bad('THREE, one length changed by 1/1000', t, f, [L[0], Q(L[1]) + Q(1, 1000)] + L[2:], o, mv)
    bad('THREE, forbidden first move', t, f, L, o, [8] + mv[1:])
    bad('THREE, too few moves', t, f, L, o, mv[:-1])
    r = verify(t, f, L, [3, 2, 1, 4, 0]); need(abs(r['lk']) == 1, 'control failed'); print('  THREE with layers 3,2,1,4,0: 1 half-twist, so the count sees the order')
    K = [tuple(map(Q, p)) for p in ((503, -937, -849), (983, -384, 478), (273, -80, -581), (475, -396, 668), (883, -152, -622), (315, 242, 891))]
    need(not any(triangle_free(K, k) for k in range(6)), 'control failed'); print('  hexagonal trefoil: no move is allowed')

# the claims: half-twists, bound for the folding, w, bound for the smooth band, square of the conjectured or known bound
CLAIMS = {
 ('bands_paper.json', 'THREE'): (3, '2.9705', Q(1, 4000), '2.987', 9),    ('bands_paper.json', 'FIVE'): (5, '3.7819', Q(1, 2000), '3.840', 25),
 ('bands_paper.json', 'SEVEN'): (7, '4.9516', Q(1, 2000), '5.047', 27),
 ('bands_short.json', 'THREE'): (3, '2.9253', Q(1, 200000), '2.9256', 9),
 ('bands_short.json', 'FIVE'): (5, '3.6883', Q(1, 50000), '3.691', 25),   ('bands_short.json', 'SEVEN'): (7, '4.7175', Q(1, 70000), '4.720', 27),
 ('bands.json', 'THREE'): (3, '2.9394', Q(1, 2000), '2.972', 9),          ('bands_original.json', 'THREE'): (3, '2.9388', Q(1, 4000), '2.955', 9),
 ('bands.json', 'FIVE'): (5, '3.7118', Q(1, 2000), '3.769', 25),          ('bands_original.json', 'FIVE'): (5, '3.7094', Q(1, 4000), '3.738', 25),
 ('bands.json', 'SEVEN'): (7, '4.8331', Q(1, 2000), '4.927', 27),         ('bands_original.json', 'SEVEN'): (7, '4.8385', Q(1, 4000), '4.886', 27)}
def main():
    print('Controls'); controls(); seen = set()
    for f in ('bands.json', 'bands_original.json', 'bands_short.json', 'bands_paper.json'):
        print(f)
        for B in json.load(open(f)):
            key = f, B['name']; n, lam, w, smooth, conj2 = CLAIMS[key]; m = len(B['t']); seen.add(key)
            r = verify(*(B[k] for k in ('t', 'flip', 'L', 'order', 'moves')), show='-v' in sys.argv)
            need(m % 2 == 1 and abs(r['lk']) == n, 'half-twists'); need(r['lam'] < Q(lam), 'bound for the folding')
            W = m*w; need((3*w/2)**2 < r['gap2'] and W <= Q(1, 8), 'conditions of the lemma on w'); bound = (r['lam'] + W) / (1 - 4*W)
            need(bound < Q(smooth) and Q(smooth)**2 < conj2, 'bound for the smooth band')
            print(f"  {B['name']}: λ = {float(r['lam']):.6f} < {lam}; pairs (a) {r['jobs'].count('a')}, (b) {r['jobs'].count('b')}, gap {float(r['gap2'])**.5:.6f}; "
                  f"lk = {r['lk']}; unknotted, {len(B['moves'])} moves; smooth band with w = {w}: λ < {smooth}")
    need(seen == set(CLAIMS), 'not all bands were checked'); print('ALL CHECKS PASSED')
if __name__ == '__main__': main()
