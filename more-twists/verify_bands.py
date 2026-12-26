"""Exact check of the polygonal bands in polybands.json. Python standard library only, fractions everywhere, no floating point in any decision.
A band is given by a flat folding of a strip of width 1 (directions d_i, lengths L_i), by cuts that divide the pieces into parts, and by heights
at the two ends of every crease and cut. The parts, lifted to these heights, must be flat quadrilaterals that form an embedded band.
Format of the file, a list of bands: n, number of half-twists; bound, claimed bound for the length; t and flip, d_i = (c, 2t/(1+t^2)) with c = (1-t^2)/(1+t^2),
or -c if flip is true; L, lengths; cuts, for every piece the list of its cuts [x on the right edge y = -1/2, x on the left edge y = 1/2] in the coordinates
of the piece with origin V_i; h, for every cut and crease in the order along the strip [height at its right end, height at its left end], right and left
as seen from the piece that contains the cut or ends at the crease; moves, the index of the removed vertex for every triangle move, counted from 0 in
the current polygon, which starts with the midpoint of the first cut or crease.
Usage:  python verify_bands.py [file.json]"""
import sys, json, os, itertools
from fractions import Fraction as Q
H = Q(1, 2)
class Bad(Exception): pass
def need(c, msg):
    if not c: raise Bad(msg)
add = lambda p, q: tuple(a+b for a, b in zip(p, q)); sub = lambda p, q: tuple(a-b for a, b in zip(p, q)); mul = lambda k, p: tuple(k*a for a in p); dot = lambda p, q: sum(a*b for a, b in zip(p, q))
left = lambda p: (-p[1], p[0]); det = lambda p, q: p[0]*q[1]-p[1]*q[0]; cross = lambda a, b: (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def direction(t, flip): c = (1-t*t)/(1+t*t); return (-c if flip else c, 2*t/(1+t*t))
def build(t, flip, L, cuts, h):
    """parts (piece, [start-right, end-right, end-left, start-left]) in R^3; checks that they tile a strip of width 1 that closes up"""
    d = [direction(Q(a), f) for a, f in zip(t, flip)]; L = [Q(a) for a in L]; m = len(d); need(len(L) == m == len(cuts) and m >= 3 and all(a > 0 for a in L), 'data'); V = [(Q(0), Q(0))]
    for i in range(m): V.append(add(V[i], mul(L[i], d[i])))
    need(V[m] == (0, 0), 'the polygon does not close'); c = []
    for i in range(m):
        e = left(sub(d[i], d[(i+1) % m])); w = dot(e, left(d[i])); need(w != 0, 'no fold'); g = mul(H/w, e); c.append((sub(V[i+1], g), add(V[i+1], g)))
    h = [(Q(a), Q(b)) for a, b in h]; need(len(h) == m+sum(map(len, cuts)), 'number of heights'); parts = []; k = 0; R, S = (*c[m-1][1], h[-1][1]), (*c[m-1][0], h[-1][0])
    for i in range(m):
        n = left(d[i]); at = lambda x, y: add(V[i], add(mul(x, d[i]), mul(y, n)))
        for r, l in [(at(Q(a), -H), at(Q(b), H)) for a, b in cuts[i]]+[c[i]]:
            r, l = (*r, h[k][0]), (*l, h[k][1]); k += 1; q = [R, r, l, S]
            need(all(dot(sub(p[:2], V[i]), n) == y for p, y in zip(q, (-H, -H, H, H))), 'edge of the strip'); need(dot(sub(r[:2], R[:2]), d[i]) > 0 and dot(sub(l[:2], S[:2]), d[i]) > 0, f'a side of a part of piece {i} is not positive')
            need(dot(cross(sub(q[1], q[0]), sub(q[2], q[0])), sub(q[3], q[0])) == 0, 'a part is not flat'); parts.append((i, q)); R, S = r, l
        R, S = S, R
    return parts, sum(L)
def separator(A, B, shared=()):
    """n with n.a < n.b for all a in A, b in B (shared points: equality)"""
    E = [sub(X[(k+1) % 4], X[k]) for X in (A, B) for k in range(4)]; up = (Q(0), Q(0), Q(1)); N = [cross(E[0], E[1]), cross(E[4], E[5])]
    if shared:
        e = sub(shared[1], shared[0]); r = [sub(p, shared[0]) for p in A+B if p not in shared]; C = [cross(e, v) for v in r+[add(a, b) for a, b in itertools.combinations(r, 2)]+[sub(a, b) for a, b in itertools.combinations(r, 2)]+[up]]
    else: C = N+[cross(a, up) for a in E]+[cross(a, b) for a in E[:4] for b in E[4:]]
    for n in C:
        for s in (1, -1):
            v = mul(s, n); a = [dot(v, p) for p in A if p not in shared]; b = [dot(v, p) for p in B if p not in shared]
            if shared: c = dot(v, shared[0]); ok = dot(v, shared[1]) == c and max(a) < c < min(b)
            else: ok = max(a) < min(b)
            if ok: return v
    return None
def curves(parts):
    mid = lambda p, q: mul(H, add(p, q)); N = len(parts); core = [mid(q[1], q[2]) for _, q in parts]; m = parts[-1][0]+1; side = 0; e = [[], []]
    for start in (0, 1):
        side = start
        for j, (i, q) in enumerate(parts): e[start].append(q[1] if side == 0 else q[2]); side = 1-side if parts[(j+1) % N][0] != i else side
    return core, ([e[0]+e[1]] if m % 2 else e)
def linking(A, B, w):
    A, B = ([(p[0]-w[0]*p[2], p[1]-w[1]*p[2], p[2]) for p in K] for K in (A, B)); s = 0
    for i, p in enumerate(A):
        q = A[(i+1) % len(A)]
        for j, r in enumerate(B):
            u = B[(j+1) % len(B)]; d, e = sub(q, p), sub(u, r); x, y, X, Y = det(d, sub(r, p)), det(d, sub(u, p)), det(e, sub(p, r)), det(e, sub(q, r))
            if x*y > 0 or X*Y > 0: continue
            need(x*y < 0 and X*Y < 0, 'projection not generic'); z = p[2]+(q[2]-p[2])*X/(X-Y)-r[2]-(u[2]-r[2])*x/(x-y); need(z != 0, 'curves meet'); s += (1 if det(d, e) > 0 else -1)*(1 if z > 0 else -1)
    need(s % 2 == 0, 'odd crossing sum'); return s//2
def triangle_free(K, k):
    """vertex k can be removed: the triangle meets the other edges only in the two neighbours"""
    N = len(K); T = [K[k-1], K[k], K[(k+1) % N]]; e = [sub(T[1], T[0]), sub(T[2], T[1]), sub(T[0], T[2])]; n = cross(e[0], e[1])
    for j in range(2, N):
        a, b = K[(k+j-1) % N], K[(k+j) % N]; s = sub(b, a); C = [n]+[cross(x, s) for x in e]+[cross(n, x) for x in e+[s]]; sh = a if j == 2 else b if j == N-1 else None; o = b if j == 2 else a; ok = False
        for v in C:
            for g in (v, mul(-1, v)):
                x = [dot(g, p) for p in T]
                if (sh is not None and max(x) <= dot(g, sh) < dot(g, o)) or (sh is None and max(x) < min(dot(g, a), dot(g, b))): ok = True
        if not ok: return False
    return True
def unknot(K, moves=None):
    K = list(K); out = []
    while len(K) > 3:
        k = next((k for k in range(len(K)) if triangle_free(K, k)), None) if moves is None else moves[len(out)]; need(k is not None and triangle_free(K, k), 'the core was not reduced to a triangle'); out.append(k); del K[k]
    need(any(cross(sub(K[1], K[0]), sub(K[2], K[0]))), 'degenerate triangle'); return out
def check(b):
    parts, lam = build(b['t'], b['flip'], b['L'], b['cuts'], b['h']); N = len(parts); pairs = 0
    for i in range(N):
        for j in range(i+1, N):
            A, B = parts[i][1], parts[j][1]; sh = A[1:3] if j == i+1 else [A[0], A[3]] if (i == 0 and j == N-1) else ()
            need(separator(A, B, sh) is not None, f'parts {i} and {j} are not separated'); pairs += 1
    core, edges = curves(parts); res = None
    for w in ((Q(3, 1009), Q(5, 2003)), (Q(17, 101), Q(-29, 103))): l = [linking(core, e, w) for e in edges]; need(res in (None, l), 'projections disagree'); res = l
    need(len(set(res)) == 1, 'the two boundary curves disagree'); mv = unknot(core, b.get('moves')); return dict(lam=lam, n=abs(sum(res)), lk=res, parts=N, pairs=pairs, moves=mv)
def controls(B):
    import copy
    b = next(x for x in B if x['n'] == 8); bad = []
    c = copy.deepcopy(b); c['L'] = [str(Q(a)*Q(99, 100)) for a in c['L']]; bad.append(('all lengths one percent shorter', c))
    c = copy.deepcopy(b); c['h'][1][0] = str(Q(c['h'][1][0])+Q(1, 1000)); bad.append(('one height changed', c))
    c = copy.deepcopy(b); c['h'] = [['0', '0']]*len(c['h']); bad.append(('all heights zero', c))
    c = copy.deepcopy(b); c['L'][0] = str(Q(c['L'][0])+Q(1, 1000)); bad.append(('one length changed', c))
    for name, c in bad:
        try: check(c); raise SystemExit(f'CONTROL FAILED: accepted: {name}')
        except Bad as e: print(f'control, rejected: {name} ({e})')
if __name__ == '__main__':
    B = json.load(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'polybands.json'))); controls(B)
    for b in B: r = check(b); need(r['n'] == b['n'] and r['lam'] < Q(b['bound']), 'claim'); print(f"n = {r['n']:2d}: aspect ratio {float(r['lam']):.6f} < {b['bound']}, {len(b['L'])} creases, {r['parts']} parts, {r['pairs']} pairs separated, {len(r['moves'])} triangle moves, linking numbers {r['lk']}", flush=True)
    print('ALL CHECKS PASSED')
