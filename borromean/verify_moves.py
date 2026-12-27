"""Exact proof that the centre lines of a link file form the Borromean rings. Python standard library, fractions only. Does not import verify_link.py.

  python verify_moves.py links/borromean_10.json

The file contains `moves` (made by find_moves.py):
  link   triangle moves for all three polygons, then a direction `view`: the projection along (view0, view1, 1) must have the signed Gauss code of the standard
         diagram with six crossings, up to renumbering and orientation of the components
  pairs  for every pair of polygons, without the third one: triangle moves that end with two triangles which a plane separates. So every pair is an unlink.
A triangle move [c, k] removes vertex k of polygon c; [c, k, [x, y, z]] inserts the point after vertex k. It is allowed if the triangle spanned by the vertex and its two neighbours
meets the rest of the link only in these neighbours. Then the triangle carries an isotopy of the link.

Standard diagram: the planar diagram code of L6a4 below. A signed Gauss code determines a connected diagram on the sphere up to orientation-preserving homeomorphism, so equal codes
mean equal links. The program also checks that the code of the mirror image (all crossings changed) equals the code itself, so it does not matter which mirror image is called standard."""
import itertools, json, sys
from fractions import Fraction as Q

PD = [(6, 1, 7, 2), (12, 8, 9, 7), (4, 12, 1, 11), (10, 5, 11, 6), (8, 4, 5, 3), (2, 9, 3, 10)]  # (lower strand in, then counterclockwise); components 1-4, 5-8, 9-12


class Bad(Exception): pass


def need(ok, why):
    if not ok: raise Bad(why)


def add(p, q): return tuple(a + b for a, b in zip(p, q))
def sub(p, q): return tuple(a - b for a, b in zip(p, q))
def dot(p, q): return sum(a * b for a, b in zip(p, q))
def det(p, q): return p[0] * q[1] - p[1] * q[0]
def cross(a, b): return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def centre_line(b):
    """midpoints of all cuts and creases of a band, lifted to their heights"""
    pt, out, h = tuple(map(Q, b['start'])), [], iter(b['h'])
    for t, f, L, cuts in zip(b['t'], b['flip'], b['L'], b['cuts']):
        t = Q(t); d = ((-1 if f else 1) * (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))
        for x in [(Q(a) + Q(c)) / 2 for a, c in cuts] + [Q(L)]: r, l = next(h); out.append((pt[0] + x * d[0], pt[1] + x * d[1], (Q(r) + Q(l)) / 2))
        pt = out[-1][:2]
    need(pt == tuple(map(Q, b['start'])), 'centre line does not close'); return out


def disjoint(T, S, common=None):
    """triangle T and segment S are separated by a plane, strictly except for the common point"""
    e = [sub(T[1], T[0]), sub(T[2], T[1]), sub(T[0], T[2])]; s = sub(S[1], S[0]); n = cross(e[0], e[1]); C = [n, s] + e + [cross(x, s) for x in e] + [cross(n, x) for x in e + [s]]
    if common is not None: o = S[0] if S[1] == common else S[1]; C += [cross(cross(sub(o, common), x), y) for x in e for y in e + [s]] + [cross(x, y) for x in [cross(s, z) for z in e] for y in e]
    for v in C:
        a, b = [dot(v, p) for p in T], [dot(v, p) for p in S]
        if common is None:
            if max(a) < min(b) or max(b) < min(a): return True
        else:
            c = dot(v, common); x = dot(v, o)
            if (max(a) <= c < x) or (min(a) >= c > x): return True
    return False


def removable(K, c, k):
    P = K[c]; n = len(P); need(n > 3, 'a triangle cannot lose a vertex'); a, v, b = P[k - 1], P[k], P[(k + 1) % n]; T = (a, v, b)
    if not any(cross(sub(v, a), sub(b, v))): need(dot(sub(v, a), sub(b, v)) > 0, 'edge runs back')  # three points on a line: v must lie between a and b
    for l, R in enumerate(K):
        for j in range(len(R)):
            S = (R[j], R[(j + 1) % len(R)])
            if l != c: ok = disjoint(T, S)
            elif j in ((k - 1) % n, k): continue
            elif j == (k + 1) % n and j == (k - 2) % n: need(False, 'polygon too short')
            elif j == (k + 1) % n: ok = disjoint(T, S, b)
            elif j == (k - 2) % n: ok = disjoint(T, S, a)
            else: ok = disjoint(T, S)
            if not ok: return False
    return True


def play(K, moves):
    K = [list(P) for P in K]
    for m in moves:
        c, k = m[:2]
        if len(m) == 3: K[c].insert(k + 1, tuple(map(Q, m[2]))); need(removable(K, c, k + 1), f'move {m} is not allowed')
        else: need(removable(K, c, k), f'move {m} is not allowed'); del K[c][k]
    return K


def gauss(K, w):
    """signed Gauss code of the projection along (w0, w1, 1): for every component the cyclic list of (crossing, over?), and the signs"""
    F = [[(p[0] - w[0] * p[2], p[1] - w[1] * p[2], p[2]) for p in P] for P in K]; S = [(c, i, P[i], P[(i + 1) % len(P)]) for c, P in enumerate(F) for i in range(len(P))]; at, sign = [[] for _ in K], []
    for (c, i, p, q), (l, j, r, s) in itertools.combinations(S, 2):
        d, e, f = sub(q, p), sub(s, r), sub(r, p); D = det(d, e)
        if c == l and (j - i) % len(K[c]) in (1, len(K[c]) - 1): need(D != 0, 'projection not generic'); continue
        if D == 0: need(det(f, d) != 0, 'projection not generic'); continue  # parallel edges on different lines
        a, b = det(f, e) / D, det(f, d) / D
        if not (0 <= a <= 1 and 0 <= b <= 1): continue
        need(0 < a < 1 and 0 < b < 1, 'projection not generic'); z = p[2] + a * d[2] - r[2] - b * e[2]; need(z != 0, 'curves meet'); x = len(sign); sign.append((1 if D > 0 else -1) * (1 if z > 0 else -1)); at[c].append((i + a, x, z > 0)); at[l].append((j + b, x, z < 0))
    for L in at: L.sort(); need(all(u[0] < v[0] for u, v in zip(L, L[1:])), 'triple point')
    return [[(x, o) for _, x, o in L] for L in at], sign


def standard():
    where = {}; sign = []
    for x, (a, b, c, d) in enumerate(PD):
        up = lambda e: e + 1 if e % 4 else e - 3
        need(c == up(a), 'planar diagram code'); where[a] = (x, False); pos = d == up(b); need(pos or b == up(d), 'planar diagram code'); where[b if pos else d] = (x, True)
        sign.append(-1 if pos else 1)  # the upper strand runs from b to d or from d to b
    return [[where[4 * c + k] for k in (1, 2, 3, 4)] for c in range(3)], sign


def same(A, B):
    """is there a renumbering of crossings and components and a choice of orientations that carries the code A to B?"""
    (P, s), (R, t) = A, B
    if sorted(map(len, P)) != sorted(map(len, R)) or len(s) != len(t): return False
    own = [[c for c in range(len(P)) for y, _ in P[c] if y == x] for x in range(len(s))]
    for perm in itertools.permutations(range(len(P))):
        if any(len(P[c]) != len(v) for c, v in zip(perm, R)): continue
        for rev in itertools.product((False, True), repeat=len(P)):
            W = [P[c][::-1] if rev[c] else P[c] for c in perm]; sg = [-v if rev[own[x][0]] != rev[own[x][1]] else v for x, v in enumerate(s)]  # reversing one of two strands changes the sign
            for sh in itertools.product(*[range(len(u)) for u in W]):
                f = {}
                if all(o == q and f.setdefault(x, y) == y and sg[x] == t[y] for u, v, h in zip(W, R, sh) for (x, o), (y, q) in zip(u[h:] + u[:h], v)) and len(set(f.values())) == len(f): return True
    return False


def mirror(A): return [[(x, not o) for x, o in c] for c in A[0]], [-s for s in A[1]]


def apart(A, B):
    """a plane separates the triangles A and B strictly"""
    e, f = [sub(A[k], A[k - 1]) for k in range(3)], [sub(B[k], B[k - 1]) for k in range(3)]
    return any(max(dot(n, p) for p in A) < min(dot(n, p) for p in B) or min(dot(n, p) for p in A) > max(dot(n, p) for p in B) for n in [cross(e[0], e[1]), cross(f[0], f[1])] + [cross(x, y) for x in e for y in f])


def prove(data):
    S = standard(); need(same(mirror(S), S), 'the standard diagram is not its own mirror image')
    K = [centre_line(b) for b in data['bands']]; need(len(K) == 3, 'three bands expected'); M = data['moves']; E = play(K, M['link']); code = gauss(E, tuple(map(Q, M['view']))); need(len(code[1]) == 6, f'{len(code[1])} crossings instead of 6')
    need(same(code, S), 'not the standard diagram')
    for i, j in ((0, 1), (0, 2), (1, 2)):
        A, B = play([K[i], K[j]], M['pairs'][f'{i}{j}']); need(len(A) == len(B) == 3, 'a pair was not reduced to two triangles')
        need(apart(A, B), 'the two triangles are not separated')
    return len(M['link']), [len(P) for P in E], [len(M['pairs'][k]) for k in ('01', '02', '12')]


if __name__ == '__main__':
    for f in sys.argv[1:]:
        n, left, p = prove(json.load(open(f))); print(f'{f}: {n} triangle moves leave polygons with {left} vertices; their diagram has 6 crossings and is the standard diagram of the Borromean rings; every pair is reduced to two separated triangles ({p} moves)')
    print('PROVED: Borromean rings')
