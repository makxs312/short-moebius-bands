"""Exact check of links made of polygonal paper bands of width 1. Python standard library, fractions everywhere, no floating point in any decision.

  python verify_link.py links/borromean_10.json [more files]

A file is a JSON object with `bound` (claimed strict upper bound for the total length), `bands` and, for verify_moves.py, `moves`. A band extends the format of
../more-twists/polybands.json by a starting point. It is a strip of width 1 folded flat along a closed polygon and then lifted to space:
  start   the point V_0 of the plane where the centre line begins, on the last crease
  t, flip directions of the pieces, d_i = (c, 2t/(1+t^2)) with c = (1-t^2)/(1+t^2), or -c if flip is true
  L       lengths of the centre line in the pieces; V_{i+1} = V_i + L_i d_i; the crease after piece i passes through V_{i+1}
  cuts    for every piece the list of its cuts [x on the right edge, x on the left edge], in the coordinates of the piece with origin V_i and x along d_i
  h       [height at the right end, height at the left end] for every cut and crease in the order along the strip, as seen from the piece that contains the
          cut or ends at the crease
Instead a band may be given by `corners`: a list of parts, each with its four corners [start right, end right, end left, start left] as points [x, y, z].
The program checks for every band: it closes up; every part between two consecutive cuts or creases is a flat quadrilateral with two positive sides on the lines at distance 1/2
from the centre line of its piece. A second test uses only the corners: opposite long sides are parallel at distance 1, and at every cut or crease the strip goes on
straight or is reflected, so the paper unfolds to a straight strip of width 1; the length is computed again. For every two parts, of the same band or of different bands, it finds a plane that separates them strictly; consecutive parts share one side, and
the plane contains this side and nothing else of the two parts. Then it computes from the centre polygons, in two projections, the linking numbers and Milnor's number mu(123).
A link is accepted if the linking numbers are 0 and mu(123) = +-1. This does not prove that it is the Borromean rings; verify_moves.py does that."""
import itertools, json, math, sys
from fractions import Fraction as Q


class Bad(Exception): pass


def need(ok, why):
    if not ok: raise Bad(why)


def add(p, q): return tuple(a + b for a, b in zip(p, q))
def sub(p, q): return tuple(a - b for a, b in zip(p, q))
def mul(k, p): return tuple(k * a for a in p)
def dot(p, q): return sum(a * b for a, b in zip(p, q))
def cross(a, b): return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
def det(p, q): return p[0] * q[1] - p[1] * q[0]
def left(p): return (-p[1], p[0])
def num(s): need(isinstance(s, (str, int)) and not isinstance(s, bool), 'numbers must be integers or strings, not floats'); return Q(s)


H = Q(1, 2)


def parts_of(b):
    """the parts of a band as lists of four points of space [start right, end right, end left, start left], and the length of the band"""
    t, L = [num(a) for a in b['t']], [num(a) for a in b['L']]; m = len(t); need(m >= 2 and len(L) == len(b['flip']) == len(b['cuts']) == m, 'data of different lengths'); need(all(l > 0 for l in L), 'a length is not positive')
    d = [((-1 if f else 1) * (1 - a * a) / (1 + a * a), 2 * a / (1 + a * a)) for a, f in zip(t, b['flip'])]; V = [tuple(num(a) for a in b['start'])]
    for i in range(m): V.append(add(V[i], mul(L[i], d[i])))
    need(V[m] == V[0], 'the band does not close up'); lines = []  # for every piece: its cuts and its end crease as pairs (right end, left end) in the plane
    for i in range(m):
        n = left(d[i]); l = [(add(V[i], add(mul(num(a), d[i]), mul(-H, n))), add(V[i], add(mul(num(c), d[i]), mul(H, n)))) for a, c in b['cuts'][i]]
        e = left(sub(d[i], d[(i + 1) % m])); w = dot(e, n); need(w != 0, 'consecutive pieces have the same direction'); e = mul(H / w, e); l.append((sub(V[i + 1], e), add(V[i + 1], e))); lines.append(l)
    h = [(num(a), num(c)) for a, c in b['h']]; need(len(h) == sum(map(len, lines)), 'number of heights'); need(len(h) >= 4, 'fewer than four parts')
    parts, k = [], 0; S = ((*lines[-1][-1][0], h[-1][0]), (*lines[-1][-1][1], h[-1][1]))  # last crease, ends as seen from the last piece
    for i in range(m):
        S = (S[1], S[0]); n = left(d[i])  # right and left change places at a crease
        for r, l in lines[i]:
            E = ((*r, h[k][0]), (*l, h[k][1])); k += 1; q = [S[0], E[0], E[1], S[1]]
            for p, y in zip(q, (-H, -H, H, H)): need(dot(sub(p[:2], V[i]), n) == y, 'the strip does not have width 1')
            need(dot(sub(q[1], q[0])[:2], d[i]) > 0 and dot(sub(q[2], q[3])[:2], d[i]) > 0, 'a part has no positive side on an edge of the strip')
            need(dot(cross(sub(q[1], q[0]), sub(q[2], q[0])), sub(q[3], q[0])) == 0, 'a part is not flat'); parts.append(q); S = E
    return parts, sum(L)


def root(q):
    """square root of a rational number that is a square"""
    a, b = math.isqrt(q.numerator), math.isqrt(q.denominator); need(a * a == q.numerator and b * b == q.denominator, 'a length is not rational'); return Q(a, b)


def straight_strip(P):
    """uses only the corners: the parts unfold to a straight strip of width 1; returns its length"""
    need(len(P) >= 4 and all(len(q) == 4 and all(len(p) == 3 for p in q) for q in P), 'data of a part'); total = Q(0)
    for q, r in zip(P, P[1:] + P[:1]):
        need(dot(cross(sub(q[1], q[0]), sub(q[2], q[0])), sub(q[3], q[0])) == 0, 'a part is not flat'); u, v, s = sub(q[1], q[0])[:2], sub(q[2], q[3])[:2], sub(q[2], q[1])[:2]; need(det(u, v) == 0 and dot(u, v) > 0, 'the edges of a part are not parallel')
        need(det(u, sub(q[3], q[0])[:2]) ** 2 == dot(u, u), 'the strip does not have width 1'); total += (root(dot(u, u)) + root(dot(v, v))) / 2; n = sub(r[1], r[0])[:2]
        need({q[1], q[2]} == {r[0], r[3]}, 'consecutive parts do not share a side'); w = u if q[1] == r[0] else sub(mul(2 * dot(u, s) / dot(s, s), s), u)  # straight on at a cut, reflected at a crease
        need(det(w, n) == 0 and dot(w, n) > 0, 'the strip is not straight')
    return total


def separated(A, B, common):
    """is there a plane with A on one side and B on the other, strictly except for the common points?"""
    a, b = [p for p in A if p not in common], [p for p in B if p not in common]; E, F = [sub(A[k], A[k - 1]) for k in range(4)], [sub(B[k], B[k - 1]) for k in range(4)]; up = (Q(0), Q(0), Q(1))
    if common:
        need(len(common) == 2, 'consecutive parts must share one side'); e = sub(common[1], common[0]); r = [sub(p, common[0]) for p in a + b]
        cand = [cross(e, v) for v in [up] + r + [add(p, q) for p, q in itertools.combinations(r, 2)] + [sub(p, q) for p, q in itertools.combinations(r, 2)]]
    else: cand = [up, cross(E[0], E[1]), cross(F[0], F[1])] + [cross(p, up) for p in E + F] + [cross(p, q) for p in E for q in F]
    for n in cand:
        x, y = [dot(n, p) for p in a], [dot(n, p) for p in b]
        if common:
            c = dot(n, common[0])
            if dot(n, common[1]) == c and (max(x) < c < min(y) or max(y) < c < min(x)): return True
        elif max(x) < min(y) or max(y) < min(x): return True
    return False


def check_embedding(bands):
    al = [(k, j, q) for k, P in enumerate(bands) for j, q in enumerate(P)]; count = 0
    for (k, i, A), (l, j, B) in itertools.combinations(al, 2):
        N = len(bands[k]); common = []
        if k == l and (j - i) % N in (1, N - 1): X, Y = (A, B) if (j - i) % N == 1 else (B, A); common = [X[1], X[2]]; need({X[1], X[2]} == {Y[0], Y[3]}, 'consecutive parts do not share a side')
        need(separated(A, B, common), f'part {i} of band {k + 1} and part {j} of band {l + 1} are not separated'); count += 1
    return count


def core(P): return [mul(H, add(q[1], q[2])) for q in P]


def crossings(K, w):
    """crossings of the closed polygons K in the projection along (w0, w1, 1): [(sign, (component, position) of the upper point, the same for the lower point)]"""
    F = [[(p[0] - w[0] * p[2], p[1] - w[1] * p[2], p[2]) for p in c] for c in K]; S = [(k, i, c[i], c[(i + 1) % len(c)], len(c)) for k, c in enumerate(F) for i in range(len(c))]; out = []
    for (k, i, p, q, n), (l, j, r, s, _) in itertools.combinations(S, 2):
        if k == l and (j - i) % n in (1, n - 1): need(det(sub(q, p), sub(s, r)) != 0 or dot(sub(q, p)[:2], sub(s, r)[:2]) > 0, 'projection folds back'); continue
        d, e, f = sub(q, p), sub(s, r), sub(r, p); D = det(d, e)
        if D == 0: need(det(f, d) != 0 or max(dot(x[:2], d[:2]) for x in (p, q)) < min(dot(x[:2], d[:2]) for x in (r, s)) or min(dot(x[:2], d[:2]) for x in (p, q)) > max(dot(x[:2], d[:2]) for x in (r, s)), 'projection not generic'); continue
        a, b = det(f, e) / D, det(f, d) / D
        if not (0 <= a <= 1 and 0 <= b <= 1): continue
        need(0 < a < 1 and 0 < b < 1, 'projection not generic'); z = p[2] + a * d[2] - r[2] - b * e[2]; need(z != 0, 'centre lines meet'); X, Y = (k, i + a), (l, j + b); out.append(((1 if D > 0 else -1) * (1 if z > 0 else -1), X, Y) if z > 0 else ((1 if D > 0 else -1) * (1 if z > 0 else -1), Y, X))
    places = [x for c in out for x in c[1:]]; need(len(set(places)) == len(places), 'projection not generic'); return out


def invariants(K, w):
    """linking numbers and, for three components with linking numbers 0, mu(123) from the longitudes (Magnus expansion up to degree 2)"""
    X = crossings(K, w); n = len(K); under = [sorted((lo[1], up, s) for s, up, lo in X if lo[0] == k) for k in range(n)]
    lk = [[sum(s for _, up, s in under[k] if up[0] == l) for l in range(n)] for k in range(n)]; need(all(lk[k][l] == lk[l][k] for k in range(n) for l in range(n)), 'linking numbers are not symmetric')
    pairs = [lk[k][l] for k in range(n) for l in range(k + 1, n)]
    if n != 3 or any(pairs): return pairs, None
    before = lambda up, l: sum(s for x, u, s in under[up[0]] if u[0] == l and x < up[1])  # signed undercrossings of the upper strand below component l since its start
    mu, a = 0, 0
    for _, up, s in under[2]:
        if up[0] == 0: a += s; mu += s * before(up, 1)
        elif up[0] == 1: mu += s * a - s * before(up, 0)
    return pairs, mu


DIRECTIONS = ((Q(3, 1009), Q(5, 2003)), (Q(17, 101), Q(-29, 103)))


def check(data):
    P, lengths, two = [], [], []
    for b in data['bands']:
        if 'corners' in b: p = [[tuple(map(num, c)) for c in q] for q in b['corners']]; l = straight_strip(p)
        else: p, l = parts_of(b); need(l == straight_strip(p), 'the two lengths disagree')
        P.append(p); lengths.append(l); two.append(sum(q[1] != r[0] for q, r in zip(p, p[1:] + p[:1])) % 2 == 0)
    pairs = check_embedding(P); K = [core(p) for p in P]; res = [invariants(K, w) for w in DIRECTIONS]; need(res[0] == res[1], 'the two projections disagree')
    lk, mu = res[0]; total = sum(lengths); need(total < num(data['bound']), 'longer than claimed'); need(not any(lk), f'linking numbers {lk}'); need(mu in (1, -1), f'mu(123) = {mu}')
    return dict(total=total, lengths=lengths, parts=[len(p) for p in P], pairs=pairs, lk=lk, mu=mu, twosided=two)


if __name__ == '__main__':
    for f in sys.argv[1:]:
        d = json.load(open(f)); r = check(d); print(f"{f}: total length {r['total']} = {float(r['total']):.6f} < {d['bound']}; lengths {[str(l) for l in r['lengths']]}, two-sided {r['twosided']}, "
                                          f"{r['parts']} parts, {r['pairs']} pairs separated, linking numbers {r['lk']}, mu(123) = {r['mu']}")
    print('ACCEPTED')
