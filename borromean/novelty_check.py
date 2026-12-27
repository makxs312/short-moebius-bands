"""What do the published general bounds give for the Borromean rings (L6a4)? Floating point and SnapPy: this file proves nothing. Needs numpy, snappy.

  python novelty_check.py

1. Yoo, arXiv:2601.10278: Rib(L) <= sqrt(3) c(L) if an alternating diagram has a bipartite checkerboard graph. The program lists both checkerboard
   graphs of the reduced diagram. For L6a4 both are K4, so the theorem does not apply to this diagram.
2. Yoo, arXiv:2602.13973: Rib(L) <= alpha_4(L) <= 2 c(L), alpha_4 = four-page index. The program carries out the construction for every spanning tree of both
   graphs: it builds the link from its arcs in the four pages and asks SnapPy whether it is the link we started from."""
import collections, itertools, math, sys
sys.dont_write_bytecode = True
import numpy as np
import snappy
from borromeo_start import link_from, is_borromean


def diagram(name):
    """edges [((crossing, strand), (crossing, strand))]; for both colours, the two shaded corners of every crossing: (first corner, face, face)"""
    L = snappy.Link(name); C = L.crossings; ix = {c.label: i for i, c in enumerate(C)}; n = len(C); edge, E, face = {}, [], {}
    for i, c in enumerate(C):
        for s in range(4):
            d, t = c.adjacent[s]
            if (i, s) not in edge: edge[i, s] = edge[ix[d.label], t] = len(E); E.append(((i, s), (ix[d.label], t)))
    for f, b in enumerate(L.faces()):
        for cs in b: face[ix[cs.crossing.label], cs.strand_index] = f
    for shift in (0, 1):  # corner s lies between the strands s and s + 1; both ends of an edge must see the same two faces
        cor = {(i, s): face[i, (s + shift) % 4] for i in range(n) for s in range(4)}; sides = lambda e: {cor[e], cor[e[0], (e[1] - 1) % 4]}
        if all(sides(a) == sides(b) for a, b in E): break
    else: raise SystemExit('corner convention not recognised')
    colour = {cor[0, 0]: 0}
    while len(colour) < n + 2:
        for i in range(n):
            for s in range(4):
                a, b = cor[i, s], cor[i, (s + 1) % 4]
                if a in colour: colour.setdefault(b, 1 - colour[a])
                if b in colour: colour.setdefault(a, 1 - colour[b])
    shaded = []
    for k in (0, 1): first = [0 if colour[cor[i, 0]] == k else 1 for i in range(n)]; shaded.append([(s, cor[i, s], cor[i, s + 2]) for i, s in enumerate(first)])
    return L, n, E, edge, shaded


def bipartite(G):
    side, ch = {G[0][1]: 0}, True
    while ch:
        ch = False
        for _, a, b in G:
            for x, y in ((a, b), (b, a)):
                if x in side and y not in side: side[y] = 1 - side[x]; ch = True
    return all(side[a] != side[b] for _, a, b in G)


def spanning_trees(G):
    V = {v for _, a, b in G for v in (a, b)}
    for T in itertools.combinations(range(len(G)), len(V) - 1):
        root = {v: v for v in V}
        for e in T:
            a, b = root[G[e][1]], root[G[e][2]]
            if a == b: break
            root = {v: a if r == b else r for v, r in root.items()}
        else: yield T


def four_pages(n, E, edge, G, T):
    """arcs (page, p, q) between the binding points 0 .. 2n-1; page = (inside or outside the binding circle, over or under)"""
    smooth = {}
    for i, (s, _, _) in enumerate(G):
        o = s + (1 if i in T else 0)  # a tree edge joins the two shaded regions
        for k in (0, 2): a, b = (i, (o + k) % 4), (i, (o + k + 1) % 4); smooth[a], smooth[b] = b, a
    tour, at = [], E[0][1]
    while edge[at] not in tour: tour.append(edge[at]); x = smooth[at]; e = E[edge[x]]; at = e[1] if x == e[0] else e[0]
    assert len(tour) == 2 * n, 'more than one state circle'
    pos = {e: k for k, e in enumerate(tour)}
    arcs = [((i in T, over), *sorted((pos[edge[i, over]], pos[edge[i, over + 2]]))) for i in range(n) for over in (0, 1)]
    for (P, a, b), (R, c, d) in itertools.combinations(arcs, 2): assert P != R or (len({a, b, c, d}) == 4 and not (a < c < b < d or c < a < d < b)), 'arcs of one page meet'
    return arcs


def curves(arcs):
    angle = {(True, 1): 135, (False, 1): 45, (True, 0): 225, (False, 0): 315}; at = collections.defaultdict(list)
    for k, (P, a, b) in enumerate(arcs): at[a].append((k, b)); at[b].append((k, a))
    Q = np.linalg.qr(np.random.default_rng(7).normal(size=(3, 3)))[0]; left, out = set(at), []
    while left:
        p = start = min(left); last, c = None, []
        while True:
            left.discard(p); k, q = next(z for z in at[p] if z[0] != last); t = math.radians(angle[arcs[k][0]]); w = abs(q - p) / 2
            c += [(0, p, 0), (w * math.cos(t), (p + q) / 2, w * math.sin(t))]; p, last = q, k
            if p == start: break
        out.append([tuple(np.array(v) @ Q) for v in c])
    return out


def same_link(K, L, name):
    if name == 'L6a4': return is_borromean(K)
    if len(K.link_components) != len(L.link_components): return False
    return any(i.extends_to_link() for i in K.exterior().is_isometric_to(L.exterior(), return_isometries=True))


if __name__ == '__main__':
    for name in ('L6a5', 'K4a1', 'L5a1', 'L6a4'):  # three controls, then the Borromean rings; all four are hyperbolic
        L, n, E, edge, shaded = diagram(name)
        print(f'{name}: {n} crossings, {len(L.link_components)} component(s), alternating: {L.is_alternating()}')
        for G in shaded:
            deg = sorted(collections.Counter(v for _, a, b in G for v in (a, b)).values()); print(f'  checkerboard graph: {len(deg)} vertices, degrees {deg}, bipartite: {bipartite(G)}')
        res = collections.Counter()
        for G in shaded:
            for T in spanning_trees(G):
                c = curves(four_pages(n, E, edge, G, T)); K, loose = link_from(c); K.simplify('global'); res[tuple(sorted(len(x) // 2 for x in c)), loose == 0 and same_link(K, L, name)] += 1
        for (arcs, ok), k in sorted(res.items()): print(f'  four-page presentations: {k} with {sum(arcs)} arcs {arcs}, the same link: {ok}')
