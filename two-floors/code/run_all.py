"""Builds the ribbons of Section 6 and checks them exactly; then tests the checker.  Python 3.9+, standard library only.
     python3 -B run_all.py          (about half a minute on ten cores)  writes results.txt"""
import math
import random
import sys
import time
from fractions import Fraction as Q
from multiprocessing import Pool
from pathlib import Path

from build import Step, half_twist, length, plat, plat_diagram, reduce_word, ribbon, two_bridge
from verify import (Boxes, Reject, alexander, all_disjoint, box, bracket, check, diagram, linking, reverse,
                    same_up_to_mirror, segment_meets_panel, segments_meet, unfold, unit)

ROUND3 = [(1, 6), (2, 5), (3, 4)]  # caps that turn a 6-plat into a closed 3-braid
PRETZEL = [(2, 3), (4, 5), (1, 6)]  # caps for the pretzel links with three columns s1, s3, s5


def pretzel(p, q, r):
    return [math.copysign(i, k) for i, k in ((1, p), (3, q), (5, r)) for _ in range(abs(k))]


# name, bridges, presentation, Alexander polynomial from the tables (coefficients) or None, fineness J (M = 97 J / 168)
TWO = [("Hopf link", 2, 1, None, 1680), ("3_1", 3, 1, [1, -1, 1], 1680), ("4_1", 5, 2, [1, -3, 1], 1680),
       ("5_2", 7, 3, [2, -3, 2], 1680), ("Whitehead link", 8, 3, None, 1680), ("6_1", 9, 2, [2, -5, 2], 1680),
       ("6_3", 13, 5, [1, -3, 5, -3, 1], 1680), ("K(29/12)", 29, 12, None, 3360), ("K(89/34)", 89, 34, None, 8400),
       ("K(233/89)", 233, 89, None, 8400)]
THREE = [("Borromean rings", ROUND3, [1, -2] * 3, None, 8400), ("8_18", ROUND3, [1, -2] * 4, [1, -5, 10, -13, 10, -5, 1], 8400),
         ("8_19 = T(4,3)", ROUND3, [1, 2] * 4, [1, -1, 0, 1, 0, -1, 1], 3360), ("T(3,3)", ROUND3, [1, 2] * 3, None, 3360),
         ("P(-2,3,7)", PRETZEL, pretzel(-2, 3, 7), [1, -1, 0, 1, -1, 1, -1, 1, 0, -1, 1], 3360),
         ("T(20,3)", ROUND3, [1, 2] * 20, None, 3360)]


def poly(cs):
    return unit({i: c for i, c in enumerate(cs) if c})


def two_bridge_alexander(p, q):
    """The formula of Hartley and Minkus for odd p."""
    q = q if q % 2 else p - q
    r, e = {}, 0
    for i in range(p):
        r[e] = r.get(e, 0) + (-1) ** i
        e += (-1) ** ((i + 1) * q // p)
    return unit({k: c for k, c in r.items() if c})


def four_plat(p, q):
    """Diagram of K(p/q) from the continued fraction of p/q with an odd number of terms, a second description."""
    a, x, y = [], p, q
    while y:
        a.append(x // y)
        x, y = y, x % y
    if len(a) % 2 == 0:
        a[-1:] = [a[-1] - 1, 1]
    return plat_diagram(4, [(1, 2), (3, 4)], [2 if i % 2 == 0 else -1 for i, k in enumerate(a) for _ in range(k)])


def det(p):
    return abs(sum(c * (-1) ** (e % 2) for e, c in p.items()))


def up(x, digits=4):
    k = 10 ** digits
    return f"{math.ceil(x * k) / k:.{digits}f}"


def example(task):
    t0 = time.time()
    name, kind, data, table, J, strong = task
    st = Step(J, J * 97 // 168)
    if kind == 2:
        A, u = two_bridge(*data)
    else:
        A, u = plat(6, *data)
    R = ribbon(A, u, st, spread=strong)
    C = check(R, strong=strong)
    assert all(c["kind"] == 1 for c in C)  # annuli
    g = diagram(C)
    a, cr, how = alexander(g), sum(map(len, g)) // 2, []
    if table:
        assert unit(a) == poly(table), name
        how.append("Alexander polynomial from the tables")
    if kind == 2:
        assert det(a) == data[0] and len(g) == 2 - data[0] % 2
        how.append("determinant p")
        if data[0] % 2:
            assert unit(a) == two_bridge_alexander(*data)
            how.append("Hartley-Minkus")
        if cr < 60:
            assert same_up_to_mirror(bracket(g), bracket(four_plat(*data))), name
            how.append("Kauffman bracket of the 4-plat")
    else:
        r = plat_diagram(6, *data)
        assert linking(g) == linking(r) and (len(g) > 1 or unit(a) == unit(alexander(r)))
        how.append("same Alexander polynomial and linking numbers as the closed braid")
        if cr < 60:
            assert unit(bracket(g)) == unit(bracket(r)), name
            how.append("same Kauffman bracket")
    b = kind
    ell = length(R)
    assert ell > 2 * b * Q(1732050807, 10 ** 9)
    row = (f"{name:16s} b={b} comps={len(R)} J={J:5d} panels={sum(len(s['folds']) for s in R):6d} length<{up(ell)}"
           f"  2sqrt3*b={2 * b * math.sqrt(3):.4f} rise={float(st.rise):.6f} crossings={cr:4d} D={'yes' if strong else 'no '}  {'; '.join(how)}")
    return row, time.time() - t0


def families(part):
    """All K(p/q) with odd p <= 37 (a coarse step), random plats on 4, 6 and 8 strands, all conditions with (D)."""
    st, n = Step(26, 15), 0
    if part < 4:
        todo = [(p, q) for p in range(3, 38, 2) for q in range(1, p) if math.gcd(p, q) == 1][part::4]
        for p, q in todo:
            g = diagram(check(ribbon(*two_bridge(p, q), st, spread=True), strong=True))
            assert len(g) == 1 and unit(alexander(g)) == two_bridge_alexander(p, q), (p, q)
            assert p > 23 or same_up_to_mirror(bracket(g), bracket(four_plat(p, q))), (p, q)
        return "two-bridge", len(todo)
    rnd = random.Random(part)
    for _ in range(100):
        m = rnd.choice([4, 6, 6, 8])
        caps = rnd.choice([[(i, i + 1) for i in range(1, m, 2)], [(i, m + 1 - i) for i in range(1, m // 2 + 1)]])
        w = [rnd.choice([1, -1]) * rnd.randint(1, m - 1) for _ in range(rnd.randint(0, 9))]
        g = diagram(check(ribbon(*plat(m, caps, w), st, spread=True), strong=True))
        r = plat_diagram(m, caps, w)
        assert len(g) == len(r) and linking(g) == linking(r)
        if sum(map(len, g)) < 120:
            assert unit(bracket(g)) == unit(bracket(r)), (m, caps, w)
            n += 1
    return "random plats", n


def fails(f, code):
    try:
        f()
    except Reject as e:
        assert str(e).startswith(code), (code, str(e))
        return str(e)
    raise AssertionError(f"accepted, but {code} was expected")


def controls():
    out = []
    good = Step(26, 15)
    A, u = two_bridge(5, 2)
    R = lambda st=good, s=False: ribbon(A, u, st, spread=s)
    check(R())
    out.append(("the undamaged ribbon", "accepted"))
    # the rise of the step: below 1, exactly 1, slightly above 1
    J, M = 168, 96
    base = Step(J, M, w=Q(0))
    sin = Q(2 * J * M, J * J + M * M)
    w1 = (1 - base.rise) / sin
    for d, name in ((-w1 / 2, "rise below 1"), (Q(0), "rise exactly 1, the floors touch")):
        st = Step(J, M, w=w1 + d)
        assert st.rise == 1 + d * sin
        out.append((name, fails(lambda: check(R(st)), "F2")))
    st = Step(J, M, w=w1 + Q(1, 10 ** 9))
    assert 1 < st.rise < 1 + Q(1, 10 ** 8)
    check(R(st))
    out.append(("rise 1 + 10^-9 or less", "accepted"))
    out.append(("fans with sigma = 0, folds meet at the edge", fails(lambda: check(R(Step(26, 15, sigma=Q(0)))), "F1")))

    def damaged(change, code, s=False, strong=False):
        r = [dict(c, folds=list(c["folds"]), heights=list(c["heights"])) for c in R(s=s)]
        change(r)
        return fails(lambda: check(r, strong), code)

    def tilt(r):
        b, t = r[0]["folds"][5]
        r[0]["folds"][5] = (b, t + Q(1, 5))

    def longer(r):
        r[0]["length"] += Q(1, 1000)

    def drop(r):
        del r[0]["folds"][7:9], r[0]["heights"][7:9]

    def equal(r):
        r[0]["heights"][3] = r[0]["heights"][9]
    out.append(("one fold tilted too far", damaged(tilt, "F1")))
    out.append(("length changed by 1/1000", damaged(longer, "closing")))
    out.append(("two folds missing", damaged(drop, "closing")))
    out.append(("two panels at the same height", damaged(equal, "heights")))
    out.append(("steps over the same place", damaged(lambda r: None, "images", strong=True)))
    check(R(s=True), strong=True)
    out.append(("steps side by side, with (D)", "accepted"))
    # exchanging the heights of two panels: the tree must agree with the test of all pairs
    r = R()
    n, same, rej = len(r[0]["heights"]), 0, 0
    walls = [k for k in range(n) if r[0]["folds"][k - 1][0] == r[0]["folds"][k - 1][1] and r[0]["folds"][k][0] == r[0]["folds"][k][1]]
    pairs = [(i, j) for a, i in enumerate(walls) for j in walls[:a]]
    for i, j in pairs:
        s = [dict(r[0], heights=list(r[0]["heights"]))]
        h = s[0]["heights"]
        h[i], h[j] = h[j], h[i]
        try:
            check(s)
            tree = True
        except Reject:
            tree = False
        c = unfold(s[0])
        slow = not any(min(h[k], h[(k + 1) % n]) < h[m] < max(h[k], h[(k + 1) % n]) and segment_meets_panel(c["seg"][k], c["panels"][m])
                       for k in range(n) for m in range(n))
        assert tree == slow
        same += 1
        rej += not tree
    out.append((f"heights of two panels exchanged, {len(pairs)} ways", f"{rej} rejected, as by a test of all pairs"))
    # the sweep against all pairs, random segments on a coarse grid
    rnd, hit = random.Random(1), 0
    for _ in range(3000):
        S = []
        for _ in range(rnd.randint(2, 6)):
            x, y = rnd.randint(0, 30), rnd.randint(0, 30)
            S.append(((Q(x), Q(y)), (Q(x + rnd.randint(-4, 4)), Q(y + rnd.randint(1, 9)))))
        slow = not any(segments_meet(S[i], S[j]) for i in range(len(S)) for j in range(i))
        assert all_disjoint(S) == slow
        hit += not slow
    out.append(("sweep for (D) on 3000 random sets of segments", f"agrees with the test of all pairs, {hit} sets with a meeting"))
    # wrong knots must be noticed
    g = diagram(check(ribbon(*two_bridge(5, 1), good)))
    assert unit(alexander(g)) != two_bridge_alexander(5, 2) and det(alexander(g)) == 5
    out.append(("K(5/1) offered as K(5/2)", "the Alexander polynomials differ"))
    g = diagram(check(ribbon(*plat(6, ROUND3, [1, -2, 1, -2, 1, 2]), good)))
    assert unit(bracket(g)) != unit(bracket(plat_diagram(6, ROUND3, [1, -2] * 3)))
    out.append(("Borromean rings with one crossing changed", "the Kauffman brackets differ"))
    # invariants on diagrams from the literature: closed braids
    t = lambda n, w: plat_diagram(2 * n, [(i, 2 * n + 1 - i) for i in range(1, n + 1)], w)
    known = {"3_1": (t(2, [1] * 3), [(0, 1), (4, -1), (12, -1)]), "4_1": (t(3, [1, -2] * 2), [(0, 1), (4, -1), (8, 1), (12, -1), (16, 1)])}
    for k, (d, v) in known.items():
        assert same_up_to_mirror(dict(unit(bracket(d))), dict(v)), k
    assert linking(t(2, [1, 1])) == [1] and linking(t(3, [1, -2] * 3)) == [0, 0, 0]
    out.append(("Kauffman brackets of 3_1, 4_1, linking numbers", "as in the tables"))
    # braid relations for the action on arcs
    rnd = random.Random(2)
    for _ in range(3000):
        n = 6
        w = (1, 0, (), 2) if rnd.random() < .5 else (3, 1, (), 4)
        for _ in range(rnd.randint(0, 6)):
            w = half_twist(w, rnd.randint(1, 5), rnd.choice([1, -1]))
        i, e = rnd.randint(1, 4), rnd.choice([1, -1])
        x = half_twist(half_twist(half_twist(w, i, e), i + 1, e), i, e)
        y = half_twist(half_twist(half_twist(w, i + 1, e), i, e), i + 1, e)
        assert x == y and half_twist(half_twist(w, i, e), i, -e) == reduce_word(w)
        assert half_twist(half_twist(w, 1, e), 4, e) == half_twist(half_twist(w, 4, e), 1, e)
    out.append(("braid relations for the arcs, 3000 random words", "hold"))
    return out


def main():
    t0 = time.time()
    tasks = [(n, 2, (p, q), a, J, False) for n, p, q, a, J in TWO] + [(n, 3, (c, w), a, J, False) for n, c, w, a, J in THREE]
    tasks += [(t[0], t[1], t[2], t[3], 168, True) for t in tasks if t[0] not in ("K(233/89)", "8_18")]
    lines = []
    with Pool() as pool:
        ex = pool.map_async(example, tasks, chunksize=1)
        fam = pool.map_async(families, range(8), chunksize=1)
        con = pool.apply_async(controls)
        lines += ["RIBBONS (exact fractions; the length is rounded up)"] + [r for r, _ in ex.get()]
        n = {}
        for k, v in fam.get():
            n[k] = n.get(k, 0) + v
        lines += ["", "FAMILIES (coarse step, 62 folds; all conditions, with (D))",
                  f"K(p/q), all p odd, 3 <= p <= 37, all q: {n['two-bridge']} ribbons, Alexander polynomials as in the formula of Hartley and Minkus,\n     for p <= 23 also the Kauffman brackets of the 4-plats",
                  f"random plats on 4, 6, 8 strands: {n['random plats']} ribbons, Kauffman brackets as for the diagram of the plat"]
        lines += ["", "CONTROLS"] + [f"{a:62s} {b}" for a, b in con.get()]
    text = "\n".join(lines) + "\n"
    (Path(__file__).resolve().parent / "results.txt").write_text(text)
    print(text + f"\n{time.time() - t0:.0f} s, Python {sys.version.split()[0]}")


if __name__ == "__main__":
    main()
