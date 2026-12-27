"""Which stacks over the right triangle can be folded with creases at exactly 90 and 45 degrees?  python straight.py stacks/right_20.txt
Search program (linear programming); the exact check is in verify_link.py and family.py.
The triangle is 0 <= x <= y <= 1: side 0 is x = 0, side 1 the hypotenuse x = y, side 2 is y = 1. Layers of type A join the sides 0 and 1 and run horizontally in the strip
d <= y <= 1 + d; layers of type B join the sides 1 and 2 and run vertically in the strip -d <= x <= 1 - d. A crease on side 0, 1, 2 lies on x = -e, x - y = e, y = 1 + e.
So d and e are the distances by which layers and creases reach over the triangle. Reflection in the crease gives: d is the same on both sides of a crease on side 0 or 2,
and d + d' = -e for a crease on side 1. Conditions, all of them linear:
 (0) the short side of every piece is positive: d + e + e' > 0 for a layer with creases e, e';
 (a) if layer q is strictly between the layers of the crease e on side s, then q reaches less far over s: e' < e for a crease e' of q on s, d < e if s is the free side of q."""
import sys
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import linprog
from check_stacks import parse, bands, curves, identify


def system(arcs):
    m = len(arcs); at = [{} for _ in range(m)]
    for k, (s, a, b) in enumerate(arcs): at[a][s] = k; at[b][s] = k
    var = lambda i: m + i; eq, pos = [], []  # variables: e of the creases, then d of the layers
    for k, (s, a, b) in enumerate(arcs):
        r = np.zeros(2 * m); r[var(a)] += 1; r[var(b)] += 1 if s == 1 else -1
        if s == 1: r[k] += 1
        eq.append(r)
        for q in range(a + 1, b): r = np.zeros(2 * m); r[k] = 1; r[at[q][s] if s in at[q] else var(q)] -= 1; pos.append(r)
    for i in range(m): r = np.zeros(2 * m); r[var(i)] = 1; r[list(at[i].values())] += 1; pos.append(r)
    length = np.zeros(2 * m)
    for i in range(m): length[var(i)] += 1; length[list(at[i].values())] += 1
    return np.array(eq), np.array(pos), length


if __name__ == '__main__':
    for k, line in enumerate(l for l in open(sys.argv[1]) if l.startswith('M ')):
        arcs = parse(line)
        if not identify(curves('right', arcs))[0]: continue
        eq, pos, length = system(arcs); r = linprog(length, A_ub=-pos, b_ub=-np.ones(len(pos)), A_eq=eq, b_eq=np.zeros(len(eq)), bounds=[(None, None)] * eq.shape[1], method='highs')
        four = [sorted(i for i, _ in c) for c in bands('right', arcs) if len(c) == 4]
        print(k, 'no straight folding' if r.status else f'length 10 + {r.fun:.3f} t, largest number {abs(r.x).max():.2f}, integers: {np.allclose(r.x, np.round(r.x))}', four, line.split('|')[1].strip() if not r.status else '')
