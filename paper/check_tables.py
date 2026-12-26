"""Reads the fractions directly from paper.tex, computes the omitted lengths (*) from the closing condition and passes everything to verify.py. This catches typing errors."""
import re, os, sys, json
from fractions import Fraction as Q
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path.insert(0, R)
import verify as v
s = open(os.path.join(R, 'paper', 'paper.tex')).read()
def frac(x):
    x = x.strip().replace(r'\tfrac', r'\frac'); neg = x.startswith('-'); x = x.lstrip('-'); m = re.fullmatch(r'\\frac\s*(?:\{(\d+)\}|(\d))\s*(?:\{(\d+)\}|(\d+))', x)
    if m: a, b = m[1] or m[2], m[3] or m[4]; q = Q(int(a), int(b))
    else: q = Q(x)
    return -q if neg else q
def items(cell):
    cell = cell.replace('$', '').replace(r'\ ', '').replace(r'\bigl(', '').replace(r'\bigr)', ''); out = []
    for x in re.split(r',(?![^{]*\})', cell):
        x = x.strip()
        if not x: continue
        bar = x.startswith(r'\overline{'); x = x[10:-1] if bar else x; out.append(('*' if x == '*' else frac(x), bar))
    return out
def complete(t, L):
    d = [v.direction(q, f) for q, f in t]; L = [x for x, _ in L]; a, b = [i for i, x in enumerate(L) if x == '*']; r = (Q(0), Q(0))
    for i, x in enumerate(L):
        if x != '*': r = v.add(r, v.mul(x, d[i]))
    D = v.det(d[a], d[b]); L[a] = -v.det(r, d[b])/D; L[b] = -v.det(d[a], r)/D; return L
def row(tab, name, k): return re.search(re.escape(name)+r'((?:[^&]*&){%d})([^&]*?)(?:&|\\\\)' % k, tab)[2]
def test(label, t, L, order, lam, n, g):
    if any(x == '*' for x, _ in L): L = complete(t, L)
    else: L = [x for x, _ in L]
    r = v.verify([q for q, _ in t], [f for _, f in t], L, order); k = sum(r['lam'] > 0 for _ in [0])
    ok = abs(r['lk']) == n and f"{float(r['lam']):.9f}".startswith(lam) and r['gap2'] > Q(g)**2; core = r['core']; mv = (2*len(t)-3)
    print('OK ' if ok else '!!!', label, float(r['lam']), 'gap >=', float(r['gap2'])**.5, 'half-twists', abs(r['lk'])); return ok
good = []
sec = s[s.index(r'\section{Three half-twists}'):]
t3 = items(re.search(r"\(t_0,\\dots,t_4\)&(.*?)\\\\\[4pt\]", sec, re.S)[1].rstrip(',')); L3 = items(re.search(r"\(L_0,\\dots,L_4\)&(.*?)\\\\\[4pt\]", sec, re.S)[1].rstrip(','))
good.append(test('Section 4', t3, L3, [3,1,2,4,0], '2.939379', 3, '0.00129'))
tab = s[s.index(r'\label{t:rest}'):]; tab = tab[:tab.index(r'\end{table}')]; O = {5: [3,1,2,6,0,4,5], 7: [2,1,4,3,0,5,7,8,6], 3: [3,1,2,4,0]}
for k, (n, lam, g) in enumerate(((5, '3.711789', '0.00112'), (7, '4.833098', '0.00406'))):
    assert [int(x) for x in row(tab, 'layers, top to bottom', k+1).strip().strip('$').split(',')] == O[n]
    good.append(test(f'Table 3, n={n}', items(row(tab, r'$t_0,t_1,\dots$', k+1)), items(row(tab, r'$L_0,L_1,\dots$', k+1)), O[n], lam, n, g))
tab = s[s.index(r'\label{t:short}'):]; rows = [[c.strip() for c in l.split('&')] for l in tab[:tab.index(r'\end{table}')].split('\\\\') if '&' in l]; find = lambda h: next(i for i, r in enumerate(rows) if h in r[0])
i, j = find(r't_0,t_1'), find(r'L_0,L_1')
for k, (n, lam, g) in enumerate(((3, '2.925276', '0.0000088'), (5, '3.688229', '0.000033'), (7, '4.717417', '0.000024')), 1):
    good.append(test(f'Table 4, n={n}', items(rows[i][k]+rows[i+1][k]), items(rows[j][k]+rows[j+1][k]), O[n], lam, n, g))
# Table 2: vertices, ends of the creases, normals
b = next(b for b in json.load(open(os.path.join(R, 'bands.json'))) if b['name'] == 'THREE'); d = [v.direction(Q(t), f) for t, f in zip(b['t'], b['flip'])]; V, c, P = v.fold(d, [Q(x) for x in b['L']]); z = [0, 3, 2, 4, 1]
tab = s[s.index(r'\label{t:three}'):]; tab = tab[:tab.index(r'\end{table}')]; near = lambda a, q: abs(Q(a)-q) <= Q(1, 100000)
pts = [tuple(p) for p in re.findall(r'\$\((-?[\d.]+),(-?[\d.]+)\)\$', tab.split('pair')[0])]; exp = [p for i in range(5) for p in (V[i], *c[i])]
good.append(len(pts) == 15 and all(near(a, p[0]) and near(e, p[1]) for (a, e), p in zip(pts, exp)))
R2 = re.findall(r'\$c_(\d),([cP])_(\d)\$ & \$\((-?\d+),(-?\d+)\)\$ & \$(-?[\d.]+)\$ & \$(-?[\d.]+)\$', tab); ok = len(R2) == 13
for i, k, q, x, y, hi, lo in R2:
    N = (int(x), int(y)); S = P[int(q)] if k == 'P' else c[int(q)]; h = max(v.dot(N, p) for p in c[int(i)]); l = min(v.dot(N, p) for p in S); ok &= h < l and near(hi, h) and near(lo, l) and float(l-h)/(N[0]**2+N[1]**2)**.5 > .00095
print('OK ' if ok and good[-1] else '!!!', 'Table 2: 15 points, 13 directions'); good.append(ok)
# bounds in the conclusions
for l, m, w, B in ((19852826257/Q(6754087500), 5, Q(1,2000), '2.972'), (3604917376331/Q(971207292750), 7, Q(1,2000), '3.769'), (Q('4.833099'), 9, Q(1,2000), '4.927'), (Q('2.925277'), 5, Q(1,200000), '2.9256'), (Q('3.688230'), 7, Q(1,50000), '3.691'), (Q('4.717418'), 9, Q(1,70000), '4.720')):
    good.append((l+m*w)/(1-4*m*w) < Q(B) and B in s)
print('ALL NUMBERS AGREE' if all(good) else 'THERE ARE DIFFERENCES'); sys.exit(not all(good))
