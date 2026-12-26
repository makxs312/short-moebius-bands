"""Writes the tables of the paper from polybands.json (and layers.json), so that no number is typed by hand.   python make_tables.py"""
import json, os, sys, math, hashlib
from fractions import Fraction as Q
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D); import verify_bands as vb, families as fm
B = {b['n']: b for b in json.load(open(os.path.join(D, 'polybands.json')))}; LAY = {int(k): v for k, v in json.load(open(os.path.join(D, 'layers.json'))).items()}
fr = lambda x: str(x) if Q(x).denominator == 1 else ('-' if Q(x) < 0 else '')+r'\frac{%d}{%d}' % (abs(Q(x).numerator), Q(x).denominator); up = lambda x, k=4: f'{math.ceil(float(x)*10**k)/10**k:.{k}f}'
def chunks(a, k): return [a[i:i+k] for i in range(0, len(a), k)]
def exact():
    o = [r'\begin{tabular}{@{}l@{\quad}l@{}}', r'\toprule']
    for n in (3, 4, 5, 6):
        b = B[n]; t = [(r'\overline{%s}' if f else '%s') % fr(x) for x, f in zip(b['t'], b['flip'])]; L = ['*' if len(x) > 13 else fr(x) for x in b['L']]; assert L.count('*') == 2
        o.append(r'\multicolumn{2}{@{}l@{}}{$n=%d$, $m=%d$, layers from top to bottom $%s$}\\' % (n, len(t), ','.join(map(str, LAY[n]))))
        for name, a in (('$t_i$', t), ('$L_i$', L)):
            for k, c in enumerate(chunks(a, 7)): o.append((name if k == 0 else '')+' & $'+',\\ '.join(c)+(',' if (k+1)*7 < len(a) else '')+r'$\\[2pt]')
        o.append(r'\midrule' if n < 6 else r'\bottomrule')
    return '\n'.join(o+[r'\end{tabular}'])
def rounded():
    o = [r'\begin{tabular}{@{}l'+'r'*13+r'@{}}', r'\toprule', ' & '+' & '.join(f'${i}$' for i in range(13))+r'\\']
    for n in (7, 9, 11):
        b = B[n]; a = [math.degrees(math.atan2(*map(float, vb.direction(Q(t), f)[::-1]))) for t, f in zip(b['t'], b['flip'])]
        o += [r'\midrule', r'\multicolumn{14}{@{}l@{}}{$n=%d$}\\' % n, 'direction & '+' & '.join(f'${x:.2f}$' for x in a)+r'\\', 'length & '+' & '.join(f'${float(Q(x)):.4f}$' for x in b['L'])+r'\\', 'cuts & '+' & '.join(str(len(c)) if c else '--' for c in b['cuts'])+r'\\']
    return '\n'.join(o+[r'\bottomrule', r'\end{tabular}'])
def ten():
    m = 12; a = 0; dirs = []
    for j in fm.J: dirs.append(a % 8); a += j
    cot = {1: (1, 1), 2: (1, 0), 3: (-1, 1), 4: (0, 0), 5: (1, -1), 6: (-1, 0), 7: (-1, -1)}; L = []
    for i in range(m):
        x = [p+q for p, q in zip(cot[fm.J[i]], cot[fm.J[i-1]])]; x = x if x[0]+x[1]*2**.5 >= 0 else [-c for c in x]; h = [Q(c, 2) for c in x]; s = ('' if h[0] == 0 else fr(h[0]))
        if h[1]: r = r'\sqrt2' if abs(h[1]) == 1 else fr(abs(h[1]))+r'\sqrt2'; s += ('-' if h[1] < 0 else '+' if s else '')+r
        L.append({r'\frac{1}{2}\sqrt2': 'A', r'1-\frac{1}{2}\sqrt2': 'B', r'-\frac{1}{2}+\frac{1}{2}\sqrt2': 'C'}[s])
    o = [r'\begin{tabular}{@{}l'+'c'*12+r'@{}}', r'\toprule', '$i$ & '+' & '.join(map(str, range(12)))+r'\\', r'\midrule', '$a_i$ & '+' & '.join(map(str, dirs))+r'\\', '$w_i$ & '+' & '.join(f'${w}$' for w in fm.TURN)+r'\\', r'$L_i(0)$ & '+' & '.join(f'${x}$' for x in L)+r'\\', '$e_i$ & '+' & '.join('$*$' if e is None else str(e) for e in fm.GROW)+r'\\', r'\bottomrule', r'\end{tabular}']
    return '\n'.join(o)
def checks():
    o = [r'\begin{tabular}{@{}ccccccc@{}}', r'\toprule', r'$n$ & $m$ & parts & pairs & moves & $\lambda$ & bound\\', r'\midrule']
    for n in B: r = vb.check(B[n]); assert r['n'] == n and r['lam'] < Q(B[n]['bound']); o.append(f"{n} & {len(B[n]['L'])} & {r['parts']} & {r['pairs']} & {len(r['moves'])} & ${float(r['lam']):.6f}$ & ${B[n]['bound']}$"+r'\\')
    return '\n'.join(o+[r'\bottomrule', r'\end{tabular}'])
if __name__ == '__main__':
    os.makedirs(os.path.join(D, 'tables'), exist_ok=True)
    for name, f in dict(exact=exact, rounded=rounded, ten=ten, checks=checks).items(): open(os.path.join(D, 'tables', name+'.tex'), 'w').write(f()+'%\n')
    h = hashlib.sha256(open(os.path.join(D, 'polybands.json'), 'rb').read()).hexdigest(); open(os.path.join(D, 'tables', 'hash.tex'), 'w').write(h[:32]+r'\allowbreak '+h[32:]+'%\n'); print('SHA-256', h)
