"""viewer.html: one offline file with the data of bands.json (the same that verify.py checks)."""
import json, numpy as np
from geometry import load
from draw import window, pole
from templates import plan
def clear(P, c): return min(abs((Q[0]-p[0])*(c[1]-p[1])-(Q[1]-p[1])*(c[0]-p[0]))/max(np.hypot(*(Q-p)), 1e-9) for p, Q in zip(P, np.roll(P, -1, 0)) if np.hypot(*(Q-p)) > 1e-3)
D = []
for name in ('THREE', 'FIVE', 'SEVEN'):
    b = load('bands.json', name); w = window(b); h, base, S = plan(b, w); m = b['m']; t = [c[2] for c in w['creases']]; k = base-1
    L = [pole(P) for _, P in w['pieces']]
    D.append(dict(name=name, n=b['n'], lam=round(b['lam'], 6), h=h, base=k, up=bool(t[k] == (h[k+1] > h[k])), seq=[s[0]-1 for s in S]+[0, m-1],
                  pieces=[np.round(P, 6).tolist() for _, P in w['pieces']], creases=[dict(lo=round(l, 6), hi=round(u, 6), v=bool(v)) for l, u, v in w['creases']],
                  lab=[[round(float(x), 4) for x in p] for p in L], lr=[round(float(clear(P, p)), 4) for (_, P), p in zip(w['pieces'], L)]))
open('viewer.html', 'w').write(open('scripts/viewer_src.html').read().replace('/*DATA*/', json.dumps(D, separators=(',', ':'))))
print('viewer.html', len(open('viewer.html').read())//1024, 'KB')
