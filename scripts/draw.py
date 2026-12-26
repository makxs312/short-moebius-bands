"""Figures from the exact coordinates checked by verify.py. Needs numpy, scipy, matplotlib.
  python3 scripts/draw.py fig         figures/*.pdf and *.png
  python3 scripts/draw.py templates   templates/*.pdf, A4 in true size, English and Ukrainian"""
import sys, os, math, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scipy import ndimage
from geometry import load
plt.rcParams.update({'pdf.fonttype': 42, 'font.size': 9, 'font.family': 'DejaVu Sans'})
FRONT, BACK, VALLEY, MOUNT, INK = '#cfe2f3', '#fbe0c4', '#0b5394', '#a61c00', '#1a1a1a'
NAMES = ('THREE', 'FIVE', 'SEVEN'); KNOWN = dict(THREE=3, FIVE=5, SEVEN=3*math.sqrt(3))

# ---------- the strip ----------
def window(b):
    """the strip cut in the middle of an outer layer (top or bottom), turned so that most folds are valley folds.
    Returns pieces [index, polygon], creases [(x below, x above, valley)], length, orientation"""
    m, lam = b['m'], b['lam']
    def cr(i):                              # crease with continued index: after m pieces the strip is turned over
        k, r = divmod(i, m); lo, hi = b['strip'][r]; t = b['toward'][r]
        return (lo + k*lam, hi + k*lam, t) if k % 2 == 0 else (hi + k*lam, lo + k*lam, not t)
    best = None
    for j in (b['order'][0], b['order'][-1]):
        a, c = cr(j-1), cr(j); w = min(c[0], c[1]) - max(a[0], a[1])
        if best is None or w > best[0]: best = (w, j, (min(c[0], c[1]) + max(a[0], a[1]))/2)
    _, j, x0 = best; C = [cr(i) for i in range(j, j+m)]; flip = sum(t for *_, t in C) * 2 < m
    C = [((h, l, not t) if flip else (l, h, t)) for l, h, t in C]; C = [(l-x0, h-x0, t) for l, h, t in C]
    ends = [(0, 0)] + [c[:2] for c in C] + [(lam, lam)]
    pcs = [((j+k) % m, np.array([[ends[k][0], 0], [ends[k+1][0], 0], [ends[k+1][1], 1], [ends[k][1], 1]])) for k in range(m+1)]
    return dict(j=j, pieces=pcs, creases=C, lam=lam, flip=flip, top=b['z'][j] == m-1, x0=x0)
def pole(poly, n=70):
    """the point farthest from the sides: a place for the number"""
    lo, hi = poly.min(0), poly.max(0); best = (-1, None)
    for x in np.linspace(lo[0], hi[0], n):
        for y in np.linspace(lo[1], hi[1], n):
            d = 1e9
            for a, c in zip(poly, np.roll(poly, -1, 0)):
                e = c - a; l = math.hypot(*e)
                if l > 1e-9: d = min(d, (e[0]*(y-a[1]) - e[1]*(x-a[0]))/l)
            if d > best[0]: best = (d, (x, y))
    return best[1]
def strip(ax, w, ox=0, oy=0, s=1, vertical=False, num=lambda k, i: str(i), lw=1.3, fs=9, frame=True):
    T = (lambda p: np.c_[ox + s*(1-p[:, 1]), oy + s*p[:, 0]]) if vertical else (lambda p: np.c_[ox + s*p[:, 0], oy + s*p[:, 1]])
    ax.add_patch(Polygon(T(np.array([[0, 0], [w['lam'], 0], [w['lam'], 1], [0, 1]])), closed=True, fc=FRONT, ec=INK if frame else 'none', lw=lw*1.2, joinstyle='miter'))
    for l, h, t in w['creases']:
        q = T(np.array([[l, 0], [h, 1]])); ax.plot(*q.T, color=VALLEY if t else MOUNT, lw=lw, ls=(0, (4, 2)) if t else '-', solid_capstyle='butt')
    for k, (i, P) in enumerate(w['pieces']):
        x, y = T(np.array([pole(P)]))[0]; ax.text(x, y, num(k, i), ha='center', va='center', fontsize=fs, color='#333')

def parts(b):
    """for each piece: [(polygon, True if the front is up)]; the piece that was cut has two parts of different colour"""
    w = window(b); out = {}
    for i in range(b['m']): out[i] = [(b['P'][i], (((i if i >= w['j'] else i + b['m']) % 2) == 0) != w['flip'])]
    j = w['j']; X = sum(b['L'][:j]); a = b['V'][j] + (w['x0'] - X)*b['d'][j]; n = np.array([-b['d'][j][1], b['d'][j][0]]); cR, cL = a - n/2, a + n/2; P = b['P'][j]
    out[j] = [(np.array([P[0], cR, cL, P[3]]), ((j + b['m']) % 2 == 0) != w['flip']), (np.array([cR, P[1], P[2], cL]), (j % 2 == 0) != w['flip'])]
    return out

# ---------- folded ----------
def folded(ax, b, below=False, num=True, fs=9, lw=1.0):
    seq = b['order'] if below else b['order'][::-1]            # draw from the far layer to the near one
    M = np.array([-1, 1]) if below else np.array([1, 1])
    polys = [p*M for p in b['P']]; allp = np.vstack(polys); lo, hi = allp.min(0), allp.max(0)
    pt = parts(b)
    for i in seq:
        for p, up in pt[i]: ax.add_patch(Polygon(p*M, closed=True, fc=FRONT if up != below else BACK, ec='#777' if len(pt[i]) > 1 else 'none', lw=.6, ls=(0, (1, 1))))
        ax.add_patch(Polygon(polys[i], closed=True, fc='none', ec=INK, lw=lw, joinstyle='round'))
    if num:                                                     # put the number in the widest visible part of the piece
        n = 260; gx, gy = np.meshgrid(np.linspace(lo[0], hi[0], n), np.linspace(lo[1], hi[1], n)); own = -np.ones((n, n), int)
        for i in seq:
            P = polys[i] if not below else polys[i][::-1]; ins = np.ones((n, n), bool)
            for a, c in zip(P, np.roll(P, -1, 0)): ins &= (c[0]-a[0])*(gy-a[1]) - (c[1]-a[1])*(gx-a[0]) >= 0
            own[ins] = i
        for i in seq:
            d = ndimage.distance_transform_edt(np.pad(own == i, 1))[1:-1, 1:-1]; k = np.unravel_index(d.argmax(), d.shape)
            if d[k] * (hi[0]-lo[0]) / n > .035: ax.text(gx[k], gy[k], str(i), ha='center', va='center', fontsize=fs)
    ax.set_xlim(lo[0]-.03, hi[0]+.03); ax.set_ylim(lo[1]-.03, hi[1]+.03); ax.set_aspect('equal'); ax.axis('off')

# ---------- layers pulled apart ----------
def exploded(ax, b, phi=20, tilt=.36, H=.62, num=True, edge=False, fs=9, alpha=1.0):
    f = math.radians(phi); R = np.array([[math.cos(f), -math.sin(f)], [math.sin(f), math.cos(f)]]); ctr = np.vstack(b['P']).mean(0)
    def pr(p, z): q = (np.atleast_2d(p) - ctr) @ R.T; return np.c_[q[:, 0], q[:, 1]*tilt + np.asarray(z)*H]
    pt = parts(b); m, z = b['m'], b['z']; level = {z[i]: i for i in range(m)}
    for k in range(m):                                          # layer k, then the walls between k and k+1: this is a correct painting order
        i = level[k]; Q = pr(b['P'][i], k)
        for p, up in pt[i]: ax.add_patch(Polygon(pr(p, k), closed=True, fc=FRONT if up else BACK, ec='none', alpha=alpha))
        ax.add_patch(Polygon(Q, closed=True, fc='none', ec=INK, lw=.8, joinstyle='round'))
        if edge:
            for a, c in ((0, 1), (3, 2)): ax.plot(*Q[[a, c]].T, color=MOUNT, lw=2.2, solid_capstyle='round')
        if num: ax.text(Q[:, 0].max()+.05, Q[Q[:, 0].argmax(), 1], str(i), ha='left', va='center', fontsize=fs)
        walls = [j for j in range(m) if min(z[j], z[(j+1) % m]) <= k < max(z[j], z[(j+1) % m])]
        for j in sorted(walls, key=lambda j: -((b['c'][j].mean(0) - ctr) @ R.T)[1]):
            c = b['c'][j]; w = np.vstack([pr(c, k), pr(c, k+1)[::-1]])
            ax.add_patch(Polygon(w, closed=True, fc='#8a8a8a', ec='none', alpha=.17))
            for e in (0, 1): ax.plot(*np.vstack([pr(c[e], k), pr(c[e], k+1)]).T, color=MOUNT if edge else '#555', lw=2.2 if edge else .8, ls='-' if edge else (0, (2, 1.5)), solid_capstyle='round')
    ax.set_aspect('equal'); ax.autoscale_view(); ax.axis('off')

# ---------- the boundary as a knot ----------
def knot_diagram(ax, K, w, colors=MOUNT, lw=2.2, gap=.035):
    """projection of the polygon K along (w0, w1, 1); the lower strand is broken at crossings"""
    A = np.c_[K[:, 0]-w[0]*K[:, 2], K[:, 1]-w[1]*K[:, 2]]; n = len(K); cuts = {i: [] for i in range(n)}; N = 0
    for i in range(n):
        for j in range(i+2, n):
            if i == 0 and j == n-1: continue
            p, q, r, s = A[i], A[(i+1) % n], A[j], A[(j+1) % n]; d, e = q-p, s-r; D = d[0]*e[1]-d[1]*e[0]
            if abs(D) < 1e-14: continue
            t = ((r-p)[0]*e[1]-(r-p)[1]*e[0])/D; u = ((r-p)[0]*d[1]-(r-p)[1]*d[0])/D
            if 0 < t < 1 and 0 < u < 1:
                N += 1; hi = K[i, 2]+t*(K[(i+1) % n, 2]-K[i, 2]); hj = K[j, 2]+u*(K[(j+1) % n, 2]-K[j, 2])
                sn = abs(D)/np.hypot(*d)/np.hypot(*e); (cuts[i] if hi < hj else cuts[j]).append((t if hi < hj else u, gap/max(sn, .25)))
    for i in range(n):
        p, q = A[i], A[(i+1) % n]; l = np.hypot(*(q-p)); a = 0
        for t, g in sorted(cuts[i]): ax.plot(*np.vstack([p+(q-p)*a, p+(q-p)*max(a, t-g/l)]).T, color=colors, lw=lw, solid_capstyle='butt'); a = min(1, t+g/l)
        ax.plot(*np.vstack([p+(q-p)*a, q]).T, color=colors, lw=lw, solid_capstyle='round')
    ax.set_aspect('equal'); ax.axis('off'); return N

def save(fig, name):
    os.makedirs('figures', exist_ok=True)
    fig.savefig(f'figures/{name}.pdf', bbox_inches='tight', pad_inches=.03, metadata={'CreationDate': None}); fig.savefig(f'figures/{name}.png', dpi=170, bbox_inches='tight', pad_inches=.05); plt.close(fig)
def legend(ax, x, y, dx, leg, fs=8.5):
    for k, (c, ls, t) in enumerate(((VALLEY, (0, (4, 2)), leg[0]), (MOUNT, '-', leg[1]), ('#555', (0, (1, 1.5)), leg[2]))):
        ax.plot([x+dx[k], x+dx[k]+.35], [y, y], color=c, ls=ls, lw=1.4); ax.text(x+dx[k]+.42, y, t, va='center', fontsize=fs)
EN = dict(ht='{} half-twists', fo='{} half-twists, folded', i={'THREE': 'instead of 3', 'FIVE': 'instead of 5', 'SEVEN': 'instead of 3√3 ≈ 5.196'}, leg=('valley fold', 'mountain fold', 'shortest published or conjectured'), e1='on the band: {} segments', e2='after {} triangle moves: {} segments', ab=('from above', 'from below'), l=('piece $i$', 'piece $i+1$', 'crease', 'length $w_i$', 'a rounded crease, side view', 'the paper with a rectangle inserted at every crease, and the strip that is kept'))
UK = dict(ht='{} півобертів', fo='складена, {} півобертів', i={'THREE': 'замість 3', 'FIVE': 'замість 5', 'SEVEN': 'замість 3√3 ≈ 5,196'}, leg=('згин на себе', 'згин від себе', 'найкоротша досі'), e1='на стрічці: {} відрізків', e2='після {} рухів: {} відрізків', ab=('згори', 'знизу'), l=('шматок $i$', 'шматок $i+1$', 'згин', 'довжина $w_i$', 'заокруглений згин збоку', 'папір із прямокутником на кожному згині та смужка, яку лишаємо'))
def figures(T=EN, suf=''):
    B = {k: load('bands.json', k) for k in NAMES}; w3 = lambda s: s.replace('3 півобертів', '3 півоберти')
    # 1. strips and folded bands
    fig = plt.figure(figsize=(6.6, 5.9)); ax = fig.add_axes([0, .42, 1, .58])
    for r, k in enumerate(NAMES):
        b, w = B[k], window(B[k]); y = -1.45*r; ax.add_patch(Polygon([[0, y], [KNOWN[k], y], [KNOWN[k], y+1], [0, y+1]], closed=True, fc='none', ec='#555', ls=(0, (1, 1.5)), lw=1.3))
        strip(ax, w, oy=y, fs=8.5); ax.text(-.12, y+.5, w3(T['ht'].format(b['n'])), ha='right', va='center')
        ax.text(max(KNOWN[k], b['lam'])+.12, y+.5, (f"λ = {b['lam']:.4f}" if T is EN else f"λ = {b['lam']:.4f}".replace('.', ','))+'\n'+T['i'][k], va='center', fontsize=8.5)
    legend(ax, .2, -3.25, (0, 1.4, 3.0) if T is EN else (0, 1.75, 3.5), T['leg']); ax.set_xlim(-1.4, 6.9); ax.set_ylim(-3.45, 1.08); ax.set_aspect('equal'); ax.axis('off')
    for r, k in enumerate(NAMES):
        a = fig.add_axes([.03+.33*r, .0, .28, .37]); folded(a, B[k], num=False); a.set_title(w3(T['fo'].format(B[k]['n'])), fontsize=9, pad=3)
    save(fig, 'fig1_strips'+suf)
    # 2. from above and from below
    for k in NAMES:
        fig, a = plt.subplots(1, 2, figsize=(6.0, 2.9)); folded(a[0], B[k]); folded(a[1], B[k], below=True); a[0].set_title(T['ab'][0], fontsize=9); a[1].set_title(T['ab'][1], fontsize=9); save(fig, f'fig2_folded_{k.lower()}'+suf)
    # 3. layers pulled apart
    fig, a = plt.subplots(1, 3, figsize=(6.8, 4.3))
    for x, k in zip(a, NAMES): exploded(x, B[k], H=.52 if k == 'THREE' else .42 if k == 'FIVE' else .36, fs=8); x.set_title(w3(T['ht'].format(B[k]['n'])), fontsize=9)
    save(fig, 'fig3_layers'+suf)
    # 4. the boundary: on the band, and simplified by exact triangle moves
    import json, simplify_edge as se, verify as v
    E = json.load(open('figures/edge_three.json')); K = se.edge('THREE'); n0 = len(K)
    for k in E['moves']: v.need(v.triangle_free(K, k), 'forbidden move'); del K[k]
    G = np.array([[float(x) for x in p] for p in K])*[1, 1, E['H']] @ np.array(E['view']).T
    fig, a = plt.subplots(1, 2, figsize=(6.0, 3.1)); exploded(a[0], B['THREE'], H=.5, edge=True, num=False, alpha=.75); a[0].set_title(T['e1'].format(n0), fontsize=9)
    n = knot_diagram(a[1], G, (0, 0), gap=.06); a[1].set_title(T['e2'].format(len(E['moves']), len(K)), fontsize=9); assert n == 3; save(fig, 'fig4_edge'+suf)
    # 5. for the lemma: profile of a fold and the unfolding with inserted rectangles
    u = np.linspace(0, 1, 2001); k = np.where((u > 0) & (u < 1), np.exp(-1/np.clip(u*(1-u), 1e-9, None)), 0); cum = lambda f: np.r_[0, np.cumsum((f[1:]+f[:-1])/2)]*(u[1]-u[0])
    th = cum(k); th *= math.pi/th[-1]; px, py = cum(np.cos(th)), cum(np.sin(th))
    fig = plt.figure(figsize=(6.6, 2.5)); ax = fig.add_axes([0, .05, .27, .85])
    ax.plot([-.75, 0], [0, 0], color=VALLEY, lw=2); ax.plot([-.75, 0], [py[-1]]*2, color=VALLEY, lw=2); ax.plot(px, py, color=MOUNT, lw=2); ax.plot([0, 0], [0, py[-1]], color='#555', ls=(0, (2, 1.5)), lw=1)
    ax.text(-.4, -.035, T['l'][0], ha='center', va='top', fontsize=8); ax.text(-.4, py[-1]+.03, T['l'][1], ha='center', va='bottom', fontsize=8); ax.text(-.03, py[-1]/2, T['l'][2], ha='right', va='center', fontsize=8); ax.text(px.max()+.03, py[-1]/2, T['l'][3], va='center', fontsize=8)
    ax.set_xlim(-.8, .85); ax.set_ylim(-.16, py[-1]+.16); ax.set_aspect('equal'); ax.axis('off'); ax.set_title(T['l'][4], fontsize=9)
    ax = fig.add_axes([.30, .05, .70, .85]); b = B['THREE']; m, lam = b['m'], b['lam']; w0 = .30; wd = [w0*abs(b['z'][(i+1) % m]-b['z'][i])/4 for i in range(m)]
    cr = [(b['strip'][-1][1]-lam, b['strip'][-1][0]-lam)] + b['strip']; t = np.zeros(2); W = sum(wd)
    for i in range(m):
        (l0, h0), (l1, h1) = cr[i], cr[i+1]; Tz = np.array([[l0, -.5], [l1, -.5], [h1, .5], [h0, .5]]) + t; ax.add_patch(Polygon(Tz, closed=True, fc=FRONT, ec=INK, lw=.8)); x, y = pole(Tz); ax.text(x, y, str(i), ha='center', va='center', fontsize=8.5)
        nu = np.array([1., -(h1-l1)]); nu /= np.hypot(*nu); R = np.array([[l1, -.5], [h1, .5]]) + t; t = t + wd[i]*nu; ax.add_patch(Polygon(np.vstack([R, (np.array([[h1, .5], [l1, -.5]]) + t)]), closed=True, fc='#e6b0a8', ec=INK, lw=.8))
    y0 = t[1]/2; q = .5 - max(abs(t[1]), .085); xs = np.array([-.05, lam + t[0] + .05])
    for s_ in (1, -1): ax.plot(xs, [y0 + s_*q]*2, color=VALLEY, lw=1.3, ls=(0, (4, 2)))
    ax.autoscale_view(); ax.set_aspect('equal'); ax.axis('off'); ax.set_title(T['l'][5], fontsize=9); save(fig, 'fig5_lemma'+suf)
if __name__ == '__main__':
    if sys.argv[1] == 'fig': figures(); figures(UK, '_uk')
    else: import templates; templates.main()
