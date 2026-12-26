"""Figures of the paper, drawn from the verified data (polybands.json).   python draw.py [en|uk]   needs numpy, scipy, matplotlib"""
import sys, os, json, math
from fractions import Fraction as Q
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import ndimage
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D); import verify_bands as vb
plt.rcParams.update({'pdf.fonttype': 42, 'font.size': 9, 'font.family': 'DejaVu Sans'})
FRONT, BACK, INK, VALLEY, MOUNT = (.80, .885, .955), (.985, .875, .765), (.1, .1, .1), '#0b5394', '#a61c00'; UK = len(sys.argv) > 1 and sys.argv[1] == 'uk'
T = (lambda en, uk: uk) if UK else (lambda en, uk: en); num = lambda x, k=4: (f'{x:.{k}f}'.replace('.', ',') if UK else f'{x:.{k}f}'); OUT = os.path.join(D, 'figures'+('_uk' if UK else '')); os.makedirs(OUT, exist_ok=True)
def load(b):
    parts, lam = vb.build(b['t'], b['flip'], b['L'], b['cuts'], b['h']); d = np.array([[float(x) for x in vb.direction(Q(t), f)] for t, f in zip(b['t'], b['flip'])]); L = np.array([float(Q(a)) for a in b['L']]); q = np.array([[[float(c) for c in p] for p in q] for _, q in parts]); own = np.array([i for i, _ in parts]); f = []
    for p in q: n = np.cross(p[1]-p[0], p[2]-p[0]); f.append((p[0][2]+(n[0]*p[0][0]+n[1]*p[0][1])/n[2], -n[0]/n[2], -n[1]/n[2]))
    # slivers are nearly vertical: recompute from the longest triangle
    for j, p in enumerate(q):
        A = np.c_[np.ones(4), p[:, :2]]; f[j] = np.linalg.lstsq(A, p[:, 2], rcond=None)[0]
    V = np.vstack([[0, 0], np.cumsum(d*L[:, None], 0)]); return dict(q=q, own=own, f=np.array(f), d=d, L=L, V=V, lam=float(lam), n=b.get('n', 8), m=len(L))
def owners(g, below, n):
    q, f, own = g['q'], g['f'], g['own']; A = q[:, :, :2].reshape(-1, 2); lo, hi = A.min(0)-.02, A.max(0)+.02; s = (hi-lo).max()/n; X, Y = np.meshgrid(np.arange(lo[0], hi[0], s), np.arange(lo[1], hi[1], s)); best = np.full(X.shape, -np.inf); who = -np.ones(X.shape, int); sx = -1 if below else 1
    for j in range(len(q)):
        ins = np.ones(X.shape, bool); P = q[j][:, :2]; o = 1 if sum(vb.det(P[k], P[(k+1) % 4]) for k in range(4)) > 0 else -1
        for a, c in zip(P, np.roll(P, -1, 0)): ins &= o*((c[0]-a[0])*(Y-a[1])-(c[1]-a[1])*(X-a[0])) >= -1e-9
        h = np.clip(f[j][0]+f[j][1]*X+f[j][2]*Y, q[j][:, 2].min(), q[j][:, 2].max())*sx; u = ins & (h > best); best[u] = h[u]; who[u] = own[j]
    return X, Y, who, s
def folded(ax, g, below=False, n=1100, fs=7, seam=True, nums=True):
    X, Y, who, s = owners(g, below, n); m = g['m']; face = who % 2
    if m % 2: V, d, L = g['V'], g['d'], g['L']; z = who == 0; face = np.where(z, np.where((X-V[0][0])*d[0][0]+(Y-V[0][1])*d[0][1] > L[0]/2, 0, 1), face)
    img = np.ones(X.shape+(3,)); on = who >= 0; fr = (face == 0) != below; img[on & fr] = FRONT; img[on & ~fr] = BACK; e = np.zeros(X.shape, bool); e[:, 1:] |= who[:, 1:] != who[:, :-1]; e[1:] |= who[1:] != who[:-1]; img[ndimage.binary_dilation(e, iterations=1)] = INK
    if below: img = img[:, ::-1]
    ax.imshow(img, origin='lower', interpolation='antialiased', extent=(0, X.shape[1]*s, 0, X.shape[0]*s))
    if nums:
        for i in range(m):
            Z = ndimage.distance_transform_edt(np.pad(who == i, 1))[1:-1, 1:-1]; k = np.unravel_index(Z.argmax(), Z.shape)
            if Z[k]*s > .035: ax.text((X.shape[1]-k[1] if below else k[1])*s, k[0]*s, str(i), ha='center', va='center', fontsize=fs)
    ax.axis('off'); return X.shape[1]*s, X.shape[0]*s
def strip(ax, g, cuts=None, lw=.9, x0=0, y0=0):
    m, L, d, q, own = (g[k] for k in ('m', 'L', 'd', 'q', 'own')); lam = L.sum(); X = np.r_[0, np.cumsum(L)]; box = ax.add_patch(plt.Rectangle((x0, y0), lam, 1, fc=FRONT, ec=INK, lw=1)); last = [max(j for j in range(len(own)) if own[j] == i) for i in range(m)]; sh = L[0]/2
    for i in range(m):
        th = math.atan2(d[i][0]*d[(i+1) % m][1]-d[i][1]*d[(i+1) % m][0], d[i]@d[(i+1) % m]); k = .5/math.tan(th/2) if abs(abs(th)-math.pi) > 1e-12 else 0.; s = (-1)**i; j = last[i]; J = (j+1) % len(own); f = g['f']; c = q[J][:, :2].mean(0)*.5+(q[j][1][:2]+q[j][2][:2])/4; v = lambda z: f[z][0]+f[z][1]*c[0]+f[z][2]*c[1]; up = (v(J) > v(j)) == (i % 2 == 0); x = X[i+1]-sh; a, b = x-s*k, x+s*k
        for r in (-1, 0, 1):
            fl = r and m % 2; u = up != bool(fl); y = [1, 0] if fl else [0, 1]; ln, = ax.plot([x0+a+r*lam, x0+b+r*lam], [y0+y[0], y0+y[1]], color=VALLEY if u else MOUNT, ls=(0, (4, 2)) if u else '-', lw=lw); ln.set_clip_path(box)
def save(fig, name): fig.savefig(os.path.join(OUT, name+'.pdf'), dpi=300, bbox_inches='tight', pad_inches=.02); fig.savefig(os.path.join(OUT, name+'.png'), dpi=130, bbox_inches='tight', facecolor='white'); plt.close(fig)
BANDS = {b['n']: b for b in json.load(open(os.path.join(D, 'polybands.json')))}
def turned(g):
    """the same band, turned so that its longest extent is horizontal"""
    P = g['q'][:, :, :2].reshape(-1, 2); w = min(np.linspace(0, math.pi, 91)[:-1], key=lambda a: np.ptp(P@[-math.sin(a), math.cos(a)])) if g['n'] != 8 else 0.; R = np.array([[math.cos(w), -math.sin(w)], [math.sin(w), math.cos(w)]]); h = dict(g); h['q'] = g['q'].copy(); h['q'][:, :, :2] = g['q'][:, :, :2]@R; h['d'] = g['d']@R; h['V'] = g['V']@R; h['f'] = np.c_[g['f'][:, 0], g['f'][:, 1:]@R]; return h
def fig_all():
    fig, axs = plt.subplots(3, 3, figsize=(7.4, 5.6)); lab = {8: '4', 10: '2+2√2'}
    for ax, n in zip(axs.flat, range(3, 12)):
        g = turned(load(BANDS[n])); w, h = folded(ax, g); ax.set_xlim(w/2-1.27, w/2+1.27); ax.set_ylim(h/2-.78, h/2+.78); ax.set_title(f'n = {n},  λ = {num(math.ceil(g["lam"]*1e4)/1e4)}'+(f' → {lab[n]}' if n in lab else ''), fontsize=9)
    fig.subplots_adjust(wspace=.02, hspace=.12); save(fig, 'fig1_all')
def fig_strips():
    fig, ax = plt.subplots(figsize=(7.4, 6.6)); y = 0
    for k, n in enumerate(range(3, 12)): g = load(BANDS[n]); c = k//5; x = 0 if k < 5 else 5.05; yy = -(k % 5)*1.45; strip(ax, g, x0=x, y0=yy, lw=.8); ax.text(x-.1, yy+.5, str(n), ha='right', va='center', fontsize=9)
    ax.set_xlim(-.5, 10.4); ax.set_ylim(-5.95, 1.1); ax.set_aspect('equal'); ax.axis('off'); save(fig, 'fig2_strips')
def render(ax, g, az=-62, el=28, zs=.32, n=900):
    """small z-buffer renderer for the polygonal band"""
    q = g['q'].copy(); c = q.reshape(-1, 3).mean(0); q = (q-[c[0], c[1], 0])*[1, 1, zs]; a, e = math.radians(az), math.radians(el); R = np.array([[math.cos(a), math.sin(a), 0], [-math.sin(a)*math.sin(e), math.cos(a)*math.sin(e), math.cos(e)], [math.sin(a)*math.cos(e), -math.cos(a)*math.cos(e), math.sin(e)]]); P = q@R.T; lo, hi = P.reshape(-1, 3).min(0)-.02, P.reshape(-1, 3).max(0)+.02; s = (hi-lo)[:2].max()/n; X, Y = np.meshgrid(np.arange(lo[0], hi[0], s), np.arange(lo[1], hi[1], s)); Zb = np.full(X.shape, -np.inf); who = -np.ones(X.shape, int); img = np.ones(X.shape+(3,)); light = np.array([.25, .5, .83])
    for j in range(len(P)):
        nn = np.cross(q[j][1]-q[j][0], q[j][2]-q[j][0]); nn = nn/np.linalg.norm(nn); nv = np.cross(P[j][1]-P[j][0], P[j][2]-P[j][0]); col = np.array(FRONT if (nv[2] > 0) == (g['own'][j] % 2 == 0) else BACK)*(.72+.28*abs(nn@light))
        for tri in ((0, 1, 2), (0, 2, 3)):
            A = P[j][list(tri)]; den = (A[1][0]-A[0][0])*(A[2][1]-A[0][1])-(A[1][1]-A[0][1])*(A[2][0]-A[0][0])
            if abs(den) < 1e-14: continue
            u = ((X-A[0][0])*(A[2][1]-A[0][1])-(Y-A[0][1])*(A[2][0]-A[0][0]))/den; v = ((A[1][0]-A[0][0])*(Y-A[0][1])-(A[1][1]-A[0][1])*(X-A[0][0]))/den; z = A[0][2]+u*(A[1][2]-A[0][2])+v*(A[2][2]-A[0][2]); k = (u >= -1e-9) & (v >= -1e-9) & (u+v <= 1+1e-9) & (z > Zb); Zb[k] = z[k]; who[k] = j; img[k] = col
    e = np.zeros(X.shape, bool); e[:, 1:] |= who[:, 1:] != who[:, :-1]; e[1:] |= who[1:] != who[:-1]; img[ndimage.binary_dilation(e)] = INK; ax.imshow(img, origin='lower', interpolation='antialiased'); ax.axis('off')
def fig_eight():
    sys.path.insert(0, os.path.join(D, '..', 'stage3')); b = json.load(open(os.path.join(D, 'eight_picture.json'))); g = load(b); fig = plt.figure(figsize=(7.4, 4.5)); gs = fig.add_gridspec(2, 3, height_ratios=(1, 2.1), width_ratios=(1, 1, 1.45), hspace=.12, wspace=.05); a = fig.add_subplot(gs[0, :]); strip(a, g, lw=1.1); X = np.r_[0, np.cumsum(g['L'])]
    for i in range(8):                                             # cuts, dotted
        for r, l in b['cuts'][i]: s = (-1)**i; x = X[i]-g['L'][0]/2; y = [0, 1] if s > 0 else [1, 0]; a.plot([x+float(Q(r)), x+float(Q(l))], y, color='#666', lw=.6, ls=':')
    a.set_xlim(-.02, g['lam']+.02); a.set_ylim(-.03, 1.03); a.set_aspect('equal'); a.axis('off')
    for k, (below, t) in enumerate(((False, T('from above', 'згори')), (True, T('from below', 'знизу')))): a = fig.add_subplot(gs[1, k]); folded(a, g, below, fs=9); a.set_title(t, fontsize=9)
    a = fig.add_subplot(gs[1, 2]); render(a, g); a.set_title(T('the band in space, heights exaggerated', 'стрічка в просторі, висоти збільшено'), fontsize=9); save(fig, 'fig3_eight')
def fig_lemma():
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.3), gridspec_kw=dict(width_ratios=(1, 1.35))); a = axs[0]; ps = math.radians(38); r = np.array([[math.cos(ps/2), math.sin(ps/2)], [math.cos(ps/2), -math.sin(ps/2)]])
    for v in r: a.plot([0, 2.6*v[0]], [0, 2.6*v[1]], color='#999', lw=1); a.plot([1.2*v[0], 2.6*v[0]], [1.2*v[1], 2.6*v[1]], color=VALLEY, lw=2)
    u = np.linspace(0, 1, 400)[1:-1]; k = np.exp(-1/(u*(1-u))); th = np.cumsum(k)/k.sum()*(math.pi-ps); hd = math.pi+ps/2-th; dx, dy = np.cos(math.pi+ps/2+0*th+th), np.sin(math.pi+ps/2+0*th+th); x, y = np.cumsum(np.cos(math.pi+ps/2+th)), np.cumsum(np.sin(math.pi+ps/2+th)); sc = 2.4*math.sin(ps/2)/(y[0]-y[-1]); a.plot(1.2*r[0][0]+x*sc, 1.2*r[0][1]+y*sc-0*sc, color=VALLEY, lw=2)
    a.text(-.12, 0, '$O$', ha='right', va='center'); a.text(1.02, 0, '$C_w$', ha='left', va='center', color=VALLEY); a.text(2.1, .95, T('$\\hat Q_j$', '$\\hat Q_j$')); a.text(2.1, -1.05, '$\\hat Q_{j+1}$'); a.set_aspect('equal'); a.axis('off'); a.set_xlim(-.4, 2.8); a.set_ylim(-1.15, 1.15)
    a = axs[1]; z = [0, 1, 2, 3]; a.plot([.55, 4.4], [3, 3], color=VALLEY, lw=2); a.plot([.55, 1.05], [3, 0], color=MOUNT, lw=2); a.plot([1.05, 4.4], [0, 0], color=VALLEY, lw=2); a.plot([1.45, 4.4], [2, 2], color='#888', lw=2); a.plot([1.9, 4.4], [1, 1], color='#888', lw=2); a.plot([1.05]*2, [0, -.45], color='#666', lw=.7, ls=':'); a.plot([.55]*2, [3, -.45], color='#666', lw=.7, ls=':'); a.annotate('', (1.05, -.35), (.55, -.35), arrowprops=dict(arrowstyle='<->', lw=.7)); a.text(.8, -.75, '$\\delta$', ha='center')
    a.text(4.5, 3, '$P_i$', va='center'); a.text(4.5, 0, '$P_{i+1}$', va='center'); a.text(4.5, 1.5, T('layers in between', 'шари між ними'), va='center', color='#555', fontsize=8); a.text(.42, 1.6, T('ramp', 'пандус'), ha='right', color=MOUNT, fontsize=8); a.set_xlim(-.4, 6); a.set_ylim(-1, 3.3); a.axis('off'); save(fig, 'fig4_lemma')
def fig_bounds():
    known = {3: 3, 4: 4, 5: 5, 6: 4, 7: 27**.5, 8: 5.3757, 9: 27**.5, 10: 5.3757, 11: 27**.5}; first = {3: 2.9253, 5: 3.6883, 7: 4.7175}; new = {n: load(BANDS[n])['lam'] for n in known}; new[8] = 4; new[10] = 2+8**.5; fig, a = plt.subplots(figsize=(5.6, 2.9))
    for n in known: a.plot([n, n], [new[n], known[n]], color='#ccc', lw=1.2, zorder=1)
    a.scatter(list(known), list(known.values()), s=62, facecolors='white', edgecolors='#444', zorder=3, label=T('known before', 'відомо раніше')); a.scatter(list(first), list(first.values()), s=26, marker='D', facecolors='white', edgecolors=VALLEY, zorder=3, label=T('first paper [Y]', 'перша стаття [Y]')); a.scatter(list(new), list(new.values()), s=34, color=MOUNT, zorder=4, label=T('this paper', 'ця стаття'))
    a.set_xlabel(T('number n of half-twists', 'кількість півобертів n')); a.set_ylabel(T('upper bound for λₙ', 'верхня межа для λₙ')); a.set_xticks(range(3, 12)); a.set_ylim(2.5, 5.7); a.spines[['top', 'right']].set_visible(False); a.legend(frameon=False, fontsize=8, loc='lower right'); save(fig, 'fig5_bounds')
if __name__ == '__main__':
    for f in (fig_all, fig_strips, fig_eight, fig_lemma, fig_bounds): f(); print(f.__name__, flush=True)
