"""Figure for the Ukrainian explanation: how the band with 3 half-twists is folded step by step (coordinates from bands_paper.json, as in the template)."""
import sys, os, math, numpy as np
import draw as D
from draw import plt, Polygon, ndimage, FRONT, BACK, VALLEY, MOUNT, INK, window
from geometry import load
b = load('bands_paper.json', 'THREE'); w = window(b); P = [p for _, p in w['pieces']]; C = w['creases']; B = 2                      # the base is piece 3
def refl(c):
    a, q = np.array([c[0], 0.]), np.array([c[1], 1.]); u = (q-a)/np.linalg.norm(q-a); R = 2*np.outer(u, u)-np.eye(2); return R, a-R@a
def state(done):
    M = {B: (np.eye(2), np.zeros(2), 1)}
    for j in list(range(B+1, 6))+list(range(B-1, -1, -1)):
        k, src = (j-1, j-1) if j > B else (j, j+1); A, t, s = M[src]
        if k in done: R, r = refl(C[k]); A, t, s = A@R, A@r+t, -s
        M[j] = (A, t, s)
    return {j: (P[j]@M[j][0].T+M[j][1], M[j][2] > 0) for j in M}, {k: np.array([[C[k][0], 0], [C[k][1], 1]])@M[k][0].T+M[k][1] for k in range(5)}
STEPS = [([], [0, 1, 2, 3, 4, 5], 'Рівна смужка з лініями згину'), ([1], [2, 3, 4, 5, 0, 1], 'Крок 1: №2 лягає на №3'), ([1, 3], [2, 3, 1, 0, 4, 5], 'Крок 2: №5 лягає на №4'),
         ([1, 3, 2], [2, 1, 0, 5, 4, 3], 'Крок 3: №4 разом із №5 — на №2 і №3'), ([1, 3, 2, 0, 4], [2, 1, 4, 3, 0, 5], 'Крок 4: №1 і №6 — на самий верх, склеїти')]
def draw(ax, done, order, title):
    S, L = state(done); pts = np.vstack([S[j][0] for j in S]); lo, hi = pts.min(0), pts.max(0)
    for z, j in enumerate(order):                                 # outline only where the paper ends or is folded
        q = S[j][0]; ax.add_patch(Polygon(q, closed=True, fc=FRONT if S[j][1] else BACK, ec='none', zorder=2*z))
        for e, (i0, i1) in enumerate(((0, 1), (1, 2), (2, 3), (3, 0))):
            if (e == 1 and j < 5 and j not in done) or (e == 3 and j > 0 and j-1 not in done): continue
            ax.plot(*q[[i0, i1]].T, color=INK, lw=1.1, solid_capstyle='round', zorder=2*z+.5)
    top = {j: z for z, j in enumerate(order)}
    for k in range(5):
        if k not in done: ax.plot(*L[k].T, color=VALLEY if C[k][2] else MOUNT, ls=(0, (4, 2)) if C[k][2] else '-', lw=1.4, zorder=2*max(top[k], top[k+1])+1)
    n = 300; gx, gy = np.meshgrid(np.linspace(lo[0], hi[0], n), np.linspace(lo[1], hi[1], n)); own = -np.ones((n, n), int)
    for j in order:
        q = S[j][0] if S[j][1] else S[j][0][::-1]; ins = np.ones((n, n), bool)
        for a, c in zip(q, np.roll(q, -1, 0)): ins &= (c[0]-a[0])*(gy-a[1])-(c[1]-a[1])*(gx-a[0]) >= -1e-9
        own[ins] = j
    for j in order:
        d = ndimage.distance_transform_edt(np.pad(own == j, 1), sampling=((hi[1]-lo[1])/n, (hi[0]-lo[0])/n))[1:-1, 1:-1]; i = np.unravel_index(d.argmax(), d.shape)
        if d[i] > .05: ax.text(gx[i], gy[i], str(j+1), ha='center', va='center', fontsize=10, zorder=99)
    ax.set_xlim(lo[0]-.04, hi[0]+.04); ax.set_ylim(lo[1]-.04, hi[1]+.04); ax.set_aspect('equal'); ax.axis('off'); ax.set_title(title, fontsize=9.5, pad=5); return hi-lo
sizes = [np.ptp(np.vstack([q for q, _ in state(d)[0].values()]), 0)+.08 for d, _, _ in STEPS]
W, u = 6.6, 1.22; rows = [[0], [1, 2], [3, 4]]; hs = [max(sizes[i][1] for i in r)*u+.42 for r in rows]; H = sum(hs); fig = plt.figure(figsize=(W, H)); y = H
for r, h in zip(rows, hs):
    y -= h; cw = W/len(r)
    for c, i in enumerate(r):
        sw, sh = sizes[i]*u; a = fig.add_axes([(c*cw+(cw-sw)/2)/W, (y+.06+(h-.42-sh)/2)/H, sw/W, sh/H]); draw(a, *STEPS[i])
D.save(fig, 'fig6_stages_uk')
