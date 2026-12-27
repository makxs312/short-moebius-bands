"""Figures of the article, in English (figures/*.pdf) and Ukrainian (figures/*_uk.pdf).   python paper/draw.py      Needs matplotlib."""
import os, sys
sys.dont_write_bytecode = True
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np
from matplotlib.patches import Ellipse, Polygon, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__)); A, B, C, INK, GREY = '#1F6FB4', '#D29A00', '#B0413E', '#222222', '#777777'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'pdf.fonttype': 42, 'savefig.bbox': 'tight', 'savefig.pad_inches': .04})
TXT = {'en': dict(ringA='ring A', ringB='ring B', bandC='band C', layers='layer', secx='section x = 1/2', secy='section y = 1/2', height='height', length='length', glue='the ends are glued', H='hull', pq='bend, length ≥ 1', X='short ring X', sides=('side $s_1$', 'side $s_2$', 'side $s_3$')),
       'uk': dict(ringA='кільце A', ringB='кільце B', bandC='стрічка C', layers='шар', secx='переріз x = 1/2', secy='переріз y = 1/2', height='висота', length='довжина', glue='кінці склеїти', H='оболонка', pq='відрізок, довжина ≥ 1', X='коротке кільце X', sides=('сторона $s_1$', 'сторона $s_2$', 'сторона $s_3$'))}
SEQ = [0, 2, 7, 5, 3, 8]; TOP = {0: 1, 2: 1, 7: 1, 5: 1, 3: 2, 8: 2}; LOW = {0: 3, 8: 3, 2: 2, 7: 2, 5: 1, 3: 1}


def save(fig, name, lang): fig.savefig(os.path.join(HERE, 'figures', name + ('' if lang == 'en' else '_uk') + '.pdf')); fig.savefig(os.path.join(HERE, 'figures', name + ('' if lang == 'en' else '_uk') + '.png'), dpi=170); plt.close(fig)


def bow(ax, x, z0, z1, s, w, col, lw): t = np.linspace(-np.pi / 2, np.pi / 2, 60); ax.plot(x + s * w * np.cos(t), (z0 + z1) / 2 + abs(z1 - z0) / 2 * np.sin(t), color=col, lw=lw, solid_capstyle='butt', zorder=3)


def sections(L):
    T = TXT[L]; fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.7), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=.12)); e = .075
    for ax in (a, b): ax.set_axis_off(); ax.set_ylim(-.9, 10.1)
    for lo, hi, col, n in ((6, 9, A, 'ringA'), (1, 4, B, 'ringB')):
        a.add_patch(Rectangle((0, lo), 1, hi - lo, color=col, alpha=.10, lw=0)); a.plot([0, 1], [lo, lo], color=col, lw=4.5, solid_capstyle='butt'); a.plot([0, 1], [hi, hi], color=col, lw=4.5, solid_capstyle='butt'); a.text(.5, (lo + hi) / 2 + (.0 if lo == 1 else .02), T[n], ha='center', va='center', color=col, fontsize=9.5, zorder=6, bbox=dict(fc='white', ec='none', pad=.8, alpha=.85))
    for k, z in enumerate(SEQ): a.plot([-LOW[z] * e, 1 + TOP[z] * e], [z, z], color=C, lw=2.6, zorder=3); n = SEQ[(k + 1) % 6]; bow(a, 1 + TOP[z] * e if k % 2 == 0 else -LOW[z] * e, z, n, 1 if k % 2 == 0 else -1, .035 + .022 * abs(n - z), C, 2.6)
    for z in SEQ: a.text(.13, z + .13, str(z), color=C, fontsize=8, va='bottom', ha='center')
    for z, col in ((1, B), (4, B), (6, A), (9, A)): a.text(.87, z + .17, str(z), color=col, fontsize=8, va='bottom', ha='center')
    a.text(.5, -.75, T['secx'], ha='center', color=GREY); a.set_xlim(-.62, 1.55)
    for lo, hi, col in ((6, 9, A), (1, 4, B)):
        for z in (lo, hi): b.plot([-e, 1 + e], [z, z], color=col, lw=2.6)
        bow(b, 1 + e, lo, hi, 1, .1, col, 2.6); bow(b, -e, lo, hi, -1, .1, col, 2.6)
    for z in SEQ: b.plot([0, 1], [z, z], color=C, lw=4.5, solid_capstyle='butt'); b.text(1.03, z, str(z), color=C, fontsize=8, va='center') if z in (0, 5) else b.text(.5, z + .17, str(z), color=C, fontsize=8, va='bottom', ha='center')
    b.text(.5, -.75, T['secy'], ha='center', color=GREY); b.set_xlim(-.35, 1.35); save(fig, 'fig1_sections', L)


def strips(L):
    T = TXT[L]; fig, ax = plt.subplots(figsize=(7.4, 2.75)); ax.set_axis_off(); ax.set_aspect('equal'); t = .06; x = 0
    for k, z in enumerate(SEQ):
        w = 1 + (TOP[z] + LOW[z]) * t; ax.add_patch(Rectangle((x, 0), w, 1, fc=C, alpha=.22 if k % 2 == 0 else .32, lw=0)); ax.text(x + w / 2, .5, f"{T['layers']} {z}", ha='center', va='center')
        if k: ax.plot([x, x], [0, 1], color=C, lw=1.6, ls=(0, (4, 2.4)))
        x += w
    ax.add_patch(Rectangle((0, 0), x, 1, fill=False, ec=C, lw=1.2)); ax.text(x + .1, .5, f"{T['bandC']}\n6 + 20t", va='center', color=C)
    for x0, z, col, n in ((0, (6, 9), A, 'ringA'), (3.7, (1, 4), B, 'ringB')):
        w = 1 + 2 * t
        for i in (0, 1): ax.add_patch(Rectangle((x0 + i * w, 1.35), w, 1, fc=col, alpha=.22 + .1 * i, lw=0)); ax.text(x0 + (i + .5) * w, 1.85, f"{T['layers']} {z[i]}", ha='center', va='center')
        ax.plot([x0 + w] * 2, [1.35, 2.35], color=col, lw=1.6, ls=(0, (4, 2.4))); ax.add_patch(Rectangle((x0, 1.35), 2 * w, 1, fill=False, ec=col, lw=1.2)); ax.text(x0 + 2 * w + .1, 1.85, f"{T[n]}\n2 + 4t", va='center', color=col)
    ax.set_xlim(-.05, x + 1.2); ax.set_ylim(-.05, 2.4); save(fig, 'fig2_strips', L)


def space(L):
    T = TXT[L]; fig, ax = plt.subplots(figsize=(4.6, 5.0)); ax.set_axis_off(); ax.set_aspect('equal'); t = .09; r = .05; Q = []; P = lambda x, y, z: (x * .95 + .42 * y, -.25 * x + .36 * y + .31 * z)
    def flat(x0, x1, y0, y1, z, col): Q.append((z, [(x0, y0, z), (x1, y0, z), (x1, y1, z), (x0, y1, z)], col, 1))
    def ramp(f, z0, z1, col):
        s = np.linspace(0, 1, 2 * abs(z1 - z0) + 1)
        for u, v in zip(s, s[1:]): a, b = f(u), f(v); za, zb = z0 + u * (z1 - z0), z0 + v * (z1 - z0); Q.append(((za + zb) / 2, [(*a[0], za), (*a[1], za), (*b[1], zb), (*b[0], zb)], col, 0))
    for k, z in enumerate(SEQ):
        y0, y1 = -LOW[z] * t, 1 + TOP[z] * t; o = SEQ[k - 1]; s = y0 if k % 2 == 0 else y1; d = r if k % 2 == 0 else -r; flat(0, 1, y0 + (r if d > 0 else 0), y1 - (r if d < 0 else 0), z, C); ramp(lambda u, s=s, d=d: ((0, s + u * d), (1, s + u * d)), o, z, C)
    for lo, hi, col in ((6, 9, A), (1, 4, B)):
        flat(-t, 1 + t - r, 0, 1, lo, col); flat(-t + r, 1 + t, 0, 1, hi, col); ramp(lambda u: ((1 + t - u * r, 0), (1 + t - u * r, 1)), hi, lo, col); ramp(lambda u: ((-t + u * r, 0), (-t + u * r, 1)), lo, hi, col)
    for z, q, col, f in sorted(Q, key=lambda q: q[0]): ax.add_patch(Polygon([P(*p) for p in q], closed=True, fc=col, ec='white' if f else 'none', lw=.8 if f else 0, alpha=.96 if f else .20))
    for z in (0, 2, 3, 5, 7, 8): x, y = P(1.0, 1.0, z); ax.text(x + .16, y - .02, str(z), color=C, fontsize=8.5, ha='left', va='center')
    for z, col in ((1, B), (4, B), (6, A), (9, A)): x, y = P(1.0, 1.0, z); ax.text(x + .3, y - .02, str(z), color=col, fontsize=8.5, ha='left', va='center')
    ax.autoscale_view(); x0, y0 = P(-t, 0, 7.5); ax.text(x0 - .1, y0, T['ringA'], color=A, ha='right', va='center'); x0, y0 = P(-t, 0, 2.5); ax.text(x0 - .1, y0, T['ringB'], color=B, ha='right', va='center'); x0, y0 = P(0, 0, 0); ax.text(x0 - .12, y0, T['bandC'], color=C, ha='right', va='center'); ax.set_xlim(-.75, 1.95); save(fig, 'fig3_space', L)


def stack(L):
    T = TXT[L]; fig, axs = plt.subplots(1, 3, figsize=(6.4, 2.35), sharey=True); X, Y = (0, 2, 4), (1, 3, 5); F = [((X[0], X[1]), (Y[1], Y[2])), ((X[1], X[2]), (Y[0], Y[2])), ((X[0], X[2]), (Y[0], Y[1]))]
    for ax, f, n in zip(axs, F, T['sides']):
        ax.set_axis_off(); ax.set_xlim(-.45, 1.5); ax.set_ylim(-.9, 5.5); ax.text(.45, -.85, n, ha='center', color=GREY)
        for k in range(3): ax.plot([-.12, .12], [X[k]] * 2, color=A, lw=3); ax.plot([-.12, .12], [Y[k]] * 2, color=B, lw=3); ax.text(-.2, X[k], f'$x_{k + 1}$', ha='right', va='center', color=A); ax.text(-.2, Y[k], f'$y_{k + 1}$', ha='right', va='center', color=B)
        for (a, b), col in zip(f, (A, B)): s = np.linspace(-np.pi / 2, np.pi / 2, 60); ax.plot(.12 + .27 * (b - a) * np.cos(s), (a + b) / 2 + (b - a) / 2 * np.sin(s), color=col, lw=1.8)
    save(fig, 'fig4_stack', L)


def lower(L):
    T = TXT[L]; fig, ax = plt.subplots(figsize=(5.9, 2.7)); ax.set_axis_off(); ax.set_aspect('equal'); q = np.array([1.75, 1.35]); P1, P2, p = np.array([2.86, .08]), np.array([.1, -.09]), np.array([1.55, -.11])
    ax.add_patch(Polygon([(0, .3), (3, .3), (3, -.3), (0, -.3)], fc=A, alpha=.10, lw=0))
    for x, n in ((0, '$H_{-1/2}$'), (1.5, '$H_0$'), (3, '$H_{1/2}$')): ax.add_patch(Ellipse((x, 0), .34, .6, fc=A, alpha=.18, lw=0)); ax.add_patch(Ellipse((x, 0), .34, .6, fill=False, ec=A, lw=1.4)); ax.text(x, -.43, n, ha='center', va='top', color=A)
    ax.plot([0, 3], [.3, .3], color=A, lw=.8); ax.plot([0, 3], [-.3, -.3], color=A, lw=.8)
    for a, b in ((P1, P2), (P2, q), (q, P1)): ax.plot(*zip(a, b), color=C, lw=1.6)
    ax.plot(*zip(p, q), color=INK, lw=1.1, ls=(0, (4, 2.5))); M = (P1 + P2) / 2; ax.plot(*M, 'o', color=C, ms=3.2, mfc='white'); ax.text(M[0] - .06, M[1] + .07, '$M$', color=C, ha='right')
    for v, n, dx, dy, c in ((P1, '$P_1$', .1, .1, C), (P2, '$P_2$', -.1, .1, C), (q, '$q$', .07, .06, C), (p, '$p$', .07, -.13, INK)): ax.plot(*v, 'o', color=c, ms=4); ax.text(v[0] + dx, v[1] + dy, n, color=c, ha='left' if dx > 0 else 'right')
    ax.annotate(T['pq'], (1.69, .85), (2.6, 1.12), fontsize=8, color=INK, va='center', arrowprops=dict(arrowstyle='-', color=GREY, lw=.7)); ax.text(3.35, 0, T['X'], color=A, va='center', fontsize=8.5); ax.set_xlim(-.45, 4.5); ax.set_ylim(-.75, 1.55); save(fig, 'fig5_lower', L)


if __name__ == '__main__':
    for L in ('en', 'uk'): sections(L); strips(L); space(L); stack(L); lower(L)
