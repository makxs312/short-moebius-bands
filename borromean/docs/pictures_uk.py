"""Pictures for explanation_uk.tex: the classical Borromean rings and the steps of the folding.   python docs/pictures_uk.py      Needs matplotlib."""
import os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'paper'))
import matplotlib.pyplot as plt, numpy as np
from matplotlib.patches import Rectangle
from draw import A, B, C, GREY, LOW, SEQ, TOP, bow

OUT = os.path.join(HERE, '..', 'paper', 'figures')


def save(fig, n): fig.savefig(os.path.join(OUT, n + '.pdf')); fig.savefig(os.path.join(OUT, n + '.png'), dpi=170); plt.close(fig)


def classic():
    """three circles, every one lies over the next one; all together and with one of them missing"""
    fig, ax = plt.subplots(1, 2, figsize=(6.2, 2.9)); r = 1.; cen = [np.array([np.cos(a), np.sin(a)]) * .62 for a in np.radians((90, 210, 330))]; col = [A, C, B]; t = np.linspace(0, 2 * np.pi, 721)
    for x, show, title in ((ax[0], (0, 1, 2), 'усі три: не роз’єднати'), (ax[1], (0, 1), 'без жовтого: просто лежать одне на одному')):
        x.set_axis_off(); x.set_aspect('equal'); x.set_xlim(-1.8, 1.8); x.set_ylim(-1.75, 1.75); x.text(0, -1.72, title, ha='center', color=GREY, fontsize=8.5)
        P = [np.c_[c[0] + r * np.cos(t), c[1] + r * np.sin(t)] for c in cen]
        for i in show: x.plot(*P[i].T, color=col[i], lw=6, zorder=2)
        for i in show:  # ring i lies over ring i+1: redraw it near the crossings
            j = (i + 1) % 3
            if j not in show: continue
            near = np.abs(np.hypot(*(P[i] - cen[j]).T) - r) < .17; k = np.flatnonzero(near); 
            for part in np.split(k, np.flatnonzero(np.diff(k) > 1) + 1): x.plot(*P[i][part].T, color='white', lw=10.5, zorder=3, solid_capstyle='butt'); x.plot(*P[i][part].T, color=col[i], lw=6, zorder=4, solid_capstyle='butt')
    save(fig, 'expl1_classic_uk')


def steps():
    """side views; every panel shows which layers are already there"""
    S = [([0], [1], [], False, '1. Червона внизу,\nжовта впоперек'), ([0, 2], [1], [], False, '2. Червона назад:\nшар 2 поверх жовтої'), ([0, 2, 7, 5, 3], [1], [], False, '3. Шар 7 угору, під ним\n5, ще нижче 3'),
         ([0, 2, 7, 5, 3, 8], [1, 4], [], False, '4. Шар 8 поверх усього,\nжовте кільце замкнене'), ([0, 2, 7, 5, 3, 8], [1, 4], [6, 9], True, '5. Синє кільце довкола 7 і 8,\nчервона склеєна')]
    fig, axs = plt.subplots(1, 5, figsize=(9.4, 2.75), gridspec_kw=dict(wspace=.02)); e = .075
    for ax, (c, b, a, closed, title) in zip(axs, S):
        ax.set_axis_off(); ax.set_ylim(-1.9, 9.8); ax.set_xlim(-.68, 1.6); ax.text(.46, -.9, title, ha='center', va='top', fontsize=7.2, color='#333333')
        for L, col in ((b, B), (a, A)):
            if len(L) == 2: ax.add_patch(Rectangle((0, L[0]), 1, L[1] - L[0], color=col, alpha=.13, lw=0))
            for z in L: ax.plot([0, 1], [z, z], color=col, lw=4, solid_capstyle='butt')
        for k, z in enumerate(c):
            ax.plot([-LOW[z] * e, 1 + TOP[z] * e], [z, z], color=C, lw=2.1, zorder=3); ax.text(.13, z + .13, str(z), color=C, fontsize=6.8, ha='center', va='bottom')
            if k + 1 < len(c) or closed: n = SEQ[(k + 1) % 6]; bow(ax, 1 + TOP[z] * e if k % 2 == 0 else -LOW[z] * e, z, n, 1 if k % 2 == 0 else -1, .035 + .022 * abs(n - z), C, 2.1)
        for L, col in ((b, B), (a, A)):
            for z in L: ax.text(.88, z + .17, str(z), color=col, fontsize=6.8, ha='center', va='bottom')
    save(fig, 'expl2_steps_uk')


if __name__ == '__main__': classic(); steps()
