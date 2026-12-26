"""A4 templates in true size from bands_paper.json. The folding sequence is computed: in every step one finished pile goes on top of another."""
import os, math, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from geometry import load
from draw import window, strip, VALLEY, MOUNT, INK, KNOWN
WIDTH = dict(THREE=90, FIVE=72, SEVEN=55)
UK = dict(title={'THREE': 'Стрічка на 3 півоберти', 'FIVE': 'Стрічка на 5 півобертів', 'SEVEN': 'Стрічка на 7 півобертів'}, no='№', pile='стос №{}–№{}', two=' і ',
    knot={'THREE': 'вузлом «трилисник»', 'FIVE': 'вузлом із 5 перетинами', 'SEVEN': 'вузлом із 7 перетинами'}, law='довжина 3 ширини: здогад каже,\nщо коротше не можна',
    size='Смужка {} × {} мм\n({} ширини)', ruler='має бути рівно 50 мм (друк 100 %)', valley='згин на себе\n(друк ховається всередину)', mount='згин від себе\n(друк лишається зовні)',
    cut='Виріж смужку по чорній рамці.', crease='Прогни всі лінії в обидва боки й розправ.', base='Поклади №{} на стіл друком {}.', up='догори', down='донизу', v='на себе', w='від себе',
    on1='Лінія {}|{}: {} лягає згори на {}.', on2='Лінія {}|{}: {} разом лягають згори на {}.', pair='Окремо: зігни лінію {}|{} {}, №{} і №{} складені.', last='№1 і №{} виведи на самий верх.', tape='Їхні краї зійдуться врівень. Склей скотчем.',
    layers='Шари знизу догори:\n{}, потім 1 і {}', test="Перевірка: проведи пальцем уздовж краю.\nКрай один, а не два. Потім розріж стрічку\nвздовж посередині: має вийти одна петля,\nзав'язана {}.",
    foot='Координати: bands_paper.json, {}.\nНайменший проміжок {} мм.', file='shablon_{}_pivobertiv', num=lambda x: x.replace('.', ','))
EN = dict(title={'THREE': 'Band with 3 half-twists', 'FIVE': 'Band with 5 half-twists', 'SEVEN': 'Band with 7 half-twists'}, no='', pile='pile {}–{}', two=' and ',
    knot={'THREE': 'a trefoil', 'FIVE': 'a knot with 5 crossings', 'SEVEN': 'a knot with 7 crossings'}, law='length 3 widths: conjectured\nto be impossible to beat',
    size='Strip {} × {} mm\n({} widths)', ruler='must be exactly 50 mm (print at 100%)', valley='valley fold\n(print hidden inside)', mount='mountain fold\n(print stays outside)',
    cut='Cut out the strip along the black frame.', crease='Crease all lines both ways and flatten.', base='Put piece {} on the table, print {}.', up='up', down='down', v='valley', w='mountain',
    on1='Line {}|{}: {} goes on top of {}.', on2='Line {}|{}: {} together go on top of {}.', pair='Separately: {2} fold at line {0}|{1}, {3} and {4} together.', last='Bring 1 and {} to the very top.', tape='Their ends meet edge to edge. Tape them.',
    layers='Layers from bottom to top:\n{}, then 1 and {}', test='Test: run a finger along the edge.\nThere is one edge, not two. Then cut the\nband along its middle: you get one loop,\ntied in {}.',
    foot='Coordinates: bands_paper.json, {}.\nSmallest gap {} mm.', file='template_{}_half_twists', num=lambda x: x)
def plan(b, w):
    """numbers 1..m+1 along the strip (1 and m+1 are the halves of the piece that was cut). Returns heights (that piece on top), the base, steps [(line k|k+1, lower pile, upper pile)]"""
    m = b['m']; Z = [b['z'][i] for i, _ in w['pieces']]; h = Z if w['top'] else [m-1-z for z in Z]; n = m+1
    base = h.index(0)+1; memo = {}
    def sep(a, c):                                    # can a..c be folded by simple folds; returns the steps
        if a == c: return []
        if (a, c) in memo: return memo[a, c]
        memo[a, c] = None
        for k in range(a, c):
            A, C = range(a, k+1), range(k+1, c+1); ha, hc = [h[i-1] for i in A], [h[i-1] for i in C]
            if max(ha) < min(hc) or max(hc) < min(ha):
                x, y = sep(a, k), sep(k+1, c)
                if x is not None and y is not None:
                    lo, up = (list(A), list(C)) if max(ha) < min(hc) else (list(C), list(A)); memo[a, c] = (x+y if base in A else y+x)+[(k, lo, up)]; break
        return memo[a, c]
    S = sep(2, n-1); assert S is not None, 'not foldable by simple folds'
    return h, base, S
def names(L, T): L = sorted(L); return T['two'].join(T['no']+str(k) for k in L) if len(L) < 3 else T['pile'].format(L[0], L[-1])   # the numbers are always consecutive
def template(name, T):
    b = load('bands_paper.json', name); w = window(b); W = WIDTH[name]; len_mm = b['lam']*W; h, base, S = plan(b, w); m = b['m']
    tow = [t for *_, t in w['creases']]                # line k|k+1 has index k-1
    k0 = base-1; side = [None]*(m+1)                   # side[k]: piece k+1 lies print up. Neighbour above and valley fold = print up
    side[k0] = tow[k0] == (h[k0+1] > h[k0])
    for k in range(k0, m): side[k+1] = not side[k]
    for k in range(k0, 0, -1): side[k-1] = not side[k]
    assert all(tow[k] == ((h[k+1] > h[k]) == side[k]) for k in range(m)), 'folds and layers contradict each other'
    fig = plt.figure(figsize=(210/25.4, 297/25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 210); ax.set_ylim(0, 297); ax.axis('off')
    y0 = (297-len_mm)/2 if name != 'THREE' else 13; strip(ax, w, ox=12, oy=y0, s=W, vertical=True, num=lambda k, i: str(k+1), fs=20 if W > 60 else 15, lw=1.4)
    x = 12+W+9; put = lambda y, s, fs=9.2, **k: ax.text(x, y, s, fontsize=fs, va='top', **k)
    if name == 'THREE':
        yl = y0+3*W; ax.plot([12, 12+W], [yl, yl], color='#555', ls=(0, (1, 1.5)), lw=1.2); ax.text(x, yl, T['law'], fontsize=8, va='center')
    y = 268; put(y, T['title'][name], 15, weight='bold'); y -= 11
    put(y, T['size'].format(W, T['num'](f'{len_mm:.1f}'), T['num'](f'{b["lam"]:.2f}')), 10.5); y -= 18
    ax.plot([x, x+50], [y, y], color=INK, lw=1.3); [ax.plot([x+d, x+d], [y-1.7, y+1.7], color=INK, lw=1.3) for d in (0, 50)]; ax.text(x+25, y-3, T['ruler'], fontsize=8, ha='center', va='top'); y -= 15
    for c, ls, s in ((VALLEY, (0, (4, 2)), T['valley']), (MOUNT, '-', T['mount'])):
        ax.plot([x, x+14], [y-3, y-3], color=c, ls=ls, lw=1.6); ax.text(x+17, y, s, fontsize=8.8, va='top'); y -= 12
    y -= 3; steps = [T['cut'], T['crease'], T['base'].format(base, T['up'] if side[k0] else T['down'])]
    for k, lo, up in S:
        if base in lo: steps.append(T['on2' if len(up) == 2 else 'on1'].format(k, k+1, names(up, T), names(lo, T)))
        else: assert len(lo)+len(up) == 2; steps.append(T['pair'].format(k, k+1, T['v'] if tow[k-1] else T['w'], up[0], lo[0]))
    steps += [T['last'].format(m+1), T['tape']]
    for i, s in enumerate(steps, 1): put(y, f'{i}. {s}', 8.9); y -= 6.2
    lay = [str(i+1) for i in sorted(range(1, m), key=lambda i: h[i])]; y -= 3; put(y, T['layers'].format(', '.join(lay), m+1), 9.6, weight='bold'); y -= 15
    put(y, T['test'].format(T['knot'][name]), 8.8); y -= 22
    put(y, T['foot'].format(name, T['num'](f'{b["gap"]*W:.1f}')), 7.5, color='#555')
    os.makedirs('templates', exist_ok=True); f = 'templates/'+T['file'].format(b['n']); fig.savefig(f+'.pdf', metadata={'CreationDate': None}); fig.savefig(f+'.png', dpi=75); plt.close(fig)
    print(f, base, side[k0], lay, round(len_mm, 1))
def main(): [template(n, T) for T in (UK, EN) for n in ('THREE', 'FIVE', 'SEVEN')]
