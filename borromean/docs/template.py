"""A4 template of the ten-layer folding, in English and Ukrainian.   python docs/template.py      Needs matplotlib. Print at 100 %."""
import os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'paper'))
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from draw import A, B, C, GREY, INK, LOW, SEQ, TOP

W, T, TAB = 34., .08, 13.  # width of the strips in mm, slack in widths, glue tab in mm
TXT = {'en': dict(name='template_A4', title='Borromean rings from three paper bands', print='Print on A4 at 100 % (no scaling). Strip width 34 mm. Printed side up at the start.', layer='layer', glue='glue', near='near you', far='far side', left='left', right='right',
    legend=('fold towards you (printed sides meet)', 'fold away from you (plain sides meet)'), check='Check: cut any one band, and the other two fall apart.', side='Side view: the numbers are the heights, 0 is the bottom.',
    steps=['1. Cut out the strips. Crease every line in the marked direction and open again.', '2. Lay layer 0 of the red strip on the table, printed side up. Put layer 1 of the yellow strip across it.', '3. Fold the red strip towards you: layer 2 covers layer 1.',
           '4. Fold it away again: layer 7. Tuck the rest under it: first layer 5 towards you,', '    then layer 3 away from you, below 5 and above 2. At the far side bring layer 8 over everything.', '5. Pass the free yellow end between 3 and 5 (layer 4) and glue the yellow ring. It holds layers 2 and 3.',
           '6. Blue strip: layer 6 goes between 5 and 7, layer 9 on top of 8. Glue the ring. It holds layers 7 and 8.', '7. Take the red tab at the end of layer 8 down at your side and glue it under layer 0.']),
       'uk': dict(name='shablon_A4', title='Кільця Борромео з трьох паперових стрічок', print='Друкувати на А4 у масштабі 100 %. Ширина стрічок 34 мм. На початку друкований бік угорі.', layer='шар', glue='клей', near='до тебе', far='від тебе', left='ліворуч', right='праворуч',
    legend=('згин до себе (друковані боки разом)', 'згин від себе (чисті боки разом)'), check='Перевірка: розріж будь-яку одну стрічку, і дві інші розпадуться.', side='Вигляд збоку: числа означають висоту, 0 найнижчий.',
    steps=['1. Виріж стрічки. Зігни кожну лінію в указаний бік і знову розправ.', '2. Поклади шар 0 червоної стрічки на стіл друкованим боком угору. Упоперек поклади шар 1 жовтої.', '3. Зігни червону стрічку до себе: шар 2 накриє шар 1.',
           '4. Зігни її знову від себе: це шар 7. Решту підгорни під нього: спершу шар 5 до себе,', '    потім шар 3 від себе, нижче за 5 і вище за 2. З дальнього боку перекинь шар 8 поверх усього.', '5. Вільний кінець жовтої просунь між 3 і 5 (це шар 4) і склей кільце. Воно тримає шари 2 і 3.',
           '6. Синя стрічка: шар 6 між 5 і 7, шар 9 поверх 8. Склей кільце. Воно тримає шари 7 і 8.', '7. Клапан на кінці шару 8 опусти зі свого боку вниз і приклей під шар 0.'])}


def towards(k, old, new):
    """is the fold after the k-th layer (counted from 0) a fold with the printed sides inside? The printed side is up in the layers with even k"""
    return (new > old) == (k % 2 == 0)


def strip(ax, x, y, heights, widths, col, t):
    for k, (z, w) in enumerate(zip(heights, widths)):
        ax.add_patch(Rectangle((x, y), w, W, fc=col, alpha=.14 if k % 2 == 0 else .24, lw=0)); ax.text(x + w / 2, y + W / 2, f"{t['layer']} {z}", ha='center', va='center', fontsize=12, color=INK)
        new = heights[(k + 1) % len(heights)]; x += w; ax.plot([x, x], [y, y + W], color=INK, lw=1.0, ls=(0, (6, 3)) if towards(k, z, new) else (0, (6, 2, 1, 2)))
    ax.add_patch(Rectangle((x, y + 1.5), TAB, W - 3, fc='white', ec=INK, lw=.8, hatch='///', alpha=.35)); ax.text(x + TAB / 2, y + W / 2, t['glue'], rotation=90, ha='center', va='center', fontsize=9); ax.add_patch(Rectangle((x - sum(widths), y), sum(widths), W, fill=False, ec=INK, lw=1.0)); return x + TAB


def page(L):
    t = TXT[L]; fig = plt.figure(figsize=(297 / 25.4, 210 / 25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 297); ax.set_ylim(0, 210); ax.set_axis_off()
    ax.text(12, 199, t['title'], fontsize=15, weight='bold'); ax.text(12, 193, t['print'], fontsize=8.5, color=GREY); wc = [W * (1 + (TOP[z] + LOW[z]) * T) for z in SEQ]; wr = [W * (1 + 2 * T)] * 2
    end = strip(ax, 12, 153, SEQ, wc, C, t); assert end < 290, end; x = strip(ax, 12, 113, (1, 4), wr, B, t); x2 = strip(ax, x + 12, 113, (6, 9), wr, A, t); assert x2 < 290
    ax.plot([x2 + 8, x2 + 24], [138, 138], color=INK, lw=1, ls=(0, (6, 3))); ax.text(x2 + 27, 138, t['legend'][0], fontsize=8, va='center'); ax.plot([x2 + 8, x2 + 24], [131, 131], color=INK, lw=1, ls=(0, (6, 2, 1, 2))); ax.text(x2 + 27, 131, t['legend'][1], fontsize=8, va='center')
    ax.plot([x2 + 8, x2 + 58], [119, 119], color=INK, lw=1.2, marker='|', ms=7); ax.text(x2 + 33, 121, '50 mm' if L == 'en' else '50 мм', ha='center', fontsize=8)
    for k, s in enumerate(t['steps']): ax.text(12, 101 - 8.2 * k, s, fontsize=9.2, va='top')
    ax.text(12, 101 - 8.2 * len(t['steps']) - 3, t['check'], fontsize=9.2, va='top', weight='bold')
    img = plt.imread(os.path.join(HERE, '..', 'paper', 'figures', 'fig1_sections' + ('' if L == 'en' else '_uk') + '.png')); img = img[:, :int(img.shape[1] * .53)]; h = 84.; w = h * img.shape[1] / img.shape[0]; ax.imshow(img, extent=(287 - w, 287, 14, 14 + h), aspect='auto', interpolation='lanczos', zorder=0); ax.text(287 - w / 2, 9, t['side'], fontsize=7.5, color=GREY, ha='center'); ax.set_xlim(0, 297); ax.set_ylim(0, 210)
    with plt.rc_context({'savefig.bbox': None}): fig.savefig(os.path.join(HERE, t['name'] + '.pdf'))
    plt.close(fig); return [towards(k, z, SEQ[(k + 1) % 6]) for k, z in enumerate(SEQ)], end


if __name__ == '__main__':
    for L in TXT: print(L, *page(L))
