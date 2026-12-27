"""The checkers must refuse broken links, each for the right reason, and accept the good ones.  Python standard library.   python controls.py"""
import copy, json, os, sys
sys.dont_write_bytecode = True
from fractions import Fraction as Q
import family, verify_link as vl, verify_moves as vm
from make_links import twelve

here = os.path.dirname(os.path.abspath(__file__)); load = lambda f: json.load(open(os.path.join(here, f))); ten, sq, tw = load('links/borromean_10.json'), load('links/borromean_10_square.json'), load('links/borromean_12.json'); t = Q(1, 1000)


def refuse(name, f, reason):
    try: f()
    except (vl.Bad, vm.Bad, SystemExit) as e:
        if reason not in str(e): sys.exit(f'CONTROL FAILED: {name}: refused for another reason: {e}')
        print(f'refused: {name} ({e})'); return
    sys.exit(f'CONTROL FAILED: accepted: {name}')


def link(name, data, reason): refuse(name, lambda: vl.check(data), reason)
def changed(d, f): c = copy.deepcopy(d); f(c); return c


def corners(d):
    """the same link, every band given by its corners"""
    return dict(bound=d['bound'], bands=[dict(corners=[[[str(x) for x in p] for p in q] for q in vl.parts_of(b)[0]]) for b in d['bands']])


def pinwheel():
    """three flattened rings along the sides of the triangle (0,0), (6,0), (3,4); ring i surrounds ring i+1 where they meet"""
    P, side, code = [(0, 0), (6, 0), (3, 4)], [6, 5, 5], [(('0', False), ('0', True)), (('2', False), ('-1/2', False)), (('-2', False), ('1/2', False))]; U = [(Q(1), Q(0)), (Q(-3, 5), Q(4, 5)), (Q(-3, 5), Q(-4, 5))]; out = []
    for p, l, c, u in zip(P, side, code, U):
        f = lambda s: 1 + Q(s) / l; a, b, w = Q(-3, 2), l + Q(3, 2), Q(1, 100); z = [f(a + w), f(b), -f(b - w), -f(a)]
        out.append(dict(start=[str(p[k] + a * u[k]) for k in (0, 1)], t=[c[0][0], c[1][0]], flip=[c[0][1], c[1][1]], L=[str(b - a)] * 2, cuts=[[[str(w), str(w)]]] * 2, h=[[str(v)] * 2 for v in z]))
    return dict(bound='100', bands=out)


def narrow(d):
    """one edge of a flat part of band 1 is moved inwards by 1/100; the neighbouring parts follow at the common corners"""
    q = d['bands'][0]['corners']; new = {}
    for a, b in ((0, 3), (1, 2)): p, o = q[1][a], q[1][b]; new[tuple(p)] = [str(Q(x) + (Q(y) - Q(x)) / 100) for x, y in zip(p, o)]
    for r in q:
        for i in range(4): r[i] = new.get(tuple(r[i]), r[i])


def scaled(d):
    """band 1 shrunk to 99/100 in the plane: a straight strip, but of width 99/100"""
    for q in d['bands'][0]['corners']:
        for p in q: p[0], p[1] = str(Q(p[0]) * Q(99, 100)), str(Q(p[1]) * Q(99, 100))


def skew(d):
    for q in d['bands'][0]['corners']:
        for p in q: p[0] = str(Q(p[0]) + Q(p[1]) / 10)


if __name__ == '__main__':
    for n, d in (('2 + 2 + 6', ten), ('2 + 2 + 6 over the square', sq), ('2 + 2 + 8', tw)): r = vl.check(d); vm.prove(d); print(f'accepted: {n}, total length {r["total"]}'); assert vl.check(corners(d))['total'] == r['total']; print('accepted: the same link given by the corners of its parts')
    family.conditions(load('ten.json')); print('accepted: the integer table of the family')
    # section 6 of the task
    link('a band that crosses another one: band 1 moved sideways by 1/100', changed(ten, lambda d: d['bands'][0]['start'].__setitem__(0, str(Q(d['bands'][0]['start'][0]) + Q(1, 100)))), 'not separated')
    link('a band that crosses another one: one layer of band 2 raised by 3', changed(ten, lambda d: [d['bands'][1]['h'].__setitem__(k, ['9', '9']) for k in (2, 3)]), 'not separated')
    link('ring A around one layer of C instead of two', dict(bound='13', bands=twelve(t, t / 5, Q(5, 2))), 'linking numbers')
    link('pinwheel of three flattened rings', pinwheel(), 'mu(123) = 0')
    link('strip narrower than 1 in one place', changed(corners(ten), narrow), 'not parallel')
    link('strip of width 99/100', changed(corners(ten), scaled), 'width 1')
    link('band that does not close: one length changed by 1/1000', changed(ten, lambda d: d['bands'][2]['L'].__setitem__(4, str(Q(d['bands'][2]['L'][4]) + t))), 'does not close')
    # further controls
    link('band that does not close, given by corners: last part missing', changed(corners(ten), lambda d: d['bands'][0]['corners'].pop()), 'do not share a side')
    link('band sheared in the plane', changed(corners(ten), skew), 'width 1')
    link('all heights zero', changed(ten, lambda d: [b.__setitem__('h', [['0', '0']] * len(b['h'])) for b in d['bands']]), 'not separated')
    link('one height changed by 1/1000', changed(ten, lambda d: d['bands'][2]['h'].__setitem__(5, [d['bands'][2]['h'][5][0], str(Q(d['bands'][2]['h'][5][1]) + t)])), 'not flat')
    link('floating-point number in the data', changed(ten, lambda d: d['bands'][0]['L'].__setitem__(0, .507)), 'not floats')
    link('bound smaller than the length', changed(ten, lambda d: d.__setitem__('bound', '10.064')), 'longer than claimed')
    link('only two of the bands', changed(ten, lambda d: d['bands'].pop()), 'mu(123)')
    refuse('moves of another link', lambda: vm.prove(dict(bands=ten['bands'], moves=tw['moves'])), '')
    refuse('one move left out', lambda: vm.prove(changed(ten, lambda d: d['moves']['link'].pop(3))), '')
    refuse('ring A around one layer, with the moves of the good link', lambda: vm.prove(dict(bands=twelve(t, t / 5, Q(5, 2)), moves=tw['moves'])), '')
    refuse('table of the family with one crease moved', lambda: family.conditions(changed(load('ten.json'), lambda T: T['folds'][3].__setitem__(3, 0))), '(')
    refuse('table of the family with one layer moved', lambda: family.conditions(changed(load('ten.json'), lambda T: T['reach'].__setitem__(5, -4))), 'reflection')
    refuse('square folding with two layers of C exchanged', lambda: family.square(family.RINGS, [(s, *[{2: 3, 3: 2}.get(i, i) for i in (a, b)], v) for s, a, b, v in family.CREASES]), '(')
    tre = ([[(0, True), (1, False), (2, True), (0, False), (1, True), (2, False)]], [1, 1, 1])
    if vm.same(vm.mirror(tre), tre) or not vm.same(tre, ([[(x, o) for x, o in tre[0][0][2:] + tre[0][0][:2]]], [1, 1, 1])): sys.exit('CONTROL FAILED: comparison of diagrams')
    print('comparison of diagrams: a trefoil equals its rotation and differs from its mirror image'); print('ALL CONTROLS PASSED')
