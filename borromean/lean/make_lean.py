"""Writes Ten.lean and LinkControls.lean from ../links/borromean_10_square.json. Separating directions are guessed in floating point, rounded to short integer vectors and
checked exactly here; Lean checks them again.   python make_lean.py"""
import itertools, json, math, os, sys
sys.dont_write_bytecode = True
from fractions import Fraction as Q
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..'))
import verify_link as vl, verify_moves as vm
from make_links import twelve

fl = lambda p: tuple(map(float, p)); norm = lambda a: math.sqrt(vl.dot(a, a)); lit = lambda x: str(Q(x).numerator) if Q(x).denominator == 1 and Q(x) >= 0 else f'({Q(x).numerator} / {Q(x).denominator})'; vec = lambda n: '⟨' + ', '.join(map(lit, n)) + '⟩'


def rounded(n, ok):
    m = max(map(abs, n))
    for k in range(1, 16):
        r = tuple(round(x / m * 10 ** k) for x in n)
        if any(r) and ok(tuple(map(Q, r))): return r


def far(A, B):
    """n with n.a < n.b"""
    a, b = [fl(p) for p in A], [fl(p) for p in B]; E = [vl.sub(X[(k + 1) % len(X)], X[k]) for X in (a, b) for k in range(len(X))]; up = (0., 0., 1.); R = []
    for n in [up, (1., 0., 0.), (0., 1., 0.), vl.cross(E[0], E[1]), vl.cross(E[len(a)], E[len(a) + 1])] + [vl.cross(x, up) for x in E] + [vl.cross(x, y) for x in E[:len(a)] for y in E[len(a):]]:
        l = norm(n)
        if l < 1e-12: continue
        x, y = [vl.dot(n, p) / l for p in a], [vl.dot(n, p) / l for p in b]; R += [(min(y) - max(x), n), (min(x) - max(y), tuple(-t for t in n))]
    for g, n in sorted(R, key=lambda r: -r[0])[:8]:
        r = rounded(n, lambda v: max(vl.dot(v, p) for p in A) < min(vl.dot(v, p) for p in B))
        if r: return r
    raise SystemExit('no separating direction')


def hinge(A, B, sh):
    """v such that the plane through the common side with normal (c - b) x v has A strictly below and B above"""
    e = vl.sub(sh[1], sh[0]); r = [vl.sub(p, sh[0]) for p in A + B if p not in sh]; C = r + [vl.add(x, y) for x, y in itertools.combinations(r, 2)] + [vl.sub(x, y) for x, y in itertools.combinations(r, 2)] + [(Q(0), Q(0), Q(1)), (Q(1), Q(0), Q(0)), (Q(0), Q(1), Q(0))]
    def ok(v): n = vl.cross(e, v); k = vl.dot(n, sh[0]); return all(vl.dot(n, p) < k for p in A if p not in sh) and all(vl.dot(n, p) >= k for p in B)
    for v in C:
        for s in (1, -1):
            w = vl.mul(s, v)
            if any(w) and ok(w): r = rounded(fl(w), ok); return r or w
    raise SystemExit('no hinge direction')


def placed(name, b):
    P, _ = vl.parts_of(b); N = len(P); hs = [hinge(P[j], P[(j + 1) % N], P[j][1:3]) for j in range(N)]; sp = [[far(P[i], P[j]) if i != j + 1 and not (j == 0 and i == N - 1) else (0, 0, 0) for j in range(i)] for i in range(N)]
    return f'''def {name} : Placed where
  start := ⟨{lit(b['start'][0])}, {lit(b['start'][1])}, 0⟩
  band :=
    {{ d := [{', '.join(f"dirOf {lit(t)} {'true' if f else 'false'}" for t, f in zip(b['t'], b['flip']))}]
      L := [{', '.join(map(lit, b['L']))}]
      cuts := [{', '.join('[' + ', '.join(f'({lit(x)}, {lit(y)})' for x, y in c) + ']' for c in b['cuts'])}]
      h := [{', '.join(f'({lit(x)}, {lit(y)})' for x, y in b['h'])}] }}
def {name}Hinges : List V3 := [{', '.join(map(vec, hs))}]
def {name}Seps : List (List V3) := [{(',' + chr(10) + '  ').join('[' + ', '.join(map(vec, r)) + ']' for r in sp)}]
'''


OK = lambda n: f'''theorem {n}_ok : BandOK {n} where
  sizes := by decide +kernel
  closed := by decide +kernel
  unit := by decide +kernel
  folds := by decide +kernel
  flat := by decide +kernel
  embedded := embedded_sound (hinges := {n}Hinges) (seps := {n}Seps) (by decide +kernel)
'''


def move(m): return f'({m[0]}, {m[1] + 1}, some {vec(m[2])})' if len(m) == 3 else f'({m[0]}, {m[1]}, none)'
def pts(L): return '[' + (',' + chr(10) + '    ').join('[' + ', '.join(map(vec, P)) + ']' for P in L) + ']'
def seps(P, R): return '[' + (',' + chr(10) + '  ').join('[' + ', '.join(vec(far(p, r)) for r in R) + ']' for p in P) + ']'


def relabel(C, S):
    """the data of `SameCode`: perm, rev, shift, f with renumber C perm rev shift f = S"""
    (P, s), (R, t) = C, S; own = [[c for c in range(3) for y, _ in P[c] if y == x] for x in range(6)]
    for perm in itertools.permutations(range(3)):
        for rev in itertools.product((False, True), repeat=3):
            W = [P[c][::-1] if rev[i] else P[c] for i, c in enumerate(perm)]; turned = {c: rev[i] for i, c in enumerate(perm)}; sg = [-v if turned[own[x][0]] != turned[own[x][1]] else v for x, v in enumerate(s)]
            for sh in itertools.product(range(4), repeat=3):
                f = {}
                if all(o == q and f.setdefault(x, y) == y and sg[x] == t[y] for u, v, h in zip(W, R, sh) for (x, o), (y, q) in zip(u[h:] + u[:h], v)) and len(set(f.values())) == 6: return perm, rev, sh, [f[x] for x in range(6)]
    raise SystemExit('not the standard diagram')


def main():
    d = json.load(open(os.path.join(D, '..', 'links', 'borromean_10_square.json'))); N = ('ringA', 'ringB', 'bandC'); P = [vl.parts_of(b)[0] for b in d['bands']]; K = [vm.centre_line(b) for b in d['bands']]; M = d['moves']; E = vm.play(K, M['link']); w = tuple(map(Q, M['view'])); code = vm.gauss(E, w); perm, rev, sh, f = relabel(code, vm.standard())
    lb = lambda x: 'true' if x else 'false'; ls = lambda l: '[' + ', '.join(map(str, l)) + ']'; bound = Q(d['bound']); out = [f'''import Link
/-!
# Borromean rings of total length 2 + 2 + 6 + 0.028. Generated by `make_lean.py` from `links/borromean_10_square.json`, the file that `verify_link.py` reads.

Ten layers over the unit square, ten creases orthogonal to the strips, t = 1/1000. `Family.lean` proves that the bands of the whole family t > 0 are embedded and disjoint.
-/
set_option maxRecDepth 100000
namespace ShortMoebius
open V3

def dirOf (t : Rat) (flip : Bool) : V3 :=
  let c := (1 - t * t) / (1 + t * t); ⟨if flip then -c else c, 2 * t / (1 + t * t), 0⟩
''']
    for n, b in zip(N, d['bands']): out += [placed(n, b), OK(n)]
    for i, j in ((0, 1), (0, 2), (1, 2)): out.append(f'def seps{i}{j} : List (List V3) := {seps(P[i], P[j])}\n')
    out.append(f'''/-- the triangle moves for the whole link -/
def moves : List Move := [{(',' + chr(10) + '  ').join(map(move, M['link']))}]
/-- the link after the moves -/
def final : List (List V3) := {pts(E)}
/-- the signed Gauss code of its projection -/
def finalCode : Code := ⟨[{', '.join('[' + ', '.join(f'({x}, {lb(o)})' for x, o in c) + ']' for c in code[0])}], {ls(code[1])}⟩

theorem link_borromean : IsBorromean [ringA.core, ringB.core, bandC.core] :=
  ⟨final, {lit(w[0])}, {lit(w[1])}, finalCode, play_sound moves _ _ (by decide +kernel), by decide +kernel,
    {ls(perm)}, {ls(map(lb, rev))}, {ls(sh)}, {ls(f)}, by decide +kernel, by decide +kernel, by decide +kernel⟩
''')
    for i, j in ((0, 1), (0, 2), (1, 2)):
        m = M['pairs'][f'{i}{j}']; A, B = vm.play([K[i], K[j]], m); out.append(f'''def moves{i}{j} : List Move := [{(',' + chr(10) + '  ').join(map(move, m))}]
theorem pair{i}{j} : IsUnlink {N[i]}.core {N[j]}.core :=
  ⟨{pts([A])[1:-1]},
   {pts([B])[1:-1]},
   {vec(far(A, B))}, play_sound moves{i}{j} _ _ (by decide +kernel), rfl, rfl, by decide +kernel⟩
''')
    out.append(f'''/-- **Three disjoint embedded polygonal paper bands of width 1 that form the Borromean rings, of total length less than {d['bound']}.** -/
theorem borromean_ten : BorromeanBands ringA ringB bandC {lit(bound)} where
  bandA := ringA_ok
  bandB := ringB_ok
  bandC := bandC_ok
  disjointAB := disjoint_sound (seps := seps01) (by decide +kernel)
  disjointAC := disjoint_sound (seps := seps02) (by decide +kernel)
  disjointBC := disjoint_sound (seps := seps12) (by decide +kernel)
  link := link_borromean
  pairAB := pair01
  pairAC := pair02
  pairBC := pair12
  total := by decide +kernel

end ShortMoebius
#print axioms ShortMoebius.borromean_ten
''')
    open(os.path.join(D, 'Ten.lean'), 'w').write('\n'.join(out))
    t = Q(1, 1000); A = twelve(t, t / 5, Q(5, 2))[0]
    open(os.path.join(D, 'LinkControls.lean'), 'w').write(f'''import Ten
import Family
/-!
# Controls: broken input is refused, and the definitions are not vacuous. Generated by `make_lean.py`.
-/
set_option maxRecDepth 100000
namespace ShortMoebius
open V3

/-- the ring A moved by 1/100 is not separated from C by the same planes -/
example : disjointCheck (Placed.parts {{ ringA with start := add ringA.start ⟨1 / 100, 0, 0⟩ }}) bandC.parts seps02 = false := by decide +kernel
/-- `DisjointBands` is a real condition: a band is not disjoint from itself -/
theorem not_disjoint_itself : ¬ DisjointBands ringA.parts ringA.parts := by
  intro h
  have c : Hull (nth ringA.parts 0).pts (add (smul 1 (nth ringA.parts 0).a) (add (smul 0 (nth ringA.parts 0).b) (add (smul 0 (nth ringA.parts 0).c) (add (smul 0 (nth ringA.parts 0).e) V3.zero)))) := by
    have k : Comb (1 + (0 + (0 + (0 + 0)))) (nth ringA.parts 0).pts _ :=
      .cons 1 _ (by decide) (.cons 0 _ (by decide) (.cons 0 _ (by decide) (.cons 0 _ (by decide) .nil)))
    have e : (1 : Rat) + (0 + (0 + (0 + 0))) = 1 := by grind
    rw [e] at k; exact k
  exact h 0 (by decide +kernel) 0 (by decide +kernel) _ ⟨c, c⟩
/-- the centre polygons have 4, 4 and 12 vertices -/
example : ringA.core.length = 4 ∧ ringB.core.length = 4 ∧ bandC.core.length = 12 := by decide +kernel
/-- The bands of `Ten.lean` are the member t = 1/1000, r = 1/5000 of the family of `Family.lean`: every corner of every part lies on the corresponding part of the family. -/
theorem member :
    (∀ i, i < 4 → ∀ p ∈ (nth ringA.parts i).pts, Family.On (1 / 1000) (1 / 5000) (Family.part (Family.ring 6 9) i) p.x p.y p.z) ∧
    (∀ i, i < 4 → ∀ p ∈ (nth ringB.parts i).pts, Family.On (1 / 1000) (1 / 5000) (Family.part (Family.ring 1 4) i) p.x p.y p.z) ∧
    (∀ i, i < 12 → ∀ p ∈ (nth bandC.parts i).pts, Family.On (1 / 1000) (1 / 5000) (Family.part Family.bandC i) p.x p.y p.z) := by decide +kernel
/-- one length changed: the band does not close -/
example : (Band.F {{ bandC.band with L := bandC.band.L.set 0 2 }}).vtx bandC.band.m ≠ V3.zero := by decide +kernel
/-- all heights zero: not separated -/
example : embeddedCheck (Placed.parts {{ bandC with band := {{ bandC.band with h := bandC.band.h.map fun _ => (0, 0) }} }}) bandCHinges bandCSeps = false := by decide +kernel
/-- without the first move the list of moves is refused -/
example : play moves.tail [ringA.core, ringB.core, bandC.core] = none := by decide +kernel
/-- the total length is not less than 10.028 -/
example : ¬ ringA.band.F.lam + ringB.band.F.lam + bandC.band.F.lam < 2507 / 250 := by decide +kernel
/-- the standard diagram is its own mirror image: the crossings can be renumbered so that all signs and all levels change -/
theorem standard_mirror : SameCode (mirror standard) standard :=
  MIRROR
/-- it is alternating -/
example : standard.strands.all (fun l => l.map (·.2) == [true, false, true, false]) = true := by decide
/-- a diagram without the right signs is not accepted by the same renumbering -/
example : renumber ⟨finalCode.strands, finalCode.signs.map (- ·)⟩ {ls(perm)} {ls(map(lb, rev))} {ls(sh)} {ls(f)} ≠ standard := by decide +kernel

end ShortMoebius
'''.replace('MIRROR', (lambda r: f"⟨{ls(r[0])}, {ls(map(lb, r[1]))}, {ls(r[2])}, {ls(r[3])}, by decide +kernel, by decide +kernel, by decide +kernel⟩")(relabel(vm.mirror(vm.standard()), vm.standard()))))


if __name__ == '__main__': main()
