import Folding
/-!
# Polygonal bands in space over a flat folding

No Mathlib, no `sorry`, no `native_decide`, no extra axioms. Definitions of vectors, rational convex hulls, linking numbers and
triangle moves come from `Folding.lean`.

A strip of width 1 is folded flat along the polygon given by `d` and `L`. Every piece may be cut into parts by segments that run from
edge to edge of the strip. A height is given at both ends of every crease and of every cut. `Embedded` says that the parts, lifted to these
heights, are flat quadrilaterals which form an embedded band: consecutive parts share exactly one side, all other pairs are disjoint.
`Good` collects the hypotheses of the smoothing lemma of the paper, the number of half-twists and the unknotting of the core.
The smoothing lemma itself is proved in the paper, not in Lean.
-/
namespace ShortMoebius
open V3

/-- One part of a piece, lifted to space: corners start-right, end-right, end-left, start-left. -/
structure Part where
  piece : Nat
  a : V3
  b : V3
  c : V3
  e : V3
deriving DecidableEq, Repr, Inhabited

def Part.pts (q : Part) : List V3 := [q.a, q.b, q.c, q.e]
/-- the same planar point at a rational height -/
def up (p : V3) (z : Rat) : V3 := ⟨p.x, p.y, z⟩

/-- `cuts i` lists the cuts of piece `i` from left to right: their coordinates along `d i` on the right and on the left edge.
`h` lists the heights at the right and the left end of every cut and crease, in the order along the strip. -/
structure Band where
  d : List V3
  L : List Rat
  cuts : List (List (Rat × Rat))
  h : List (Rat × Rat)

namespace Band
variable (B : Band)
def F : Folding := ⟨B.d, B.L, []⟩
def m : Nat := B.d.length
/-- direction of the crease `i`: orthogonal to `d i - d (i+1)`; the piece may also turn by 180 degrees -/
def half (i : Nat) : V3 :=
  let s := left (sub (B.F.dir i) (B.F.dir (i + 1)))
  smul (1 / 2 / dot s (left (B.F.dir i))) s
def creaseR (i : Nat) : V3 := sub (B.F.vtx (i % B.m + 1)) (B.half i)
def creaseL (i : Nat) : V3 := add (B.F.vtx (i % B.m + 1)) (B.half i)
/-- the point of piece `i` with coordinates `x` along the strip and `y` across it -/
def point (i : Nat) (x y : Rat) : V3 := add (B.F.vtx i) (add (smul x (B.F.dir i)) (smul y (left (B.F.dir i))))
/-- cuts and end crease of piece `i`, as pairs (right end, left end) -/
def lines (i : Nat) : List (V3 × V3) :=
  (B.cuts.getD i []).map (fun c => (B.point i c.1 (-1 / 2), B.point i c.2 (1 / 2))) ++ [(B.creaseR i, B.creaseL i)]
/-- parts of piece `i` from its lines; `r`, `l`: lifted ends of the line where the piece starts.
Returns the parts, the unused heights and the last line. -/
def walk (i : Nat) : List (V3 × V3) → List (Rat × Rat) → V3 → V3 → List Part × List (Rat × Rat) × V3 × V3
  | [], h, r, l => ([], h, r, l)
  | _ :: _, [], r, l => ([], [], r, l)
  | p :: ps, h :: hs, r, l =>
    let r' := up p.1 h.1; let l' := up p.2 h.2
    let w := walk i ps hs r' l'
    (⟨i, r, r', l', l⟩ :: w.1, w.2)
/-- all parts; at a crease the right and the left edge change places -/
def go : List Nat → List (Rat × Rat) → V3 → V3 → List Part
  | [], _, _, _ => []
  | i :: is, h, r, l =>
    let w := walk i (B.lines i) h r l
    w.1 ++ go is w.2.1 w.2.2.2 w.2.2.1
def parts : List Part :=
  let z := B.h.getLastD (0, 0)
  B.go (List.range B.m) B.h (up (B.creaseL (B.m - 1)) z.2) (up (B.creaseR (B.m - 1)) z.1)
end Band

def nth (P : List Part) (i : Nat) : Part := P.getD (i % P.length) default
def mid (p q : V3) : V3 := smul (1 / 2) (add p q)
/-- the core: midpoints of the creases and cuts -/
def coreOf (P : List Part) : List V3 := P.map fun q => mid q.b q.c
/-- an edge of the strip that starts on the given side (`true` = right); the sides change places at every crease -/
def edgeFrom (P : List Part) : Bool → List Nat → List V3
  | _, [] => []
  | s, j :: js => (if s then (nth P j).b else (nth P j).c) ::
      edgeFrom P (if (nth P (j + 1)).piece = (nth P j).piece then s else !s) js
def edge (P : List Part) (s : Bool) : List V3 := edgeFrom P s (List.range P.length)

/-- one part is a flat quadrilateral whose sides on the two edges of the strip are positive -/
def PartOK (B : Band) (q : Part) : Prop :=
  let i := q.piece; let v := B.F.vtx i; let d := B.F.dir i
  dot (sub q.a v) (left d) = -(1 / 2) ∧ dot (sub q.b v) (left d) = -(1 / 2) ∧
  dot (sub q.c v) (left d) = 1 / 2 ∧ dot (sub q.e v) (left d) = 1 / 2 ∧
  0 < dot (sub q.b q.a) d ∧ 0 < dot (sub q.c q.e) d ∧
  dot (cross (sub q.b q.a) (sub q.c q.a)) (sub q.e q.a) = 0
instance (B : Band) (q : Part) : Decidable (PartOK B q) := by unfold PartOK; infer_instance

/-- consecutive parts have one side in common and no other point; all other parts are disjoint -/
def Embedded (P : List Part) : Prop :=
  (∀ j, j < P.length → (nth P j).b = (nth P (j + 1)).a ∧ (nth P j).c = (nth P (j + 1)).e ∨
      (nth P j).b = (nth P (j + 1)).e ∧ (nth P j).c = (nth P (j + 1)).a) ∧
  (∀ j, j < P.length → ∀ p, Hull (nth P j).pts p → Hull (nth P (j + 1)).pts p → Hull [(nth P j).b, (nth P j).c] p) ∧
  (∀ i, i < P.length → ∀ j, j < i → i ≠ j + 1 → (j ≠ 0 ∨ i + 1 ≠ P.length) →
      ∀ p, ¬ (Hull (nth P i).pts p ∧ Hull (nth P j).pts p))

/-- `n` half-twists: the core and the boundary have linking number `± n`. For an odd number of creases the boundary is one curve
that runs around twice, for an even number it consists of two curves with linking number `± n/2` each, of the same sign. -/
def HalfTwists (B : Band) (n : Nat) : Prop :=
  let P := B.parts
  (B.m % 2 = 1 ∧ ∃ s : Int, s * s = 1 ∧ Linking (coreOf P) (edge P true ++ edge P false) (s * n)) ∨
  (B.m % 2 = 0 ∧ ∃ s : Int, s * s = 1 ∧ ∃ k : Nat, n = 2 * k ∧
    Linking (coreOf P) (edge P true) (s * k) ∧ Linking (coreOf P) (edge P false) (s * k))

/-- everything the smoothing lemma needs, for a band with `n` half-twists and aspect ratio below `bound` -/
structure Space (B : Band) (n : Nat) (bound : Rat) : Prop where
  sizes : 3 ≤ B.m ∧ B.L.length = B.m ∧ B.cuts.length = B.m ∧ B.h.length = B.parts.length ∧ 4 ≤ B.parts.length
  closed : B.F.vtx B.m = V3.zero
  unit : ∀ i, i < B.m → dot (B.F.dir i) (B.F.dir i) = 1 ∧ (B.F.dir i).z = 0 ∧ 0 < B.F.len i
  folds : ∀ i, i < B.m → dot (left (sub (B.F.dir i) (B.F.dir (i + 1)))) (left (B.F.dir i)) ≠ 0
  flat : ∀ q ∈ B.parts, PartOK B q
  embedded : Embedded B.parts
  halfTwists : HalfTwists B n
  unknotted : Unknotted (coreOf B.parts)
  ratio : B.F.lam < bound

/-! ## Certificates and their soundness -/

/-- all points of `A` lie strictly below all points of `C` in the direction `n` -/
def farCheck (n : V3) (A C : List V3) : Bool := sepCheck 0 A C n (maxDot n A) (minDot n C)

theorem farCheck_sound {n : V3} {A C : List V3} (h : farCheck n A C = true) (p : V3) : ¬ (Hull A p ∧ Hull C p) := by
  rintro ⟨h1, h2⟩
  have := sep_sound h p p h1 h2
  rw [dist2_self] at this
  grind

/-- the plane through `b`, `c` with normal `cross (c - b) v` has `a`, `e` strictly below and `C` above -/
def hingeCheck (v : V3) (a b c e : V3) (C : List V3) : Bool :=
  let n := cross (sub c b) v; let k := dot n b
  decide (dot n c = k) && decide (dot n a < k) && decide (dot n e < k) && C.all (fun q => decide (k ≤ dot n q))

theorem hinge_sound {v a b c e : V3} {C : List V3} (h : hingeCheck v a b c e C = true) {p : V3}
    (h1 : Hull [a, b, c, e] p) (h2 : Hull C p) : Hull [b, c] p := by
  simp only [hingeCheck, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at h
  obtain ⟨⟨⟨hc, ha⟩, he⟩, hC⟩ := h
  generalize cross (sub c b) v = n at *
  have h3 := le_comb h2 n _ hC
  unfold Hull at h1 ⊢
  generalize hs : (1 : Rat) = S at h1
  cases h1 with
  | cons t _ ht h1 =>
    cases h1 with
    | cons u _ hu h1 =>
      cases h1 with
      | cons w _ hw h1 =>
        cases h1 with
        | cons x _ hx h1 =>
          cases h1
          rw [dot_add_smul, dot_add_smul, dot_add_smul, dot_add_smul] at h3
          have z0 : dot n V3.zero = 0 := by simp only [dot, V3.zero]; grind
          rw [z0, hc] at h3
          have hta := Rat.mul_nonneg ht (show 0 ≤ dot n b - dot n a by grind)
          have hxe := Rat.mul_nonneg hx (show 0 ≤ dot n b - dot n e by grind)
          have e0 : dot n b = (t + (u + (w + (x + 0)))) * dot n b := by rw [← hs]; grind
          have key : t * (dot n b - dot n a) + x * (dot n b - dot n e) ≤ 0 := by grind
          have ht0 : t = 0 := by
            apply Rat.le_antisymm _ ht
            apply Rat.not_lt.mp
            intro hp
            have := Rat.mul_pos hp (show 0 < dot n b - dot n a by grind)
            grind
          have hx0 : x = 0 := by
            apply Rat.le_antisymm _ hx
            apply Rat.not_lt.mp
            intro hp
            have := Rat.mul_pos hp (show 0 < dot n b - dot n e by grind)
            grind
          subst ht0; subst hx0
          have h4 : Comb (u + (w + 0)) [b, c] (add (smul u b) (add (smul w c) V3.zero)) :=
            .cons u b hu (.cons w c hw .nil)
          have e1 : (0 : Rat) + (u + (w + (0 + 0))) = u + (w + 0) := by grind
          have e2 : add (smul 0 a) (add (smul u b) (add (smul w c) (add (smul 0 e) V3.zero))) =
              add (smul u b) (add (smul w c) V3.zero) := by
            simp only [add, smul, V3.zero]; congr 1 <;> grind
          rw [e2, e1]; exact h4

/-- `hinges j`: a direction for the consecutive parts `j`, `j+1`; `seps i j` (`j < i`): a direction for the parts `i`, `j` -/
def embeddedCheck (P : List Part) (hinges : List V3) (seps : List (List V3)) : Bool :=
  decide (∀ j, j < P.length → ((nth P j).b = (nth P (j + 1)).a ∧ (nth P j).c = (nth P (j + 1)).e ∨
      (nth P j).b = (nth P (j + 1)).e ∧ (nth P j).c = (nth P (j + 1)).a)) &&
  decide (∀ j, j < P.length → hingeCheck (hinges.getD j V3.zero) (nth P j).a (nth P j).b (nth P j).c (nth P j).e
      (nth P (j + 1)).pts = true) &&
  decide (∀ i, i < P.length → ∀ j, j < i → i ≠ j + 1 → (j ≠ 0 ∨ i + 1 ≠ P.length) →
      farCheck ((seps.getD i []).getD j V3.zero) (nth P i).pts (nth P j).pts = true)

theorem embedded_sound {P : List Part} {hinges : List V3} {seps : List (List V3)}
    (h : embeddedCheck P hinges seps = true) : Embedded P := by
  simp only [embeddedCheck, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨h1, h2⟩, h3⟩ := h
  exact ⟨h1, fun j hj p hp hq => hinge_sound (h2 j hj) hp hq, fun i hi j hj h4 h5 p => farCheck_sound (h3 i hi j hj h4 h5) p⟩

end ShortMoebius
