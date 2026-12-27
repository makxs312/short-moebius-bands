/-!
# The whole family of total length 10 + 28 t is embedded, for every t > 0 and every ramp width 0 < r < t / 2

No Mathlib, no `sorry`, no `native_decide`. This file does not use the others.

Rings A (layers 6, 9) and B (layers 1, 4) run in the direction x over 0 ≤ y ≤ 1 between creases on x = -t and x = 1 + t. Band C runs in the direction y over 0 ≤ x ≤ 1 through
the layers 0 2 7 5 3 8. Every crease is followed by a ramp of width r, which leads from the height of the old layer to the height of the new one. Points have rational coordinates.
-/
namespace Family

/-- a number `a + b t + c r` -/
structure Lin where
  a : Int
  b : Int
  c : Int
deriving DecidableEq
def Lin.val (l : Lin) (t r : Rat) : Rat := l.a + l.b * t + l.c * r

/-- One part. `along = true`: the strip runs in the direction y (band C), otherwise in the direction x (the rings). The part lies between `lo` and `hi` along its strip and between
0 and 1 across it. `ramp = 0`: a flat layer at the height `z`. `ramp = 1` or `-1`: a ramp that starts at the crease, which is `lo` or `hi`, at the height `z`, and reaches the height `z'` at its other end. -/
structure Part where
  along : Bool
  lo : Lin
  hi : Lin
  ramp : Int
  z : Int
  z' : Int
deriving DecidableEq

/-- the point (x, y, h) lies on the part -/
def On (t r : Rat) (P : Part) (x y h : Rat) : Prop :=
  let u := if P.along then y else x; let v := if P.along then x else y
  0 ≤ v ∧ v ≤ 1 ∧ P.lo.val t r ≤ u ∧ u ≤ P.hi.val t r ∧
  (if P.ramp = 0 then h = P.z
   else if P.ramp = 1 then r * (h - P.z) = (u - P.lo.val t r) * (P.z' - P.z)
   else r * (h - P.z) = (P.hi.val t r - u) * (P.z' - P.z))

instance (t r : Rat) (P : Part) (x y h : Rat) : Decidable (On t r P x y h) := by unfold On; infer_instance

/-- a layer and the ramp before it: `up` = the strip runs upwards in its coordinate; the layer goes from the crease `s` to the crease `e` -/
def piece (along up : Bool) (s e : Lin) (old new : Int) : List Part :=
  if up then [⟨along, s, ⟨s.a, s.b, s.c + 1⟩, 1, old, new⟩, ⟨along, ⟨s.a, s.b, s.c + 1⟩, e, 0, new, new⟩]
  else [⟨along, ⟨s.a, s.b, s.c - 1⟩, s, -1, old, new⟩, ⟨along, e, ⟨s.a, s.b, s.c - 1⟩, 0, new, new⟩]

/-- the crease at `-e t` or at `1 + e t` -/
def low (e : Int) : Lin := ⟨0, -e, 0⟩
def top (e : Int) : Lin := ⟨1, e, 0⟩

def ring (h k : Int) : List Part := piece false false (top 1) (low 1) k h ++ piece false true (low 1) (top 1) h k
def bandC : List Part :=
  piece true true (low 3) (top 1) 8 0 ++ piece true false (top 1) (low 2) 0 2 ++ piece true true (low 2) (top 1) 2 7 ++
  piece true false (top 1) (low 1) 7 5 ++ piece true true (low 1) (top 2) 5 3 ++ piece true false (top 2) (low 3) 3 8
def bands : List (List Part) := [ring 6 9, ring 1 4, bandC]

/-! ## Separation of parts by coordinate planes -/

/-- `l < m` for all `t > 2 r > 0`: the difference is nonnegative on the two boundary directions and somewhere positive -/
def ltCheck (l m : Lin) : Bool :=
  let a := m.a - l.a; let b := m.b - l.b; let c := 2 * (m.b - l.b) + (m.c - l.c)
  decide (0 ≤ a) && decide (0 ≤ b) && decide (0 ≤ c) && (decide (0 < a) || decide (0 < b) || decide (0 < c))

theorem ltCheck_sound {l m : Lin} (h : ltCheck l m = true) {t r : Rat} (hr : 0 < r) (ht : 2 * r < t) : l.val t r < m.val t r := by
  simp only [ltCheck, Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨h1, h2⟩, h3⟩, h4⟩ := h
  have a1 : (0 : Rat) ≤ ((m.a - l.a : Int) : Rat) := by exact_mod_cast h1
  have b1 : (0 : Rat) ≤ ((m.b - l.b : Int) : Rat) := by exact_mod_cast h2
  have c1 : (0 : Rat) ≤ ((2 * (m.b - l.b) + (m.c - l.c) : Int) : Rat) := by exact_mod_cast h3
  have hs : 0 < t - 2 * r := by grind
  have key : m.val t r - l.val t r = ((m.a - l.a : Int) : Rat) + ((m.b - l.b : Int) : Rat) * (t - 2 * r) + ((2 * (m.b - l.b) + (m.c - l.c) : Int) : Rat) * r := by
    simp only [Lin.val, Rat.intCast_sub, Rat.intCast_add, Rat.intCast_mul]; grind
  have p1 := Rat.mul_nonneg b1 (Rat.le_of_lt hs)
  have p2 := Rat.mul_nonneg c1 (Rat.le_of_lt hr)
  rcases h4 with (h4 | h4) | h4
  · have : (0 : Rat) < ((m.a - l.a : Int) : Rat) := by exact_mod_cast h4
    grind
  · have := Rat.mul_pos (show (0 : Rat) < ((m.b - l.b : Int) : Rat) by exact_mod_cast h4) hs
    grind
  · have := Rat.mul_pos (show (0 : Rat) < ((2 * (m.b - l.b) + (m.c - l.c) : Int) : Rat) by exact_mod_cast h4) hr
    grind

/-- lower and upper bound of a coordinate of the points of a part: the direction along the band C, and across it -/
def yLo (P : Part) : Lin := if P.along then P.lo else ⟨0, 0, 0⟩
def yHi (P : Part) : Lin := if P.along then P.hi else ⟨1, 0, 0⟩
def xLo (P : Part) : Lin := if P.along then ⟨0, 0, 0⟩ else P.lo
def xHi (P : Part) : Lin := if P.along then ⟨1, 0, 0⟩ else P.hi
def zLo (P : Part) : Int := if P.ramp = 0 then P.z else min P.z P.z'
def zHi (P : Part) : Int := if P.ramp = 0 then P.z else max P.z P.z'

theorem x_bounds {t r x y h : Rat} {P : Part} (o : On t r P x y h) : (xLo P).val t r ≤ x ∧ x ≤ (xHi P).val t r := by
  obtain ⟨o1, o2, o3, o4, _⟩ := o
  cases ha : P.along <;> simp only [ha, xLo, xHi, Lin.val, ite_true, Bool.false_eq_true, ite_false] at * <;> grind
theorem y_bounds {t r x y h : Rat} {P : Part} (o : On t r P x y h) : (yLo P).val t r ≤ y ∧ y ≤ (yHi P).val t r := by
  obtain ⟨o1, o2, o3, o4, _⟩ := o
  cases ha : P.along <;> simp only [ha, yLo, yHi, Lin.val, ite_true, Bool.false_eq_true, ite_false] at * <;> grind

/-- the height on a ramp stays between the heights of its two ends -/
theorem ramp_bounds {r h w a b : Rat} (hr : 0 < r) (h0 : 0 ≤ w) (h1 : w ≤ r) (e : r * (h - a) = w * (b - a)) : min a b ≤ h ∧ h ≤ max a b := by
  have inv : ∀ u v : Rat, r * u ≤ r * v → u ≤ v := fun u v k => Rat.le_of_mul_le_mul_left k hr
  rcases (Rat.le_total : a ≤ b ∨ b ≤ a) with k | k
  · have p := Rat.mul_nonneg h0 (show 0 ≤ b - a by grind)
    have q := Rat.mul_nonneg (show 0 ≤ r - w by grind) (show 0 ≤ b - a by grind)
    have s1 := inv a h (by grind)
    have s2 := inv h b (by grind)
    grind
  · have p := Rat.mul_nonneg h0 (show 0 ≤ a - b by grind)
    have q := Rat.mul_nonneg (show 0 ≤ r - w by grind) (show 0 ≤ a - b by grind)
    have s1 := inv h a (by grind)
    have s2 := inv b h (by grind)
    grind

/-- a ramp has the width `r` -/
def Wide (P : Part) : Bool := P.ramp == 0 || (P.hi.a == P.lo.a && P.hi.b == P.lo.b && P.hi.c == P.lo.c + 1 && (P.ramp == 1 || P.ramp == -1))

theorem z_bounds {t r x y h : Rat} {P : Part} (hr : 0 < r) (w : Wide P = true) (o : On t r P x y h) : ((zLo P : Int) : Rat) ≤ h ∧ h ≤ ((zHi P : Int) : Rat) := by
  obtain ⟨_, _, o3, o4, o5⟩ := o
  generalize (if P.along = true then y else x) = u at *
  by_cases k : P.ramp = 0
  · simp only [k, ite_true] at o5
    simp only [zLo, zHi, k, ite_true, o5]; grind
  · have wd : P.hi.val t r = P.lo.val t r + r ∧ (P.ramp = 1 ∨ P.ramp = -1) := by
      simp only [Wide, Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq] at w
      rcases w with w | ⟨⟨⟨w1, w2⟩, w3⟩, w4⟩
      · exact absurd w k
      · refine ⟨?_, w4⟩
        simp only [Lin.val, w1, w2, w3, Rat.intCast_add]; grind
    have cm : ((min P.z P.z' : Int) : Rat) = min (P.z : Rat) (P.z' : Rat) := by
      rcases Int.le_total P.z P.z' with q | q
      · rw [Int.min_eq_left q]; have : (P.z : Rat) ≤ P.z' := by exact_mod_cast q
        grind
      · rw [Int.min_eq_right q]; have : (P.z' : Rat) ≤ P.z := by exact_mod_cast q
        grind
    have cM : ((max P.z P.z' : Int) : Rat) = max (P.z : Rat) (P.z' : Rat) := by
      rcases Int.le_total P.z P.z' with q | q
      · rw [Int.max_eq_right q]; have : (P.z : Rat) ≤ P.z' := by exact_mod_cast q
        grind
      · rw [Int.max_eq_left q]; have : (P.z' : Rat) ≤ P.z := by exact_mod_cast q
        grind
    simp only [zLo, zHi, k, ite_false, cm, cM]
    rcases wd.2 with s | s
    · simp only [s, ite_true, show ¬ ((1 : Int) = 0) by decide, ite_false] at o5
      exact ramp_bounds hr (show 0 ≤ u - P.lo.val t r by grind) (by grind) o5
    · simp only [s, show ¬ ((-1 : Int) = 0) by decide, show ¬ ((-1 : Int) = 1) by decide, ite_false] at o5
      exact ramp_bounds hr (show 0 ≤ P.hi.val t r - u by grind) (by grind) o5

/-- a plane x = const, y = const or z = const separates the two parts strictly -/
def apart (P Q : Part) : Bool :=
  ltCheck (xHi P) (xLo Q) || ltCheck (xHi Q) (xLo P) || ltCheck (yHi P) (yLo Q) || ltCheck (yHi Q) (yLo P) ||
  decide (zHi P < zLo Q) || decide (zHi Q < zLo P)

theorem apart_sound {P Q : Part} (wP : Wide P = true) (wQ : Wide Q = true) (h : apart P Q = true) {t r : Rat} (hr : 0 < r) (ht : 2 * r < t) (x y z : Rat) :
    ¬ (On t r P x y z ∧ On t r Q x y z) := by
  rintro ⟨p, q⟩
  have p1 := x_bounds p; have q1 := x_bounds q; have p2 := y_bounds p; have q2 := y_bounds q
  have p3 := z_bounds hr wP p; have q3 := z_bounds hr wQ q
  simp only [apart, Bool.or_eq_true, decide_eq_true_eq] at h
  rcases h with ((((h | h) | h) | h) | h) | h
  · have := ltCheck_sound h hr ht; grind
  · have := ltCheck_sound h hr ht; grind
  · have := ltCheck_sound h hr ht; grind
  · have := ltCheck_sound h hr ht; grind
  · have : ((zHi P : Int) : Rat) < ((zLo Q : Int) : Rat) := by exact_mod_cast h
    grind
  · have : ((zHi Q : Int) : Rat) < ((zLo P : Int) : Rat) := by exact_mod_cast h
    grind

/-! ## Consecutive parts -/

/-- the common side of a layer and the ramp after it, or of a ramp and its layer: its coordinate along the strip and its height -/
def fold (P Q : Part) : Lin × Int := if P.ramp = 0 then (if Q.ramp = 1 then Q.lo else Q.hi, P.z) else (if P.ramp = 1 then P.hi else P.lo, Q.z)

/-- the two parts belong to one strip and follow each other at a crease or at a cut -/
def follows (P Q : Part) : Bool :=
  P.along == Q.along &&
  ((P.ramp == 0 && Q.z == P.z && Q.z' != Q.z && ((Q.ramp == 1 && Q.lo == P.lo) || (Q.ramp == -1 && Q.hi == P.hi))) ||
   (Q.ramp == 0 && P.z' == Q.z && ((P.ramp == 1 && P.hi == Q.lo) || (P.ramp == -1 && P.lo == Q.hi))))

theorem mul_zero_right {w d : Rat} (h : 0 = w * d) (hd : d ≠ 0) : w = 0 := by
  rcases Rat.mul_eq_zero.mp h.symm with k | k
  · exact k
  · exact absurd k hd

/-- consecutive parts have no other common points than those of their common side -/
theorem follows_sound {P Q : Part} (h : follows P Q = true) {t r x y z : Rat} (p : On t r P x y z) (q : On t r Q x y z) :
    (if P.along then y else x) = (fold P Q).1.val t r ∧ z = ((fold P Q).2 : Rat) := by
  simp only [follows, Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq, bne_iff_ne] at h
  obtain ⟨al, h⟩ := h
  obtain ⟨_, _, p3, p4, p5⟩ := p; obtain ⟨_, _, q3, q4, q5⟩ := q
  rw [← al] at q3 q4 q5
  generalize (if P.along = true then y else x) = u at *
  rcases h with ⟨⟨⟨a, b⟩, c⟩, d⟩ | ⟨⟨a, b⟩, d⟩
  · simp only [a, ite_true] at p5
    have nz : ((Q.z' : Int) : Rat) - (Q.z : Rat) ≠ 0 := by
      intro k; apply c
      have : ((Q.z' : Int) : Rat) = ((Q.z : Int) : Rat) := by grind
      exact_mod_cast this
    rcases d with ⟨d, e⟩ | ⟨d, e⟩
    · simp only [d, show ¬ ((1 : Int) = 0) by decide, ite_false, ite_true] at q5
      have := mul_zero_right (w := u - Q.lo.val t r) (show 0 = _ by rw [← q5, p5, b]; grind) nz
      simp only [fold, a, d, ite_true]; grind
    · simp only [d, show ¬ ((-1 : Int) = 0) by decide, show ¬ ((-1 : Int) = 1) by decide, ite_false] at q5
      have := mul_zero_right (w := Q.hi.val t r - u) (show 0 = _ by rw [← q5, p5, b]; grind) nz
      simp only [fold, a, d, ite_true, show ¬ ((-1 : Int) = 1) by decide, ite_false]; grind
  · simp only [a, ite_true] at q5
    rcases d with ⟨d, e⟩ | ⟨d, e⟩
    · simp only [fold, d, show ¬ ((1 : Int) = 0) by decide, ite_false, ite_true]; rw [e] at p4 ⊢; grind
    · simp only [fold, d, show ¬ ((-1 : Int) = 0) by decide, show ¬ ((-1 : Int) = 1) by decide, ite_false]; rw [e] at p3 ⊢; grind

/-! ## The theorem -/

def part (B : List Part) (i : Nat) : Part := B.getD (i % B.length) ⟨true, ⟨0, 0, 0⟩, ⟨0, 0, 0⟩, 0, 0, 0⟩

/-- the parts of one band form a closed chain: consecutive parts meet only in their common side, all others are disjoint -/
def Embedded (t r : Rat) (B : List Part) : Prop :=
  (∀ i, i < B.length → ∀ x y z, On t r (part B i) x y z → On t r (part B (i + 1)) x y z →
      (if (part B i).along then y else x) = (fold (part B i) (part B (i + 1))).1.val t r ∧ z = ((fold (part B i) (part B (i + 1))).2 : Rat)) ∧
  (∀ i, i < B.length → ∀ j, j < i → i ≠ j + 1 → (j ≠ 0 ∨ i + 1 ≠ B.length) → ∀ x y z, ¬ (On t r (part B i) x y z ∧ On t r (part B j) x y z))

def Disjoint (t r : Rat) (B C : List Part) : Prop :=
  ∀ i, i < B.length → ∀ j, j < C.length → ∀ x y z, ¬ (On t r (part B i) x y z ∧ On t r (part C j) x y z)

def embeddedCheck (B : List Part) : Bool :=
  decide (∀ i, i < B.length → Wide (part B i) = true ∧ ltCheck (part B i).lo (part B i).hi = true ∧ follows (part B i) (part B (i + 1)) = true) &&
  decide (∀ i, i < B.length → ∀ j, j < i → i ≠ j + 1 → (j ≠ 0 ∨ i + 1 ≠ B.length) → apart (part B i) (part B j) = true)

theorem embedded_sound {B : List Part} (h : embeddedCheck B = true) {t r : Rat} (hr : 0 < r) (ht : 2 * r < t) : Embedded t r B := by
  simp only [embeddedCheck, Bool.and_eq_true, decide_eq_true_eq] at h
  exact ⟨fun i hi x y z p q => follows_sound (h.1 i hi).2.2 p q,
    fun i hi j hj h1 h2 x y z => apart_sound (h.1 i hi).1 (h.1 j (by omega)).1 (h.2 i hi j hj h1 h2) hr ht x y z⟩

def disjointCheck (B C : List Part) : Bool :=
  decide (∀ i, i < B.length → ∀ j, j < C.length → Wide (part B i) = true ∧ Wide (part C j) = true ∧ apart (part B i) (part C j) = true)

theorem disjoint_sound {B C : List Part} (h : disjointCheck B C = true) {t r : Rat} (hr : 0 < r) (ht : 2 * r < t) : Disjoint t r B C := by
  simp only [disjointCheck, decide_eq_true_eq] at h
  exact fun i hi j hj x y z => apart_sound (h i hi j hj).1 (h i hi j hj).2.1 (h i hi j hj).2.2 hr ht x y z

/-- length of the centre line of a band: the sum of the lengths of its parts along the strip -/
def length (t r : Rat) (B : List Part) : Rat := B.foldr (fun P s => (P.hi.val t r - P.lo.val t r) + s) 0

/-- **For every t > 0 and 0 < r < t/2 the three bands are embedded and pairwise disjoint, and their lengths are 2 + 4t, 2 + 4t and 6 + 20t.** -/
theorem family {t r : Rat} (hr : 0 < r) (ht : 2 * r < t) :
    Embedded t r (ring 6 9) ∧ Embedded t r (ring 1 4) ∧ Embedded t r bandC ∧
    Disjoint t r (ring 6 9) (ring 1 4) ∧ Disjoint t r (ring 6 9) bandC ∧ Disjoint t r (ring 1 4) bandC ∧
    length t r (ring 6 9) = 2 + 4 * t ∧ length t r (ring 1 4) = 2 + 4 * t ∧ length t r bandC = 6 + 20 * t :=
  ⟨embedded_sound (by decide +kernel) hr ht, embedded_sound (by decide +kernel) hr ht, embedded_sound (by decide +kernel) hr ht,
   disjoint_sound (by decide +kernel) hr ht, disjoint_sound (by decide +kernel) hr ht, disjoint_sound (by decide +kernel) hr ht,
   by simp only [length, ring, piece, low, top, Lin.val]; grind,
   by simp only [length, ring, piece, low, top, Lin.val]; grind,
   by simp only [length, bandC, piece, low, top, Lin.val]; grind⟩

/-- the total length is less than 10 + ε for small t -/
theorem total {ε : Rat} (h : 0 < ε) : ∃ t r : Rat, 0 < r ∧ 2 * r < t ∧ length t r (ring 6 9) + length t r (ring 1 4) + length t r bandC < 10 + ε := by
  refine ⟨ε / 56, ε / 224, by grind, by grind, ?_⟩
  have f := family (t := ε / 56) (r := ε / 224) (by grind) (by grind)
  rw [f.2.2.2.2.2.2.1, f.2.2.2.2.2.2.2.1, f.2.2.2.2.2.2.2.2]; grind

/-- control: a ring around the layers 6 to 9 whose creases do not reach over the square is not accepted -/
example : disjointCheck (piece false false (top 0) (low 0) 9 6 ++ piece false true (low 0) (top 0) 6 9) bandC = false := by decide +kernel
/-- control: if the crease between the layers 3 and 8 of the band C does not reach further than the crease between 7 and 5, the band is refused -/
example : embeddedCheck (piece true true (low 3) (top 1) 8 0 ++ piece true false (top 1) (low 2) 0 2 ++ piece true true (low 2) (top 1) 2 7 ++
    piece true false (top 1) (low 1) 7 5 ++ piece true true (low 1) (top 1) 5 3 ++ piece true false (top 1) (low 3) 3 8) = false := by decide +kernel

end Family
#print axioms Family.family
#print axioms Family.total
