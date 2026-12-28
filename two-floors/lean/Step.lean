/-
Lemma 6 (the step) of "Bridge number bounds ribbonlength from above" for a fixed fan.  Lean 4, no Mathlib.

K is any ordered field.  C and S are elements with C^2 + S^2 = 1 and S > 0; they play the roles of cos phi and sin phi.
`dir C S k` is (cos k phi, sin k phi), computed by the addition formulas.  The strip is [0, len] x [0, 1] (in the article
[0, l] x [-1/2, 1/2]).  A fan has the folds 0, ..., N with N = 2 M.  The fold k joins (k sigma, 0) to
(k sigma + tan k phi, 1).  Then comes a slab of width w and the second fan, the first one after a point reflection.

`step_lemma`  The folds do not meet; the maps on the panels are isometries of alternating orientation that agree on the
              folds; the strip enters by the identity and leaves by (s, t) -> (s - len - shift, t + rise);
              the images of the folds lie in the column -shift <= x <= 0, 0 <= y <= rise + 1 and are pairwise disjoint.
`sixty`       If cos N phi = 1/2, then rise > 1, shift = sigma + w/2 and len = r + w + 2 N sigma with r > 0, r^2 = 3.

Not in this file: that the real numbers contain such C and S for every even N (C = cos (pi/3N)), and that S -> 0.
-/
open Lean.Grind

set_option linter.unusedSectionVars false

namespace Step

variable {K : Type} [Field K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]

/-- (cos k phi, sin k phi) by the addition formulas, from C = cos phi and S = sin phi. -/
def dir (C S : K) : Nat → K × K
  | 0 => (1, 0)
  | k + 1 => ((dir C S k).1 * C - (dir C S k).2 * S, (dir C S k).2 * C + (dir C S k).1 * S)

/-- An affine map (s, t) ↦ (a s + b t + p, c s + d t + q). -/
structure Aff (K : Type) where
  a : K
  b : K
  p : K
  c : K
  d : K
  q : K

def Aff.app (A : Aff K) (s t : K) : K × K := (A.a * s + A.b * t + A.p, A.c * s + A.d * t + A.q)

/-- Orthogonal linear part, with determinant e. -/
def Aff.Isom (A : Aff K) (e : K) : Prop :=
  A.a * A.a + A.c * A.c = 1 ∧ A.b * A.b + A.d * A.d = 1 ∧ A.a * A.b + A.c * A.d = 0 ∧ A.a * A.d - A.b * A.c = e

/-- 1 on even numbers, -1 on odd ones. -/
def sgn : Nat → K
  | 0 => 1
  | k + 1 => - sgn k

/-- Index of the direction that becomes vertical on the panel k: k for even k, k - 1 for odd k. -/
def ix (k : Nat) : Nat := 2 * (k / 2)

theorem dir_unit (C S : K) (h : C * C + S * S = 1) (k : Nat) :
    (dir C S k).1 * (dir C S k).1 + (dir C S k).2 * (dir C S k).2 = 1 := by
  induction k with
  | zero => simp only [dir]; grind
  | succ k ih => simp only [dir]; grind

theorem dir_sin_pos (C S : K) (h : C * C + S * S = 1) (hS : 0 < S) (n : Nat)
    (hc : ∀ k, k ≤ n → 0 < (dir C S k).1) : ∀ k, k ≤ n → 0 ≤ (dir C S k).2 := by
  intro k
  induction k with
  | zero => intro _; simp only [dir]; grind
  | succ k ih =>
    intro hk
    have h1 := ih (by omega)
    have h2 := hc k (by omega)
    have h3 := hc (k + 1) hk
    have u := dir_unit C S h k
    have e : (dir C S (k+1)).2 * (dir C S k).1 = S + (dir C S (k+1)).1 * (dir C S k).2 := by
      simp only [dir]; grind
    have p : 0 ≤ (dir C S (k+1)).1 * (dir C S k).2 := OrderedRing.mul_nonneg (by grind) h1
    refine Classical.byContradiction fun hn => ?_
    have q : 0 < (-(dir C S (k+1)).2) * (dir C S k).1 := OrderedRing.mul_pos (by grind) h2
    grind

/-- Neighbouring directions differ by phi. -/
theorem dir_diff (C S : K) (h : C * C + S * S = 1) (k : Nat) :
    (dir C S (k+1)).2 * (dir C S k).1 - (dir C S (k+1)).1 * (dir C S k).2 = S ∧
    (dir C S (k+1)).2 * (dir C S k).2 + (dir C S (k+1)).1 * (dir C S k).1 = C := by
  have u := dir_unit C S h k
  constructor <;> simp only [dir] <;> grind

section Fan

variable (C S σ : K)

/-- Lower end of the fold k. -/
def bot : Nat → K
  | 0 => 0
  | k + 1 => bot k + σ

/-- Upper end of the fold k: the lower end plus tan k phi. -/
def top (k : Nat) : K := bot σ k + (dir C S k).2 / (dir C S k).1

/-- Image of the lower end of the fold k. -/
def pos : Nat → K × K
  | 0 => (0, 0)
  | k + 1 => ((pos k).1 + σ * (sgn (k+1) * (dir C S (ix (k+1))).1), (pos k).2 + σ * (dir C S (ix (k+1))).2)

/-- The map on the panel k (before the fold k), first fan and slab. -/
def pan (k : Nat) : Aff K :=
  { a := sgn k * (dir C S (ix k)).1, b := -(sgn k * (dir C S (ix k)).2),
    p := (pos C S σ k).1 - sgn k * (dir C S (ix k)).1 * bot σ k,
    c := (dir C S (ix k)).2, d := (dir C S (ix k)).1,
    q := (pos C S σ k).2 - (dir C S (ix k)).2 * bot σ k }

end Fan

theorem sgn_even (j : Nat) : (sgn (2*j) : K) = 1 := by
  induction j with
  | zero => rfl
  | succ j ih => show -(-(sgn (2*j) : K)) = 1; grind

theorem sgn_odd (j : Nat) : (sgn (2*j+1) : K) = -1 := by
  show -(sgn (2*j) : K) = -1; rw [sgn_even]

theorem ix_even (j : Nat) : ix (2*j) = 2*j := by unfold ix; omega
theorem ix_odd (j : Nat) : ix (2*j+1) = 2*j := by unfold ix; omega

/-- Two consecutive panels of the first fan agree at both ends of the fold between them. -/
theorem pan_agree (C S σ : K) (h : C * C + S * S = 1) (k : Nat) (hc : 0 < (dir C S k).1) :
    (pan C S σ k).app (bot σ k) 0 = (pan C S σ (k+1)).app (bot σ k) 0 ∧
    (pan C S σ k).app (top C S σ k) 1 = (pan C S σ (k+1)).app (top C S σ k) 1 := by
  have hk : k = 2 * (k/2) ∨ k = 2 * (k/2) + 1 := by omega
  generalize k / 2 = j at hk
  have hne : (dir C S k).1 ≠ 0 := by grind
  rcases hk with rfl | rfl
  · have T : (dir C S (2*j)).1 * ((dir C S (2*j)).2 / (dir C S (2*j)).1) = (dir C S (2*j)).2 := by grind
    simp only [Aff.app, pan, pos, bot, top, sgn_even, sgn_odd, ix_even, ix_odd, Prod.mk.injEq]
    generalize (dir C S (2*j)).2 / (dir C S (2*j)).1 = T at *
    refine ⟨⟨?_, ?_⟩, ?_, ?_⟩ <;> grind
  · have e : 2*j+1+1 = 2*(j+1) := by omega
    have T : (dir C S (2*j+1)).1 * ((dir C S (2*j+1)).2 / (dir C S (2*j+1)).1) = (dir C S (2*j+1)).2 := by grind
    have d1 := dir_diff C S h (2*j)
    have d2 := dir_diff C S h (2*j+1)
    rw [e] at d2
    simp only [Aff.app, pan, pos, bot, top, e, sgn_even, sgn_odd, ix_even, ix_odd, Prod.mk.injEq]
    generalize (dir C S (2*j+1)).2 / (dir C S (2*j+1)).1 = T at *
    have cancel : ∀ x y : K, (dir C S (2*j+1)).1 * x = (dir C S (2*j+1)).1 * y → x = y := by
      intro x y hxy
      have := congrArg (fun z => (dir C S (2*j+1)).1⁻¹ * z) hxy
      grind
    refine ⟨⟨?_, ?_⟩, ?_, ?_⟩
    · grind
    · grind
    · apply cancel; grind
    · apply cancel; grind

/-! ### The whole step: N = 2 M folds in a fan, the slab, the reflected fan -/

section Whole

variable (C S σ w : K) (M : Nat)

/-- Length of the step: tan(N phi) + 2 N sigma + w. -/
def len : K := bot σ (2*M) + bot σ (2*M) + (dir C S (2*M)).2 / (dir C S (2*M)).1 + w

/-- The folds 0, ..., 4M+1.  The second fan is the first one after (s, t) ↦ (len - s, 1 - t). -/
def fold (k : Nat) : K × K :=
  if k ≤ 2*M then (bot σ k, top C S σ k)
  else (len C S σ w M - top C S σ (4*M+1-k), len C S σ w M - bot σ (4*M+1-k))

/-- Twice the image of the centre of the strip. -/
def ctr : K × K :=
  (((pan C S σ (2*M+1)).app 0 0).1 + ((pan C S σ (2*M+1)).app (len C S σ w M) 1).1,
   ((pan C S σ (2*M+1)).app 0 0).2 + ((pan C S σ (2*M+1)).app (len C S σ w M) 1).2)

/-- The map (s, t) ↦ Z - A (len - s, 1 - t). -/
def flip (A : Aff K) : Aff K :=
  { a := A.a, b := A.b, p := (ctr C S σ w M).1 - (A.a * len C S σ w M + A.b + A.p),
    c := A.c, d := A.d, q := (ctr C S σ w M).2 - (A.c * len C S σ w M + A.d + A.q) }

/-- The map on the panel k, 0 ≤ k ≤ 4M+2.  Panel k lies between the folds k-1 and k. -/
def panel (k : Nat) : Aff K :=
  if k ≤ 2*M+1 then pan C S σ k else flip C S σ w M (pan C S σ (4*M+2-k))

/-- x-shift (a in the article) and rise (c in the article) of the step. -/
def shift : K := σ * (2 * (1 - (dir C S (2*M)).1)) + (dir C S (2*M)).1 * w
def rise : K := (ctr C S σ w M).2 - 1

end Whole

theorem flip_app (C S σ w : K) (M : Nat) (A : Aff K) (s t : K) :
    (flip C S σ w M A).app s t =
      ((ctr C S σ w M).1 - (A.app (len C S σ w M - s) (1 - t)).1,
       (ctr C S σ w M).2 - (A.app (len C S σ w M - s) (1 - t)).2) := by
  simp only [flip, Aff.app, Prod.mk.injEq]; constructor <;> grind

theorem flip_mid (C S σ w : K) (M : Nat) (s t : K) :
    (flip C S σ w M (pan C S σ (2*M+1))).app s t = (pan C S σ (2*M+1)).app s t := by
  simp only [flip, ctr, Aff.app, Prod.mk.injEq]; constructor <;> grind

/-- Consecutive panels agree on the fold between them. -/
theorem panel_agree (C S σ w : K) (M : Nat) (h : C * C + S * S = 1)
    (hc : ∀ k, k ≤ 2*M → 0 < (dir C S k).1) (k : Nat) (hk : k ≤ 4*M+1) :
    (panel C S σ w M k).app (fold C S σ w M k).1 0 = (panel C S σ w M (k+1)).app (fold C S σ w M k).1 0 ∧
    (panel C S σ w M k).app (fold C S σ w M k).2 1 = (panel C S σ w M (k+1)).app (fold C S σ w M k).2 1 := by
  by_cases h1 : k ≤ 2*M
  · have := pan_agree C S σ h k (hc k h1)
    simp only [panel, fold, h1, show k ≤ 2*M+1 by omega, show k+1 ≤ 2*M+1 by omega, ite_true]
    exact this
  · have key := pan_agree C S σ h (4*M+1-k) (hc _ (by omega))
    have e2 : 4*M+1-k+1 = 4*M+2-k := by omega
    have e3 : 4*M+2-(k+1) = 4*M+1-k := by omega
    have left : ∀ s t, (panel C S σ w M k).app s t = (flip C S σ w M (pan C S σ (4*M+2-k))).app s t := by
      intro s t
      by_cases h2 : k ≤ 2*M+1
      · have : k = 2*M+1 := by omega
        subst this
        rw [show 4*M+2-(2*M+1) = 2*M+1 by omega, flip_mid]
        simp [panel]
      · simp [panel, h2]
    have right : (panel C S σ w M (k+1)) = flip C S σ w M (pan C S σ (4*M+1-k)) := by
      simp only [panel, show ¬ (k+1 ≤ 2*M+1) by omega, ite_false, e3]
    rw [e2] at key
    rw [left, left, right]
    simp only [fold, h1, ite_false, flip_app]
    have a1 : len C S σ w M - (len C S σ w M - top C S σ (4*M+1-k)) = top C S σ (4*M+1-k) := by grind
    have a2 : len C S σ w M - (len C S σ w M - bot σ (4*M+1-k)) = bot σ (4*M+1-k) := by grind
    have a3 : (1:K) - 0 = 1 := by grind
    have a4 : (1:K) - 1 = 0 := by grind
    rw [a1, a2, a3, a4, key.1, key.2]
    exact ⟨rfl, rfl⟩

/-- The folds are strictly ordered on both edges of the strip. -/
theorem fold_mono (C S σ w : K) (M : Nat) (h : C * C + S * S = 1) (hS : 0 < S) (hσ : 0 < σ) (hw : 0 < w)
    (hc : ∀ k, k ≤ 2*M → 0 < (dir C S k).1) (k : Nat) (hk : k < 4*M+1) :
    (fold C S σ w M k).1 < (fold C S σ w M (k+1)).1 ∧ (fold C S σ w M k).2 < (fold C S σ w M (k+1)).2 := by
  have inc : ∀ i, i + 1 ≤ 2*M → bot σ i < bot σ (i+1) ∧ top C S σ i < top C S σ (i+1) := by
    intro i hi
    have p0 := hc i (by omega)
    have p1 := hc (i+1) hi
    have d := (dir_diff C S h i).1
    have t : (dir C S i).2 / (dir C S i).1 < (dir C S (i+1)).2 / (dir C S (i+1)).1 := by
      have e : ((dir C S (i+1)).2 / (dir C S (i+1)).1 - (dir C S i).2 / (dir C S i).1) * ((dir C S (i+1)).1 * (dir C S i).1) = S := by
        grind
      refine Classical.byContradiction fun hn => ?_
      have q : 0 ≤ ((dir C S i).2 / (dir C S i).1 - (dir C S (i+1)).2 / (dir C S (i+1)).1) * ((dir C S (i+1)).1 * (dir C S i).1) :=
        OrderedRing.mul_nonneg (by grind) (by have := OrderedRing.mul_pos p1 p0; grind)
      grind
    constructor
    · simp only [bot]; grind
    · simp only [top, bot]; grind
  by_cases h1 : k + 1 ≤ 2*M
  · simpa [fold, h1, show k ≤ 2*M by omega] using inc k h1
  · by_cases h2 : k ≤ 2*M
    · have : k = 2*M := by omega
      subst this
      simp only [fold, Nat.le_refl, ite_true, h1, ite_false, show 4*M+1-(2*M+1) = 2*M by omega, len, top]
      constructor <;> grind
    · have i := inc (4*M+1-(k+1)) (by omega)
      rw [show 4*M+1-(k+1)+1 = 4*M+1-k by omega] at i
      simp only [fold, h1, h2, ite_false]
      constructor <;> grind

/-- Every panel is mapped isometrically, and neighbouring panels have opposite orientations. -/
theorem panel_isom (C S σ w : K) (M : Nat) (h : C * C + S * S = 1) (k : Nat) (hk : k ≤ 4*M+2) :
    (panel C S σ w M k).Isom (sgn k) := by
  have base : ∀ i, (pan C S σ i).Isom (sgn i) := by
    intro i
    have u := dir_unit C S h (ix i)
    have hi : i = 2 * (i/2) ∨ i = 2 * (i/2) + 1 := by omega
    generalize i / 2 = j at hi
    rcases hi with rfl | rfl <;> simp only [Aff.Isom, pan, sgn_even, sgn_odd] <;>
      (refine ⟨?_, ?_, ?_, ?_⟩ <;> grind)
  by_cases h1 : k ≤ 2*M+1
  · simpa only [panel, h1, ite_true] using base k
  · have b := base (4*M+2-k)
    have e : (sgn (4*M+2-k) : K) = sgn k := by
      have hi : k = 2 * (k/2) ∨ k = 2 * (k/2) + 1 := by omega
      rcases hi with hi | hi
      · rw [show 4*M+2-k = 2*(2*M+1-k/2) by omega, hi, sgn_even, sgn_even]
      · rw [show 4*M+2-k = 2*(2*M-k/2)+1 by omega, hi, sgn_odd, sgn_odd]
    rw [e] at b
    simpa only [panel, h1, ite_false, flip, Aff.Isom] using b

/-! ### Positions of the images -/

theorem pos_succ_x (C S σ : K) (k : Nat) :
    (pos C S σ (k+1)).1 = (pos C S σ k).1 + σ * (sgn (k+1) * (dir C S (ix (k+1))).1) := rfl

theorem pos_x (C S σ : K) (j : Nat) :
    (pos C S σ (2*j)).1 = -(σ * (1 - (dir C S (2*j)).1)) ∧ (pos C S σ (2*j+1)).1 = -σ := by
  have odd : ∀ i, (pos C S σ (2*i)).1 = -(σ * (1 - (dir C S (2*i)).1)) → (pos C S σ (2*i+1)).1 = -σ := by
    intro i hi
    rw [pos_succ_x, hi, sgn_odd, ix_odd]; grind
  induction j with
  | zero =>
    have z : (pos C S σ (2*0)).1 = -(σ * (1 - (dir C S (2*0)).1)) := by
      show (0:K) = -(σ * (1 - 1)); grind
    exact ⟨z, odd 0 z⟩
  | succ j ih =>
    have a : (pos C S σ (2*(j+1))).1 = -(σ * (1 - (dir C S (2*(j+1))).1)) := by
      have e : (pos C S σ (2*(j+1))).1 = (pos C S σ (2*j+1)).1 + σ * (sgn (2*(j+1)) * (dir C S (ix (2*(j+1)))).1) := rfl
      rw [e, ih.2, sgn_even, ix_even]; grind
    exact ⟨a, odd _ a⟩

theorem C_lt_one (C S : K) (h : C * C + S * S = 1) (hS : 0 < S) : C < 1 := by
  refine Classical.byContradiction fun hn => ?_
  have q := OrderedRing.mul_pos hS hS
  have r : 0 ≤ (C - 1) * (C - 1) := OrderedRing.mul_nonneg (by grind) (by grind)
  grind

/-- cos k phi decreases. -/
theorem cos_anti (C S : K) (h : C * C + S * S = 1) (hS : 0 < S) (n : Nat)
    (hc : ∀ k, k ≤ n → 0 < (dir C S k).1) (i d : Nat) (hd : i + d ≤ n) :
    (dir C S (i+d)).1 ≤ (dir C S i).1 ∧ (0 < d → (dir C S (i+d)).1 < (dir C S i).1) := by
  have one := C_lt_one C S h hS
  induction d with
  | zero => constructor <;> intros <;> grind
  | succ d ih =>
    have p := hc (i+d) (by omega)
    have q := dir_sin_pos C S h hS n hc (i+d) (by omega)
    have a : 0 < (dir C S (i+d)).1 * (1 - C) := OrderedRing.mul_pos p (by grind)
    have b : 0 ≤ (dir C S (i+d)).2 * S := OrderedRing.mul_nonneg q (by grind)
    have e : (dir C S (i+(d+1))).1 = (dir C S (i+d)).1 * C - (dir C S (i+d)).2 * S := rfl
    have := (ih (by omega)).1
    constructor <;> intros <;> grind

/-- The lower ends of the images do not go down. -/
theorem pos_y (C S σ : K) (h : C * C + S * S = 1) (hS : 0 < S) (hσ : 0 < σ) (n : Nat)
    (hc : ∀ k, k ≤ n → 0 < (dir C S k).1) (i d : Nat) (hd : i + d ≤ n) :
    (pos C S σ i).2 ≤ (pos C S σ (i+d)).2 := by
  induction d with
  | zero => grind
  | succ d ih =>
    have q := dir_sin_pos C S h hS n hc (ix (i+d+1)) (by unfold ix; omega)
    have b := OrderedRing.mul_nonneg (show 0 ≤ σ by grind) q
    have e : (pos C S σ (i+(d+1))).2 = (pos C S σ (i+d)).2 + σ * (dir C S (ix (i+d+1))).2 := rfl
    have := ih (by omega)
    grind

/-- The point of the image of the fold k at the parameter u, 0 ≤ u ≤ 1. -/
def pt (C S σ w : K) (M k : Nat) (u : K) : K × K :=
  (panel C S σ w M k).app ((fold C S σ w M k).1 + u * ((fold C S σ w M k).2 - (fold C S σ w M k).1)) u

/-- The images of the folds of the first fan: even ones are vertical, odd ones parallel to (-S, C). -/
theorem pt_first (C S σ w : K) (M : Nat) (h : C * C + S * S = 1)
    (hc : ∀ k, k ≤ 2*M → 0 < (dir C S k).1) (u : K) :
    (∀ j, 2*j ≤ 2*M → pt C S σ w M (2*j) u =
      (-(σ * (1 - (dir C S (2*j)).1)), (pos C S σ (2*j)).2 + u / (dir C S (2*j)).1)) ∧
    (∀ j, 2*j+1 ≤ 2*M → pt C S σ w M (2*j+1) u =
      (-σ - u * S / (dir C S (2*j+1)).1, (pos C S σ (2*j+1)).2 + u * C / (dir C S (2*j+1)).1)) := by
  constructor
  · intro j hj
    have p := hc _ hj
    have un := dir_unit C S h (2*j)
    have x := (pos_x C S σ j).1
    simp only [pt, panel, fold, hj, show 2*j ≤ 2*M+1 by omega, ite_true, Aff.app, pan, top, sgn_even, ix_even, Prod.mk.injEq]
    constructor <;> grind
  · intro j hj
    have p := hc _ hj
    have dd := dir_diff C S h (2*j)
    have x := (pos_x C S σ j).2
    simp only [pt, panel, fold, hj, show 2*j+1 ≤ 2*M+1 by omega, ite_true, Aff.app, pan, top, sgn_odd, ix_odd, Prod.mk.injEq]
    constructor <;> grind

/-- Two affine maps that agree at (x, 0) and (y, 1) agree on the segment between these points. -/
theorem agree_segment (A B : Aff K) (x y v : K) (h0 : A.app x 0 = B.app x 0) (h1 : A.app y 1 = B.app y 1) :
    A.app (x + v * (y - x)) v = B.app (x + v * (y - x)) v := by
  simp only [Aff.app, Prod.mk.injEq] at *
  constructor <;> grind

/-- The images of the second fan are the reflected images of the first fan. -/
theorem pt_second (C S σ w : K) (M : Nat) (h : C * C + S * S = 1)
    (hc : ∀ k, k ≤ 2*M → 0 < (dir C S k).1) (k : Nat) (hk : k ≤ 2*M) (u : K) :
    pt C S σ w M (4*M+1-k) u =
      ((ctr C S σ w M).1 - (pt C S σ w M k (1-u)).1, (ctr C S σ w M).2 - (pt C S σ w M k (1-u)).2) := by
  have ag := pan_agree C S σ h k (hc k hk)
  have seg := agree_segment _ _ (bot σ k) (top C S σ k) (1-u) ag.1 ag.2
  have lhs : ∀ s t, (panel C S σ w M (4*M+1-k)).app s t = (flip C S σ w M (pan C S σ (k+1))).app s t := by
    intro s t
    by_cases h2 : 4*M+1-k ≤ 2*M+1
    · have : k = 2*M := by omega
      subst this
      rw [flip_mid, show 4*M+1-2*M = 2*M+1 by omega]
      simp [panel]
    · simp only [panel, h2, ite_false, show 4*M+2-(4*M+1-k) = k+1 by omega]
  have f1 : fold C S σ w M (4*M+1-k) = (len C S σ w M - top C S σ k, len C S σ w M - bot σ k) := by
    simp only [fold, show ¬ (4*M+1-k ≤ 2*M) by omega, ite_false, show 4*M+1-(4*M+1-k) = k by omega]
  have r : pt C S σ w M k (1-u) = (pan C S σ k).app (bot σ k + (1-u) * (top C S σ k - bot σ k)) (1-u) := by
    simp only [pt, panel, fold, hk, show k ≤ 2*M+1 by omega, ite_true]
  rw [r, seg]
  simp only [pt, f1]
  rw [lhs, flip_app]
  have e : len C S σ w M - (len C S σ w M - top C S σ k + u * (len C S σ w M - bot σ k - (len C S σ w M - top C S σ k)))
      = bot σ k + (1-u) * (top C S σ k - bot σ k) := by grind
  rw [e]

/-- The centre: x-shift and rise in closed form. -/
theorem ctr_eq (C S σ w : K) (M : Nat) (h : C * C + S * S = 1) (hc : 0 < (dir C S (2*M)).1) :
    (ctr C S σ w M).1 = -shift C S σ w M ∧
    (ctr C S σ w M).2 = 2 * (pos C S σ (2*M)).2 + 1 / (dir C S (2*M)).1 + (dir C S (2*M)).2 * w := by
  have u := dir_unit C S h (2*M)
  have x := pos_x C S σ M
  have y : (pos C S σ (2*M+1)).2 = (pos C S σ (2*M)).2 + σ * (dir C S (ix (2*M+1))).2 := rfl
  rw [ix_odd] at y
  simp only [ctr, shift, Aff.app, pan, sgn_odd, ix_odd, len, y, x.2, bot]
  constructor <;> grind

theorem div_bounds (c c' u S : K) (h' : 0 < c') (hcc : c' ≤ c) (h0 : 0 ≤ u) (h1 : u ≤ 1) (hS : 0 ≤ S) :
    0 ≤ u * S / c ∧ u * S / c ≤ S / c' := by
  have us : 0 ≤ u * S := OrderedRing.mul_nonneg h0 hS
  have us' : 0 ≤ (1 - u) * S := OrderedRing.mul_nonneg (by grind) hS
  have q : u * S / c * c = u * S := by grind
  have r : S / c' * c' = S := by grind
  generalize u * S / c = Q at *
  generalize S / c' = R at *
  have hQ : 0 ≤ Q := by
    refine Classical.byContradiction fun hn => ?_
    have := OrderedRing.mul_pos (show 0 < -Q by grind) (show 0 < c by grind)
    grind
  refine ⟨hQ, Classical.byContradiction fun hn => ?_⟩
  have a := OrderedRing.mul_pos (show 0 < Q - R by grind) h'
  have b := OrderedRing.mul_nonneg hQ (show 0 ≤ c - c' by grind)
  grind

/-- The first fan lies in a thin column. -/
theorem first_box (C S σ w : K) (M : Nat) (h : C * C + S * S = 1) (hS : 0 < S) (hσ : 0 < σ)
    (hc : ∀ k, k ≤ 2*M → 0 < (dir C S k).1) (hC : 0 ≤ C) (k : Nat) (hk : k ≤ 2*M) (u : K) (h0 : 0 ≤ u) (h1 : u ≤ 1) :
    -σ - S / (dir C S (2*M)).1 ≤ (pt C S σ w M k u).1 ∧ (pt C S σ w M k u).1 ≤ 0 ∧
    0 ≤ (pt C S σ w M k u).2 ∧ (pt C S σ w M k u).2 ≤ (pos C S σ (2*M)).2 + 1 / (dir C S (2*M)).1 := by
  have pf := pt_first C S σ w M h hc u
  have ck := hc k hk
  have cn := hc (2*M) (Nat.le_refl _)
  have mono := (cos_anti C S h hS (2*M) hc k (2*M-k) (by omega)).1
  rw [show k + (2*M-k) = 2*M by omega] at mono
  have top1 := (cos_anti C S h hS (2*M) hc 0 k (by omega)).1
  rw [Nat.zero_add] at top1
  have one : (dir C S 0).1 = 1 := rfl
  rw [one] at top1
  have y0 := pos_y C S σ h hS hσ (2*M) hc 0 k (by omega)
  have y1 := pos_y C S σ h hS hσ (2*M) hc k (2*M-k) (by omega)
  rw [show k + (2*M-k) = 2*M by omega] at y1
  rw [Nat.zero_add] at y0
  have z : (pos C S σ 0).2 = 0 := rfl
  rw [z] at y0
  have a := div_bounds (dir C S k).1 (dir C S (2*M)).1 u S cn mono h0 h1 (by grind)
  have a' := div_bounds (dir C S (2*M)).1 (dir C S (2*M)).1 1 S cn (by grind) (by grind) (by grind) (by grind)
  have b := div_bounds (dir C S k).1 (dir C S (2*M)).1 u 1 cn mono h0 h1 (by grind)
  have C1 := C_lt_one C S h hS
  have d := div_bounds (dir C S k).1 (dir C S (2*M)).1 u C cn mono h0 h1 hC
  have d' : C / (dir C S (2*M)).1 ≤ 1 / (dir C S (2*M)).1 := by
    have t := div_bounds (dir C S (2*M)).1 (dir C S (2*M)).1 C 1 cn (by grind) hC (by grind) (by grind)
    grind
  have m : 0 ≤ σ * (1 - (dir C S k).1) := OrderedRing.mul_nonneg (by grind) (by grind)
  have m' : 0 < σ * (dir C S k).1 := OrderedRing.mul_pos hσ ck
  have hi : k = 2 * (k/2) ∨ k = 2 * (k/2) + 1 := by omega
  generalize k / 2 = j at hi
  rcases hi with rfl | rfl
  · rw [pf.1 j hk]; refine ⟨?_, ?_, ?_, ?_⟩ <;> grind
  · rw [pf.2 j hk]; refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- The lower ends of the odd folds have different heights. -/
theorem odd_up (C S σ : K) (h : C * C + S * S = 1) (hS : 0 < S) (hσ : 0 < σ) (n : Nat)
    (hc : ∀ k, k ≤ n → 0 < (dir C S k).1) (i j : Nat) (hij : i < j) (hj : 2*j+1 ≤ n) :
    (pos C S σ (2*i+1)).2 < (pos C S σ (2*j+1)).2 := by
  have a := pos_y C S σ h hS hσ n hc (2*i+1) (2*j-(2*i+1)) (by omega)
  rw [show 2*i+1 + (2*j-(2*i+1)) = 2*j by omega] at a
  have e : (pos C S σ (2*j+1)).2 = (pos C S σ (2*j)).2 + σ * (dir C S (ix (2*j+1))).2 := rfl
  rw [ix_odd] at e
  -- sin (2 j phi) > 0
  have p0 := hc (2*j-1) (by omega)
  have p1 := hc (2*j) (by omega)
  have q := dir_sin_pos C S h hS n hc (2*j-1) (by omega)
  have d := (dir_diff C S h (2*j-1)).1
  rw [show 2*j-1+1 = 2*j by omega] at d
  have s : 0 < (dir C S (2*j)).2 := by
    refine Classical.byContradiction fun hn => ?_
    have x := OrderedRing.mul_nonneg (show 0 ≤ -(dir C S (2*j)).2 by grind) (show 0 ≤ (dir C S (2*j-1)).1 by grind)
    have y := OrderedRing.mul_nonneg (show 0 ≤ (dir C S (2*j)).1 by grind) q
    grind
  have := OrderedRing.mul_pos hσ s
  grind

/-- Different folds of the first fan have disjoint images. -/
theorem first_disjoint (C S σ w : K) (M : Nat) (h : C * C + S * S = 1) (hS : 0 < S) (hσ : 0 < σ)
    (hc : ∀ k, k ≤ 2*M → 0 < (dir C S k).1) (i j : Nat) (hij : i < j) (hj : j ≤ 2*M)
    (u v : K) (hu : 0 ≤ u) (hv : 0 ≤ v) : pt C S σ w M i u ≠ pt C S σ w M j v := by
  intro eq
  have pu := pt_first C S σ w M h hc u
  have pv := pt_first C S σ w M h hc v
  have ci := hc i (by omega)
  have cj := hc j hj
  have x := congrArg Prod.fst eq
  have y := congrArg Prod.snd eq
  have nn : ∀ a c : K, 0 ≤ a → 0 < c → 0 ≤ a * S / c := by
    intro a c ha hc
    have t := OrderedRing.mul_nonneg ha (show 0 ≤ S by grind)
    have q : a * S / c * c = a * S := by grind
    refine Classical.byContradiction fun hn => ?_
    have := OrderedRing.mul_pos (show 0 < -(a * S / c) by grind) hc
    grind
  have hi : i = 2 * (i/2) ∨ i = 2 * (i/2) + 1 := by omega
  have hj' : j = 2 * (j/2) ∨ j = 2 * (j/2) + 1 := by omega
  generalize i / 2 = a at hi
  generalize j / 2 = b at hj'
  have mi := OrderedRing.mul_pos hσ ci
  have mj := OrderedRing.mul_pos hσ cj
  rcases hi with rfl | rfl <;> rcases hj' with rfl | rfl
  · rw [pu.1 a (by omega), pv.1 b hj] at x
    have m := (cos_anti C S h hS (2*M) hc (2*a) (2*b-2*a) (by omega)).2 (by omega)
    rw [show 2*a + (2*b-2*a) = 2*b by omega] at m
    have := OrderedRing.mul_pos hσ (show 0 < (dir C S (2*a)).1 - (dir C S (2*b)).1 by grind)
    simp only at x; grind
  · rw [pu.1 a (by omega), pv.2 b hj] at x
    have := nn v _ hv cj
    simp only at x; grind
  · rw [pu.2 a (by omega), pv.1 b hj] at x
    have := nn u _ hu ci
    simp only at x; grind
  · rw [pu.2 a (by omega), pv.2 b hj] at x y
    simp only at x y
    have up := odd_up C S σ h hS hσ (2*M) hc a b (by omega) hj
    have t : u / (dir C S (2*a+1)).1 = v / (dir C S (2*b+1)).1 := by
      have : S * (u / (dir C S (2*a+1)).1) = S * (v / (dir C S (2*b+1)).1) := by grind
      have := congrArg (fun z => S⁻¹ * z) this
      grind
    grind

/-- **The step lemma** for a fixed fan.  K is any ordered field, C and S play the roles of cos phi and sin phi, the
fan has the folds 0, ..., 2M with cos (2 M phi) > 0, and the slab is wide enough. -/
theorem step_lemma (C S σ w : K) (M : Nat) (hM : 1 ≤ M) (h : C * C + S * S = 1) (hS : 0 < S) (hσ : 0 < σ)
    (hc : ∀ k, k ≤ 2*M → 0 < (dir C S k).1)
    (hw : 2 * σ * (dir C S (2*M)).1 + 2 * (S / (dir C S (2*M)).1) < (dir C S (2*M)).1 * w) :
    -- the first and the last fold are perpendicular to the strip, and the folds do not meet
    fold C S σ w M 0 = (0, 0) ∧ fold C S σ w M (4*M+1) = (len C S σ w M, len C S σ w M) ∧
    (∀ k, k < 4*M+1 → (fold C S σ w M k).1 < (fold C S σ w M (k+1)).1 ∧ (fold C S σ w M k).2 < (fold C S σ w M (k+1)).2) ∧
    -- the panels are mapped by isometries of alternating orientation that agree on the folds
    (∀ k, k ≤ 4*M+2 → (panel C S σ w M k).Isom (sgn k)) ∧
    (∀ k, k ≤ 4*M+1 → ∀ u, (panel C S σ w M k).app ((fold C S σ w M k).1 + u * ((fold C S σ w M k).2 - (fold C S σ w M k).1)) u
        = (panel C S σ w M (k+1)).app ((fold C S σ w M k).1 + u * ((fold C S σ w M k).2 - (fold C S σ w M k).1)) u) ∧
    -- the strip comes in on one floor and leaves on the other one
    (∀ s t, (panel C S σ w M 0).app s t = (s, t)) ∧
    (∀ s t, (panel C S σ w M (4*M+2)).app s t = (s - len C S σ w M - shift C S σ w M, rise C S σ w M + t)) ∧
    0 < shift C S σ w M ∧ 1 / (dir C S (2*M)).1 - 1 < rise C S σ w M ∧
    -- the images of the folds lie in a thin column and are disjoint
    (∀ k, k ≤ 4*M+1 → ∀ u, 0 ≤ u → u ≤ 1 → -shift C S σ w M ≤ (pt C S σ w M k u).1 ∧ (pt C S σ w M k u).1 ≤ 0 ∧
        0 ≤ (pt C S σ w M k u).2 ∧ (pt C S σ w M k u).2 ≤ rise C S σ w M + 1) ∧
    (∀ i j, i < j → j ≤ 4*M+1 → ∀ u v, 0 ≤ u → u ≤ 1 → 0 ≤ v → v ≤ 1 → pt C S σ w M i u ≠ pt C S σ w M j v) := by
  have cn := hc (2*M) (Nat.le_refl _)
  have hC : 0 ≤ C := by
    have := hc 1 (by omega)
    simp only [dir] at this; grind
  have sq : 0 < S / (dir C S (2*M)).1 := by
    have q : S / (dir C S (2*M)).1 * (dir C S (2*M)).1 = S := by grind
    refine Classical.byContradiction fun hn => ?_
    have := OrderedRing.mul_nonneg (show 0 ≤ -(S / (dir C S (2*M)).1) by grind) (show 0 ≤ (dir C S (2*M)).1 by grind)
    grind
  have w0 : 0 < w := by
    have t := OrderedRing.mul_pos hσ cn
    refine Classical.byContradiction fun hn => ?_
    have := OrderedRing.mul_nonneg (show 0 ≤ (dir C S (2*M)).1 by grind) (show 0 ≤ -w by grind)
    grind
  have cz := ctr_eq C S σ w M h cn
  have wide : 2 * σ + 2 * (S / (dir C S (2*M)).1) < shift C S σ w M := by simp only [shift]; grind
  have box := first_box C S σ w M h hS hσ hc hC
  have sec := pt_second C S σ w M h hc
  have y0 := pos_y C S σ h hS hσ (2*M) hc 0 (2*M) (by omega)
  rw [Nat.zero_add] at y0
  have z : (pos C S σ 0).2 = 0 := rfl
  rw [z] at y0
  have sn := dir_sin_pos C S h hS (2*M) hc (2*M) (Nat.le_refl _)
  -- sin (2 M phi) > 0, as in odd_up
  have snp : 0 < (dir C S (2*M)).2 := by
    have q := dir_sin_pos C S h hS (2*M) hc (2*M-1) (by omega)
    have p0 := hc (2*M-1) (by omega)
    have d := (dir_diff C S h (2*M-1)).1
    rw [show 2*M-1+1 = 2*M by omega] at d
    refine Classical.byContradiction fun hn => ?_
    have x := OrderedRing.mul_nonneg (show 0 ≤ -(dir C S (2*M)).2 by grind) (show 0 ≤ (dir C S (2*M-1)).1 by grind)
    have y := OrderedRing.mul_nonneg (show 0 ≤ (dir C S (2*M)).1 by grind) q
    grind
  have sw := OrderedRing.mul_pos snp w0
  have one : 0 < 1 / (dir C S (2*M)).1 := by
    refine Classical.byContradiction fun hn => ?_
    have := OrderedRing.mul_nonneg (show 0 ≤ -(1 / (dir C S (2*M)).1) by grind) (show 0 ≤ (dir C S (2*M)).1 by grind)
    grind
  refine ⟨?_, ?_, fold_mono C S σ w M h hS hσ w0 hc, panel_isom C S σ w M h, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp only [fold, Nat.zero_le, ite_true, bot, top, dir, Prod.mk.injEq]; constructor <;> grind
  · simp only [fold, show ¬ (4*M+1 ≤ 2*M) by omega, ite_false, Nat.sub_self, bot, top, dir, Prod.mk.injEq]; constructor <;> grind
  · intro k hk u
    have a := panel_agree C S σ w M h hc k hk
    exact agree_segment _ _ _ _ u a.1 a.2
  · intro s t
    have i0 : ix 0 = 0 := rfl
    simp only [panel, Nat.zero_le, ite_true, Aff.app, pan, pos, sgn, i0, bot, dir, Prod.mk.injEq]
    constructor <;> grind
  · intro s t
    have e : panel C S σ w M (4*M+2) = flip C S σ w M (pan C S σ 0) := by
      simp only [panel, show ¬ (4*M+2 ≤ 2*M+1) by omega, ite_false, Nat.sub_self]
    rw [e, flip_app, cz.1]
    have i0 : ix 0 = 0 := rfl
    simp only [Aff.app, pan, pos, sgn, i0, bot, dir, rise, Prod.mk.injEq]
    constructor <;> grind
  · grind
  · simp only [rise, cz.2]; grind
  · intro k hk u u0 u1
    by_cases hk' : k ≤ 2*M
    · have b := box k hk' u u0 u1
      simp only [rise, cz.2]
      refine ⟨?_, ?_, ?_, ?_⟩ <;> grind
    · have b := box (4*M+1-k) (by omega) (1-u) (by grind) (by grind)
      have s := sec (4*M+1-k) (by omega) u
      rw [show 4*M+1-(4*M+1-k) = k by omega] at s
      rw [s]
      simp only [rise, cz.1, cz.2]
      refine ⟨?_, ?_, ?_, ?_⟩ <;> grind
  · intro i j hij hj u v u0 u1 v0 v1
    by_cases hj' : j ≤ 2*M
    · exact first_disjoint C S σ w M h hS hσ hc i j hij hj' u v u0 v0
    · have sj := sec (4*M+1-j) (by omega) v
      rw [show 4*M+1-(4*M+1-j) = j by omega] at sj
      by_cases hi' : i ≤ 2*M
      · have b := box i hi' u u0 u1
        have b' := box (4*M+1-j) (by omega) (1-v) (by grind) (by grind)
        intro eq
        have x := congrArg Prod.fst eq
        rw [sj] at x
        simp only [cz.1] at x
        grind
      · have si := sec (4*M+1-i) (by omega) u
        rw [show 4*M+1-(4*M+1-i) = i by omega] at si
        have d := first_disjoint C S σ w M h hS hσ hc (4*M+1-j) (4*M+1-i) (by omega) (by omega) (1-v) (1-u) (by grind) (by grind)
        intro eq
        apply d
        rw [si, sj] at eq
        have x := congrArg Prod.fst eq
        have y := congrArg Prod.snd eq
        simp only at x y
        exact Prod.ext (by grind) (by grind)

attribute [local instance] Semiring.natCast

/-- The lower end of the fold k is k sigma. -/
theorem bot_eq (σ : K) (k : Nat) : bot σ k = (k : K) * σ := by
  induction k with
  | zero => simp only [bot]; grind
  | succ k ih => simp only [bot, ih]; grind

/-- **The angle 60°.**  If cos (2 M phi) = 1/2, then the step rises by more than 1, and its length is
2 (2M) sigma + w + r with r > 0 and r² = 3. -/
theorem sixty (C S σ w : K) (M : Nat) (hM : 1 ≤ M) (h : C * C + S * S = 1) (hS : 0 < S) (hσ : 0 < σ)
    (hc : ∀ k, k ≤ 2*M → 0 < (dir C S k).1) (h60 : 2 * (dir C S (2*M)).1 = 1) (hw : 2 * σ + 8 * S < w) :
    1 < rise C S σ w M ∧ shift C S σ w M = σ + w / 2 ∧
    ∃ r : K, 0 < r ∧ r * r = 3 ∧ len C S σ w M = r + w + 2 * ((2 * M : Nat) : K) * σ := by
  have cn := hc (2*M) (Nat.le_refl _)
  have c2 : (dir C S (2*M)).1 = 1/2 := by grind
  have u := dir_unit C S h (2*M)
  have e : S / (dir C S (2*M)).1 = 2 * S := by rw [c2]; grind
  have big := step_lemma C S σ w M hM h hS hσ hc (by rw [e, c2]; grind)
  have r1 := big.2.2.2.2.2.2.2.2.1
  have two : (1:K) / (1/2) = 2 := by grind
  refine ⟨by rw [c2, two] at r1; grind, by simp only [shift, c2]; grind, (dir C S (2*M)).2 / (dir C S (2*M)).1, ?_, ?_, ?_⟩
  · have mono := (fold_mono C S σ w M h hS hσ (by grind) hc)
    have sn := dir_sin_pos C S h hS (2*M) hc (2*M) (Nat.le_refl _)
    rw [c2] at u ⊢
    have : (dir C S (2*M)).2 ≠ 0 := by intro z; rw [z] at u; grind
    grind
  · rw [c2] at u ⊢; grind
  · simp only [len, bot_eq]; grind

/-! ### Controls: the definitions on numbers -/

/-- tan(phi/2) = 1/10 and M = 1: the hypotheses of `step_lemma` can be satisfied, here by rational numbers. -/
theorem example_hyp : (99/101 : Rat) * (99/101) + (20/101) * (20/101) = 1 ∧ (0:Rat) < 20/101 ∧
    (∀ k, k ≤ 2*1 → 0 < (dir (99/101 : Rat) (20/101) k).1) ∧
    2 * (1/1000) * (dir (99/101 : Rat) (20/101) (2*1)).1 + 2 * ((20/101) / (dir (99/101 : Rat) (20/101) (2*1)).1)
      < (dir (99/101 : Rat) (20/101) (2*1)).1 * 1 := by
  refine ⟨by grind, by grind, ?_, ?_⟩
  · intro k hk
    have : k = 0 ∨ k = 1 ∨ k = 2 := by omega
    rcases this with rfl | rfl | rfl <;> simp only [dir] <;> grind
  · simp only [dir]; grind

end Step

#print axioms Step.step_lemma
#print axioms Step.sixty
#print axioms Step.example_hyp
