/-
Lemma 5 (the tube lemma) of "Bridge number bounds ribbonlength from below",
for piecewise linear data.  Lean 4, no Mathlib.

Data: vertices (F_j, h_j); on each edge |F_{j+1} - F_j| <= |h_{j+1} - h_j|.
All coordinates are integers divisible by 4 (rational data can be scaled).
At a vertex the lazy curve is given by formula (1) of the paper.  As a function
of x it is linear between neighbouring even integers, and the number of turns
T(x) is constant there.  So the integral of T is twice the sum of T over the odd
integers, and "integral T dx <= 2 Var h" becomes "sum over odd x of T(x) <= Var h".
-/
namespace Tube

/-- A vertex of the data. -/
structure Vertex where
  F : Int
  h : Int

/-- |a - b| -/
def dist (a b : Int) : Int := if a ≤ b then b - a else a - b

/-- The lazy curve at a fixed x: height, last direction (0 = never moved), turns. -/
structure St where
  g : Int
  dir : Int
  turns : Int

/-- Formula (1): the state after the edge that ends at q. -/
def step (x : Int) (s : St) (p q : Vertex) : St :=
  if p.h < q.h then
    if s.g < q.h - dist q.F x then
      ⟨q.h - dist q.F x, 1, if s.dir = -1 then s.turns + 1 else s.turns⟩
    else s
  else
    if q.h + dist q.F x < s.g then
      ⟨q.h + dist q.F x, -1, if s.dir = 1 then s.turns + 1 else s.turns⟩
    else s

/-- The state at the end of the path `p, l`. -/
def run (x : Int) : St → Vertex → List Vertex → St
  | s, _, [] => s
  | s, p, q :: l => run x (step x s p q) q l

/-- The hypotheses on the data. -/
def Admissible : Vertex → List Vertex → Prop
  | p, [] => p.F % 4 = 0 ∧ p.h % 4 = 0
  | p, q :: l => p.F % 4 = 0 ∧ p.h % 4 = 0 ∧ dist p.F q.F ≤ dist p.h q.h ∧ Admissible q l

/-- Total variation of h. -/
def var : Vertex → List Vertex → Int
  | _, [] => 0
  | p, q :: l => dist p.h q.h + var q l

/-- Sum of f over the n odd integers a+1, a+3, ..., a+2n-1 (a even). -/
def sumOdd (f : Int → Int) (a : Int) : Nat → Int
  | 0 => 0
  | n + 1 => sumOdd f a n + f (a + 2 * n + 1)

/-- One cell [x-1, x+1] at a vertex (A, H): the state is linear on the cell, with
slope 0 if the point never moved and slope 1 or -1 otherwise, and lies in the tube. -/
def Cell (A H x a b c d : Int) : Prop :=
  (H - dist A (x-1) ≤ a ∧ a ≤ H + dist A (x-1)) ∧
  (H - dist A x ≤ b ∧ b ≤ H + dist A x) ∧
  (H - dist A (x+1) ≤ c ∧ c ≤ H + dist A (x+1)) ∧
  ((d = 0 ∧ a = b ∧ b = c ∧ b % 4 = 0) ∨
   ((d = 1 ∨ d = -1) ∧ (a - (x-1)) % 4 = 0 ∧ ((b = a + 1 ∧ c = b + 1) ∨ (b = a - 1 ∧ c = b - 1))))

/-- "loaded" in the sense of the paper, as 0 or 1: direction * slope * (F - x) < 0. -/
def loaded (A x b c d : Int) : Int :=
  if (d = 1 ∧ ((x < A ∧ c < b) ∨ (A < x ∧ b < c))) ∨
     (d = -1 ∧ ((x < A ∧ b < c) ∨ (A < x ∧ c < b))) then 1 else 0

def clamp (lo hi t : Int) : Int := if t < lo then lo else if hi < t then hi else t

/-- What one edge does to a value, going up. -/
def up (A1 H1 x g : Int) : Int := if g < H1 - dist A1 x then H1 - dist A1 x else g

theorem dist_right {a b : Int} (h : b ≤ a) : dist a b = a - b := by
  unfold dist; split <;> omega

theorem dist_left {a b : Int} (h : a ≤ b) : dist a b = b - a := by
  unfold dist; split <;> omega

theorem dist_bounds {a b c : Int} (h : dist a b ≤ c) : b - a ≤ c ∧ a - b ≤ c := by
  unfold dist at h; split at h <;> omega

theorem up_cases (A1 H1 x g : Int) :
    (g < H1 - dist A1 x ∧ up A1 H1 x g = H1 - dist A1 x) ∨
    (H1 - dist A1 x ≤ g ∧ up A1 H1 x g = g) := by
  unfold up; split
  · exact Or.inl ⟨by assumption, rfl⟩
  · exact Or.inr ⟨by omega, rfl⟩

/-- On a cell x ± 1 with x odd and A even, |A - .| is linear. -/
theorem dist_cell {A x : Int} (hx : x % 2 = 1) (hA : A % 4 = 0) :
    (x < A ∧ dist A (x-1) = A - (x-1) ∧ dist A x = A - x ∧ dist A (x+1) = A - (x+1)) ∨
    (A < x ∧ dist A (x-1) = (x-1) - A ∧ dist A x = x - A ∧ dist A (x+1) = (x+1) - A) := by
  rcases Int.lt_or_gt_of_ne (show x ≠ A by omega) with h | h
  · exact Or.inl ⟨h, dist_right (by omega), dist_right (by omega), dist_right (by omega)⟩
  · exact Or.inr ⟨h, dist_left (by omega), dist_left (by omega), dist_left (by omega)⟩

/-- If the middle of a cell is pushed, the whole cell lies on the edge of the tube
afterwards; if it is not pushed, nothing changes in the cell. -/
theorem push_all {A1 H1 x a b c d : Int} (hx : x % 2 = 1)
    (hA1 : A1 % 4 = 0) (hH1 : H1 % 4 = 0)
    (h7 : (d = 0 ∧ a = b ∧ b = c ∧ b % 4 = 0) ∨
      ((d = 1 ∨ d = -1) ∧ (a - (x-1)) % 4 = 0 ∧
        ((b = a + 1 ∧ c = b + 1) ∨ (b = a - 1 ∧ c = b - 1)))) :
    (b < H1 - dist A1 x ∧ up A1 H1 (x-1) a = H1 - dist A1 (x-1) ∧
      up A1 H1 x b = H1 - dist A1 x ∧ up A1 H1 (x+1) c = H1 - dist A1 (x+1)) ∨
    (H1 - dist A1 x ≤ b ∧ up A1 H1 (x-1) a = a ∧ up A1 H1 x b = b ∧
      up A1 H1 (x+1) c = c) := by
  have ua := up_cases A1 H1 (x-1) a
  have ub := up_cases A1 H1 x b
  have uc := up_cases A1 H1 (x+1) c
  rcases dist_cell hx hA1 with ⟨k, e1, e2, e3⟩ | ⟨k, e1, e2, e3⟩ <;>
  rw [e1] at ua ⊢ <;> rw [e2] at ub ⊢ <;> rw [e3] at uc ⊢ <;>
  rcases ub with ⟨ub, vb⟩ | ⟨ub, vb⟩
  all_goals first
    | (refine Or.inl ⟨ub, ?_, vb, ?_⟩ <;>
        rcases h7 with ⟨_, h8, h9, h10⟩ | ⟨_, h9, ⟨h10, h11⟩ | ⟨h10, h11⟩⟩ <;> omega)
    | (refine Or.inr ⟨ub, ?_, vb, ?_⟩ <;>
        rcases h7 with ⟨_, h8, h9, h10⟩ | ⟨_, h9, ⟨h10, h11⟩ | ⟨h10, h11⟩⟩ <;> omega)

/-- The cell stays linear when it is pushed up. -/
theorem cell_up {A0 H0 A1 H1 x a b c d : Int} (hx : x % 2 = 1)
    (hA0 : A0 % 4 = 0) (hA1 : A1 % 4 = 0) (hH1 : H1 % 4 = 0)
    (hd : dist A0 A1 ≤ H1 - H0) (hc : Cell A0 H0 x a b c d) :
    Cell A1 H1 x (up A1 H1 (x-1) a) (up A1 H1 x b) (up A1 H1 (x+1) c)
      (if b < H1 - dist A1 x then 1 else d) := by
  obtain ⟨hd1, hd2⟩ := dist_bounds hd
  obtain ⟨⟨h1, h2⟩, ⟨h3, h4⟩, ⟨h5, h6⟩, h7⟩ := hc
  rcases push_all hx hA1 hH1 h7 with ⟨p, ea, eb, ec⟩ | ⟨p, ea, eb, ec⟩
  · rw [ea, eb, ec, ite_eq_left p]
    rcases dist_cell hx hA1 with ⟨k, e1, e2, e3⟩ | ⟨k, e1, e2, e3⟩ <;>
      unfold Cell <;> rw [e1, e2, e3] <;>
      refine ⟨by omega, by omega, by omega, Or.inr ⟨Or.inl rfl, by omega, by omega⟩⟩
  · have hn : ¬ b < H1 - dist A1 x := by omega
    have pa : H1 - dist A1 (x-1) ≤ a := by
      rcases up_cases A1 H1 (x-1) a with ⟨_, v⟩ | ⟨v, _⟩ <;> omega
    have pc : H1 - dist A1 (x+1) ≤ c := by
      rcases up_cases A1 H1 (x+1) c with ⟨_, v⟩ | ⟨v, _⟩ <;> omega
    rw [ea, eb, ec, ite_eq_right hn]
    refine ⟨⟨pa, ?_⟩, ⟨p, ?_⟩, ⟨pc, ?_⟩, h7⟩ <;> clear h7 ea eb ec pa pc p hn
    all_goals
      rcases dist_cell hx hA1 with ⟨k, e1, e2, e3⟩ | ⟨k, e1, e2, e3⟩ <;>
      rcases dist_cell hx hA0 with ⟨m, f1, f2, f3⟩ | ⟨m, f1, f2, f3⟩ <;> omega

theorem clamp_cases (lo hi t : Int) :
    (t < lo ∧ clamp lo hi t = lo) ∨ (lo ≤ t ∧ hi < t ∧ clamp lo hi t = hi) ∨
    (lo ≤ t ∧ t ≤ hi ∧ clamp lo hi t = t) := by
  unfold clamp; split
  · exact Or.inl ⟨by assumption, rfl⟩
  · split
    · exact Or.inr (Or.inl ⟨by omega, by assumption, rfl⟩)
    · exact Or.inr (Or.inr ⟨by omega, by omega, rfl⟩)

theorem clamp_mono {lo hi s t : Int} (h : lo ≤ hi) (hst : s ≤ t) :
    clamp lo hi s ≤ clamp lo hi t := by
  have h1 := clamp_cases lo hi s; have h2 := clamp_cases lo hi t; omega

theorem clamp_id {lo hi t : Int} (h1 : lo ≤ t) (h2 : t ≤ hi) : clamp lo hi t = t := by
  have := clamp_cases lo hi t; omega

theorem clamp_range {lo hi : Int} (h : lo ≤ hi) (t : Int) :
    lo ≤ clamp lo hi t ∧ clamp lo hi t ≤ hi := by
  have := clamp_cases lo hi t; omega

theorem loaded_cases (A x b c d : Int) :
    (((d = 1 ∧ ((x < A ∧ c < b) ∨ (A < x ∧ b < c))) ∨
      (d = -1 ∧ ((x < A ∧ b < c) ∨ (A < x ∧ c < b)))) ∧ loaded A x b c d = 1) ∨
    (¬ ((d = 1 ∧ ((x < A ∧ c < b) ∨ (A < x ∧ b < c))) ∨
      (d = -1 ∧ ((x < A ∧ b < c) ∨ (A < x ∧ c < b)))) ∧ loaded A x b c d = 0) := by
  unfold loaded; split
  · exact Or.inl ⟨by assumption, rfl⟩
  · exact Or.inr ⟨by assumption, rfl⟩

/-- The potential for item (iii): how far e has come on the way between A0 and A1. -/
def mid (A0 A1 e : Int) : Int := if A0 ≤ A1 then clamp A0 A1 e else clamp A1 A0 e

theorem mid_mono {A0 A1 e e' : Int} (h : e ≤ e') : mid A0 A1 e ≤ mid A0 A1 e' := by
  unfold mid; split <;> exact clamp_mono (by omega) h

/-- The sum of the potentials for the items (i), (ii) and (iii) of the proof. -/
def pot (A0 H0 A1 H1 e g : Int) : Int :=
  clamp (H0 + A0) (H1 + A1) (g + e) - clamp (H0 - A0) (H1 - A1) (g - e) + 2 * mid A0 A1 e

/-- The change of the potential over a cell pays for a turn and for new loaded points. -/
theorem cell_ineq {A0 H0 A1 H1 x a b c d : Int} (hx : x % 2 = 1)
    (hA0 : A0 % 4 = 0) (hH0 : H0 % 4 = 0) (hA1 : A1 % 4 = 0) (hH1 : H1 % 4 = 0)
    (hd : dist A0 A1 ≤ H1 - H0) (hc : Cell A0 H0 x a b c d) :
    4 * (if b < H1 - dist A1 x then (if d = -1 then 1 else 0) else 0)
      + 4 * loaded A1 x (up A1 H1 x b) (up A1 H1 (x+1) c) (if b < H1 - dist A1 x then 1 else d)
    ≤ 4 * loaded A0 x b c d + (pot A0 H0 A1 H1 (x+1) c - pot A0 H0 A1 H1 (x-1) a) := by
  obtain ⟨hd1, hd2⟩ := dist_bounds hd
  obtain ⟨⟨h1, h2⟩, ⟨h3, h4⟩, ⟨h5, h6⟩, h7⟩ := hc
  have hs : a - 1 ≤ b ∧ b ≤ a + 1 ∧ b - 1 ≤ c ∧ c ≤ b + 1 := by omega
  -- all three potentials are monotone along the cell
  have mV : clamp (H0 - A0) (H1 - A1) (c - (x+1)) ≤ clamp (H0 - A0) (H1 - A1) (a - (x-1)) :=
    clamp_mono (by omega) (by omega)
  have mW : clamp (H0 + A0) (H1 + A1) (a + (x-1)) ≤ clamp (H0 + A0) (H1 + A1) (c + (x+1)) :=
    clamp_mono (by omega) (by omega)
  have mM : mid A0 A1 (x-1) ≤ mid A0 A1 (x+1) := mid_mono (by omega)
  -- between A0 and A1 the third one grows by 2
  have mid1 : (A0 < x ∧ x < A1) ∨ (A1 < x ∧ x < A0) → mid A0 A1 (x+1) = mid A0 A1 (x-1) + 2 := by
    intro h; unfold mid
    rcases h with ⟨u, v⟩ | ⟨u, v⟩
    · rw [ite_eq_left (show A0 ≤ A1 by omega), ite_eq_left (show A0 ≤ A1 by omega),
        clamp_id (by omega) (by omega), clamp_id (by omega) (by omega)]; omega
    · rw [ite_eq_right (show ¬ A0 ≤ A1 by omega), ite_eq_right (show ¬ A0 ≤ A1 by omega),
        clamp_id (by omega) (by omega), clamp_id (by omega) (by omega)]; omega
  have l0 := loaded_cases A0 x b c d
  rcases push_all hx hA1 hH1 h7 with ⟨p, ea, eb, ec⟩ | ⟨p, ea, eb, ec⟩
  · -- the cell is pushed: it is not loaded afterwards
    rw [eb, ec, ite_eq_left p, ite_eq_left p]
    have l1 : loaded A1 x (H1 - dist A1 x) (H1 - dist A1 (x+1)) 1 = 0 := by
      have := loaded_cases A1 x (H1 - dist A1 x) (H1 - dist A1 (x+1)) 1
      rcases dist_cell hx hA1 with ⟨k, e1, e2, e3⟩ | ⟨k, e1, e2, e3⟩ <;>
        rw [e2, e3] at this ⊢ <;> omega
    rw [l1]
    by_cases hm : (A0 < x ∧ x < A1) ∨ (A1 < x ∧ x < A0)
    · have := mid1 hm; unfold pot; split <;> omega
    · split
      · rename_i hdir
        rcases h7 with ⟨h8, _⟩ | ⟨_, h9, h10⟩
        · omega
        · rcases dist_cell hx hA0 with ⟨m, f1, f2, f3⟩ | ⟨m, f1, f2, f3⟩ <;>
          rcases dist_cell hx hA1 with ⟨k, e1, e2, e3⟩ | ⟨k, e1, e2, e3⟩ <;>
          rcases h10 with ⟨s1, s2⟩ | ⟨s1, s2⟩
          all_goals first
            | omega
            | (exfalso; omega)
            | (unfold pot; rw [e2] at p; rw [f1] at h1 h2; rw [f3] at h5 h6
               rw [clamp_id (lo := H0 - A0) (t := c - (x+1)) (by omega) (by omega),
                   clamp_id (lo := H0 - A0) (t := a - (x-1)) (by omega) (by omega)]; omega)
            | (unfold pot; rw [e2] at p; rw [f1] at h1 h2; rw [f3] at h5 h6
               rw [clamp_id (lo := H0 + A0) (t := c + (x+1)) (by omega) (by omega),
                   clamp_id (lo := H0 + A0) (t := a + (x-1)) (by omega) (by omega)]; omega)
            | (unfold pot; omega)
      · unfold pot; omega
  · -- nothing moves: the cell can become loaded only between A0 and A1
    have hn : ¬ b < H1 - dist A1 x := by omega
    rw [eb, ec, ite_eq_right hn, ite_eq_right hn]
    have l1 := loaded_cases A1 x b c d
    by_cases hm : (A0 < x ∧ x < A1) ∨ (A1 < x ∧ x < A0)
    · have := mid1 hm; unfold pot; omega
    · have hx0 : x ≠ A0 := by omega
      have hx1 : x ≠ A1 := by omega
      have : loaded A1 x b c d = loaded A0 x b c d := by
        rcases Int.lt_or_gt_of_ne hx0 with u | u <;> rcases Int.lt_or_gt_of_ne hx1 with v | v <;> omega
      unfold pot; omega

/-- The potential changes by at most 4 (H1 - H0) altogether. -/
theorem pot_range {A0 H0 A1 H1 : Int} (hd : dist A0 A1 ≤ H1 - H0) (e g e' g' : Int) :
    pot A0 H0 A1 H1 e g - pot A0 H0 A1 H1 e' g' ≤ 4 * (H1 - H0) := by
  obtain ⟨hd1, hd2⟩ := dist_bounds hd
  have a1 := clamp_range (show H0 + A0 ≤ H1 + A1 by omega) (g + e)
  have a2 := clamp_range (show H0 + A0 ≤ H1 + A1 by omega) (g' + e')
  have b1 := clamp_range (show H0 - A0 ≤ H1 - A1 by omega) (g - e)
  have b2 := clamp_range (show H0 - A0 ≤ H1 - A1 by omega) (g' - e')
  unfold pot mid; split
  · have c1 := clamp_range (show A0 ≤ A1 by omega) e
    have c2 := clamp_range (show A0 ≤ A1 by omega) e'
    omega
  · have c1 := clamp_range (show A1 ≤ A0 by omega) e
    have c2 := clamp_range (show A1 ≤ A0 by omega) e'
    omega

/-! ### Reflection h -> -h -/

theorem cell_neg {A H x a b c d : Int} (hx : x % 2 = 1) (hc : Cell A H x a b c d) :
    Cell A (-H) x (-a) (-b) (-c) (-d) := by
  obtain ⟨h1, h3, h5, h7⟩ := hc
  refine ⟨by omega, by omega, by omega, ?_⟩
  rcases h7 with ⟨h8, h9, h10, h11⟩ | ⟨h8, h9, h10⟩
  · exact Or.inl (by omega)
  · exact Or.inr ⟨by omega, by omega, by omega⟩

theorem loaded_neg (A x b c d : Int) : loaded A x (-b) (-c) (-d) = loaded A x b c d := by
  have h1 := loaded_cases A x (-b) (-c) (-d)
  have h2 := loaded_cases A x b c d
  omega

/-! ### One edge, all points -/

/-- The potential of the edge p q. -/
def P (p q : Vertex) (e g : Int) : Int :=
  if p.h < q.h then pot p.F p.h q.F q.h e g else pot p.F (-p.h) q.F (-q.h) e (-g)

theorem P_range {p q : Vertex} (hd : dist p.F q.F ≤ dist p.h q.h) (e g e' g' : Int) :
    P p q e g - P p q e' g' ≤ 4 * dist p.h q.h := by
  unfold P; split
  · rw [dist_left (show p.h ≤ q.h by omega)] at hd ⊢; exact pot_range hd _ _ _ _
  · rw [dist_right (show q.h ≤ p.h by omega)] at hd ⊢
    have := pot_range (A0 := p.F) (H0 := -p.h) (A1 := q.F) (H1 := -q.h) (by omega) e (-g) e' (-g')
    omega

def CellAt (p : Vertex) (S : Int → St) (x : Int) : Prop :=
  Cell p.F p.h x (S (x-1)).g (S x).g (S (x+1)).g (S x).dir

def loadedAt (p : Vertex) (S : Int → St) (x : Int) : Int :=
  loaded p.F x (S x).g (S (x+1)).g (S x).dir

theorem step_up_g {x : Int} {s : St} {p q : Vertex} (h : p.h < q.h) :
    (step x s p q).g = up q.F q.h x s.g ∧
    (step x s p q).dir = (if s.g < q.h - dist q.F x then 1 else s.dir) ∧
    (step x s p q).turns = s.turns +
      (if s.g < q.h - dist q.F x then (if s.dir = -1 then 1 else 0) else 0) := by
  unfold step up
  rw [ite_eq_left h]
  by_cases h2 : s.g < q.h - dist q.F x
  · simp only [ite_eq_left h2]
    refine ⟨trivial, trivial, ?_⟩; split <;> omega
  · simp only [ite_eq_right h2]
    refine ⟨trivial, trivial, by omega⟩

theorem step_down_g {x : Int} {s : St} {p q : Vertex} (h : ¬ p.h < q.h) :
    (step x s p q).g = -(up q.F (-q.h) x (-s.g)) ∧
    (step x s p q).dir = -(if -s.g < -q.h - dist q.F x then 1 else -s.dir) ∧
    (step x s p q).turns = s.turns +
      (if -s.g < -q.h - dist q.F x then (if -s.dir = -1 then 1 else 0) else 0) := by
  unfold step up
  rw [ite_eq_right h]
  by_cases h2 : q.h + dist q.F x < s.g
  · have h3 : -s.g < -q.h - dist q.F x := by omega
    simp only [ite_eq_left h2, ite_eq_left h3]
    refine ⟨by omega, trivial, ?_⟩
    by_cases h4 : s.dir = 1
    · rw [ite_eq_left h4, ite_eq_left (by omega)]
    · rw [ite_eq_right h4, ite_eq_right (by omega)]; omega
  · have h3 : ¬ -s.g < -q.h - dist q.F x := by omega
    simp only [ite_eq_right h2, ite_eq_right h3]
    refine ⟨by omega, by omega, by omega⟩

/-- One edge: the cells stay linear, and the potential pays. -/
theorem step_cell {p q : Vertex} {S : Int → St} {x : Int} (hx : x % 2 = 1)
    (hp1 : p.F % 4 = 0) (hp2 : p.h % 4 = 0) (hq1 : q.F % 4 = 0) (hq2 : q.h % 4 = 0)
    (hd : dist p.F q.F ≤ dist p.h q.h) (hc : CellAt p S x) :
    CellAt q (fun y => step y (S y) p q) x ∧
    4 * ((step x (S x) p q).turns + loadedAt q (fun y => step y (S y) p q) x) ≤
      4 * ((S x).turns + loadedAt p S x)
        + (P p q (x+1) (S (x+1)).g - P p q (x-1) (S (x-1)).g) := by
  unfold CellAt loadedAt P at *
  by_cases h : p.h < q.h
  · rw [dist_left (show p.h ≤ q.h by omega)] at hd
    have i1 := cell_up hx hp1 hq1 hq2 hd hc
    have i2 := cell_ineq hx hp1 hp2 hq1 hq2 hd hc
    simp only [(step_up_g (x := x) (s := S x) h).1, (step_up_g (x := x) (s := S x) h).2.1,
      (step_up_g (x := x) (s := S x) h).2.2, (step_up_g (x := x-1) (s := S (x-1)) h).1,
      (step_up_g (x := x+1) (s := S (x+1)) h).1, ite_eq_left h]
    exact ⟨i1, by omega⟩
  · rw [dist_right (show q.h ≤ p.h by omega)] at hd
    have hc' := cell_neg hx hc
    have i1 := cell_neg hx (cell_up (H1 := -q.h) hx hp1 hq1 (by omega) (by omega) hc')
    have i2 := cell_ineq (H1 := -q.h) hx hp1 (by omega) hq1 (by omega) (by omega) hc'
    rw [Int.neg_neg] at i1
    rw [loaded_neg p.F] at i2
    simp only [(step_down_g (x := x) (s := S x) h).1, (step_down_g (x := x) (s := S x) h).2.1,
      (step_down_g (x := x) (s := S x) h).2.2, (step_down_g (x := x-1) (s := S (x-1)) h).1,
      (step_down_g (x := x+1) (s := S (x+1)) h).1, ite_eq_right h, loaded_neg]
    exact ⟨i1, by omega⟩

/-! ### Summation -/

theorem sum_telescope (f f' G : Int → Int) (a : Int)
    (h : ∀ x, x % 2 = 1 → 4 * f' x ≤ 4 * f x + (G (x+1) - G (x-1))) (ha : a % 2 = 0) (n : Nat) :
    4 * sumOdd f' a n ≤ 4 * sumOdd f a n + (G (a + 2 * n) - G a) := by
  induction n with
  | zero => simp [sumOdd]
  | succ n ih =>
    have h1 := h (a + 2 * n + 1) (by omega)
    have e1 : a + 2 * (n : Int) + 1 + 1 = a + 2 * ((n + 1 : Nat) : Int) := by omega
    have e2 : a + 2 * (n : Int) + 1 - 1 = a + 2 * (n : Int) := by omega
    rw [e1, e2] at h1
    simp only [sumOdd]
    omega

theorem main_induction (a : Int) (ha : a % 2 = 0) (n : Nat) (l : List Vertex) :
    ∀ (p : Vertex) (S : Int → St), Admissible p l → (∀ x, x % 2 = 1 → CellAt p S x) →
      sumOdd (fun x => (run x (S x) p l).turns) a n ≤
        sumOdd (fun x => (S x).turns + loadedAt p S x) a n + var p l := by
  induction l with
  | nil =>
    intro p S _ _
    simp only [run, var]
    have : ∀ m, sumOdd (fun x => (S x).turns) a m ≤
        sumOdd (fun x => (S x).turns + loadedAt p S x) a m := by
      intro m
      induction m with
      | zero => simp [sumOdd]
      | succ m ih =>
        simp only [sumOdd]
        have : 0 ≤ loadedAt p S (a + 2 * m + 1) := by unfold loadedAt loaded; split <;> omega
        omega
    have := this n
    omega
  | cons q l ih =>
    intro p S had hc
    obtain ⟨hp1, hp2, hd, had'⟩ := had
    have hq : q.F % 4 = 0 ∧ q.h % 4 = 0 := by
      cases l with
      | nil => exact had'
      | cons r l => exact ⟨had'.1, had'.2.1⟩
    have hs := fun x hx => step_cell (S := S) hx hp1 hp2 hq.1 hq.2 hd (hc x hx)
    have i1 := ih q (fun y => step y (S y) p q) had' (fun x hx => (hs x hx).1)
    have i2 := sum_telescope (fun x => (S x).turns + loadedAt p S x)
      (fun x => (step x (S x) p q).turns + loadedAt q (fun y => step y (S y) p q) x)
      (fun e => P p q e (S e).g) a (fun x hx => (hs x hx).2) ha n
    have i3 := P_range hd (a + 2 * n) (S (a + 2 * n)).g a (S a).g
    simp only [run, var]
    omega

/-- **Lemma 5 for piecewise linear data.**  In every window of 2n units the sum of the
numbers of turns over the odd integers is at most the variation of h.  The lazy curve
starts at the height of the first vertex. -/
theorem tube_lemma (p : Vertex) (l : List Vertex) (h : Admissible p l)
    (a : Int) (ha : a % 2 = 0) (n : Nat) :
    sumOdd (fun x => (run x ⟨p.h, 0, 0⟩ p l).turns) a n ≤ var p l := by
  have hp : p.h % 4 = 0 := by
    cases l with
    | nil => exact h.2
    | cons q l => exact h.2.1
  have hc : ∀ x, x % 2 = 1 → CellAt p (fun _ => ⟨p.h, 0, 0⟩) x := by
    intro x _
    have d : ∀ y, 0 ≤ dist p.F y := by intro y; unfold dist; split <;> omega
    have d1 := d (x-1); have d2 := d x; have d3 := d (x+1)
    show Cell p.F p.h x p.h p.h p.h 0
    exact ⟨⟨by omega, by omega⟩, ⟨by omega, by omega⟩, ⟨by omega, by omega⟩,
      Or.inl ⟨rfl, rfl, rfl, hp⟩⟩
  have i := main_induction a ha n l p (fun _ => ⟨p.h, 0, 0⟩) h hc
  have z : ∀ m, sumOdd (fun x => (0 : Int) + loadedAt p (fun _ => ⟨p.h, 0, 0⟩) x) a m = 0 := by
    intro m
    induction m with
    | zero => rfl
    | succ m ih =>
      have e : loadedAt p (fun _ => ⟨p.h, 0, 0⟩) (a + 2 * m + 1) = 0 := by
        show loaded p.F (a + 2 * m + 1) p.h p.h 0 = 0
        have := loaded_cases p.F (a + 2 * m + 1) p.h p.h 0
        omega
      simp only [sumOdd, ih, e]; omega
  have z' := z n
  simp only at i
  rw [z'] at i
  omega

end Tube

/-! ### Controls: the definitions give the numbers of `code/tube_lemma.py` -/
open Tube

/-- A zigzag 0, 40, 0, 40, 0 with constant F = 0. -/
def zig : List Vertex := [⟨0, 40⟩, ⟨0, 0⟩, ⟨0, 40⟩, ⟨0, 0⟩]
-- the edges 2, 3, 4 turn the 20 odd points with |x| < 20, and nothing else turns
example : sumOdd (fun x => (run x ⟨0, 0, 0⟩ ⟨0, 0⟩ zig).turns) (-100) 100 = 60 := by decide +kernel
example : var ⟨0, 0⟩ zig = 160 := by decide

def ex1 : List Vertex :=
  [⟨16, 24⟩, ⟨-4, -4⟩, ⟨-36, 28⟩, ⟨-36, 0⟩, ⟨-20, 24⟩, ⟨-28, -12⟩, ⟨-20, -4⟩, ⟨-8, -20⟩, ⟨-28, 8⟩]
example : Admissible ⟨0, 0⟩ ex1 := by simp [ex1, Admissible, dist]
example : sumOdd (fun x => (run x ⟨0, 0, 0⟩ ⟨0, 0⟩ ex1).turns) (-68) 68 = 84 ∧ var ⟨0, 0⟩ ex1 = 224 := by decide +kernel

def ex2 : List Vertex :=
  [⟨-24, 20⟩, ⟨-40, 0⟩, ⟨-28, 28⟩, ⟨-52, -4⟩, ⟨-60, 4⟩, ⟨-76, -16⟩, ⟨-52, 16⟩, ⟨-44, 4⟩, ⟨-60, 36⟩]
example : Admissible ⟨-4, 0⟩ ex2 := by simp [ex2, Admissible, dist]
example : sumOdd (fun x => (run x ⟨0, 0, 0⟩ ⟨-4, 0⟩ ex2).turns) (-100) 100 = 78 ∧ var ⟨-4, 0⟩ ex2 = 204 := by decide +kernel

def ex3 : List Vertex :=
  [⟨32, 28⟩, ⟨16, 12⟩, ⟨32, 28⟩, ⟨32, 16⟩, ⟨60, 48⟩, ⟨72, 12⟩, ⟨64, 20⟩, ⟨84, 0⟩, ⟨80, 24⟩]
example : Admissible ⟨4, 0⟩ ex3 := by simp [ex3, Admissible, dist]
example : sumOdd (fun x => (run x ⟨0, 0, 0⟩ ⟨4, 0⟩ ex3).turns) (-112) 112 = 46 ∧ var ⟨4, 0⟩ ex3 = 192 := by decide +kernel

#print axioms Tube.tube_lemma
