/-!
# Stacks of optimal triangular Moebius bands: every band is linked with at most one other band

No Mathlib, no `sorry`, no `native_decide`.

An optimal triangular band is three layers over one equilateral triangle. Its three folds lie along the three different sides. So it is given by the heights of its layers:
`p` has folds along the sides 2 and 0, `q` along 0 and 1, `r` along 1 and 2; the fold along side 0 joins `p` and `q`, along side 1 `q` and `r`, along side 2 `r` and `p`.
In a common stack the folds of two bands along the same side must not cross: they are nested or disjoint.

In the projection that puts the folds along side 0 in front of the folds along side 1, and the folds along side 2 on the other side of the axis, band `X` passes over band `Y`
exactly where the fold of `X` along side 0 crosses the fold of `Y` along side 1. That is at most one point, so the linking number of `X` and `Y` is `±1` if these two folds
interleave and `0` otherwise. This topological fact is explained in `STACKS.md`; Lean proves the statements about heights.
-/
namespace Stacks

structure Band where
  p : Int
  q : Int
  r : Int
deriving DecidableEq, Repr

/-- `x` lies strictly between `a` and `b` -/
def Between (a b x : Int) : Prop := (a < x ∧ x < b) ∨ (b < x ∧ x < a)
/-- exactly one of `c`, `d` lies strictly between `a` and `b` -/
def Interleave (a b c d : Int) : Prop := ¬ (Between a b c ↔ Between a b d)
instance (a b x : Int) : Decidable (Between a b x) := by unfold Between; infer_instance
instance (a b c d : Int) : Decidable (Interleave a b c d) := by unfold Interleave; infer_instance

/-- the three layers of a band have different heights -/
def Band.Proper (X : Band) : Prop := X.p ≠ X.q ∧ X.q ≠ X.r ∧ X.r ≠ X.p

/-- two bands fit into one stack: all heights are different, and folds along the same side do not cross -/
structure Fit (X Y : Band) : Prop where
  heights : X.p ≠ Y.p ∧ X.p ≠ Y.q ∧ X.p ≠ Y.r ∧ X.q ≠ Y.p ∧ X.q ≠ Y.q ∧ X.q ≠ Y.r ∧ X.r ≠ Y.p ∧ X.r ≠ Y.q ∧ X.r ≠ Y.r
  side0 : ¬ Interleave X.p X.q Y.p Y.q
  side1 : ¬ Interleave X.q X.r Y.q Y.r
  side2 : ¬ Interleave X.r X.p Y.r Y.p

/-- the linking number is `±1` -/
def Linked (X Y : Band) : Prop := Interleave X.p X.q Y.q Y.r
instance (X Y : Band) : Decidable (Linked X Y) := by unfold Linked; infer_instance

/-- the six heights alternate, the lowest layer belongs to `X`, and the sides correspond in the only possible way -/
def Below (X Y : Band) : Prop :=
  (X.p < Y.r ∧ Y.r < X.q ∧ X.q < Y.p ∧ Y.p < X.r ∧ X.r < Y.q) ∨
  (X.p < Y.q ∧ Y.q < X.r ∧ X.r < Y.p ∧ Y.p < X.q ∧ X.q < Y.r) ∨
  (X.q < Y.r ∧ Y.r < X.p ∧ X.p < Y.q ∧ Y.q < X.r ∧ X.r < Y.p) ∨
  (X.r < Y.q ∧ Y.q < X.p ∧ X.p < Y.r ∧ Y.r < X.q ∧ X.q < Y.p) ∨
  (X.q < Y.p ∧ Y.p < X.r ∧ X.r < Y.q ∧ Y.q < X.p ∧ X.p < Y.r) ∨
  (X.r < Y.p ∧ Y.p < X.q ∧ X.q < Y.r ∧ Y.r < X.p ∧ X.p < Y.q)

/-- folds with sorted ends that do not interleave are disjoint or nested -/
theorem apart {a b c d : Int} (h : ¬ Interleave a b c d) (ab : a < b) (cd : c < d) (h1 : a ≠ c) (h2 : a ≠ d) (h3 : b ≠ c) (h4 : b ≠ d) :
    b < c ∨ d < a ∨ (a < c ∧ d < b) ∨ (c < a ∧ b < d) := by
  unfold Interleave Between at h; omega

theorem comm12 {a b c d : Int} (h : ¬ Interleave a b c d) : ¬ Interleave b a c d := by unfold Interleave Between at *; omega
theorem comm34 {a b c d : Int} (h : ¬ Interleave a b c d) : ¬ Interleave a b d c := by unfold Interleave Between at *; omega

/-- the same for folds whose ends come in any order; `m`, `M` are the lower and the upper end -/
theorem apart' {a b c d : Int} (h : ¬ Interleave a b c d) (ab : a ≠ b) (cd : c ≠ d) (h1 : a ≠ c) (h2 : a ≠ d) (h3 : b ≠ c) (h4 : b ≠ d) :
    (a < c ∧ a < d ∧ b < c ∧ b < d) ∨ (c < a ∧ c < b ∧ d < a ∧ d < b) ∨
    (a < c ∧ a < d ∧ c < b ∧ d < b) ∨ (b < c ∧ b < d ∧ c < a ∧ d < a) ∨ (c < a ∧ c < b ∧ a < d ∧ b < d) ∨ (d < a ∧ d < b ∧ a < c ∧ b < c) := by
  rcases Int.lt_or_gt_of_ne ab with a' | a' <;> rcases Int.lt_or_gt_of_ne cd with c' | c'
  · rcases apart h a' c' h1 h2 h3 h4 with g | g | g | g <;> first | exact Or.inl ⟨by omega, by omega, by omega, by omega⟩ | exact Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩) | exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩)) | exact Or.inr (Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩))) | exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩)))) | exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (⟨by omega, by omega, by omega, by omega⟩)))))
  · rcases apart (comm34 h) a' c' h2 h1 h4 h3 with g | g | g | g <;> first | exact Or.inl ⟨by omega, by omega, by omega, by omega⟩ | exact Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩) | exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩)) | exact Or.inr (Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩))) | exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩)))) | exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (⟨by omega, by omega, by omega, by omega⟩)))))
  · rcases apart (comm12 h) a' c' h3 h4 h1 h2 with g | g | g | g <;> first | exact Or.inl ⟨by omega, by omega, by omega, by omega⟩ | exact Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩) | exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩)) | exact Or.inr (Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩))) | exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩)))) | exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (⟨by omega, by omega, by omega, by omega⟩)))))
  · rcases apart (comm34 (comm12 h)) a' c' h4 h3 h2 h1 with g | g | g | g <;> first | exact Or.inl ⟨by omega, by omega, by omega, by omega⟩ | exact Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩) | exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩)) | exact Or.inr (Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩))) | exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl ⟨by omega, by omega, by omega, by omega⟩)))) | exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (⟨by omega, by omega, by omega, by omega⟩)))))

/-- two bands that are linked: one end of the second fold lies inside the first one, the other end outside -/
theorem inter {a b c d : Int} (h : Interleave a b c d) (h1 : a ≠ c) (h2 : a ≠ d) (h3 : b ≠ c) (h4 : b ≠ d) :
    (a < c ∧ c < b ∧ (d < a ∧ d < b ∨ a < d ∧ b < d)) ∨ (b < c ∧ c < a ∧ (d < a ∧ d < b ∨ a < d ∧ b < d)) ∨
    (a < d ∧ d < b ∧ (c < a ∧ c < b ∨ a < c ∧ b < c)) ∨ (b < d ∧ d < a ∧ (c < a ∧ c < b ∨ a < c ∧ b < c)) := by
  by_cases p : Between a b c <;> by_cases q : Between a b d
  · exact absurd (iff_of_true p q) h
  · unfold Between at p q
    rcases p with p | p <;> rcases Int.lt_or_gt_of_ne h2 with e | e <;> rcases Int.lt_or_gt_of_ne h4 with f | f <;>
    first | (exfalso; omega) | exact Or.inl ⟨by omega, by omega, Or.inl ⟨by omega, by omega⟩⟩ | exact Or.inl ⟨by omega, by omega, Or.inr ⟨by omega, by omega⟩⟩ | exact Or.inr (Or.inl ⟨by omega, by omega, Or.inl ⟨by omega, by omega⟩⟩) | exact Or.inr (Or.inl ⟨by omega, by omega, Or.inr ⟨by omega, by omega⟩⟩)
  · unfold Between at p q
    rcases q with q | q <;> rcases Int.lt_or_gt_of_ne h1 with e | e <;> rcases Int.lt_or_gt_of_ne h3 with f | f <;>
    first | (exfalso; omega) | exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega, Or.inl ⟨by omega, by omega⟩⟩)) | exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega, Or.inr ⟨by omega, by omega⟩⟩)) | exact Or.inr (Or.inr (Or.inr (⟨by omega, by omega, Or.inl ⟨by omega, by omega⟩⟩))) | exact Or.inr (Or.inr (Or.inr (⟨by omega, by omega, Or.inr ⟨by omega, by omega⟩⟩)))
  · exact absurd (iff_of_false p q) h

set_option maxHeartbeats 4000000 in
/-- linked bands alternate -/
theorem below_of_linked {X Y : Band} (hX : X.Proper) (hY : Y.Proper) (h : Fit X Y) (l : Linked X Y) : Below X Y ∨ Below Y X := by
  obtain ⟨p, q, r⟩ := X; obtain ⟨s, t, u⟩ := Y
  obtain ⟨h1, h2, h3, h4⟩ := h
  simp only [Linked, Band.Proper, Below] at *
  obtain ⟨x1, x2, x3⟩ := hX; obtain ⟨y1, y2, y3⟩ := hY
  obtain ⟨n1, n2, n3, n4, n5, n6, n7, n8, n9⟩ := h1
  have l' := inter l n2 n3 n5 n6
  have g2 := apart' h2 x1 y1 n1 n2 n4 n5
  have g3 := apart' h3 x2 y2 n5 n6 n8 n9
  have g4 := apart' h4 x3 y3 n9 n7 n3 n1
  clear h2 h3 h4 l
  rcases l' with ⟨a, b, ⟨c, d⟩ | ⟨c, d⟩⟩ | ⟨a, b, ⟨c, d⟩ | ⟨c, d⟩⟩ | ⟨a, b, ⟨c, d⟩ | ⟨c, d⟩⟩ | ⟨a, b, ⟨c, d⟩ | ⟨c, d⟩⟩ <;>
  rcases g2 with g2 | g2 | g2 | g2 | g2 | g2 <;> (try (exfalso; omega)) <;>
  rcases g3 with g3 | g3 | g3 | g3 | g3 | g3 <;> (try (exfalso; omega)) <;>
  rcases g4 with g4 | g4 | g4 | g4 | g4 | g4 <;> (try (exfalso; omega)) <;>
  rcases Int.lt_or_gt_of_ne x1 with e1 | e1 <;> rcases Int.lt_or_gt_of_ne x2 with e2 | e2 <;> rcases Int.lt_or_gt_of_ne x3 with e3 | e3 <;>
  rcases Int.lt_or_gt_of_ne y1 with e4 | e4 <;> rcases Int.lt_or_gt_of_ne y2 with e5 | e5 <;> rcases Int.lt_or_gt_of_ne y3 with e6 | e6 <;>
  first | (exfalso; omega) | simp [*] | omega

set_option maxHeartbeats 4000000 in
/-- **Three bands in one stack:** a band is not linked with both others. -/
theorem not_two_partners {X Y Z : Band} (hX : X.Proper) (hY : Y.Proper) (hZ : Z.Proper) (xy : Fit X Y) (xz : Fit X Z) (yz : Fit Y Z) :
    ¬ (Linked X Y ∧ Linked X Z) := by
  rintro ⟨l1, l2⟩
  have a1 := below_of_linked hX hY xy l1
  have a2 := below_of_linked hX hZ xz l2
  obtain ⟨p, q, r⟩ := X; obtain ⟨s, t, u⟩ := Y; obtain ⟨v, w, x⟩ := Z
  obtain ⟨h1, h2, h3, h4⟩ := yz
  simp only [Band.Proper, Below] at *
  obtain ⟨y1, y2, y3⟩ := hY; obtain ⟨z1, z2, z3⟩ := hZ
  obtain ⟨n1, n2, n3, n4, n5, n6, n7, n8, n9⟩ := h1
  have g2 := apart' h2 y1 z1 n1 n2 n4 n5
  have g3 := apart' h3 y2 z2 n5 n6 n8 n9
  have g4 := apart' h4 y3 z3 n9 n7 n3 n1
  clear h2 h3 h4 xy xz l1 l2 hX
  rcases a1 with (a1 | a1 | a1 | a1 | a1 | a1) | (a1 | a1 | a1 | a1 | a1 | a1) <;>
  rcases a2 with (a2 | a2 | a2 | a2 | a2 | a2) | (a2 | a2 | a2 | a2 | a2 | a2) <;>
  first
  | omega
  | (rcases g2 with g2 | g2 | g2 | g2 | g2 | g2 <;> first | omega | (rcases g3 with g3 | g3 | g3 | g3 | g3 | g3 <;> omega))

/-- A stack of any number of bands: every two different bands fit. -/
def Stack (S : List Band) : Prop := (∀ X ∈ S, X.Proper) ∧ ∀ X ∈ S, ∀ Y ∈ S, X ≠ Y → Fit X Y

/-- **Any number of bands:** in a stack every band is linked with at most one other band. -/
theorem at_most_one_partner {S : List Band} (h : Stack S) {X Y Z : Band} (hX : X ∈ S) (hY : Y ∈ S) (hZ : Z ∈ S)
    (xy : X ≠ Y) (xz : X ≠ Z) (l1 : Linked X Y) (l2 : Linked X Z) : Y = Z := by
  by_cases e : Y = Z
  · exact e
  · exact absurd ⟨l1, l2⟩ (not_two_partners (h.1 X hX) (h.1 Y hY) (h.1 Z hZ) (h.2 X hX Y hY xy) (h.2 X hX Z hZ xz) (h.2 Y hY Z hZ e))

/-! Controls: the definitions are not vacuous. -/
/-- the Hopf link of two triangular bands -/
example : Fit ⟨0, 2, 4⟩ ⟨3, 5, 1⟩ ∧ Linked ⟨0, 2, 4⟩ ⟨3, 5, 1⟩ :=
  ⟨⟨by decide, by decide, by decide, by decide⟩, by decide⟩
/-- two separate bands -/
example : Fit ⟨0, 1, 2⟩ ⟨3, 4, 5⟩ ∧ ¬ Linked ⟨0, 1, 2⟩ ⟨3, 4, 5⟩ :=
  ⟨⟨by decide, by decide, by decide, by decide⟩, by decide⟩
/-- the same heights with the wrong sides do not fit -/
example : ¬ Fit ⟨0, 2, 4⟩ ⟨1, 3, 5⟩ := fun h => absurd h.side0 (by decide)

#print axioms at_most_one_partner

end Stacks
