/-!
# Flat folded Moebius bands: definitions, certificates, soundness

No Mathlib, no `sorry`, no `native_decide`, no extra axioms.
All coordinates are rational. A planar point is a point of `V3` with third coordinate `0`.

What is proved here for a concrete folding is the predicate `Good`: exactly the hypotheses of the
approximation lemma of the paper, the number of half-twists of the polygonal model, and an explicit
unknotting of its core. The approximation lemma itself is proved in the paper, not in Lean.
-/
namespace ShortMoebius

structure V3 where
  x : Rat
  y : Rat
  z : Rat
deriving DecidableEq, Repr, Inhabited

namespace V3
def add (a b : V3) : V3 := ⟨a.x + b.x, a.y + b.y, a.z + b.z⟩
def sub (a b : V3) : V3 := ⟨a.x - b.x, a.y - b.y, a.z - b.z⟩
def smul (t : Rat) (a : V3) : V3 := ⟨t * a.x, t * a.y, t * a.z⟩
def dot (a b : V3) : Rat := a.x * b.x + a.y * b.y + a.z * b.z
def cross (a b : V3) : V3 := ⟨a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x⟩
def zero : V3 := ⟨0, 0, 0⟩
/-- rotation of a planar vector by a quarter turn -/
def left (a : V3) : V3 := ⟨-a.y, a.x, 0⟩
/-- the same planar point at height `h` -/
def lift (a : V3) (h : Nat) : V3 := ⟨a.x, a.y, (h : Rat)⟩
/-- squared distance -/
def dist2 (a b : V3) : Rat := dot (sub b a) (sub b a)
end V3
open V3

/-! ## Convex hulls (rational weights) -/

/-- `Comb s A p`: `p` is a combination of the points of `A` with nonnegative weights of sum `s`. -/
inductive Comb : Rat → List V3 → V3 → Prop
  | nil : Comb 0 [] V3.zero
  | cons {s A p} (t : Rat) (a : V3) : 0 ≤ t → Comb s A p → Comb (t + s) (a :: A) (add (smul t a) p)

/-- `p` lies in the convex hull of the points of `A`. -/
def Hull (A : List V3) (p : V3) : Prop := Comb 1 A p

/-! ## Foldings -/

/-- Directions `d i`, side lengths `L i`, heights `z i` of the `m` pieces. -/
structure Folding where
  d : List V3
  L : List Rat
  z : List Nat

namespace Folding
variable (F : Folding)
def m : Nat := F.d.length
def dir (i : Nat) : V3 := F.d.getD (i % F.m) V3.zero
def len (i : Nat) : Rat := F.L.getD (i % F.m) 0
def ht (i : Nat) : Nat := F.z.getD (i % F.m) 0
/-- vertices of the centre polygon -/
def vtx : Nat → V3
  | 0 => V3.zero
  | i + 1 => add (vtx i) (smul (F.len i) (F.dir i))
/-- the aspect ratio of the folding -/
def lam : Rat := F.L.foldr (· + ·) 0
/-- half of the crease `i`, from its midpoint to its end on the left edge of piece `i` -/
def halfCrease (i : Nat) : V3 :=
  let s := add (F.dir i) (F.dir (i + 1))
  smul (1 / 2 / dot s (left (F.dir i))) s
def creaseR (i : Nat) : V3 := sub (F.vtx (i % F.m + 1)) (F.halfCrease i)
def creaseL (i : Nat) : V3 := add (F.vtx (i % F.m + 1)) (F.halfCrease i)
/-- crease between the pieces `i` and `i+1` -/
def crease (i : Nat) : List V3 := [F.creaseR i, F.creaseL i]
/-- piece `i`: the trapezoid with vertices right-start, right-end, left-end, left-start.
At a crease the right and the left edge of the paper change places. -/
def piece (i : Nat) : List V3 :=
  [F.creaseL (i + F.m - 1), F.creaseR i, F.creaseL i, F.creaseR (i + F.m - 1)]
def lo (i : Nat) : Nat := min (F.ht i) (F.ht (i + 1))
def hi (i : Nat) : Nat := max (F.ht i) (F.ht (i + 1))
/-- core of the polygonal band in space -/
def core : List V3 :=
  (List.range F.m).flatMap fun i => [(F.vtx i).lift (F.ht i), (F.vtx (i + 1)).lift (F.ht i)]
/-- boundary of the polygonal band in space (`m` odd: one closed curve that runs around twice) -/
def boundary : List V3 :=
  (List.range (2 * F.m)).flatMap fun k =>
    if k % 2 = 0 then [(F.creaseL (k + F.m - 1)).lift (F.ht k), (F.creaseR k).lift (F.ht k)]
    else [(F.creaseR (k + F.m - 1)).lift (F.ht k), (F.creaseL k).lift (F.ht k)]
end Folding

/-! ## Linking number of two closed polygons, from a projection along `(u, v, 1)` -/

def cyc (K : List V3) (i : Nat) : V3 := K.getD (i % K.length) V3.zero
def project (u v : Rat) (p : V3) : V3 := ⟨p.x - u * p.z, p.y - v * p.z, p.z⟩
def det (a b : V3) : Rat := a.x * b.y - a.y * b.x
def sgn (q : Rat) : Int := if 0 < q then 1 else if q < 0 then -1 else 0

/-- Contribution of the projected edges `pq` and `rs`: `none` if they are not in general position,
`some 0` if they do not cross, `some (±1)` for a crossing (sign: orientation times over/under). -/
def crossing (p q r s : V3) : Option Int :=
  let d := sub q p; let e := sub s r
  let x := det d (sub r p); let y := det d (sub s p)
  let X := det e (sub p r); let Y := det e (sub q r)
  if (0 < x ∧ 0 < y) ∨ (x < 0 ∧ y < 0) ∨ (0 < X ∧ 0 < Y) ∨ (X < 0 ∧ Y < 0) then some 0
  else if x = 0 ∨ y = 0 ∨ X = 0 ∨ Y = 0 then none
  else
    let h := (p.z + (q.z - p.z) * (X / (X - Y))) - (r.z + (s.z - r.z) * (x / (x - y)))
    if h = 0 then none else some (sgn (det d e) * sgn h)

/-- Sum of the signs over all pairs of edges; `none` if the projection is not generic. -/
def crossingSum (A B : List V3) (u v : Rat) : Option Int :=
  let A' := A.map (project u v); let B' := B.map (project u v)
  (List.range A'.length).foldl (fun acc i =>
    (List.range B'.length).foldl (fun acc j =>
      match acc, crossing (cyc A' i) (cyc A' (i + 1)) (cyc B' j) (cyc B' (j + 1)) with
      | some a, some c => some (a + c)
      | _, _ => none) acc) (some 0)

/-- The linking number is `n`: some generic projection has crossing sum `2 n`. -/
def Linking (A B : List V3) (n : Int) : Prop := ∃ u v, crossingSum A B u v = some (2 * n)

/-! ## Unknotting by triangle moves -/

/-- The vertex `k` of the closed polygon `K` can be removed: every common point of the triangle
`K (k-1), K k, K (k+1)` and of another edge is a common end point `K (k-1)` or `K (k+1)`. -/
def TriangleFree (K : List V3) (k : Nat) : Prop :=
  let N := K.length
  let T := [cyc K (k + N - 1), cyc K k, cyc K (k + 1)]
  ∀ e, 2 ≤ e → e < N → ∀ p, Hull T p → Hull [cyc K (k + e - 1), cyc K (k + e)] p →
    (e = 2 ∧ p = cyc K (k + 1)) ∨ (e = N - 1 ∧ p = cyc K (k + N - 1))

/-- `K` can be reduced to a nondegenerate triangle by triangle moves. -/
inductive Unknotted : List V3 → Prop
  | triangle (a b c : V3) : cross (sub b a) (sub c a) ≠ V3.zero → Unknotted [a, b, c]
  | move (K : List V3) (k : Nat) : 3 < K.length → k < K.length → TriangleFree K k →
      Unknotted (K.eraseIdx k) → Unknotted K

/-! ## The hypotheses of the approximation lemma -/

/-- All that the paper needs to know about a folding: `n` half-twists, `w` is the length of paper
used for the widest rounded crease, `bound` is the resulting bound for the smooth band. -/
structure Good (F : Folding) (n : Nat) (w bound : Rat) : Prop where
  odd : F.m % 2 = 1
  sizes : F.L.length = F.m ∧ F.z.length = F.m
  closed : F.vtx F.m = V3.zero
  unit : ∀ i, i < F.m → dot (F.dir i) (F.dir i) = 1 ∧ (F.dir i).z = 0 ∧ 0 < F.len i
  transverse : ∀ i, i < F.m → dot (add (F.dir i) (F.dir (i + 1))) (left (F.dir i)) ≠ 0
  /-- condition (0): the corners lie on the two edges of the strip of width 1, both parallel sides are positive -/
  trapezoid : ∀ i, i < F.m →
    dot (sub (F.creaseR i) (F.vtx i)) (left (F.dir i)) = -(1 / 2) ∧
    dot (sub (F.creaseL i) (F.vtx i)) (left (F.dir i)) = 1 / 2 ∧
    dot (sub (F.creaseL (i + F.m - 1)) (F.vtx i)) (left (F.dir i)) = -(1 / 2) ∧
    dot (sub (F.creaseR (i + F.m - 1)) (F.vtx i)) (left (F.dir i)) = 1 / 2 ∧
    0 < dot (sub (F.creaseR i) (F.creaseL (i + F.m - 1))) (F.dir i) ∧
    0 < dot (sub (F.creaseL i) (F.creaseR (i + F.m - 1))) (F.dir i)
  heights : ∀ i, i < F.m → ∀ j, j < i → F.ht i ≠ F.ht j
  /-- condition (a) with margin `w` -/
  condA : ∀ i, i < F.m → ∀ q, q < F.m → F.lo i < F.ht q → F.ht q < F.hi i →
    ∀ x y, Hull (F.crease i) x → Hull (F.piece q) y → w * w < dist2 x y
  /-- condition (b) with margin `3w/2` -/
  condB : ∀ i, i < F.m → ∀ j, j < i → max (F.lo i) (F.lo j) ≤ min (F.hi i) (F.hi j) →
    ∀ x y, Hull (F.crease i) x → Hull (F.crease j) y → (3 / 2 * w) * (3 / 2 * w) < dist2 x y
  halfTwists : Linking F.core F.boundary n
  unknotted : Unknotted F.core
  small : 0 < w ∧ F.m * w ≤ 1 / 8
  ratio : (F.lam + F.m * w) / (1 - 4 * (F.m * w)) < bound

/-! ## Certificates and their soundness -/

/-- all points of `A` satisfy `n·a ≤ c₁`, all points of `B` satisfy `c₂ ≤ n·b`, and the slab is wider than `g` -/
def sepCheck (g : Rat) (A B : List V3) (n : V3) (c₁ c₂ : Rat) : Bool :=
  A.all (fun a => decide (dot n a ≤ c₁)) && B.all (fun b => decide (c₂ ≤ dot n b)) &&
    decide (c₁ < c₂) && decide (g * g * dot n n < (c₂ - c₁) * (c₂ - c₁))

theorem dot_add_smul (n a p : V3) (t : Rat) : dot n (add (smul t a) p) = t * dot n a + dot n p := by
  simp only [dot, add, smul]; grind

theorem comb_le {s A p} (h : Comb s A p) (n : V3) (c : Rat) (H : ∀ a ∈ A, dot n a ≤ c) :
    dot n p ≤ s * c := by
  induction h with
  | nil => simp only [dot, V3.zero]; grind
  | cons t a ht _ ih =>
    rename_i s A p _
    have h1 := H a (by simp)
    have h2 := ih (fun b hb => H b (by simp [hb]))
    have h3 : t * dot n a ≤ t * c := Rat.mul_le_mul_of_nonneg_left h1 ht
    rw [dot_add_smul]; grind

theorem le_comb {s A p} (h : Comb s A p) (n : V3) (c : Rat) (H : ∀ a ∈ A, c ≤ dot n a) :
    s * c ≤ dot n p := by
  induction h with
  | nil => simp only [dot, V3.zero]; grind
  | cons t a ht _ ih =>
    rename_i s A p _
    have h1 := H a (by simp)
    have h2 := ih (fun b hb => H b (by simp [hb]))
    have h3 : t * c ≤ t * dot n a := Rat.mul_le_mul_of_nonneg_left h1 ht
    rw [dot_add_smul]; grind

theorem sq_nonneg (q : Rat) : 0 ≤ q * q := by
  rcases (Rat.le_total : (0 : Rat) ≤ q ∨ q ≤ 0) with h | h
  · exact Rat.mul_nonneg h h
  · have := Rat.mul_nonneg (show 0 ≤ -q by grind) (show 0 ≤ -q by grind)
    grind

theorem cauchy (n v : V3) : dot n v * dot n v ≤ dot n n * dot v v := by
  have h1 := sq_nonneg (n.y * v.z - n.z * v.y)
  have h2 := sq_nonneg (n.z * v.x - n.x * v.z)
  have h3 := sq_nonneg (n.x * v.y - n.y * v.x)
  simp only [dot]; grind

theorem dot_self_nonneg (n : V3) : 0 ≤ dot n n := by
  have h1 := sq_nonneg n.x
  have h2 := sq_nonneg n.y
  have h3 := sq_nonneg n.z
  simp only [dot]; grind

theorem dot_sub (n x y : V3) : dot n (sub y x) = dot n y - dot n x := by
  simp only [dot, sub]; grind

/-- A slab wider than `g` between two point sets keeps their convex hulls farther than `g` apart. -/
theorem sep_sound {g : Rat} {A B : List V3} {n : V3} {c₁ c₂ : Rat} (h : sepCheck g A B n c₁ c₂ = true) :
    ∀ x y, Hull A x → Hull B y → g * g < dist2 x y := by
  intro x y hx hy
  simp only [sepCheck, Bool.and_eq_true, List.all_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨hA, hB⟩, hc⟩, hg⟩ := h
  have h1 := comb_le hx n c₁ hA
  have h2 := le_comb hy n c₂ hB
  have h3 := cauchy n (sub y x)
  rw [dot_sub] at h3
  have hd : c₂ - c₁ ≤ dot n y - dot n x := by grind
  have hs : (c₂ - c₁) * (c₂ - c₁) ≤ (dot n y - dot n x) * (dot n y - dot n x) := by
    have e1 : (c₂ - c₁) * (c₂ - c₁) ≤ (c₂ - c₁) * (dot n y - dot n x) :=
      Rat.mul_le_mul_of_nonneg_left hd (by grind)
    have e2 : (dot n y - dot n x) * (c₂ - c₁) ≤ (dot n y - dot n x) * (dot n y - dot n x) :=
      Rat.mul_le_mul_of_nonneg_left hd (by grind)
    grind
  have hN := dot_self_nonneg n
  apply Rat.not_le.mp
  intro hle
  have h4 : dot n n * dist2 x y ≤ dot n n * (g * g) := Rat.mul_le_mul_of_nonneg_left hle hN
  simp only [dist2] at h4
  grind

def maxDot (n : V3) : List V3 → Rat
  | [] => 0
  | [a] => dot n a
  | a :: A => max (dot n a) (maxDot n A)
def minDot (n : V3) : List V3 → Rat
  | [] => 0
  | [a] => dot n a
  | a :: A => min (dot n a) (minDot n A)

/-- candidate directions: normals and directions of all edges, with both signs -/
def planarCands (A : List V3) : List V3 :=
  (List.range A.length).flatMap fun i =>
    let e := sub (cyc A (i + 1)) (cyc A i)
    [left e, smul (-1) (left e), e, smul (-1) e]

def sepAuto (g : Rat) (A B : List V3) : Bool :=
  (planarCands A ++ planarCands B).any fun n => sepCheck g A B n (maxDot n A) (minDot n B)

theorem sepAuto_sound {g : Rat} {A B : List V3} (h : sepAuto g A B = true) :
    ∀ x y, Hull A x → Hull B y → g * g < dist2 x y := by
  simp only [sepAuto, List.any_eq_true] at h
  obtain ⟨n, _, hn⟩ := h
  exact sep_sound hn

theorem dist2_self (x : V3) : dist2 x x = 0 := by simp only [dist2, dot, sub]; grind

/-- If `c` is a highest point of `T` in direction `n` and `q` is strictly higher, then the segment
`cq` meets the hull of `T` in `c` only. -/
theorem touch_sound {T : List V3} {n c q : V3} (hT : ∀ t ∈ T, dot n t ≤ dot n c) (hq : dot n c < dot n q)
    {p : V3} (h1 : Hull T p) (h2 : ∃ s : Rat, 0 ≤ s ∧ p = add (smul (1 - s) c) (smul s q)) : p = c := by
  obtain ⟨s, hs, rfl⟩ := h2
  have h3 := comb_le h1 n _ hT
  have h4 : dot n (add (smul (1 - s) c) (smul s q)) = dot n c + s * (dot n q - dot n c) := by
    simp only [dot, add, smul]; grind
  rw [h4] at h3
  have h5 : s = 0 := by
    apply Rat.le_antisymm _ hs
    apply Rat.not_lt.mp
    intro h
    have := Rat.mul_pos h (show 0 < dot n q - dot n c by grind)
    grind
  subst h5
  cases c; simp only [add, smul]; congr 1 <;> grind

theorem hull_pair {a b p : V3} (h : Hull [a, b] p) :
    ∃ s : Rat, 0 ≤ s ∧ p = add (smul (1 - s) a) (smul s b) ∧ s ≤ 1 := by
  unfold Hull at h
  generalize hs : (1 : Rat) = S at h
  cases h with
  | cons t _ ht h =>
    cases h with
    | cons u _ hu h =>
      cases h
      refine ⟨u, hu, ?_, by grind⟩
      have ht' : t = 1 - u := by grind
      subst ht'
      cases a; cases b; simp only [add, smul, V3.zero]; congr 1 <;> grind

/-! ## The checker -/

def spaceCands (T S : List V3) : List V3 :=
  let e₁ := sub (cyc T 1) (cyc T 0); let e₂ := sub (cyc T 2) (cyc T 1); let e₃ := sub (cyc T 0) (cyc T 2)
  let s := sub (cyc S 1) (cyc S 0); let n := cross e₁ e₂
  let c := [n, cross e₁ s, cross e₂ s, cross e₃ s, cross n e₁, cross n e₂, cross n e₃, cross n s]
  c ++ c.map (smul (-1))

/-- the segment `cq` leaves `T` at once: `c` is highest in some direction, `q` is higher -/
def touchAuto (T : List V3) (c q : V3) : Bool :=
  (spaceCands T [c, q]).any fun n =>
    T.all (fun t => decide (dot n t ≤ dot n c)) && decide (dot n c < dot n q)

def farAuto (T S : List V3) : Bool :=
  (spaceCands T S).any fun n => sepCheck 0 T S n (maxDot n T) (minDot n S)

def triangleFree (K : List V3) (k : Nat) : Bool :=
  let N := K.length
  let T := [cyc K (k + N - 1), cyc K k, cyc K (k + 1)]
  decide (∀ e, e < N → 2 ≤ e →
    (e = 2 ∧ touchAuto T (cyc K (k + 1)) (cyc K (k + 2)) = true) ∨
    (e = N - 1 ∧ 2 ≤ N ∧ touchAuto T (cyc K (k + N - 1)) (cyc K (k + N - 2)) = true) ∨
    farAuto T [cyc K (k + e - 1), cyc K (k + e)] = true)

theorem touchAuto_sound {T : List V3} {c q p : V3} (h : touchAuto T c q = true) (h1 : Hull T p)
    (h2 : ∃ s : Rat, 0 ≤ s ∧ p = add (smul (1 - s) c) (smul s q)) : p = c := by
  simp only [touchAuto, List.any_eq_true, Bool.and_eq_true, List.all_eq_true, decide_eq_true_eq] at h
  obtain ⟨n, _, hT, hq⟩ := h
  exact touch_sound hT hq h1 h2

theorem triangleFree_sound {K : List V3} {k : Nat} (h : triangleFree K k = true) : TriangleFree K k := by
  simp only [triangleFree, decide_eq_true_eq] at h
  intro e he1 he2 p hp hq
  rcases h e he2 he1 with ⟨h1, h2⟩ | ⟨h1, h1', h2⟩ | h2
  · left
    refine ⟨h1, touchAuto_sound h2 hp ?_⟩
    subst h1
    obtain ⟨s, hs, rfl, _⟩ := hull_pair hq
    exact ⟨s, hs, rfl⟩
  · right
    refine ⟨h1, touchAuto_sound h2 hp ?_⟩
    have e1 : k + e - 1 = k + K.length - 2 := by omega
    have e2 : k + e = k + K.length - 1 := by omega
    rw [e1, e2] at hq
    obtain ⟨s, _, rfl, hs⟩ := hull_pair hq
    refine ⟨1 - s, by grind, ?_⟩
    simp only [add, smul]; congr 1 <;> grind
  · exfalso
    simp only [farAuto, List.any_eq_true] at h2
    obtain ⟨n, _, hn⟩ := h2
    have := sep_sound hn p p hp hq
    rw [dist2_self] at this
    grind

/-- removes the listed vertices one after another, checking each move -/
def untangle : List Nat → List V3 → Bool
  | [], [a, b, c] => decide (cross (sub b a) (sub c a) ≠ V3.zero)
  | [], _ => false
  | k :: ks, K => decide (3 < K.length) && decide (k < K.length) && triangleFree K k && untangle ks (K.eraseIdx k)

theorem untangle_sound : ∀ (ks : List Nat) (K : List V3), untangle ks K = true → Unknotted K
  | [], [a, b, c], h => .triangle a b c (by simpa [untangle] using h)
  | [], [], h => by simp [untangle] at h
  | [], [_], h => by simp [untangle] at h
  | [], [_, _], h => by simp [untangle] at h
  | [], _ :: _ :: _ :: _ :: _, h => by simp [untangle] at h
  | k :: ks, K, h => by
    simp only [untangle, Bool.and_eq_true, decide_eq_true_eq] at h
    exact .move K k h.1.1.1 h.1.1.2 (triangleFree_sound h.1.2) (untangle_sound ks _ h.2)

/-- condition (a), certificate form -/
def condACheck (F : Folding) (w : Rat) : Bool :=
  decide (∀ i, i < F.m → ∀ q, q < F.m → F.lo i < F.ht q → F.ht q < F.hi i →
    sepAuto w (F.crease i) (F.piece q) = true)
/-- condition (b), certificate form -/
def condBCheck (F : Folding) (w : Rat) : Bool :=
  decide (∀ i, i < F.m → ∀ j, j < i → max (F.lo i) (F.lo j) ≤ min (F.hi i) (F.hi j) →
    sepAuto (3 / 2 * w) (F.crease i) (F.crease j) = true)

theorem condA_sound {F : Folding} {w : Rat} (h : condACheck F w = true) :
    ∀ i, i < F.m → ∀ q, q < F.m → F.lo i < F.ht q → F.ht q < F.hi i →
      ∀ x y, Hull (F.crease i) x → Hull (F.piece q) y → w * w < dist2 x y := by
  simp only [condACheck, decide_eq_true_eq] at h
  exact fun i hi q hq h1 h2 => sepAuto_sound (h i hi q hq h1 h2)

theorem condB_sound {F : Folding} {w : Rat} (h : condBCheck F w = true) :
    ∀ i, i < F.m → ∀ j, j < i → max (F.lo i) (F.lo j) ≤ min (F.hi i) (F.hi j) →
      ∀ x y, Hull (F.crease i) x → Hull (F.crease j) y → (3 / 2 * w) * (3 / 2 * w) < dist2 x y := by
  simp only [condBCheck, decide_eq_true_eq] at h
  exact fun i hi j hj h1 => sepAuto_sound (h i hi j hj h1)

end ShortMoebius
