import Space
/-!
# Links made of polygonal paper bands

No Mathlib, no `sorry`, no `native_decide`, no extra axioms. `Folding.lean` and `Space.lean` are the files of the second article, unchanged; they define vectors, rational
convex hulls, polygonal bands over a flat folding, triangle moves for one polygon and `Embedded`.

New here: several bands at given places, triangle moves in a link, the signed Gauss code of a projection, and the predicate `BorromeanBands`.
What the paper adds and Lean does not prove: triangle moves are isotopies, a signed Gauss code determines a connected diagram, and the smoothing lemma.
-/
namespace ShortMoebius
open V3

/-- a band whose centre line starts at `start` (a point of the plane) -/
structure Placed where
  start : V3
  band : Band

def Part.move (v : V3) (q : Part) : Part := ⟨q.piece, add v q.a, add v q.b, add v q.c, add v q.e⟩
def Placed.parts (B : Placed) : List Part := B.band.parts.map (Part.move B.start)
def Placed.core (B : Placed) : List V3 := coreOf B.parts

/-- a closed embedded polygonal band of width 1 over a flat folding -/
structure BandOK (B : Placed) : Prop where
  sizes : 2 ≤ B.band.m ∧ B.band.L.length = B.band.m ∧ B.band.cuts.length = B.band.m ∧ B.band.h.length = B.parts.length ∧ 4 ≤ B.parts.length
  closed : B.band.F.vtx B.band.m = V3.zero
  unit : ∀ i, i < B.band.m → dot (B.band.F.dir i) (B.band.F.dir i) = 1 ∧ (B.band.F.dir i).z = 0 ∧ 0 < B.band.F.len i
  folds : ∀ i, i < B.band.m → dot (left (sub (B.band.F.dir i) (B.band.F.dir (i + 1)))) (left (B.band.F.dir i)) ≠ 0
  flat : ∀ q ∈ B.band.parts, PartOK B.band q
  embedded : Embedded B.parts

/-- no part of one band has a point in common with a part of the other band -/
def DisjointBands (P Q : List Part) : Prop :=
  ∀ i, i < P.length → ∀ j, j < Q.length → ∀ p, ¬ (Hull (nth P i).pts p ∧ Hull (nth Q j).pts p)

def disjointCheck (P Q : List Part) (seps : List (List V3)) : Bool :=
  decide (∀ i, i < P.length → ∀ j, j < Q.length → farCheck ((seps.getD i []).getD j V3.zero) (nth P i).pts (nth Q j).pts = true)

theorem disjoint_sound {P Q : List Part} {seps : List (List V3)} (h : disjointCheck P Q seps = true) : DisjointBands P Q := by
  simp only [disjointCheck, decide_eq_true_eq] at h
  exact fun i hi j hj p => farCheck_sound (h i hi j hj) p

/-! ## Triangle moves in a link -/

def comp (L : List (List V3)) (c : Nat) : List V3 := L.getD c []
def triangle (K : List V3) (k : Nat) : List V3 := [cyc K (k + K.length - 1), cyc K k, cyc K (k + 1)]

/-- The vertex `k` of the component `c` can be removed: the triangle that it spans with its neighbours meets the rest of its own component only in these
neighbours and does not meet the other components. -/
def Free (L : List (List V3)) (c k : Nat) : Prop :=
  TriangleFree (comp L c) k ∧
  ∀ d, d < L.length → d ≠ c → ∀ e, e < (comp L d).length → ∀ p, Hull (triangle (comp L c) k) p → ¬ Hull [cyc (comp L d) e, cyc (comp L d) (e + 1)] p

/-- `Moves L M`: triangle moves lead from the link `L` to the link `M`. -/
inductive Moves : List (List V3) → List (List V3) → Prop
  | done (L) : Moves L L
  | remove (L M) (c k : Nat) : c < L.length → 3 < (comp L c).length → k < (comp L c).length → Free L c k →
      Moves (L.set c ((comp L c).eraseIdx k)) M → Moves L M
  | insert (L M) (c k : Nat) (x : V3) : c < L.length → k < ((comp L c).insertIdx k x).length → 3 < ((comp L c).insertIdx k x).length →
      Free (L.set c ((comp L c).insertIdx k x)) c k → Moves (L.set c ((comp L c).insertIdx k x)) M → Moves L M

def freeCheck (L : List (List V3)) (c k : Nat) : Bool :=
  triangleFree (comp L c) k &&
  decide (∀ d, d < L.length → d ≠ c → ∀ e, e < (comp L d).length →
    farAuto (triangle (comp L c) k) [cyc (comp L d) e, cyc (comp L d) (e + 1)] = true)

theorem free_sound {L : List (List V3)} {c k : Nat} (h : freeCheck L c k = true) : Free L c k := by
  simp only [freeCheck, Bool.and_eq_true, decide_eq_true_eq] at h
  refine ⟨triangleFree_sound h.1, fun d hd hc e he p hp hq => ?_⟩
  have h2 := h.2 d hd hc e he
  simp only [farAuto, List.any_eq_true] at h2
  obtain ⟨n, _, hn⟩ := h2
  have := sep_sound hn p p hp hq
  rw [dist2_self] at this
  grind

/-- `(c, k, none)`: remove vertex `k` of component `c`; `(c, k, some x)`: insert `x` so that it becomes vertex `k` -/
abbrev Move := Nat × Nat × Option V3

def play : List Move → List (List V3) → Option (List (List V3))
  | [], L => some L
  | (c, k, none) :: ms, L =>
    if c < L.length ∧ 3 < (comp L c).length ∧ k < (comp L c).length ∧ freeCheck L c k = true then play ms (L.set c ((comp L c).eraseIdx k)) else none
  | (c, k, some x) :: ms, L =>
    let K := (comp L c).insertIdx k x
    if c < L.length ∧ k < K.length ∧ 3 < K.length ∧ freeCheck (L.set c K) c k = true then play ms (L.set c K) else none

theorem play_sound : ∀ (ms : List Move) (L M : List (List V3)), play ms L = some M → Moves L M
  | [], L, M, h => by simp only [play, Option.some.injEq] at h; subst h; exact .done _
  | (c, k, none) :: ms, L, M, h => by
    simp only [play] at h
    split at h
    · rename_i g; exact .remove L M c k g.1 g.2.1 g.2.2.1 (free_sound g.2.2.2) (play_sound ms _ _ h)
    · simp at h
  | (c, k, some x) :: ms, L, M, h => by
    simp only [play] at h
    split at h
    · rename_i g; exact .insert L M c k x g.1 g.2.1 g.2.2.1 (free_sound g.2.2.2) (play_sound ms _ _ h)
    · simp at h

/-! ## The signed Gauss code of a projection -/

/-- a passage: place on the component, number of the crossing, upper strand or not -/
abbrev Passage := Rat × Nat × Bool
structure State where
  strands : List (List Passage)
  signs : List Int
/-- a signed Gauss code: for every component the cyclic list of its crossings (`true` = over), and the signs of the crossings -/
structure Code where
  strands : List (List (Nat × Bool))
  signs : List Int
deriving DecidableEq, Repr

def insertP (x : Passage) : List Passage → List Passage
  | [] => [x]
  | y :: l => if x.1 < y.1 then x :: y :: l else y :: insertP x l

/-- all edges as (component, number of the edge, start, end), projected along `(u, v, 1)` -/
def edgesOf (L : List (List V3)) (u v : Rat) : List (Nat × Nat × V3 × V3) :=
  (List.range L.length).flatMap fun c => (List.range (comp L c).length).map fun i =>
    (c, i, project u v (cyc (comp L c) i), project u v (cyc (comp L c) (i + 1)))

/-- adds the crossing of two edges; `none` if the projection is not generic -/
def cross2 (L : List (List V3)) (E F : Nat × Nat × V3 × V3) (s : State) : Option State :=
  let (c, i, p, q) := E; let (d, j, r, t) := F; let n := (comp L c).length
  let e := sub q p; let f := sub t r; let g := sub r p; let D := det e f
  if c = d ∧ (j = i + 1 ∨ (i = 0 ∧ j + 1 = n)) then (if D = 0 then none else some s)
  else if D = 0 then (if det g e = 0 then none else some s)
  else
    let a := det g f / D; let b := det g e / D
    if a < 0 ∨ 1 < a ∨ b < 0 ∨ 1 < b then some s
    else if a = 0 ∨ a = 1 ∨ b = 0 ∨ b = 1 then none
    else
      let z := p.z + a * e.z - r.z - b * f.z
      if z = 0 then none else
        let k := s.signs.length; let over := decide (0 < z)
        let st := s.strands.set c (insertP ((i : Rat) + a, k, over) (s.strands.getD c []))
        let st := st.set d (insertP ((j : Rat) + b, k, !over) (st.getD d []))
        some ⟨st, s.signs ++ [sgn D * sgn z]⟩

def pairsOf {α : Type} : List α → List (α × α)
  | [] => []
  | x :: l => l.map (fun y => (x, y)) ++ pairsOf l

def distinct : List Passage → Bool
  | x :: y :: l => decide (x.1 < y.1) && distinct (y :: l)
  | _ => true

/-- the code of the projection of `L` along `(u, v, 1)`; `none` if the projection is not generic -/
def gauss (L : List (List V3)) (u v : Rat) : Option Code :=
  let r := (pairsOf (edgesOf L u v)).foldl (fun s EF => s.bind (cross2 L EF.1 EF.2)) (some ⟨L.map (fun _ => []), []⟩)
  r.bind fun s => if s.strands.all distinct then some ⟨s.strands.map (·.map (·.2)), s.signs⟩ else none

/-- renumbers a code: component `i` of the new code is component `perm i`, turned around if `rev i`, started at place `shift i`; crossing `x` gets the number `f x` -/
def renumber (C : Code) (perm : List Nat) (rev : List Bool) (shift : List Nat) (f : List Nat) : Code :=
  let turned := fun c => rev.getD (perm.idxOf c) false
  let own := fun x => (List.range C.strands.length).filter fun c => (C.strands.getD c []).any fun y => y.1 == x
  let flip := fun x => match own x with | [a, b] => turned a != turned b | _ => false
  ⟨(List.range perm.length).map fun i =>
      let l := C.strands.getD (perm.getD i 0) []; let l := if rev.getD i false then l.reverse else l; let n := shift.getD i 0
      (l.drop n ++ l.take n).map fun y => (f.getD y.1 0, y.2),
   (List.range C.signs.length).map fun y => let x := f.idxOf y; if flip x then -(C.signs.getD x 0) else C.signs.getD x 0⟩

def isPerm (l : List Nat) (n : Nat) : Bool := l.length == n && (List.range n).all fun i => l.contains i

/-- the two codes differ only by the numbering of components and crossings, the orientations of the components and the starting points -/
def SameCode (C D : Code) : Prop :=
  ∃ perm rev shift f, isPerm perm C.strands.length = true ∧ isPerm f C.signs.length = true ∧ renumber C perm rev shift f = D

/-- The standard diagram of the Borromean rings: six crossings, alternating, every two components cross twice. Planar diagram code (lower strand in, then
counterclockwise) 6 1 7 2 | 12 8 9 7 | 4 12 1 11 | 10 5 11 6 | 8 4 5 3 | 2 9 3 10, the link L6a4. -/
def standard : Code :=
  ⟨[[(0, true), (5, false), (4, true), (2, false)], [(3, true), (0, false), (1, true), (4, false)], [(5, true), (3, false), (2, true), (1, false)]],
   [-1, 1, 1, -1, 1, -1]⟩

def mirror (C : Code) : Code := ⟨C.strands.map (·.map fun y => (y.1, !y.2)), C.signs.map (- ·)⟩

/-- triangle moves lead from `L` to a link with a projection that is the standard diagram -/
def IsBorromean (L : List (List V3)) : Prop := ∃ M u v C, Moves L M ∧ gauss M u v = some C ∧ SameCode C standard

/-- triangle moves lead from the two polygons to two triangles that a plane separates -/
def IsUnlink (K₁ K₂ : List V3) : Prop :=
  ∃ T₁ T₂ n, Moves [K₁, K₂] [T₁, T₂] ∧ T₁.length = 3 ∧ T₂.length = 3 ∧ farCheck n T₁ T₂ = true

/-- everything that the smoothing lemma and the theorem of the paper need from one member of the family -/
structure BorromeanBands (A B C : Placed) (bound : Rat) : Prop where
  bandA : BandOK A
  bandB : BandOK B
  bandC : BandOK C
  disjointAB : DisjointBands A.parts B.parts
  disjointAC : DisjointBands A.parts C.parts
  disjointBC : DisjointBands B.parts C.parts
  link : IsBorromean [A.core, B.core, C.core]
  pairAB : IsUnlink A.core B.core
  pairAC : IsUnlink A.core C.core
  pairBC : IsUnlink B.core C.core
  total : A.band.F.lam + B.band.F.lam + C.band.F.lam < bound

end ShortMoebius
