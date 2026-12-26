import Bands
/-!
# Controls: the definitions are not vacuous, broken input is rejected
-/
set_option maxRecDepth 100000
namespace ShortMoebius
open V3

theorem comb_zero : ∀ A : List V3, Comb 0 A V3.zero
  | [] => .nil
  | a :: A => by
    have h := Comb.cons 0 a (by decide) (comb_zero A)
    have e1 : (0 : Rat) + 0 = 0 := by grind
    have e2 : add (smul 0 a) V3.zero = V3.zero := by simp only [add, smul, V3.zero]; congr 1 <;> grind
    rwa [e1, e2] at h

/-- every listed point lies in the hull, so `Hull` is not empty -/
theorem hull_of_mem : ∀ {A : List V3} {a : V3}, a ∈ A → Hull A a
  | b :: A, a, h => by
    rcases List.mem_cons.mp h with rfl | h
    · have h := Comb.cons 1 a (by decide) (comb_zero A)
      have e1 : (1 : Rat) + 0 = 1 := by grind
      have e2 : add (smul 1 a) V3.zero = a := by cases a; simp only [add, smul, V3.zero]; congr 1 <;> grind
      unfold Hull; rwa [e1, e2] at h
    · have h := Comb.cons 0 b (by decide) (hull_of_mem h)
      have e1 : (0 : Rat) + 1 = 1 := by grind
      have e2 : add (smul 0 b) a = a := by cases a; simp only [add, smul]; congr 1 <;> grind
      unfold Hull; rwa [e1, e2] at h

/-- `three` with the layers 3,4,2,1,0 from top to bottom: crease 4 runs into piece 1 -/
def badOrder : Folding := { three with z := [0, 1, 2, 4, 3] }
example : condACheck badOrder 0 = false := by decide +kernel
/-- `three` with the layers 3,2,1,4,0: a legal folding, but with one half-twist -/
def oneTwist : Folding := { three with z := [0, 2, 3, 4, 1] }
example : condACheck oneTwist (1 / 10000) = true ∧ condBCheck oneTwist (1 / 10000) = true := by decide +kernel
example : crossingSum oneTwist.core oneTwist.boundary (3 / 1009) (5 / 2003) ∈ [some 2, some (-2)] := by decide +kernel
/-- all lengths one percent shorter: a piece is no longer a trapezoid -/
def shrunk : Folding := { three with L := three.L.map (99 / 100 * ·) }
example : shrunk.vtx 5 = V3.zero ∧
    ¬ 0 < dot (sub (shrunk.creaseR 0) (shrunk.creaseL 4)) (shrunk.dir 0) := by decide +kernel
/-- one length changed by 1/1000: the polygon does not close -/
def open' : Folding := { three with L := three.L.set 1 (651 / 1000) }
example : open'.vtx 5 ≠ V3.zero := by decide +kernel
/-- too wide rounding is refused -/
example : condACheck three (1 / 500) = false := by decide +kernel
/-- the claimed bounds are nearly sharp for the given data -/
example : ¬ (three.lam + 5 * (1 / 2000)) / (1 - 4 * (5 * (1 / 2000))) < 2971 / 1000 := by decide +kernel
/-- a hexagonal trefoil admits no triangle move at all -/
def trefoil : List V3 := [⟨503, -937, -849⟩, ⟨983, -384, 478⟩, ⟨273, -80, -581⟩, ⟨475, -396, 668⟩, ⟨883, -152, -622⟩, ⟨315, 242, 891⟩]
example : ∀ k, k < 6 → triangleFree trefoil k = false := by decide +kernel
/-- a second projection gives the same linking numbers -/
example : crossingSum three.core three.boundary (17 / 101) (-29 / 103) = some 6 ∧
    crossingSum five.core five.boundary (17 / 101) (-29 / 103) = some 10 ∧
    crossingSum seven.core seven.boundary (17 / 101) (-29 / 103) = some 14 := by decide +kernel
/-- numbers of conditions (a) and (b), as in the paper -/
def countA (F : Folding) : Nat := ((List.range F.m).flatMap fun i => (List.range F.m).filter fun q =>
  decide (F.lo i < F.ht q ∧ F.ht q < F.hi i)).length
def countB (F : Folding) : Nat := ((List.range F.m).flatMap fun i => (List.range i).filter fun j =>
  decide (max (F.lo i) (F.lo j) ≤ min (F.hi i) (F.hi j))).length
example : [three, five, seven].map countA = [5, 9, 11] ∧ [three, five, seven].map countB = [8, 13, 17] := by decide +kernel
end ShortMoebius
#eval (ShortMoebius.three.core ++ ShortMoebius.three.boundary).map fun p => (p.x, p.y, p.z)
