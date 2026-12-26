# Lean 4 check of the flat foldings

Lean 4.37.1, no Mathlib, no `sorry`, no `native_decide`, only the standard axioms
(`propext`, `Classical.choice`, `Quot.sound`). Build: `lake build` (about 15 seconds).

| File | Content |
|---|---|
| `Folding.lean` | definitions (creases, pieces, core, boundary, linking number, triangle moves), the predicate `Good`, soundness of the certificates |
| `Bands.lean` | data generated from the JSON files by `make_lean.py`; `three_good`, `threeShort_good`, `five_good`, `fiveShort_good`, `seven_good`, `sevenShort_good` |
| `Controls.lean` | broken inputs are rejected, definitions are not vacuous |

**Proved in Lean, for each band:** the polygon closes, every piece is a trapezoid of width 1, every rational
point of a crease keeps the required distance from every rational point of the pieces and creases it must avoid,
the crossing sum of core and boundary in a generic projection is 2n, the core reduces to a triangle by triangle
moves, and the inequality for the aspect ratio of the smooth band.

**Not proved in Lean:** the approximation lemma (flat folding to smooth band) and the general topology behind it
(the crossing sum computes the linking number, triangle moves are isotopies). These are in the paper.

The compiled proofs were also accepted by `leanchecker` and by the independent checker `nanoda` 0.4.31.
