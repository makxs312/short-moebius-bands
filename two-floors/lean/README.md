# Lemma 6 in Lean 4

`Step.lean` proves the lemma about the step from floor to floor for a fixed fan. Lean 4.37.1, no Mathlib, no `sorry`; `#print axioms` shows only `propext`, `Classical.choice` and `Quot.sound`. A few seconds:

```bash
lake build
```

**Statement** (`Step.step_lemma` and `Step.sixty`). Let K be an ordered field and C, S in K with C² + S² = 1 and S > 0. Define elements for cos kφ and sin kφ by the addition formulas from C and S. Suppose that they are positive (cos) for k ≤ N = 2M, that the one for cos Nφ is 1/2, and that w > 2σ + 8S, σ > 0. Then the folds of the lemma do not meet in the strip, the maps on the panels are isometries that agree on the folds and change the orientation at every fold, the strip leaves on a floor that is more than 1 higher, all images of folds lie in a column of width σ + w/2, and they are pairwise disjoint. The length is r + w + 2Nσ with r > 0 and r² = 3.

**What is not in the file.** That the real numbers contain such C and S for every even N, namely cos φ and sin φ with φ = π/(3N), and that the width of the column and the length tend to 0 and √3. The rest of the article (the two floors, the type of the link, smooth bands, corollaries) is not formalised.

`Step.example_hyp` is a control: rational numbers that satisfy the hypotheses of `step_lemma`, so these are not contradictory.
