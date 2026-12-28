# Lemma 5 in Lean 4

`TubeLemma.lean` proves the main lemma of the article for piecewise linear data. Lean 4.37.1, no Mathlib, no `sorry`; `#print axioms` shows only `propext`, `Classical.choice` and `Quot.sound`. A few seconds:

```bash
lake build
```

**Statement** (`Tube.tube_lemma`). Let the vertices (F_j, h_j) be integers divisible by 4 with |F_{j+1} − F_j| ≤ |h_{j+1} − h_j|. Let T(x) be the number of turns of the lazy curve, which moves by formula (1) of the article. Then in every finite window the sum of T(x) over the odd integers x is at most Var(h).

**What is not in the file.** For such data T is constant between neighbouring even integers, so the integral of T is twice this sum, and the statement is ∫T dx ≤ 2 Var(h). Rational data can be scaled to this form. These two remarks, and the passage to general Lipschitz functions, are made on paper only. Nothing else in the article is formalised.

The proof follows the article. `cell_up` says that the curve stays linear on each cell [x − 1, x + 1], `cell_ineq` is the estimate of items (i)–(iii) and the bookkeeping with Φ for one cell, and `main_induction` sums over cells and edges. The examples at the end compare the definitions with numbers from `../code/tube_lemma.py`.
