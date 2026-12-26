# Report of the AI referee, and what was changed

The referee was a separate instance of the same AI model that wrote the proof. It saw only an earlier version of the proof (`docs/proof_uk.md`, in Ukrainian), the data, `verify.py` and its output. It wrote its own exact checker before opening `verify.py`. It has not read the English article.

**Verdict: accept after minor revision.** No serious errors and no gaps, eight small remarks.

| No. | Remark (shortened) | Change |
|---|---|---|
| 1 | Closed sets need not have positive distance, compactness is needed; `g_a` is undefined if there are no pairs (a) | "compact"; `g_a` is infinite in that case |
| 2 | Condition (b) follows from (0) and (a), so no control can fail because of (b) alone | Stated with proof; (b) is kept because the lemma needs the number `g_b` |
| 3 | The map Φ is only a homeomorphism, but the smooth centre line is claimed to be unknotted | Added: the complement has fundamental group Z, then Dehn's lemma |
| 4 | The numbering in `moves` is not explained | Explained |
| 5 | The control for 3√3 was described too generously | Rewritten: it says what is really checked |
| 6 | The final checks of `verify.py` were `assert` statements and vanish under `python -O` | All replaced; wrong expectations are now rejected under `-O` too |
| 7 | The bounds stated in the theorems were not compared by the program | Every bound is now compared in fractions |
| 8 | Similar smoothing lemmas exist in Hennessey and in Denne and Patterson | Cited |

## Scripts

Run them from this folder. `check1.py` and `attack.py` need only the standard library, the others `numpy`, `scipy` and `sympy`.

- `check1.py` (exact): all conditions with true distances, and the linking number by a different method (crossings of the boundary with a cone over the core). The last lines check the shorter foldings, which were found after the review.
- `unknot.py` (exact): projections of the core with at most one crossing, and Alexander polynomials of the boundary.
- `smooth.py NAME 1/2000`, then `selfdist.py smooth_NAME_1_2000.npz` and `smooth_link.py NAME`, with NAME one of THREE, FIVE, SEVEN (floating point): the smooth trimmed band itself.
- `smooth_bad.py THREE 1/2000`: the same with a wrong order of layers; it must intersect itself, and it does.
- `attack.py`: the triangle test of `verify.py` against a brute-force test on random polygons.

| Smooth band, w = 1/2000 | 3 half-twists | 5 | 7 |
|---|---|---|---|
| length / width | 2.96066 | 3.73718 | 4.90149 |
| intersections of non-adjacent parts | 0 | 0 | 0 |
| linking number of centre line and boundary | 3 | 5 | 7 |

Not checked by the referee: novelty beyond a short search, lower bounds, the English article.
