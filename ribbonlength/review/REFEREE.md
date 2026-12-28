# Report of an AI referee, shortened

A separate instance of Claude (Opus 5.6) read the article on 28 December 2026. It saw only the text and 13 of the cited papers, not our programs or notes. It was asked for one pass and to stop when a point was settled. It is **not a human expert**, and it is the same model that wrote the proof.

**Overall:** no fatal and no serious problem. Verdict "correct" for Theorem 1, the corollaries, Lemmas 5, 6, 7 and 10 and Proposition 8; "correct but incomplete" for Lemmas 9 and 11.

| # | Finding (all minor) | What was done |
|---|---|---|
| 1 | Section 7 said that a search with up to 64 pieces found no quotient above 0.97. The zigzag of the preceding sentence already exceeds this, so the search says little | exact value for the zigzag, and a plain statement of how weak the search was |
| 2 | Lemma 11: the claim was stated for points of P_g but used for points under a wall of g. When a fold is not perpendicular to the core, these are not the same near the ends of the collar | claim and formula (6) stated for both kinds of points; the proof is the same |
| 3 | Lemma 9 did not cover a component of constant height | added |
| 4 | Tameness of the curves was not justified | the isotopy along the bends extends to space; the slab is replaced inside thin boxes |
| 5 | "All but finitely many v are generic" had no reason | reason added: on a face the bend direction is constant or turns strictly |
| 6 | "(b) follows from (a)" needs an approximation lemma that is stated for knots only and proved in outline | remark corrected; it is not used |

The referee also suggested to credit a remark in arXiv:2010.04188 on the knots T(q+1,q). This was added.

**Not checked by the referee:** the sources that are not on arXiv, the claim to be the first such bound beyond the 13 papers, the programs, the numbers in the table of Section 8 and the journal data. The Lean file did not exist yet.
