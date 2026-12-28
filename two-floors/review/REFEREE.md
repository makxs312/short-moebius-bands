# Report of an AI referee, shortened

A separate instance of Claude (Opus 5.6) read the article on 28 December 2026. It saw only the text and ten of the cited papers, not our programs or notes. It was asked for one pass and to stop when a point was settled. It is **not a human expert**, and it is the same model that wrote the proof.

**Overall:** no fatal and no serious problem. Verdict "correct" for the embedding of the polygonal band, Theorem 1(b), Corollaries 2 to 5, Lemmas 6 and 8, the remark on the cost √3 and Proposition 7; "correct but incomplete" for Theorem 1(a), because of findings 1 and 2.

| # | Finding (all minor) | What was done |
|---|---|---|
| 1 | The coordinates (x, h, y) of the bridge presentation and (x, y, h) of the ribbon have opposite orientations, so the construction gave the mirror image of L | the proof now starts with a presentation of the mirror image, which has the same bridge number |
| 2 | Condition (F2) for an arc of β that turns downwards after its first point was hidden in "the argument is the same" | case written out |
| 3 | "So the construction does not give the length 2√3 b itself" did not follow from the sentence before | correct reason given |
| 4 | The ground plans in Figure 1 are not in the normal form of Section 4 | said in the caption |
| 5 | "Up to a change at Q" suggested a gap that is not there | deleted |
| 6 | The remark on the question of Denne and Patterson seemed to contradict the fourth article | made precise: the inequality holds for T(q+1, q), not for all torus knots; for q = 2 this was known |
| 7 | Fox's inequality is called a conjecture in the literature | wording and reference changed |
| 8 | K(p/q), P(-2,3,7) and "plat" were not explained | explained; it is also said that mirror images are not distinguished |

**Not checked by the referee:** the programs and the numbers in Table 2, SnapPy, the proof of the lower bound in the fourth article, sources that were not in its folder (among them the fifth article, Schubert, Fox, Hartley, Minkus), and the novelty claim. The Lean file did not exist yet.
