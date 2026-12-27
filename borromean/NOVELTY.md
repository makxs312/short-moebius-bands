# Stage 0: what is known, what was reproduced

Search done on 27 December 2026 by Claude (Opus 5.6). Labels: **proved** (a proof we read), **claimed** (stated in a preprint, proof read but not refereed by us),
**computed** (a program found it, floating point or SnapPy), **not found** (absence in a search, which proves nothing).

Notation: B is the infimum of the total length of three paper bands of width 1 that form the Borromean rings; Rib(L) is the folded ribbonlength of a link L.

## 1. Main finding: the number 12 is not new

H. Yoo, *Four-page index and linear upper bounds for ribbonlength*, [arXiv:2602.13973](https://arxiv.org/abs/2602.13973) (v1, 15 February 2026), states for every
non-split nontrivial link

    Rib(L) <= alpha_4(L) <= 2 c(L),

where alpha_4 is the least number of arcs in a four-page presentation. For the Borromean rings c = 6, so **Rib <= 12 is already in the literature** (claimed).
The paper does not mention the Borromean rings.

We carried out its construction for the reduced six-crossing diagram (`python novelty_check.py`, computed): all 32 choices of a spanning tree (16 for each
checkerboard graph) give a presentation with 12 arcs, 4 for each component, and SnapPy finds the Borromean rings every time. So the literature gives 4 + 4 + 4,
three bands folded over one unit square. Our starting construction is 2 + 2 + 8. It is a different folding with the same total.

What may still be new at 12: a proof for *smooth* embedded bands. The paper works with flat folded ribbons with crossing information; the step to smooth
bands needs a smoothing lemma for several components (stage 2).

**Consequence for this project: only a total length below 12 improves the known number.**

## 2. Cheap targets below 12 that follow from the same papers

- A four-page presentation of the Borromean rings with m arcs gives length m (arXiv:2602.13973, Theorem 1). m <= 11 would beat 12. Every such presentation is also
  an arc presentation, so m is at least the arc index. For non-split alternating links the arc index is c + 2 (Bae and Park), here 8; we quote this and did not check the original.
- A *rotated* three-page presentation with 3n arcs gives length n sqrt(3) (H. Yoo, [arXiv:2601.10278](https://arxiv.org/abs/2601.10278), Lemma on length).
  n = 6 would give 6 sqrt(3) = 10.392, n = 5 gives 8.660, n = 4 gives 6.928. This is the "stack over one triangle" of `borromeo_start.py`; there n = 3 is
  excluded by exhaustion (computed).
- We found neither number for the Borromean rings in the literature. Both searches are finite. Added after stage 1: they are done, see `STACKS.md`; the least values are m = 10 and n = 6 (computed; so the four-page index of the Borromean rings is 10),
  and a third kind of stack gives total length 10, proved in `SMOOTHING.md`.

## 3. The bounds quoted in the task, checked against the originals

| Statement | Source | Result of the check |
|---|---|---|
| Rib(L) <= (5/2) c(L) + 1 | Kim, No, Yoo, [arXiv:2409.13572](https://arxiv.org/abs/2409.13572), Theorem 1, for any knot or link; the arXiv page lists doi 10.2140/agt.2026.26.553 | Correct quotation. For c = 6 the proof gives 2(c + 1 + floor((c-2)/4)) = 16, the same as the formula. Superseded by 2c = 12. |
| Rib(L) <= sqrt(3) c(L) for alternating links with a bipartite "dual graph" (= checkerboard graph) | Yoo, arXiv:2601.10278, Theorem 1 | Does **not** apply to the reduced diagram of the Borromean rings: both checkerboard graphs are K4, which has triangles (computed, and visible by hand). Otherwise it would give 10.392. |
| Rib(Hopf link) <= 2 sqrt(3) | same paper, Section 2 | Explicit: two triangular Moebius bands, length sqrt(3) each. |
| Rib(Hopf link) >= 2 sqrt(3) | same paper, Theorem in Section 2 | **The printed argument is incomplete**, see below. |

**The gap in the lower bound for the Hopf link.** The paper observes that in its construction both components are Moebius bands, quotes Schwartz's theorem
(a smooth embedded paper Moebius band has aspect ratio > sqrt(3), [arXiv:2308.12641](https://arxiv.org/abs/2308.12641)), and concludes that 2 sqrt(3) is the value for the
Hopf link. Its definition of ribbonlength allows one-sided and two-sided ribbons, so other realisations must be excluded too:

- both bands are Moebius bands: covered, the sum is > 2 sqrt(3);
- an annulus whose two boundary curves form a non-split link: length > 2 by Montgomery and Schwartz ([arXiv:2309.14033](https://arxiv.org/abs/2309.14033), first theorem), so covered
  if the other band is of this kind or a Moebius band. The paper does not say this;
- **at least one band is an annulus with split boundary, for example untwisted: not covered by either theorem.** Such an annulus alone can be arbitrarily short, so a bound
  has to use the linking. Denne's older Hopf link (2 + 2 = 4) is of this kind.

We have no counterexample and no proof for the last case, and we did not look for one. Until it is settled, "Rib(Hopf) = 2 sqrt(3)" should be quoted as an
upper bound. This matters for stage 5: the rings A and B of our construction are untwisted annuli, so no known theorem bounds their lengths from below.

## 4. Search log

| Where | Query | Result |
|---|---|---|
| arXiv API | `ribbonlength` (17 hits), `"folded ribbon"` (16), `"paper bands"` (1), `"paper Moebius"` (7) | all ribbonlength papers up to 2602.13973; none later; no Borromean rings in a title or abstract |
| arXiv API | `Borromean` with `ribbon` (1), `ropelength` (2), `folded` (8), `paper` and `band` (0), `"arc index"` (0); `linked paper annuli` (6); `"three-page index"` (3); `"four-page" knot` (1) | nothing on paper bands |
| arXiv sources, full text, searched for "Borrom", "L6a4", "6^3_2" | 1807.00691, 2010.03611, 2010.04188, 2509.18370, 2510.16190, 2512.12830, 2601.10278, 2601.12846, 2602.13973, 2409.13572, 2308.12641, 2309.14033 | no occurrence |
| Tables of small links | Chen, Denne, Patterson, Patterson, [arXiv:2510.16190](https://arxiv.org/abs/2510.16190); Denne, [arXiv:2512.12830](https://arxiv.org/abs/2512.12830) | links listed: L2a1, L4a1, L6a3; not L6a4 |
| Hexagon | `ribbonlength` (0), `folded ribbon` (0), `paper band` (1), `Moebius band` (2), `Borromean` (1) | the author's two articles; hexagon:2612.07652 (Cook's conjecture for rigid copies of unknots), unrelated to paper bands |
| Web | folded ribbonlength + Borromean; linked paper annuli; Borromean rings from paper strips; three-page and four-page index | nothing on the shortest Borromean paper bands |

Not covered: MathSciNet, zbMATH, theses, books on recreational mathematics, papers without an arXiv version. Related but different problems exist
(ropelength of the Borromean rings, their minimal lattice length).

**Result:** we found no paper that studies B, and no published number below 12.

## 5. Reproduction (computed, `borromeo_start.py` unchanged)

- `link`: the construction 2 + 2 + 8 is recognised as the Borromean rings, 18 crossings simplify to 8; without any one band the other two fall apart. Both broken
  variants (linking number 1 for one pair) and the pinwheel (falls apart completely) are refused; the three ellipses are accepted.
- `stacks`: two bands: 114 stacks, 6 of them Hopf links, 108 with linking number 0. Three bands: 2916 stacks, 324 with exactly one linked pair, none with two or
  three linked pairs, 2592 with no linked pair; all of these simplify to the unlink.
- All numbers agree with the task file. Versions: Python 3.11.9, numpy 2.4.6, SnapPy 3.3.2, spherogram 2.4.1.

## 6. What `more-twists/` provides

- `verify_bands.py` ran and accepted all nine bands; `lake build` passed in a copy outside the repository (Lean 4.37.1), standard axioms only.
- The format of `polybands.json` describes one closed band: directions, lengths, cuts, heights. The checker finds a separating plane for every pair of parts. For several bands
  we must add a position and a direction for each band, separating planes between parts of *different* bands, and a topology check for links.
- Lemma 4 (smoothing) is for one band. Two points need care for three bands: the scaling of heights must be common to all bands, and the shear that corrects the holonomy of an
  annulus (Step 5) must be found for all annuli at the same time or replaced by independent small changes.
- `search/lattice.cpp` lists foldings of **one** band into triangles with crease angles that are multiples of 180/N degrees. The equilateral lattice of the task is N = 3. It
  handles neither several bands nor their relative position, so stage 3 needs a new program; the layer solver inside can be reused.
- The Lean file `Space.lean` defines `Embedded` for one band. Links need a new predicate for pairs of bands and a certificate for the link type.
