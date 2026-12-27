> **Note of the author's side, 27 December 2026.** This is the draft report of an AI referee: a separate instance of Claude Opus 5.6 that saw only the article, the data of one example and the cited papers, not our programs, notes or Lean files. It was stopped before it finished, because its two last runs only
> repeated lists of solutions and no result depends on them. Notes in square brackets are ours. All findings except 9 (a proof of the link type by hand) and 10 (the arc index) were taken into the article.

# Referee report: "Borromean rings from three paper bands"

Independent review. All programs were written from scratch in this folder. The author's checkers, notes and Lean files were not opened.

## Verdicts

| Statement | Verdict |
|---|---|
| Theorem 1 (B <= 10) | correct |
| Lemma 4 (ordered layers), Lemma 5 (family) | correct |
| Proposition 6 (the link) | correct |
| Lemma 7 (smoothing) | correct; one omitted sentence (finding 8) |
| Theorem 2, Lemmas 8 and 9 | correct; the "bends" paragraph contains one false word, which is not used (finding 3), and the method is not credited (finding 1) |
| Remark on two annuli (x + y >= 2) | correct |
| Theorem 3, Lemmas 10 and 11 | correct |
| Proposition 12 (computer-assisted) | numbers confirmed by my own full enumeration; the definition of a stack is incomplete, and read literally the triangle case is false (finding 2) |
| Four-page index = 10 | confirmed, for the definition in Yoo's paper |
| Introduction | citations correct; three statements need more precision (findings 4, 5, 6) |

I found no fatal error.

## Findings

### Serious

**1. The method of Section 6 is that of Montgomery and Schwartz, and the paper does not say so.**
Section 6, Lemmas 8 and 9(a). [MS] is cited only for the existence of bends. But Section 3 of [MS] ("The Second Proof") has the same skeleton: if a boundary curve F misses the convex hull H of the boundary curve G, the link splits; otherwise take x in F and H, take the bend through x, and compare its length >= 1 with diam H <= (length)/2. Lemma 8 and Lemma 9(a) carry this from the two boundary curves of one band to different bands. What is new is: moving the centre lines of Y and Z to a boundary curve, and part (b) with three parallel curves and the midpoint estimate. As it stands, a reader who knows [MS] will object.
*Repair:* one sentence at the start of Section 6, for example: "The argument extends the second proof of [MS, Section 3], where a boundary curve of a twisted annulus must meet the convex hull of the other one." Also change "our argument gives a first bound" in the introduction accordingly.

**2. The definition of a "stack over a polygon" is incomplete; read literally, Proposition 12 is false for the equilateral triangle.**
Section 8, first paragraph: "every layer covers the same polygon and joins two of its sides, and the folds along one side are nested or disjoint". For the square this is exactly a four-page presentation, and the text says so. A reader will then take the triangle case to be a three-page presentation. But Yoo (arXiv:2601.12846, Theorem 1, in the source folder) proves alpha_3(L) <= 3c(L) - 1, which is 17 for the Borromean rings, and 17/sqrt3 = 9.815 < 6 sqrt3 = 10.392. The missing condition is that a strip of width 1 runs through the sides in cyclic order (Yoo's *rotated* three-page presentations), so the number of layers of every band is a multiple of 3. In the same way, over the right isosceles triangle a layer must join the hypotenuse and a leg (a strip joining the two legs would have width 1/sqrt2), and a fold along the hypotenuse changes the leg, so the number of layers is a multiple of 4. With these conditions the numbers in the proposition are right (see below).
*Repair:* add: "The layers are pieces of a strip of width 1. Hence over the equilateral triangle every band meets the sides in cyclic order (a rotated three-page presentation, [Y1]), and over the right triangle every layer joins the hypotenuse and a leg, and the two legs alternate at the folds along the hypotenuse."

### Minor

**3. "X is a union of pairwise disjoint straight segments" is false in general at the boundary.**
Section 6, "Bends". Two bends can share an end point. Take a flat triangle with apex p on one edge of the strip and base on the other edge, and on both sides of it cylinders with rulings parallel to the two sides b1, b2 of the triangle and with curvature exp(-1/d), where d is the distance from b1 or b2. This is C-infinity and isometric on the closed strip near p. b1 and b2 are both forced to be bends, and both end at p. ([S] and [MS] have the same slip: they prove disjointness at the boundary only for bends of nonzero mean curvature and then pass to the closure.) The proof in Section 6 uses only that *some* bend passes through every point, which is true.
*Repair:* "X is a union of straight segments, called bends, with disjoint interiors, ...".

**4. The bends are quoted for a case that the sources do not state.**
Same place. I read both proofs. Neither uses the twist or the aspect ratio; what both use is that the set U of points with nonzero mean curvature is not empty. [MS] calls U "the nonempty subset" without a reason. For an untwisted annulus this needs one line: if U were empty, the band would lie in a plane and its boundary would be a closed straight line. The other questions of the request: every boundary point is an end of a bend (limits of bends through interior points are bends, and the preimage of a bend is not horizontal). A bend cannot have both ends on one boundary curve, because its preimage is a straight segment in the flat strip, and a non-horizontal one leaves through both edges. The midpoint statement also holds for short annuli, where a segment may wind around.
*Repair:* add these two sentences; replace "they do not use the twist" by "they use only that the band is not contained in a plane".

**5. The remark on the Hopf link is fair but not complete.**
Introduction, second paragraph of "What was known". [Y1] defines Rib without distinguishing one-sided and two-sided ribbons, notes that in its construction both components are Moebius bands, quotes Schwartz, and concludes. So the claim about the gap is correct. But (i) the pair "one Moebius band and one annulus" is not covered either, by [Y1] or by this paper; (ii) the consequence is left to the reader: 2 < 2 sqrt3, so the present paper does not close the gap, and Rib(Hopf) = 2 sqrt3 is not proved. Twisted annuli are no problem: each is longer than 2 by [MS].
*Repair:* "It does not discuss links with an untwisted annulus. For two annuli the argument of Section 6 gives total length at least 2; this does not close the gap, and the mixed case remains open too."

**6. Statement of Theorem 2.**
"Three pairwise disjoint smooth *annuli* ... If at least two of *the three bands* are Moebius bands": the second sentence refers to objects that the first sentence excludes.
*Repair:* "Let three pairwise disjoint smooth bands of width 1 have centre lines that form the Borromean rings. If all are annuli, the total length is at least 3; if exactly one is a Moebius band, it is greater than sqrt3; if at least two are, greater than 2 sqrt3."

**7. Abstract: "every total length greater than 10 is possible" is more than Theorem 1 says.**
Theorem 1 gives lengths *below* 2+eps, 2+eps, 6+eps, not every total. The claim is true.
*Repair:* add after the proof: "Given bands of total length l and any l' > l, cut all bands down to the middle strip of width l/l' and scale the space by l'/l; the total length becomes l'."

**8. Lemma 7, Step 4: non-consecutive parts of the same band are not mentioned.**
The last paragraph speaks of the U_S, of Q and Q', and of "parts of different bands". Two parts of one band that are not consecutive are also needed for "embedded".
*Repair:* "All other pairs of parts, of the same or of different bands, were disjoint before and have only become smaller."

**9. Proposition 6 can be proved by hand; the 43 moves are not needed.**
The moves are legal (I checked them), but a proof of half a page is available, and it would remove the largest computer-assisted step from Theorem 1. The centre polygon of C lies in the plane x = 1/2, those of A and B in the plane y = 1/2.
- C bounds a disc D in the plane x = 1/2. The ring B meets this plane at the heights 1 and 4 (y = 1/2), both inside D. The ring A meets it at 6 and 9, both outside D. The vertical segment alpha from 6 to 9 crosses D in one chord, between the heights 7 and 8, and this chord separates the two points of B in D. The segment beta from 1 to 4 leaves D at 2 and comes back at 3 and does not meet alpha.
- A is alpha pushed to x > 1/2 together with alpha pushed to x < 1/2; B is the same for beta.
- A homeomorphism of the plane makes D an ellipse with alpha along the short axis (its ends outside D) and the points of B at (+-1, 0). Then beta goes from (-1,0) around one end of alpha to (1,0). In the front half-space the arc of B can be lifted and slid over that end of the arc of A, so that it passes in front of A along the straight segment from (-1,0) to (1,0); in the back half-space in the same way. C is not touched.
- The result is three ellipses in three orthogonal planes, each inside the next in cyclic order: the standard Borromean rings.

I confirmed the last two pictures with SnapPy and with the Jones polynomial (`hand.py`).

**10. The four-page index has a lower bound that is not mentioned.**
Section 8. [Y2, Section 2] shows alpha(L) <= alpha_4(L) for the arc index alpha, and for non-split alternating links alpha(L) = c(L) + 2 (Bae and Park, cited in [Y2]; the value I quote from memory), here 8. So the statement "index 10" rests on the program only for 8 and 9 arcs. This is worth saying, since the paper stresses that the claim depends on one program.

**11. The remark after Theorem 2: "the minimum was close to 3 - x".**
It is not said what was minimised over. I minimised |P1P2| + |P1q| + |P2q| over closed polygons X_+, X_- of length <= x with matched vertices at distance >= 1, p in the hull of the midpoints and |p - q| >= 1. I got 3 - x to five digits for x = 0.05, 0.2, 0.4, 0.6, 0.8, but [not finished]. So "close to 3 - x" is right as an observation but 3 - x is not a lower bound in this model for x near 1.
*Repair:* say which quantities vary, and "for x <= 0.8", or delete the sentence.

**12. The literature search is not described.**
Introduction: "We found no paper about the Borromean rings made of paper bands." The request says that arXiv, Hexagon and the web were searched, but not MathSciNet or zbMATH. The paper should say the same. The rest of the novelty statement is careful; in particular it is right to say that for flat ribbons the number 10 follows from [Y2, Theorem 1] once the presentation is known.

**13. The upper bound 4 in Section 9 has no source.**
"the best constant between 2 and 4": the 4 is Denne's folded Hopf link of two rings of length 2, described in [Y1, Section 2]. Cite it.

**14. The numbers 29 and 5 in Section 8 have no symmetry group.**
[Not finished: the referee was stopped before the two runs with 18 and 20 layers ended.]

### Wording and notation

15. Introduction, before Theorem 3: "This is impossible, also with more bands" makes no sense for the Borromean rings, which have three components. Say: "This is impossible; more generally:".
16. "does not apply to the reduced diagram": by [Y1, Lemma on minimal diagrams] a bipartite alternating diagram can be made reduced, and the Borromean rings have only one reduced alternating diagram up to reflection. So the bound does not apply to this link at all, which is the statement one wants.
17. Lemma 5: "All sides are longer than 1. For (0) this is enough if t <= 1; for larger t ...". Shorter and complete: "All sides have length at least 1 + 2t > t."
18. Lemma 11: "If Y does not alternate with X, then X does not alternate with Y either" needs the reason: alternating means y1 < x1 < y2 < x2 < y3 < x3 or x1 < y1 < x2 < y2 < x3 < y3, which is symmetric.
19. Step 2 and Step 3: "the line through 0" is right only if 0 is on the centre line of the unfolded band; say so.
20. Letters with two meanings: r (width of a ramp; a side in Section 7), p (distance p_i; point; side), q (index of a piece; point; side), h (flattening factor) next to H_s and "height s", b (generator; small number). At least the sides p, q, r in Section 7 should be renamed.
21. The folder contains `fig3_space.png`, which the paper does not use. Figures 1, 2, 4 and 5 agree with the text; all cross-references in the PDF are resolved and correct, and [Ya, Lemma 4] and [Y2, Theorem 1] have the right numbers in the sources.

## The proofs, step by step

**Lemma 4.** Correct. The three cases for two ramps are complete: two different intervals that meet either have an end of one in the interior of the other or have only an end in common, and equal intervals force m = 2, because the heights are different. For m = 2 the product of the two reflections preserves d_0 and the strip, so the creases are parallel, and by (0) they are orthogonal to d_0 and different; so case (iii) holds. For four parts the consecutive pairs are treated by the ramp/flat step.

**Lemma 5.** Correct. I checked every crease against every layer between its ends. The bound r < t/2 is sufficient, not necessary: for t = 1/10 the bands are still embedded for r = 1.1 t and meet for r = 1.5 t.

**Lemma 7.** Correct.
- *Step 2, holonomy.* The gradient of the height on a ramp is orthogonal to the crease, so the stretch is orthogonal to the crease and both long sides keep length and direction. The shifts are carried to each other by the linear part of g_0, so v_h does not depend on the part where one starts. This holds for m even and odd and agrees with formula (2) for the angle in [Ya], where all terms vanish for such ramps.
- *Common factors.* h, w, b and the final factor 1/(1-4b) are the same for all bands, and the order b, h, w is consistent.
- *Ends of the folds.* The inserted piece is cut off over the removed strips in the direction of the bisector, so the edge of the surface stays connected; the strip of width 1-4b stays away from it. No other fold can come near the line of S inside Q, because Q is convex and S is a side of it.
- *Two pieces.* There are four parts and four folds; every fold is disjoint from the two parts that do not contain it. Correct.
- *Isometric embedding.* The strip modulo the period isometry (a translation, or a glide reflection) is the flat annulus or Moebius band, and the map is smooth across the straight sides because of the infinite contact. Correct.
- *Step 6.* The displacement is O(w), the cut-off lives on the scale u, so the maps are homeomorphisms for small w; the supports lie within 2u and the distances are larger than 4u. The rest of Q is not moved, because it lies at |alpha| >= w sin(angle/2). Correct.

**Lemma 8.** Correct. The three motions take place in three disjoint compact bands, so together they are an isotopy of the link, also for s = +-1/2. If H_s is contained in a plane or a line, take the closed delta-neighbourhood: it is convex with interior points, so its boundary is a sphere. A boundary curve and H_s are compact, so a nearby parallel curve also misses H_s.

**Lemma 9.** Correct. In (b), <nu, p> >= <nu, e_0> because p is in H_0 and e_0 is a minimum on H_0; the minimum on the hull is attained on X_0; e_0 is the midpoint of its bend; and |P_i - e_i| <= x/2 because P_i is in the hull of the curve that contains e_i. The choice of sides is consistent: P_1, P_2 and q are all on Y_-. The hypothesis "disjoint" is not used.

**Proof of Theorem 2.** Correct. Equal lengths and x >= 1 cause no problem. In the first case Y blocks at one height and Z at another, and (a) is applied to both with the same X. In the second case z >= x is used with the right band.

**Remark.** Correct: with two components, Lemma 8 leaves only Y, so y >= 2 - x.

**Theorem 3.** Correct. In Lemma 11 the disc is D = p and r near tau, q and r near rho. In the cyclic order p, q, r the page q is on one side of D at tau and the page p is on the other side of D at rho. The model is justified: the layers are parallel copies of one triangle, so the centre lines can be pulled to the axis in all layers at once. The statement about real bands is only for bands stacked over one triangle, and the paper says so.

## What I checked myself and how

1. **Bands (`geom.py`, exact fractions).** I built all parts from Section 2 for (t, r) = (1/1000, 1/5000), (1/1000, 0.000499999), (1/7, 1/15), (1/7, 71/1000), (3, 1), (3, 1.4999), (100, 49), (100, 49.99999), (10^-6, 10^-9), (1, 0.499). In every case: closed strips of width 1; 20 consecutive pairs meet exactly in their common side; the other 170 pairs are disjoint (exact intersection test of convex polygons); lengths 2+4t, 2+4t, 6+20t.
2. **JSON (`link.py`).** Decoded by the description only. The bands close up; folds and centre polygons are identical to those of my family for t = 1/1000, r = 1/5000.
3. **Triangle moves.** All 43 moves are legal, with no degenerate triangle, and the polygons are simple after every move; they end with 3, 3, 5 vertices. The moves for the pairs (4, 14, 14) are legal and end in two triangles separated by a plane.
4. **Link type (`diag.py`).** Without SnapPy: the final diagram has 6 crossings, is alternating, each component has 4 crossings, and every crossing has 4 different neighbours, so the underlying graph is the octahedron; that is the standard diagram. My own Kauffman bracket gives for the *original* polygons, in four projections (8 to 24 crossings), the Jones polynomial -q^-3+3q^-2-2q^-1+4-2q+3q^2-q^3. All linking numbers are 0, mu(123) = +-1 and antisymmetric. A second proof by hand is in finding 9. With SnapPy: volume 7.32772..., isometric to L6a4. Pairs: Jones polynomial of the unlink and free fundamental group after simplification; A and B are separated by a horizontal plane.
5. **Half-twists.** Linking numbers of the centre polygons with both edges of their bands: all 0.
6. **Lower bound (`lower.py`).** 200000 random configurations for |M-p| <= x/2: largest ratio 0.84. 360 runs of constrained minimisation for the perimeter: never below 3-2x. No counterexample.
7. **Theorem 3 (`thm3.py`).** All stacks of 2, 3 and 4 bands: 114, 2916 and 85752. No band with two partners; linked is the same as alternating; all linking numbers 0 or +-1. SnapPy simplifies all 114 stacks of two, all 2916 of three and a random sample of 3000 of the 85752 stacks of four to diagrams with exactly 2 crossings per linked pair.
8. **Proposition 12 (`enum.cpp`).** Full enumeration *without any reduction by symmetry*. The numbers of stacks agree with an independent dynamic-programming count (`dpcount.py`).

[Not finished by the referee. The files that it left show: no stack with the invariants of the Borromean rings over the square with 6, 7, 8, 9 layers, over the equilateral triangle with 9, 12, 15 layers, over the right triangle with 12, 16 layers; 20 stacks over the square with 10 layers, counted without symmetry. The runs with 18 and 20 layers were stopped.]

9. **Yoo's definition.** A four-page presentation is a set of pairwise disjoint proper arcs in each of four pages, and the number of arcs equals the number of points on the axis ([Y2, Section 2]). "Pairwise disjoint" excludes two consecutive arcs in one page. This is exactly what is enumerated; the ten-arc solution uses all four pages. So "index = 10" is justified.
10. **Citations.** [KNY], [Y1], [Y2], [S], [MS], [Ya] are quoted correctly. Both checkerboard graphs of the octahedral diagram are K_4.

## What I did not check

- The Lean files and the author's programs. The description in Section 10 is plausible as worded, and it is honest that the topological steps are not in Lean. The formal statements themselves should be read by somebody.
- The simulated annealing (3429 runs) and the four lengths by number of Moebius bands.
- [D], and the bibliographic data of [S], [Sn] and [Ya], which are not in the folder.
- The literature. I had no network access. The equality alpha = c + 2 in finding 10 is from memory.
- Whether 10 can be improved by bands that are not close to flat foldings.
