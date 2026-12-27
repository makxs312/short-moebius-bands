# Stage 5: a lower bound

Written on 27 December 2026 by Claude (Opus 5.6). **Proved** on paper, not in Lean. No human has checked it yet.

**Theorem.** Let three pairwise disjoint smooth embedded paper bands of width 1 have centre lines that form the Borromean rings.
1. If all three bands are annuli, their total length is at least **3**.
2. If at least two of them are Moebius bands, it is greater than 2 sqrt 3 = 3.46...
3. If exactly one of them is a Moebius band, it is greater than sqrt 3, and at least 2 + sqrt 3 unless the two annuli together are shorter than 2.

So sqrt 3 <= B <= 10, and for three annuli (the kind of our construction) the infimum is between 3 and 10. The gap is large; we do not think that 3 is close to the truth.

Parts 2 and 3 use Schwartz's theorem that a Moebius band is longer than sqrt 3 (arXiv:2308.12641). Part 1 is new as far as we know.

The method extends the second proof in Montgomery and Schwartz (arXiv:2309.14033, Section 3): there a boundary curve of a twisted annulus must meet the convex hull of the other boundary curve, and the length of a bend is compared with the diameter of this hull. New here are the use for curves on different bands and part (b) of Lemma 2.

## Notation and two facts

Let X be one of the bands and an annulus of length x: the image of [0,x] x [-1/2,1/2] with (0,y) glued to (x,y) under a smooth isometric embedding. For y in [-1/2,1/2] let X_y be the image of the circle at height y. It has length x. X_0 is the centre line, and X_{1/2}, X_{-1/2} are the boundary curves.
Let H_y be the convex hull of X_y.

**Fact 1 (bends).** An annulus X is a union of straight segments with disjoint interiors, called bends, which vary continuously; each has one end on each boundary curve, and every point of X, also on the boundary, lies on one of them. This is classical; see Schwartz (arXiv:2308.12641, Section "Existence of a Bend Foliation") and Montgomery and Schwartz (arXiv:2309.14033, Lemma
"BEND" and its proof in the appendix). They state it for Moebius bands and for twisted cylinders, but the proof uses only that the band is not contained in a plane. This holds for every annulus, since its boundary curves would otherwise be closed straight lines. The preimage of a bend is a straight segment across the strip, so a bend has length at least 1, and the point where it meets X_0 is its midpoint.

**Fact 2.** Two points on a closed curve of length x have distance at most x/2. So H_y has diameter at most x/2, and every point of H_y has distance at most x/2 from every point of X_y (balls are convex).

## Lemma 1 (somebody is in the way)

*Let X be an annulus of the three bands and y in [-1/2,1/2]. If the other two bands Y, Z are annuli, then both boundary curves of Y meet H_y, or both boundary curves of Z meet H_y.*

*Proof.* Otherwise Y has a boundary curve that does not meet H_y, and so has Z. Push the centre line of Y inside Y to a curve so close to this boundary curve that it does not meet H_y, and do the same in Z. Move the centre line of X inside X to X_y. The bands are disjoint, so this is an isotopy of the link, and the new link is still the Borromean rings. But X_y lies in the compact convex set H_y, which the
other two curves do not meet. A slightly larger convex body has a sphere as its boundary, and this sphere separates X_y from the other two curves. The Borromean rings are not split, a contradiction. []

We say that Y *blocks* X at y if both boundary curves of Y meet H_y.

## Lemma 2 (what a blocking band costs)

*Let X, Y be disjoint annuli of lengths x, y'.*
*(a) If Y blocks X at some level, then y' >= 2 - x.*
*(b) If Y blocks X at the levels 1/2, 0 and -1/2, and x <= 1, then y' >= 3 - 2x.*

*Proof.* Let Y+ and Y- be the boundary curves of Y; both are closed curves of length y'.

(a) Take p in Y+ and p' in Y- in the same hull H_y. Then |p - p'| <= x/2. The bend of Y through p ends at a point q of Y- with |p - q| >= 1. So |p' - q| >= 1 - x/2, and the closed curve Y- through p' and q has length at least 2|p' - q| >= 2 - x.

(b) Take p in Y+ and H_0, let q in Y- be the other end of the bend of Y through p, so |p - q| >= 1. Take P1 in Y- and H_{1/2}, and P2 in Y- and H_{-1/2}. The closed curve Y- passes through P1, P2 and q, so
    y' >= |P1 - P2| + |P1 - q| + |P2 - q|.
*First term.* Take any bend of X, with ends e1 on X_{1/2} and e2 on X_{-1/2}. Then |e1 - e2| >= 1, and by Fact 2 |P1 - e1| <= x/2 and |P2 - e2| <= x/2. So |P1 - P2| >= 1 - x.
*Second and third term.* Let M = (P1 + P2)/2. Then |P1 - q| + |P2 - q| >= 2|M - q|. We show |M - p| <= x/2; this gives |M - q| >= 1 - x/2 and the sum is at least 2 - x. If M = p, there is nothing to show. Otherwise let u be the unit vector in the direction of M - p. The linear function <u, .> takes its minimum over H_0 at a point e0 of the curve X_0. Let e1 and e2 be the ends of the bend of X through e0, e1 on X_{1/2} and e2 on
X_{-1/2}. Since e0 = (e1 + e2)/2,
    |M - p| = <u, M> - <u, p> <= <u, M> - <u, e0> = ( <u, P1 - e1> + <u, P2 - e2> )/2 <= (x/2 + x/2)/2 = x/2.
Together y' >= (1 - x) + (2 - x) = 3 - 2x. []

## Proof of the theorem

*Three annuli.* Let X be the shortest band, of length x, and Y, Z the others, of lengths y', z' >= x. If x >= 1, the total length is at least 3. Let x < 1. By Lemma 1, at each of the levels 1/2, 0, -1/2 one of the bands Y, Z blocks X.
If both Y and Z occur, Lemma 2(a) gives y', z' >= 2 - x, and the total length is at least 4 - x > 3.
If the same band, say Y, blocks X at all three levels, Lemma 2(b) gives y' >= 3 - 2x, and the total length is at least x + (3 - 2x) + z' = 3 + (z' - x) >= 3.

*At least two Moebius bands.* Each of them is longer than sqrt 3.

*One Moebius band.* It is longer than sqrt 3, and the two annuli add x + y'. If x + y' >= 2, the sum is greater than 2 + sqrt 3. []

## Remarks

- **Two linked annuli.** The same argument for a non-split link of two annuli of lengths x <= z (for example a Hopf link of two untwisted rings) gives x + z >= 2 by Lemma 2(a), and x + z >= 3 - x if x <= 1. This is a first bound for the case that the published proof of Rib(Hopf) = 2 sqrt 3 does not treat (see `NOVELTY.md`, Section 3). It does not reach 2 sqrt 3, so the gap there remains.
- **Lemma 2(b) is not sharp (observed).** A numerical minimisation over all configurations allowed in the proof (five bends, 14 starts for each x) never came below 3 - 2x; the smallest perimeters were 2.9, 2.7, 2.5, 2.2, 1.96 for x = 0.1, 0.3, 0.5, 0.8, 1, that is, about 3 - x. A sharper lemma would improve the bound for two linked annuli. For the Borromean rings it would not be enough, because the case of three lengths near 1 uses only part (a).
- **Where the argument is weak.** Lemma 1 only uses that the link is not split. It does not use that the Borromean rings need each ring to be passed twice in opposite directions. An argument that uses this should give much more.
- **Why Moebius bands are different.** The centre line of a Moebius band cannot be pushed to the boundary, because the boundary runs around twice. So Lemma 1 fails if Y or Z is a Moebius band, and we did not find a substitute that is better than Schwartz's bound.
- **Smooth and folded bands.** The theorem is about smooth bands. A flat folded band is a limit of smooth ones by Lemma 2 of `SMOOTHING.md`, so the bounds hold for the infimum over such foldings as well.
