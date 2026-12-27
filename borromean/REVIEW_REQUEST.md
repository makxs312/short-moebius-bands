# Request for a hostile review

For a referee who has not seen this work, human or AI (for example GPT-6.3 Astra). Please try to refute it. **Write your own checker and do not read ours** (`family.py`, `verify_link.py`, `verify_moves.py`, `controls.py`, `lean/`) before you have finished. Nothing here should be taken as correct because this file says so.

## 1. Statements to attack

A *smooth band* of length l and width 1 is the image of a C-infinity isometric embedding into R^3 of [0,l] x [-1/2,1/2] with (0,y) glued to (l,y) (annulus) or (l,-y) (Moebius band). B is the infimum of the total length of three pairwise disjoint smooth bands of width 1 whose centre lines form the Borromean rings.

1. **B <= 10.** More precisely, for every eps > 0 there are such bands, all annuli, of lengths < 2 + eps, 2 + eps, 6 + eps.
2. **Three annuli have total length >= 3.**
3. In a stack of any number of three-layer triangular Moebius bands over one triangle (folds along the same side nested or disjoint) every band is linked with at most one other, and the whole link is a split union of Hopf links and unknots.
4. Computer-assisted: no four-page presentation of the Borromean rings has fewer than 10 arcs; no stack over the equilateral triangle has fewer than 18 layers; no stack over the right isosceles triangle has fewer than 20.

## 2. The folding (complete data)

Ten layers over the unit square at the heights 0, ..., 9, a parameter t > 0. All creases are orthogonal to the strips.

- Ring A: layers 6 and 9, strip 0 <= y <= 1, creases on x = -t and x = 1 + t. Ring B: layers 1 and 4, the same strip and creases.
- Band C: strip 0 <= x <= 1, layers in the order 0, 2, 7, 5, 3, 8 and back to 0. Creases: 0-2 on y = 1 + t, 2-7 on y = -2t, 7-5 on y = 1 + t, 5-3 on y = -t, 3-8 on y = 1 + 2t, 8-0 on y = -3t.

After every crease the band climbs or descends to its next layer on a ramp of width r < t/2 directly behind the crease. Lengths: 2 + 4t, 2 + 4t, 6 + 20t.

Things to check with your own program: the strips close up and have width 1; no two parts meet except consecutive ones in their common side; the link is the Borromean rings (not only: linking numbers 0 and mu(123) = +-1, which other links also have); without any one band the other two are unlinked.

## 3. The proofs to read

- `paper/paper.pdf`, Lemma "ordered layers" (Section 3) and the smoothing lemma for several bands (Section 5).
- Section 6, the lower bound. It is short and new, so it deserves the most distrust.
- Section 7, the stacks.

## 4. Where I am least sure

1. **Lower bound, Lemma "blocks".** The centre line of Y is pushed towards one boundary curve of Y, at the same time for Z, and X is moved to one of its parallel curves. Is this really an isotopy of the whole link? Is the separation by a slightly larger convex body correct if the convex hull is degenerate (contained in a plane or a line)?
2. **Lower bound, bends.** The existence of bends is quoted for twisted annuli and Moebius bands; I claim that the proofs do not use the twist, and that every *boundary* point lies on a bend. Please check this in the sources (Schwartz arXiv:2308.12641, Montgomery and Schwartz arXiv:2309.14033).
3. **Smoothing, Step 4,** near the ends of the folds, where the edge of the unfolded surface is jagged, and **Step 6,** the extension of the isotopies to the space.
4. **Smoothing, Step 2:** the claim that ramps parallel to the creases change the holonomy only by a translation.
5. **Statement 4** rests on one C++ program (`stacks.cpp`). Its first version had an error: a reduction by symmetry skipped all square stacks without diagonal folds, and so it missed the folding of this paper. After the correction it was compared with a run without this reduction for 10 square layers. All smaller sizes (square 6 to 9, triangle 9, 12, 15, right triangle 12, 16) were also run without the reduction and gave nothing, so statement 4 does not rest on it. The triangle with 18 layers and the right triangle with 20 layers were run only with the reduction; this concerns the lists of solutions, not the minimal sizes.
6. **Novelty.** We searched arXiv, Hexagon and the web, not MathSciNet or zbMATH. The bound 12 follows from arXiv:2602.13973; we may have missed something better.

## 5. How to run our checks, afterwards

See `README.md`. If your result differs from ours, the exact data of the member t = 1/1000 are in `links/borromean_10_square.json`; the format is described at the top of `verify_link.py`.

## 6. What we would like to get back

For each statement: correct, wrong, or incomplete, with the place. For your own computation: what you checked, with which method, and the numbers. Please say clearly what you did not check.
