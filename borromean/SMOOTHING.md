# Stage 2: the upper bound B <= 10

Written on 27 December 2026 by Claude (Opus 5.6). Labels: **proved** (proof below), **computed** (exact arithmetic, programs listed in Section 6), **observed** (floating point or SnapPy).
No human has checked this text yet.

**Theorem.** For every eps > 0 there are three pairwise disjoint smooth embedded paper bands of width 1 whose centre lines form the Borromean rings and whose total length is less than 10 + eps. So B <= 10.
The three bands are annuli without twist, and their lengths tend to 2, 2 and 6.

The proof has four parts: a table of integers (Section 2), a lemma that lifts folded strips to polygonal bands in space (Section 1), the exact identification of the link (Section 3), and a
smoothing lemma for several bands (Section 4). We do not claim that 10 is the shortest.

## 0. Definitions

A *smooth band* of length l and width 1 is the image of a C-infinity isometric embedding into R^3 of the flat strip [0,l] x [-1/2,1/2] with (0,y) glued to (l,y) (annulus) or to (l,-y) (Moebius band). Its centre
line is the image of y = 0. B is the infimum of l1 + l2 + l3 over all triples of pairwise disjoint smooth bands of width 1 whose centre lines form the Borromean rings.

A *flat folding* of a closed strip of length l consists of m >= 2 pieces P_0, ..., P_{m-1}, indices modulo m. Piece P_i is a trapezoid in the plane, cut out of a straight strip of width 1 with direction d_i by two lines; its two
parallel sides, on the edges of the strip, are positive. P_i and P_{i+1} have a common side, the crease c_i, and the reflection in the line of c_i carries the strip of P_i to the strip of P_{i+1} and d_i to d_{i+1}. The length l is the sum of the
lengths of the centre lines of the pieces. Unfolding the pieces one after another gives a straight strip of width 1, which is tiled by copies of the pieces.

## 1. Several folded strips with ordered layers

Consider finitely many flat foldings. Give all pieces of all strips pairwise different heights: piece q lies at the height z_q. For a crease c_i between P_i and P_{i+1} (of the same strip) let I_i be the closed interval between z_i and z_{i+1}.
Suppose that there is a number g > 0 such that

- **(0)** both parallel sides of every piece have length at least g;
- **(a)** for every crease c_i and every piece P_q *of any strip* with z_q strictly inside I_i there is an affine function f on the plane with f >= 0 on c_i, f <= -g on P_q and |f(x+sd) - f(x)| <= s for every direction d of a piece and s >= 0.

For 0 < r < g/2 let the *ramp* R_i be the part of P_{i+1} between c_i and its translate c_i + r d_{i+1}, the *cut*. Lift R_i by the affine function that is z_i on c_i and z_{i+1} on the cut. Let P'_{i+1} be the rest of P_{i+1}, lifted to the
height z_{i+1}. So every strip becomes a closed chain of 2m >= 4 flat quadrilaterals, its *parts*: P'_0, R_0, P'_1, R_1, ...

**Lemma 1.** For 0 < r < g/2 two consecutive parts of the same strip meet exactly in their common side, and all other pairs of parts, of the same strip or of different strips, are disjoint. So the parts form pairwise disjoint embedded polygonal bands. The
link type of their centre polygons does not change if r varies in (0, g/2), or if the foldings vary continuously and (0), (a) stay true with g > 2r and the same heights.

*Proof.* By (0) and r < g the sides of all parts on the edges of the strips are positive.
*Two flat parts* lie at different heights.
*A ramp R_i and a flat part P'_q.* If z_q is not in I_i, they have no common height. If z_q is strictly inside I_i, take f from (a). Every point of R_i is x + sd_{i+1} with x in c_i and 0 <= s <= r, so f >= -r on R_i, and f <= -g < -r on P_q. If q = i, the ramp has the height z_i
only over c_i, which is the common side of R_i and P'_i. If q = i+1, it has the height z_{i+1} only over the cut, the common side of R_i and P'_{i+1}.
*Two ramps R_i and R_j.* If I_i and I_j are disjoint, there is nothing to show. Otherwise there are three cases.
(i) An end of one interval lies strictly inside the other one, say z_q strictly inside I_i with q = j or q = j+1. Take f from (a). If q = j+1, then R_j is contained in P_q, so f <= -g on R_j. If q = j, then c_j is contained in P_q, so f <= -g on c_j and f <= -g + r on R_j. In both cases f < -r on R_j because 2r < g, and f >= -r on R_i.
(ii) The intervals have only an end in common. Since the heights are different, the two creases belong to a common piece, say j = i+1, and the common height is z_{i+1}. Over it lie, of R_i, only the cut c_i + r d_{i+1}, and of R_{i+1}, only c_{i+1}. On every line parallel to d_{i+1} in
P_{i+1} the distance from c_i to c_{i+1} is between the lengths of the two parallel sides, so it is at least g > r. So the cut and c_{i+1} are disjoint.
(iii) I_i = I_j. Then {i, i+1} = {j, j+1} with i different from j, so m = 2. The two pieces have opposite directions, both creases are orthogonal to them, and their distance is at least g. The ramps have width r < g/2 and start at different creases, so they are disjoint.
Everything depends continuously on r and on the foldings, and the bands stay embedded and disjoint. So the vertices of the centre polygons move continuously and the polygons stay simple and disjoint. []

## 2. The family of total length 10 + 64 t

Layers from top to bottom. Every layer has two creases; the table says to which layer each crease leads, and its number e.

| Layer | Band | d | side 0: to layer, e | side 1: to layer, e | side 2: to layer, e | d + e + e' |
|---|---|---|---|---|---|---|
| 19 | C | -5 | 5, 2 | 10, 9 |  | 6 |
| 18 | A | -2 |  | 11, 8 | 1, 1 | 7 |
| 17 | C | -3 | 14, 0 | 12, 7 |  | 4 |
| 16 | B | -1 |  | 13, 6 | 3, 0 | 5 |
| 15 | C | -2 |  | 14, 5 | 9, -1 | 2 |
| 14 | C | -3 | 17, 0 | 15, 5 |  | 2 |
| 13 | B | -5 | 6, 1 | 16, 6 |  | 2 |
| 12 | C | -4 |  | 17, 7 | 10, -2 | 1 |
| 11 | A | -6 | 8, -1 | 18, 8 |  | 1 |
| 10 | C | -4 |  | 19, 9 | 12, -2 | 3 |
| 9 | C | -2 |  | 0, 9 | 15, -1 | 6 |
| 8 | A | -6 | 11, -1 | 1, 8 |  | 1 |
| 7 | C | 0 |  | 2, 7 | 4, -4 | 3 |
| 6 | B | -5 | 13, 1 | 3, 6 |  | 2 |
| 5 | C | -5 | 19, 2 | 4, 5 |  | 2 |
| 4 | C | 0 |  | 5, 5 | 7, -4 | 1 |
| 3 | B | -1 |  | 6, 6 | 16, 0 | 5 |
| 2 | C | -7 | 0, 1 | 7, 7 |  | 1 |
| 1 | A | -2 |  | 8, 8 | 18, 1 | 7 |
| 0 | C | -7 | 2, 1 | 9, 9 |  | 3 |

- band A: layers 1 - 8 - 11 - 18 - 1
- band B: layers 3 - 6 - 13 - 16 - 3
- band C: layers 0 - 2 - 7 - 4 - 5 - 19 - 10 - 12 - 17 - 14 - 15 - 9 - 0

Let t > 0. All pieces lie near the triangle 0 <= x <= y <= 1 with the sides x = 0 (side 0), x = y (side 1) and y = 1 (side 2). The height of a layer is its number.
A layer with creases on the sides 0 and 1 is cut out of the horizontal strip dt <= y <= 1 + dt, a layer with creases on the sides 1 and 2 out of the vertical strip -dt <= x <= 1 - dt. A crease with the number e lies on the line x = -et, x - y = et or y = 1 + et
if it is on side 0, 1 or 2. In words: d and e say how far a layer or a crease reaches over the triangle.

- *Reflection.* The reflections in x = -et and y = 1 + et keep horizontal and vertical strips, so d is the same on both sides. The reflection in x - y = et is (x,y) -> (y + et, x - et) and carries dt <= y <= 1 + dt to -d't <= x <= 1 - d't with d' = -d - e.
- *(0).* The parallel sides of a layer have the lengths (d + e + e')t and 1 + (d + e + e')t, where e, e' are its two creases. For example a horizontal layer reaches on its lower edge y = dt from x = -et to x = dt + e't. The centre line has the length 1/2 + (d + e + e')t.
- *(a).* On side 0, 1, 2 take f = -x - et, x - y - et, y - 1 - et. This is 0 on the crease and has slope 0 or +-1 along both axes. If a layer q has a crease e' on the same side, f <= (e' - e)t on it; otherwise this side is an edge of its strip, and f <= (d_q - e)t.

So with g = t all conditions are linear in t with integer coefficients: d_i = d_j or d_i + d_j = -e for every crease, d + e + e' >= 1 for every layer, and e - e' >= 1 or e - d_q >= 1 for every layer q strictly between the two layers of a crease. `family.py` checks these
120 inequalities; they can also be checked by hand from the tables. The sum of d + e + e' over the layers is 16, 14 and 34 for the three bands. So for **every** t > 0 the lengths are 2 + 16t, 2 + 14t, 6 + 34t.

## 2a. A simpler folding: total length 10 + 28 t

This folding was found in stage 3. It has ten layers over the unit square and ten creases, all orthogonal to the strips. For t > 0 let the heights be 0, ..., 9.

- Band A has the layers 6 and 9, band B the layers 1 and 4. Both run horizontally in the strip 0 <= y <= 1, with creases on x = -t and x = 1 + t.
- Band C runs vertically in the strip 0 <= x <= 1 through the layers 0, 2, 7, 5, 3, 8. Its creases are 0-2 on y = 1 + t, 2-7 on y = -2t, 7-5 on y = 1 + t, 5-3 on y = -t, 3-8 on y = 1 + 2t, 8-0 on y = -3t.

Conditions (0) and (a) of Section 1 hold with g = t. The sides of all pieces have length greater than 1. Between the layers of a crease of A or B there are only layers of C (7, 8 or 2, 3), and they stay in 0 <= x <= 1, at distance t from the crease. The layers of A and B stay in 0 <= y <= 1, at distance at least t from every crease of C. It remains to compare the
creases of C with the layers of C between their ends: 2-7 lies at 2t below the square, and the layers 3 and 5 end at t; 3-8 lies at 2t above, and the layers 5 and 7 end at t; 8-0 lies at 3t below, and the layers 2, 3, 5, 7 end at 2t or t. Between the ends of 0-2, 7-5 and 5-3 there is no layer of C.

The lengths are 2 + 4t, 2 + 4t and 6 + 20t. `links/borromean_10_square.json` is the member t = 1/1000 with ramps of width t/5; `verify_link.py` and `verify_moves.py` prove as in Section 3 that it is embedded and that it is the Borromean rings (190 pairs of parts, 43 triangle moves). Lean proves the same and, for all t > 0 and 0 < r < t/2, that the bands are embedded and disjoint (`lean/README.md`). So this folding alone proves the theorem, and Section 2 is a second, independent proof.

## 3. The link

`links/borromean_10.json` contains the polygonal bands for t = 1/1000 and r = t/5; `family.py` compares the file with the table. `verify_link.py` checks this member again without Lemma 1: it finds a separating plane for each of the 780 pairs of parts (computed).
`verify_moves.py` proves with exact fractions (computed) that the three centre polygons are the Borromean rings: 72 triangle moves lead to polygons with 3, 3 and 6 vertices, and their projection has the signed Gauss code of the standard diagram with six crossings. For each pair of polygons, without the third one,
triangle moves lead to two triangles that are separated by a plane. Independently, `verify_link.py` computes the linking numbers 0, 0, 0 and mu(123) = -1 in two projections.

By Lemma 1, applied for 0 < t <= 1/1000 with r = t/5 and the heights of the table, all members of the family have the same link type. So all of them are the Borromean rings.

## 4. Smoothing several bands at the same time

**Lemma 2.** Let M_1, ..., M_n be the disjoint polygonal bands of Lemma 1, over flat foldings of lengths l_1, ..., l_n. For every eps > 0 there are pairwise disjoint smooth bands B_1, ..., B_n of width 1 with lengths less than l_k + eps, where B_k is an annulus or a Moebius band like M_k, and an orientation-preserving
homeomorphism of R^3 that carries the centre lines of B_1, ..., B_n to the centre polygons of M_1, ..., M_n.

For one band this is Lemma 4 of the second article (`../more-twists/paper.pdf`). With several bands three things need care. All bands must be flattened by the same factor and scaled to width 1 by the same factor, because the scalings act on the whole space. The rounded creases must keep
clear of the other bands. And for every annulus the unfolded band must close up without a turn; the article achieves this with a shear of the space, which can serve only one annulus. Here no correction is needed, because the ramps are parallel to the creases (Step 2).

*Step 1: flattening.* For 0 < h <= 1 apply (x,y,z) -> (x,y,hz) to all bands. This is an orientation-preserving linear map, so the images M_k^h are disjoint embedded polygonal bands and form the same link.

*Step 2: unfolding.* Fix k and omit it. A flat part of M^h is congruent to its projection. A ramp lies over the parallelogram between c_i and c_i + r d_{i+1}; let p_i > 0 be the distance of these two parallel sides. Its height function is constant along c_i and changes by h(z_{i+1} - z_i) over the distance p_i. So the
ramp in space is congruent to the parallelogram stretched orthogonally to c_i by the factor (1 + h^2 (z_{i+1}-z_i)^2 / p_i^2)^(1/2), and the lengths and directions of its sides over c_i and over the cut do not change.
Now unfold M^h into the plane, part after part. Compared with the unfolded flat strip R x [-1/2,1/2], every ramp becomes wider by s_i(h) = (p_i^2 + h^2 (z_{i+1}-z_i)^2)^(1/2) - p_i, orthogonally to its crease, and all later parts are translated by this amount and are not turned.
So the isometry of the plane that carries the unfolded band to itself, one period further, is
    g_h = (translation by v_h) o g_0,   g_0(x,y) = (x + l, (-1)^m y),   v_h -> 0 for h -> 0.
If m is even, g_h is a translation, by a vector close to (l,0). If m is odd, it is a glide reflection whose axis is parallel to the x-axis and close to it, with translation length close to l. Let a_h be the line through 0 in the direction of the translation, or the axis of the glide reflection, and let l_h be the translation length. So l_h -> l.

*Step 3: a straight strip.* Fix a small b > 0, the same for all bands. Let W_h be the closed strip of width 1 - 2b with centre line a_h. It is invariant under g_h. On a bounded region that contains more than one period, the unfolded parts converge for h -> 0 to the parts of the flat strip, which tile R x [-1/2,1/2]. So for small h the strip W_h lies there in the interior of the unfolded band,
and the unfolded creases and cuts cross it from edge to edge, one after another. By invariance this holds everywhere. Fix h such that this is true for all n bands and |l_h - l| is as small as we like.

*Step 4: rounding.* Call the common sides of consecutive parts, over creases and cuts, the *folds* of M^h. Any two folds, of the same or of different bands, are disjoint, because the parts have positive sides on the edges of the strips and by Lemma 1. A fold is also disjoint from every part that does not contain it: such a part is not consecutive to at least one of
the two parts that contain the fold, because every band has at least four parts, or it belongs to another band. Let 4u > 0 be smaller than all distances between two folds and between a fold and a part that does not contain it. *Here all bands are taken together.*
Let S be a fold and let Q, Q' be the parts that meet there. The angle between them is not 0 and not pi: at a crease it is arctan(h|z_{i+1}-z_i|/p_i), because P_i and P_{i+1} lie on the same side of the crease, and at a cut it is pi minus this. In a plane orthogonal to S the two parts give two rays from a point O. Let C_1 be a smooth convex arc in the
triangle spanned by O and the points at distance 1 on the rays, which joins these two points and has contact of infinite order with the rays there. Its length is 2 - k_S with 0 < k_S < 2. Let 0 < w < u, and let C_w be C_1 scaled by w. Remove from Q and Q' all points at distance less than w from the line of S and insert the piece U_S of the cylinder over C_w
that lies over the removed strips in the direction of the bisector of the two rays. Do this at all folds of all bands with the same w. Call the resulting surfaces S_1, ..., S_n.
For small w they are embedded and pairwise disjoint. Indeed U_S lies within the distance u of S if w is small. (The lines on which Q and Q' end near S meet the line of S at positive angles, so the removed strips are contained in a neighbourhood of S whose size is proportional to w.) So two different U_S are disjoint, and U_S does not meet a part that does not contain S. The rest of Q and the rest of Q' meet U_S only
along its two straight sides and do not meet each other. Parts of different bands were disjoint before, and they only became smaller.

*Step 5: the smooth bands.* Unfold S_k. At every fold a strip of width 2w is replaced by one of width (2 - k_S)w, so all later parts are translated by k_S w orthogonally to the fold and not turned. As in Step 2 the new period isometry is again a translation (m even) or a glide reflection with an axis parallel to the x-axis (m odd), and it converges to the one of M_k^h as w -> 0. So for small w the
strip of width 1 - 4b around its axis lies in the interior of the unfolded surface and avoids the ends of the folds. The map from the unfolded surface to S_k is isometric, and it is smooth in the interior because of the contact of infinite order. The image of the strip is a smooth band B'_k of width 1 - 4b, an annulus for even m and a Moebius band for odd m. Its length is as close to l_k as we like if h and w are small. The B'_k are pairwise disjoint because the S_k are.
Scale the space by 1/(1 - 4b). All bands now have width 1, and for small b, then small h, then small w their lengths are less than l_k + eps.

*Step 6: the link.* In the plane orthogonal to a fold S use coordinates (a, c) with the c-axis along the bisector of the angle. The corner and the arc C_w are graphs of functions of a which agree outside a small interval. Moving points parallel to the c-axis, by an amount multiplied with a cut-off function of c and of the coordinate along S, gives a homeomorphism of R^3 that is isotopic to the identity, carries U_S to
the union of the two removed strips and does not move the rest of Q and Q'. For small w its support lies within the distance 2u of S. So the supports for different folds are disjoint, and none of them meets a part that does not contain S. The composition over all folds of all bands carries S_1, ..., S_n to M_1^h, ..., M_n^h.
On the surface S_k, the centre line of B'_k and the preimage of the centre polygon of M_k^h are simple closed curves in the interior. Both cross each of the disjoint segments of S_k that correspond to the folds exactly once, in the same order. Slide the crossing points along these segments, and then use that two arcs in a disc with the same end points on its boundary are isotopic. This gives an isotopy in the interior of S_k between
the two curves. It extends to an isotopy of R^3 with support in a neighbourhood of S_k that does not meet the other surfaces. Together with Step 1 this proves the lemma. []

**Proof of the theorem.** Given eps, choose t <= 1/1000 with 64t < eps/2 and apply Lemma 2 to the member t of the family with r = t/5 and with eps/6 for each band. The centre lines are the Borromean rings by Section 3. []

The same argument with `links/borromean_12.json` proves that the original construction 2 + 2 + 8 can be realised with total length less than 12.0221 + eps; there g = t = 1/1000 and r = t/5, and the functions in (a) are plus or minus a coordinate.

## 5. Remarks

- All three bands have linking number 0 between the centre line and each boundary curve (computed), so they have no half-twists. Alone, each of them could be arbitrarily short. No published lower bound applies to them.
- The two short bands occupy the layers 1, 8, 11, 18 and 3, 6, 13, 16. Both sets are symmetric under i -> 19 - i, but the stack as a whole is not.
- The stack of Section 2 is the only one of the 29 Borromean stacks over the right triangle with length 10 that can be folded with creases at exactly 90 and 45 degrees (observed, `straight.py`).

## 6. What rests on what, and how to repeat it

| Statement | Where | Kind |
|---|---|---|
| conditions of the table for all t > 0 | `family.py`, or by hand | exact integers |
| Lemma 1, Lemma 2 | this file | proof on paper, not in Lean (for the folding of Section 2a Lean proves the conclusion of Lemma 1 directly) |
| the members t = 1/1000 of both families are embedded | `verify_link.py` | exact fractions, independent of Lemma 1 |
| they are the Borromean rings; pairs are unlinks | `verify_moves.py` | exact fractions; the moves were found by `find_moves.py` |
| linking numbers 0, mu(123) = +-1 | `verify_link.py` | exact fractions, independent of the moves |
| broken links are refused | `controls.py` | 20 broken inputs, and a test that the comparison of diagrams tells a trefoil from its mirror image |

    python3 family.py
    python3 verify_link.py links/*.json
    python3 verify_moves.py links/*.json
    python3 controls.py

These four commands need only Python 3.9 or newer and take a few seconds. Facts that are used and not proved here: triangle moves are isotopies; a signed Gauss code determines a connected diagram on the sphere; two arcs in a disc with common ends on the boundary are isotopic.

Where I am least sure: the wording of Step 4 near the ends of the folds, where the edge of the unfolded surface is jagged, and the extension of the isotopies in Step 6 to the space. Both are the same as in Lemma 4 of the second article.
