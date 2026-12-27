# Stage 1: stacks of paper bands

**Corrected on 27 December 2026, during stage 3:** the first version said that there is no Borromean stack with 10 layers over the square. This was wrong, see Section 4.

Written on 27 December 2026 by Claude (Opus 5.6). Labels: **proved** (proof below or in Lean), **computed** (exhaustive, integers only), **observed** (floating point or SnapPy),
**open**. No human has checked this text yet.

## 1. Results

1. **Proved.** If any number of optimal triangular Moebius bands (length sqrt 3 each) lie in one stack over a triangle, every band is linked with at most one other band.
   Lean: `lean/Stacks.lean`, `at_most_one_partner` (statement about heights).
2. **Proved.** The whole link is then a split union of Hopf links and unknots. So such a stack is never the Borromean rings, for any number of bands.
3. **Computed and observed.** There are Borromean stacks shorter than 12: total lengths **11**, **6 sqrt 3 = 10.392...** and **10 = 2 + 2 + 6**.
4. When this text was written, B <= 10 was not proved. Stage 2 proves it for one of the stacks of length 10, see `SMOOTHING.md`. The other stacks are still candidates.

## 2. The model

A stack consists of layers at heights 0, 1, 2, ... over one polygon. Every layer joins two different sides; layers are joined by folds along the sides. Folds along the same side
must be nested or disjoint: for folds joining the layers a < b and c < d the order a < c < b < d is impossible. This is an open book: the axis meets the layers, and the folds along
one side are disjoint arcs in one page. The core of the bands is isotopic to the link formed by these arcs.

| Name | Polygon | Length of one layer | Order of the sides along a band | Layers of a closed band |
|---|---|---|---|---|
| `tri` | equilateral triangle of height 1 | 1/sqrt 3 | 0 1 2 0 1 2 ... | 3k |
| `sq` | unit square; a layer that joins adjacent sides is folded along a diagonal | 1 | any | any k >= 2 |
| `right` | right isosceles triangle with legs 1; side 1 is the hypotenuse | 1/2 | 0 1 2 1 0 1 2 1 ... | 4k |

`tri` and `sq` are the constructions of H. Yoo (arXiv:2601.10278, arXiv:2602.13973). We did not find `right` for links in the literature; for one band of length 2 it is the
twisted cylinder of Montgomery and Schwartz (arXiv:2309.14033).

## 3. The theorem on triangular bands

An optimal triangular band X has three layers x1 < x2 < x3 and three folds [x1,x2], [x2,x3], [x1,x3] along three different sides; call these sides p, q, r. Any two layers
are joined by a fold, along the side that the third layer does not use. Let D(X) be the disc bounded by X that consists of the three half-discs between the folds and the axis.
A second band Y *alternates* with X if exactly one layer of Y lies in (x1,x2), one in (x2,x3), and one outside [x1,x3].

**Lemma 1.** Let X and Y lie in one stack, and suppose that not all layers of Y lie in (x1,x3). Then no layer of Y lies in (x1,x3), or Y alternates with X.

*Proof.* A fold of Y along p has both ends in (x1,x2) or none; along q the same holds for (x2,x3), along r for (x1,x3). Let t be a layer of Y in (x1,x2); the case (x2,x3) follows by
turning the stack upside down. Call the other two layers u and v.
(i) Suppose t uses p and r. Let p join t and u, and r join t and v. Then u is in (x1,x2) and v in (x1,x3). The fold along q joins u and v; u is not in (x2,x3), so v is not either. So all
layers of Y are in (x1,x3), which was excluded.
(ii) Suppose t uses p and q. Let p join t and u. Then u is in (x1,x2) and uses p and r, which is impossible by (i).
(iii) So t uses q and r. Let r join t and v. Then v is in (x1,x3) and uses r and p, so v is not in (x1,x2) by (i), and v is in (x2,x3). The last layer u is joined to v along p and to t along q.
Since v is not in (x1,x2) and t is not in (x2,x3), u is in neither interval. So Y alternates with X. []

**Lemma 2.** If Y alternates with X, then Y crosses D(X) exactly once, and the linking number is +-1. If neither band alternates with the other, X and Y are split.

*Proof.* In the first case, by (iii), Y meets D(X) exactly in its fold from t to v along r, which lies in the half-disc of [x1,x3]. Y leaves this fold at t into the page q, where D(X) consists of the
pages p and r, and at v into the page p, where D(X) consists of q and r. The three pages have a cyclic order, so these are different sides of D(X), and Y crosses it once. In the
second case one of the two bands, say X, does not have all layers of the other one inside its span. By Lemma 1 no layer of Y is in (x1,x3), so no fold of Y enters D(X). []

So linked bands alternate. If x1 < y1 < x2 < y2 < x3 < y3, the rule for folds leaves only one possibility for the sides of Y: [y2,y3] along p, [y1,y3] along q, [y1,y2] along r.
(On p the folds [y1,y2] and [y1,y3] would cross [x1,x2]; on q the fold [y1,y2] would cross [x2,x3].) Turned upside down: if y1 < x1 < y2 < x2 < y3 < x3, then Y has [y1,y3] along p, [y1,y2] along q, [y2,y3] along r.

**Theorem A.** In a stack of n optimal triangular bands every band is linked with at most one other band.

*Proof.* Taking away bands leaves a stack, so it is enough to show that X cannot be linked with both Y and Z in a stack of three.
*Y and Z both above X* (x1 < y1 < x2 < y2 < x3 < y3, the same for Z). Let y1 < z1. Along r: [y1,y2] and [z1,z2] with y1 < z1 < x2 < y2, so z2 < y2. Along q: [y1,y3] and [z1,z3], so z3 < y3.
Along p: [z2,z3] and [y2,y3] with z2 < y2 < x3 < z3 < y3. These cross. *Both below X:* turn the stack upside down.
*Y above, Z below* (z1 < x1 < z2 < x2 < z3 < x3). Along p: [y2,y3] and [z1,z3]; since z3 < x3 < y3, we get z3 < y2. Along q: [y1,y3] and [z1,z2]; since z1 < y1 and z2 < y3, we get z2 < y1. Along r: [y1,y2] and [z2,z3]
with z2 < y1 < x2 < z3 < y2. These cross. []

**Theorem B.** The link of such a stack is a split union of Hopf links and unknots.

*Proof.* Induction on n. Choose X so that no other band has all its layers in (x1,x3), for example with the smallest x3 - x1. By Lemma 1 every other band has no layer in (x1,x3) or alternates with X, and by Theorem A at
most one alternates. If none does, D(X) is disjoint from all other bands, and X is a split unknot; remove it. If Y does, D(X) meets the other bands in one point of Y, so X is a meridian of Y. Without X
the link is a split union of Hopf links and unknots by induction. There Y is linked with no other band by Theorem A, so Y is a split unknot, and together with its meridian it is a split Hopf link. []

**Lean and computation.** Lean 4.37.1 proves Theorem A as a statement about heights: a band is a triple of integers, `Linked` means that the fold of X along side 0 interleaves with the fold of Y along side 1. If side 0 is drawn in
front of side 1 and side 2 on the other side of the axis, X passes over Y only at this crossing, so this is the condition that the linking number is +-1. Theorem B and this remark are not in Lean.
`check_four.py`, written separately from the search program, finds:

| Bands | Stacks | no linked pair | one pair | two pairs | a band with two partners |
|---|---|---|---|---|---|
| 1 | 6 | 6 | | | 0 |
| 2 | 114 | 108 | 6 | | 0 |
| 3 | 2 916 | 2 592 | 324 | 0 | 0 |
| 4 | 85 752 | 71 280 | 14 256 | 216 | 0 |

In all these stacks SnapPy simplifies the link to the split union of Theorem B (observed). `stacks.cpp` gives the same numbers.

## 4. Search for short Borromean stacks

`stacks.cpp` lists all stacks of three bands up to rotation of the axis. In integers it computes the three linking numbers and, if they vanish, Milnor's number mu(123) from two different cyclic orders. For the Borromean rings the linking
numbers are 0 and mu = +-1, so a stack without this property is excluded. The survivors go to `check_stacks.py` (independent program, SnapPy).

| Polygon | Layers | Total length | Stacks visited | mu != 0, up to symmetry | Borromean rings by SnapPy | Bands (lengths) |
|---|---|---|---|---|---|---|
| `tri` | 9, 12, 15 | up to 8.660 | 3 023 598 for 15 | 0 | none | |
| `tri` | 18 | 10.392 | 328 017 435 | 8 | **5** | (3, 6, 9) or (6, 6, 6) layers |
| `sq` | 6 to 9 | up to 9 | 132 859 for 9 | 0 | none | |
| `sq` | 10 | **10** | 2 923 522 | 1 | **1** | 2 + 2 + 6, no diagonal folds |
| `sq` | 11 | 11 | 38 089 934 | 6 | **6** | 2 + 2 + 7 or 2 + 3 + 6 |
| `right` | 12, 16 | 6, 8 | 668 097 for 16 | 0 | none | |
| `right` | 20 | **10** | 287 517 887 | 76 | **29** | 2 + 2 + 6 |

**Correction.** The first version of `stacks.cpp` assumed that at least one layer of a square stack joins adjacent sides and skipped all other square stacks. So it missed the stack with 10 layers. It was found by the search of stage 3. Now the reduction agrees with the full enumeration for 10 layers (94 570 800 stacks, the same single result). For 8 and 9 layers the
full enumeration had already been done. The lists for 11 layers and for the triangles did not change.

Within these three families the shortest Borromean stacks have total length 10 (computed, as far as the program is correct). This says nothing about other foldings. In the rejected stacks two of the bands form a
nontrivial link with linking number 0, which mu does not see; this is why the second program is needed.

## 5. Can the stacks be folded from paper?

In a stack the folds lie on the boundary of the layers between them. `realise.py` varies the directions, lengths and positions of the three strips to first order and looks for a direction in which every crease moves away from every layer
between its two ends, and in which every piece gets two positive sides on the edges of the paper. Then it builds the folding for t = 0.002 and tests it with the full geometry.

- All 29 stacks of length 10 and all 5 of length 6 sqrt 3 have a positive margin. The foldings for t = 0.002 have lengths 10.025 to 10.033 and 10.418 to 10.422, positive gaps, and SnapPy recognises the Borromean rings from their centre lines
  with the real coordinates (observed).
- Control: stacks with two crossing folds, which cannot exist, never get a positive margin.
- The six square stacks of length 11 were not tested, because they are longer.

The limit data of the `right` family are rational (directions along the axes, lengths 1/2). One of the 29 stacks can even be folded with creases at exactly 90 and 45 degrees (`straight.py`); stage 2 uses it.

## 6. How to repeat

    clang++ -O3 -march=native -std=c++17 -o /tmp/stacks stacks.cpp -lpthread
    /tmp/stacks right 20 3 7          # polygon, layers, bands, threads; about a minute
    python check_four.py
    python check_stacks.py right stacks/right_20.txt
    python check_stacks.py sq stacks/sq_10.txt
    python realise.py right stacks/right_20.txt
    lean lean/Stacks.lean

The programs need numpy, scipy and snappy. The lists found are in `stacks/`.

## 7. Where the weak points are

- The search is exhaustive only if `stacks.cpp` is correct. Evidence: its counts for one to four bands agree with `check_four.py`, mu agrees for two cyclic orders in every case, and the reduction by
  rotations was tested on counts: the representatives, weighted with the sizes of their orbits, give exactly the number of all stacks of three bands (`tri` 9, 12, 15; `right` 12, 16; `sq` 7, 8, 9 layers).
  These counts did not reveal the error in the reduction for `sq`, because the test program skipped the faulty condition. The corrected program was compared with the full enumeration at 10 layers, where there is a solution. All sizes without a solution (`sq` 6 to 9, `tri` 9, 12, 15, `right` 12, 16) were also run without the reduction.
- The step from a stack to a folding with real distances is numerical, except for the stack used in stage 2.
- Mixed stacks, tilted folds and layers of different shape were not searched. We do not claim that 10 is the shortest.
