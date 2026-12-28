# How the first proof was checked

The first proof covered smooth bands, with the constant 10. It was written by Claude (Opus 5.6) in a conversation with the author on 27 December 2026. A second session of the same model was asked to refute it. This is its report, shortened. It is **not an independent review**: the same model may repeat its own mistakes.

## Verdict

No false statement was found. Five places were incomplete. All could be closed without changing the constants. Numbers refer to the article.

| Place | What was missing | How it was closed |
|---|---|---|
| Bends (Section 3) | "The bends are disjoint" is true only in the interior; two bends may share a point on an edge | only interior points are used |
| Averages (Section 4) | measurability of the number of turns | the lazy curve depends continuously on the data (remark after Lemma 5) |
| Zeros of f + H (Proposition 8) | why the curve can pass a horizontal bend without new turns | keep the position on the bends constant on both sides and slide along the horizontal bend; there is room because r < r_1 |
| Horizontal arcs (Lemma 9) | the bridge number counts strict maxima | insert a thin slab of space; a first repair of this point by the reviewer was itself incomplete |
| Choice of the direction (Section 4) | exceptional directions | they form a null set |

## What was added

- Part (b) of Theorem 1. The first proof said nothing about folded ribbons. The lemma in [../../borromean/SMOOTHING.md](../../borromean/SMOOTHING.md) is not enough, because it needs a constant height for every layer. The article uses a direction parallel to the paper and an explicit lift instead.
- The constant 4.4 instead of 10: the base point in the middle of each piece, and a better length of the pieces.

## Mistakes found on the way

- The first comparison of two programs for Lemma 5 disagreed at single points. These were breakpoints, a null set; the test now avoids them.
- The first end-to-end test reported a change of the knot type. The cause was a polygon that was too coarse near the folds; the polygons are now exact.
- The first test of the lift accepted inadmissible layer orders. A control found this, and the test was corrected.
