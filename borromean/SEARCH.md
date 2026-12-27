# Stage 3: search for total lengths below 10

Written on 27 December 2026 by Claude (Opus 5.6). Everything in Sections 1 to 3 is **observed** (floating point, SnapPy) unless it says otherwise. A search that finds nothing proves nothing.

## 1. Result

**No folding shorter than 10 was found.** Very different starting points lead to the same limit 10 = 2 + 2 + 6. We do not claim that 10 is the infimum.

A by-product is a much simpler folding of total length 10 + 28t, with only ten creases, all orthogonal to the strips. It is checked exactly (`SMOOTHING.md`, Section 2a).

| Moebius bands among the three | shortest found | lengths | pieces | limit |
|---|---|---|---|---|
| 0 | 10.0056 | 2.001 + 2.001 + 6.004 | 2, 2, 6 | 10 (proved upper bound) |
| 1 | 10.5756 | 2.002 + 2.996 + 5.578 | 4, 6, 13 | unknown; it still fell slowly when pleats were added (10.684, 10.640, 10.596, 10.579, 10.576) |
| 2 | 10.4000 | 1.734 + 3.467 + 5.199 | 3, 6, 9 | 6 sqrt 3 = 10.392, a triangle stack of stage 1 |
| 3 | 11.0382 | 3.013 + 3.014 + 5.011 | 5, 7, 11 | perhaps 11 |

Also found: three two-sided bands of equal length, 3.467 each, with 4, 4 and 8 pieces; the limit seems to be 3 * 2 sqrt 3 = 10.392. One folding of this kind needs only 4 + 4 + 4 creases (10.426 in the search).

The data are in `search/best.jsonl`. `search/check_best.py` computes lengths, gaps and the link again with other code: all gaps are about 1.8e-4, and SnapPy sees the Borromean rings in three projections.

## 2. What was done

1. **The stacks of stage 1.** All 34 Borromean stacks of the right and of the equilateral triangle are critical to first order: with the order of the layers fixed, no small change of directions, lengths and positions shortens them (linear program at the stack itself, optimum 0 up to 1e-9). `search/from_stacks.py`.
2. **Annealing** over the shapes of three closed polygons and one common order of all layers, `search/anneal.cpp`, `search/scan.py`. Steps that change the linking numbers or mu(123) = +-1 are refused. 3429 runs with 10 to 18 creases in most distributions over the three bands (for 14 or more creases at most 9 or 10 in one band); 425 of them ended
   in a folding with positive gaps that SnapPy accepts. (A first scan is not counted, see Section 3.)
3. **Jumps between local minima**, `search/hop_link.py`: perturb, exchange layers, insert small pleats, remove creases, then shorten again (`search/squeeze_link.py`). Up to 30 pieces, about 12 000 attempted jumps, separately for 0, 1, 2 and 3 Moebius bands.

The known values served as a test: the annealing found the square stack 2 + 3 + 6 = 11 of stage 1 without help, and the length 10 from many different distributions of creases.

What was not searched: foldings whose layers have no common order (like the flaps of a box), foldings with more than 30 pieces, smooth bands that are not close to flat foldings.

## 3. Mistakes on the way

- **An error in stage 1 was found.** The symmetry reduction in `stacks.cpp` skipped all square stacks without diagonal folds, and `STACKS.md` said that there is no Borromean square stack with 10 layers. There is exactly one, 2 + 2 + 6. The program and the text are corrected; the corrected reduction agrees with the full enumeration of all
  94 570 800 stacks with 10 layers. The triangle stacks are not affected, because there every stack contains the pair of sides from which the reduction starts.
- The first version of the annealing reported a length of 8 = 2 + 2 + 4, and SnapPy confirmed the Borromean rings. The folding does not exist: the creases of two bands lay exactly on each other, and the smallest gap was -3e-8. Now every crease must keep a distance of 0.004 during the search and at least 1e-4 at the end.
- The first descent program let the gaps shrink by one half in every step, so good foldings were thrown away. The first scan (9 to 14 creases) is therefore not used in the counts above.

## 4. Why 10 may be hard to beat with straight strips

This is an explanation, not a proof. In the square folding C has to run through the rings as b^-1 a b a^-1. If all strips are straight and lie over one square, every passage of C through a ring of width 1 costs length 1, and passages through a given ring in opposite directions run in opposite directions across the square. So between a and b, and between a^-1 and b^-1, C has to
come back outside the rings, which costs 1 each time. That gives 4 + 2 = 6, and each ring needs 2 to go around a strip of width 1.
