# Supplement to Folded ribbonlength of the figure-eight knot

**Maksym Yaromych**

This self-contained supplement checks the numerical examples and enumerates the two finite book models. The general family and the passage to an infimum are proved in the paper. No knot library, network connection, platform-specific path, generated build files or downloaded data are needed. The scripts use Python 3.12+ and its standard library.

## Reproduce

From this directory run

~~~sh
python3 -B verify.py --controls
python3 -B verify.py
python3 -B verify.py --json
python3 -B count.py
~~~

An exception, unresolved reduction or nonzero exit code is a failed check. On the small diagrams the enumeration typically takes seconds. It stops on an unresolved diagram after a finite search of at most 20,000 states for one input.

## What is checked

- [examples.json](examples.json) has a bottom-to-top order, an offset vector in cyclic panel order, and a sequence of signed face blocks for each knot. The trefoil is a control. The two letters of each block are consecutive visits in the directed cyclic word. Capitals indicate overpasses. Spaces between blocks within one JSON string separate edges of the same face. Each string represents one move. For the few diagrams with more than 26 crossings the alphabet continues with Ψ and Ω.
- [diagrams.py](diagrams.py) implements the support inequalities, nesting, end windows and crossing criteria of the paper, constructs the signed word, walks faces in the rotation system and matches the terminal oriented planar diagram. Each sign is the sign of the determinant of the over and under tangents in that order. For a fixed order and offsets, the rational values stored under `unit`, `q` and `gaps` correspond to s = 1. All support clearances scale linearly with s. Each normalized length q varies as 1 + s(q(1) − 1).
- [verify.py](verify.py) checks the positive cases and deliberately bad inputs. Its JSON output lists all ranks indirectly via the order, the intervals, the coefficients, the crossing names, signs, words, the checked moves, and the final matching with the reference diagram. P reflects the plane. H reverses the height order. Each changes the sign at all crossings, and H also exchanges uppercase and lowercase. Both preserve ribbonlength. The main example matches with neither operation.
- [count.py](count.py) uses three last-in-first-out stacks to generate noninterleaving orders with bottom panel zero. It reduces a projection of minimal crossing count among three page choices. A cache reuses solutions of identical signed diagrams. The reference labels are compared only via paths of valid Reidemeister moves. The anchored output is weighted by three for the stated quotient. This enumeration says nothing about an arbitrary strip with different angles.

## Reference tuples

[atlas.json](atlas.json) is a transcription of numerical planar-diagram tuples from the Knot Atlas entries for [3₁](https://katlas.org/wiki/3_1), [4₁](https://katlas.org/wiki/4_1), [5₂](https://katlas.org/wiki/5_2), [6₁](https://katlas.org/wiki/6_1), [7₂](https://katlas.org/wiki/7_2), [7₄](https://katlas.org/wiki/7_4), [9₄₆](https://katlas.org/wiki/9_46) and [10₁₄₅](https://katlas.org/wiki/10_145). The tuple order at a crossing begins with the incoming underpass and runs counterclockwise. The comparison checks both the order of visits and all signs.

## Enumeration fingerprints

The digest is SHA-256 of the concatenated anchored permutations in lexicographic order, one unsigned byte per label with no separators.

| Panels | Anchored orders | Orders modulo shifts by 3 | Digest |
| --- | ---: | ---: | --- |
| 9 | 1,486 | 4,458 | `b18c31888d7609beb1b4f050a3149b892488d2616f54e22d67f70fbcb69c46c1` |
| 12 | 93,132 | 279,396 | `6391f0cae7e79c0e6b6ee3a732461686ad9c20e92fce6a2971c1c37527d0297c` |

The archived implementation used separate determinant-based geometry checks and the Regina and SnapPy programs for comparison. The included checks are portable reductions of the same research workflow. The provenance statement in the paper applies to this code.
