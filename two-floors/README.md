# Bridge number bounds ribbonlength from above

Article [paper/paper.pdf](paper/paper.pdf) by Maksym Yaromych (Yaromych Discovery Lab, [ORCID 0009-0005-3299-6695](https://orcid.org/0009-0005-3299-6695)), with programs that check examples exactly.

Українською: [переклад статті](docs/paper_uk.pdf) і [пояснення для тих, хто не математик](docs/explanation_uk.pdf).

How much paper is enough to tie a given knot? Fold a strip of paper of width 1 flat so that its centre line is a knot or link *L*. The article proves that a total length of

> 2√3 · b(L) + ε

is enough for every ε > 0, where b(L) is the bridge number. The same holds for smooth paper bands. With the lower bound (b − m)/4.4 of the [fourth article](../ribbonlength/) (m is the number of components), the ribbonlength of a nontrivial knot is the bridge number up to a constant factor.

| Links | Known before | Here |
|---|---|---|
| all two-bridge knots | 2c ([Yoo](https://arxiv.org/abs/2602.13973)), grows with the crossing number c | 4√3 < 6.93 |
| (2, q) torus knots | [13.86](https://arxiv.org/abs/2509.18370) | 4√3 |
| twist knots | [17.59](https://arxiv.org/abs/2509.18370) | 4√3 |
| pretzel links with n strands | [(18n + 1)/√3](https://arxiv.org/abs/2512.12830) | 2√3 n |
| torus links T(p, q), p ≥ q | [2p](https://arxiv.org/abs/2010.04188) | 2√3 q |
| non-split links with c ≥ 13 | [2c](https://arxiv.org/abs/2602.13973) | √3 c + 2√3 |

**Idea.** A link with b bridges consists of b disjoint arcs in one plane, b disjoint arcs in a parallel plane, and 2b segments between them. Build walls over the first arcs on floor 1 and over the other arcs on floor 2. Walls cost almost no paper, because they can be compressed. A step from floor to floor raises the strip by its own width and costs √3: the right triangle with the sides 1 and √3 has the hypotenuse 2.

We do not claim that 2√3 is the best constant. For the trefoil 3√3 is known, and the Hopf link has 2√3.

## Check it

Python 3.9 or newer, standard library only, about half a minute on ten cores:

```bash
cd code && python3 -B run_all.py
```

It writes [code/results.txt](code/results.txt): 16 links with two and three bridges, 292 two-bridge knots and 400 random plats with a coarse step, and the damaged ribbons that must be rejected. The step from floor to floor (Lemma 6, for a fixed fan) is also proved in Lean 4.37.1 (no Mathlib, no `sorry`, standard axioms only), a few seconds:

```bash
cd lean && lake build
```

Optional, with the package `snappy`: `python3 -B snappy_check.py` writes [code/snappy_results.txt](code/snappy_results.txt).

**What rests on what.** The theorem is proved in the article; no step of the proof uses a computer. The programs check examples of the construction in exact fractions: the folds, the order of the layers, the closing of the strips. They compare the knot with a second description by polynomials, which do not determine a knot in general. SnapPy is not exact. Lean covers Lemma 6 for a fixed fan and nothing else, see [lean/README.md](lean/README.md). The lower bound is quoted from the fourth article, which no human expert has checked either.

## Contents

| Path | Content |
|---|---|
| `paper/` | the article, `draw.py` (draws the two figures), `build.sh` (needs `tectonic`) |
| `docs/` | in Ukrainian: translation of the paper (compared with the original by `check_translation.py`) and an explanation for everyone |
| `lean/` | Lemma 6 for a fixed fan in Lean 4 |
| `code/verify.py` | the checker; it does not know how a ribbon was built |
| `code/build.py` | builds a ribbon on two floors from a bridge presentation |
| `code/run_all.py`, `code/results.txt` | examples, families and controls |
| `code/lemma_check.py` | the step exactly as in Lemma 6, a floating point test |
| `code/snappy_check.py`, `code/snappy_results.txt` | comparison with SnapPy |
| `NOVELTY.md` | literature search: what was read and what was not |
| `review/REFEREE.md` | findings of a separate AI referee and what was done about them |

## Use of AI

The idea of the two floors and a first floating point test came from a conversation of the author with Claude (Anthropic). A second session of Claude (Opus 5.6) was asked to look for errors as if the proof were someone else's; it wrote the proof, the programs, the figures and the text in their present form. A separate instance, which saw only the text and ten of the cited papers, acted as a referee and found eight minor points. All of them are the same model, so these are not independent checks. No human expert has checked the work so far. If you find a mistake, please open an issue.

Licences as in the main folder: programs and data [MIT](../LICENSE); article, figures and other texts [CC BY 4.0](../LICENSE-text.md).
