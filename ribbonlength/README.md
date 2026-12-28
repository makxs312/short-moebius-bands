# Bridge number bounds ribbonlength from below

Programs and notes for the article [paper/paper.pdf](paper/paper.pdf) by Maksym Yaromych (Yaromych Discovery Lab, [ORCID 0009-0005-3299-6695](https://orcid.org/0009-0005-3299-6695)).

Українською: [переклад статті](docs/paper_uk.pdf) і [пояснення для тих, хто не математик](docs/explanation_uk.pdf).

How much paper is needed to tie a given knot? A strip of paper of width 1 and length *L* is closed to a band whose centre line is a knot *K*. The article proves

> b(K) ≤ 4.4 L + 1,

where b(K) is the bridge number, for smooth paper bands and for ribbons folded flat. So the folded ribbonlength is at least (b(K) − 1)/4.4.

- **Torus knots T(q+1, q):** the ribbonlength grows like the square root of the crossing number. This answers Open Question 30 of [Denne and Patterson](https://arxiv.org/abs/2509.18370).
- **Sums of n trefoils:** it grows linearly in the crossing number, so the known linear upper bound has the right order.
- **Pretzel links with n strands** (at least two half-twists in each): lower and upper bounds, for knots both linear in n.

The constant 4.4 is not optimal, and nothing follows for knots with bridge number 2.

## Check it

Python 3.9 or newer, standard library only, about a minute on ten cores:

```bash
python3 code/run_all.py
```

It writes [code/results.txt](code/results.txt). Every run is determined by its seed.

The main lemma for piecewise linear data is also proved in Lean 4.37.1 (no Mathlib, no `sorry`, standard axioms only), a few seconds:

```bash
cd lean && lake build
```

**What rests on what.** The theorem is proved in the article; no step of the proof uses a computer. The programs are tests; only `tube_lemma.py` and `constants.py` use exact arithmetic. Lean covers Lemma 5 for piecewise linear data and nothing else, see [lean/README.md](lean/README.md).

## Contents

| Path | Content |
|---|---|
| `paper/` | the article, the program that draws the figure, `build.sh` (needs `tectonic`, for the paper alternatively pdfLaTeX) |
| `docs/` | in Ukrainian: translation of the paper (compared with the original by `check_translation.py`) and an explanation for everyone (pictures: `pictures_uk.py`) |
| `lean/` | Lemma 5 for piecewise linear data in Lean 4 |
| `code/tube_lemma.py` | the main lemma (Lemma 5) in integer arithmetic, with every estimate of the proof tested separately |
| `code/constants.py`, `code/strip_geometry.py`, `code/convergence_check.py` | the constants of Section 3 and a test on random developable strips |
| `code/folded.py`, `code/folded_test.py`, `code/knotinv.py` | folded ribbons, their lift to space, the curves of the proof, knot invariants, and controls that must fail |
| `code/search_constant.py`, `code/search_constant.out` | search for the best constant in Lemma 5 (about five minutes with the argument 25); an observation only |
| `NOVELTY.md` | literature search: what was read and what was not |
| `review/REPORT.md` | how the first version of the proof was checked and what was changed |
| `review/REFEREE.md` | findings of a separate AI referee and what was done about them |

## Use of AI

The proofs, the programs, the Lean file, the figure and the text were produced with Claude (Anthropic, Opus 5.6). The author directed the work, set the rules for the verification and takes responsibility for the paper, and has checked and understood only the question and the conclusions. No human expert has checked it so far. If you find a mistake, please open an issue.

Licences as in the main folder: programs and data [MIT](../LICENSE); article, figure and other texts [CC BY 4.0](../LICENSE-text.md).
