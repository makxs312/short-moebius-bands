# Short paper bands with 3 to 11 half-twists

Data, exact checks, Lean proofs and figures for the second article, [paper.pdf](paper.pdf), by Maksym Yaromych (Yaromych Discovery Lab, [ORCID 0009-0005-3299-6695](https://orcid.org/0009-0005-3299-6695)). The first article is [hexagon:2612.08299](https://hexagonmath.org/2612.08299); its material is in the main folder of this repository.

Українською: [переклад статті](docs/paper_uk.pdf), [пояснення для тих, хто не математик](docs/explanation_uk.pdf) і [аркуш A4, щоб скласти стрічку на 8 півобертів](docs/shablon_8_pivobertiv.pdf).

![The nine foldings from above](figures/fig1_all.png)

| Half-twists | Known before | First article | Now |
|---|---|---|---|
| 3 | 3 | 2.9253 | 2.8219 |
| 4 | 4 | | 3.0049 |
| 5 | 5 | 3.6883 | 3.4343 |
| 6 | 4 | | 3.3375 |
| 7 | 3√3 ≈ 5.1962 | 4.7175 | 4.1484 |
| 8 | 5.38 | | **4** |
| 9 | 3√3 | | 5.0531 |
| 10 | 5.38 | | **2+2√2** ≈ 4.8285 |
| 11 | 3√3 | | 5.1860 |

The numbers are upper bounds for the infimal ratio of length to width. We do not claim that they are sharp. The band with 8 half-twists folds into a square, closed like the flaps of a cardboard box:

![Eight half-twists](figures/fig3_eight.png)

## Check it

Python 3.9 or newer, standard library only:

```bash
python3 verify_bands.py
```

checks the nine bands of `polybands.json` in exact fractions: the strip, a separating plane for every pair of parts, the linking numbers, the unknotted core, the length. It first rejects four broken bands. About ten seconds.

```bash
python3 families.py
```

proves the limits 4 and 2+2√2 with exact power series over Q(√2). About a minute. `eight_family_sturm.py` (needs SymPy) checks the family for 8 half-twists on the whole interval 0 < t ≤ 1/200.

```bash
cd lean && lake build
```

checks the nine bands in Lean 4 (4.37.1, no Mathlib, no `sorry`, standard axioms only); see [lean/README.md](lean/README.md) for what is and what is not proved there.

**What rests on what.** Programs and Lean check polygonal bands in space. That such a band can be smoothed at an arbitrarily small cost in length is Lemma 4 of the article. It is proved there, not in Lean.

## Contents

| Path | Content |
|---|---|
| `verify_bands.py`, `polybands.json` | the checker and the exact data of the nine bands; the format is described at the top of the program |
| `families.py`, `eight_family_sturm.py` | the two limit families |
| `lean/` | definitions, proofs and controls in Lean 4 |
| `paper.tex`, `tables/`, `make_tables.py`, `draw.py`, `figures/` | the article; tables and figures are generated from the data |
| `review/` | report and scripts of an AI referee |
| `search/` | the main search programs as they were used (comments partly in Ukrainian); nothing in the proofs depends on them |
| `docs/` | in Ukrainian: translation, explanation for non-mathematicians, a template to fold |

## Use of AI

The search programs, the checks, the Lean files, the proofs, the figures and the text were produced with Claude (Anthropic), all of them with Opus 5.6 except the first version of the search program, which is older. The author posed the problem and set the rules for the verification, and declares an understanding of some parts of the work. No human expert has checked it so far. If you find a mistake, please open an issue.

Licences as in the main folder: programs, Lean files and data [MIT](../LICENSE); article, figures and other texts [CC BY 4.0](../LICENSE-text.md).
