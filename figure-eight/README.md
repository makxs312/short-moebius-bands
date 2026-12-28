# Folded ribbonlength of the figure-eight knot

Article [paper/paper.pdf](paper/paper.pdf) by Maksym Yaromych ([ORCID 0009-0005-3299-6695](https://orcid.org/0009-0005-3299-6695)), with the data and exact checks.

Українською: [переклад статті](docs/paper_uk.pdf) і [пояснення для тих, хто не математик](docs/explanation_uk.pdf).

Fold a strip of paper of width 1 flat so that its centre line is a figure-eight knot. How short can the strip be? [Chen, Denne, K. Patterson and T. Patterson](https://arxiv.org/abs/2510.16190) found a folding of length 8 and conjectured that nothing shorter is possible (Conjecture 12). The article gives twelve-panel foldings of length

> 4√3 (1 + s/100) for every 0 < s ≤ 1,

so the infimum is at most 4√3 ≈ 6.93 and the conjecture is false. Already s = 1 gives a length below 7.

| Knot | Panels | Infimum at most |
|---|---|---|
| 4₁, 5₂ | 12 | 4√3 ≈ 6.93 |
| 6₁, 7₂, 7₄, 9₄₆, 10₁₄₅ | 15 | 5√3 ≈ 8.66 |

We do not claim that these values are optimal. The triangular stacks are due to [Yoo](https://arxiv.org/abs/2601.10278); the article adds explicit layer orders and displacements that keep all folds disjoint. The model is the usual flat one with paper of zero thickness.

## Check it

Python 3.12 or newer (3.11 also worked), standard library only, a few seconds:

```bash
cd code
python3 -B verify.py --controls
python3 -B verify.py
python3 -B count.py
```

`verify.py` checks the seven foldings and a trefoil in exact arithmetic and replays the Reidemeister moves that identify each knot. `count.py` regenerates Table 2. See [code/README.md](code/README.md).

**What rests on what.** That the foldings exist for every s, and that the layer order extends over all folds, is Lemma 2 of the article. It is proved there, not by a program. Nothing is formalised in Lean.

## Contents

| Path | Content |
|---|---|
| `paper/` | the article; `main.tex` compiles with pdfLaTeX or Tectonic |
| `docs/` | in Ukrainian: translation of the paper (compared with the original by `check_translation.py`) and an explanation for everyone (pictures: `pictures_uk.py`) |
| `code/verify.py`, `code/diagrams.py`, `code/examples.json` | the checks and the foldings |
| `code/count.py` | enumeration of the layer orders with 9 and 12 panels |
| `code/atlas.json` | planar diagrams of the knots, copied from the Knot Atlas |

## Use of AI

The candidate came from an enumeration by Claude (Anthropic, Opus 5.6). An OpenAI assistant developed the displacements, wrote the programs and drafted the text and the figures. Claude Opus 5.6 then wrote a separate exact checker from unlabelled data before it read the article, and got the same results. No human expert has checked the work so far. If you find a mistake, please open an issue.

Licences as in the main folder: programs and data [MIT](../LICENSE); article, figures and other texts [CC BY 4.0](../LICENSE-text.md).
