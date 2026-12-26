# Short paper Moebius bands with 3, 5 and 7 half-twists

Data, exact checks, Lean proofs, figures and paper templates for the article [paper/paper.pdf](paper/paper.pdf) by Maksym Yaromych (Yaromych Discovery Lab, [ORCID 0009-0005-3299-6695](https://orcid.org/0009-0005-3299-6695)).

The article is on Hexagon: [hexagon:2612.08299](https://hexagonmath.org/2612.08299).

**Newer:** [more-twists/](more-twists/) has the second article, with shorter bands for 3 to 11 half-twists.

Українською: [переклад статті](docs/paper_uk.pdf) і [пояснення для тих, хто не математик](docs/explanation_uk.pdf).

![The strips with their fold lines, and the folded bands](figures/fig1_strips.png)

Take a strip of paper of width 1, give it *n* half-twists and join the ends. The paper may bend, but not stretch. How short can the strip be?

| Half-twists | Known before | Smooth band here | Infimum at most |
|---|---|---|---|
| 3 | 3, conjectured optimal ([Brown, Schwartz](https://arxiv.org/abs/2310.10000), Conjecture 1.2) | < 2.9256 | 2.9253 |
| 5 | 5 ([Denne, Patterson](https://arxiv.org/abs/2509.18370), Proposition 13) | < 3.691 | 3.6883 |
| 7 | 3√3 ≈ 5.196, conjectured optimal ([Denne, Patterson](https://arxiv.org/abs/2509.18370), Conjecture 14) | < 4.720 | 4.7175 |

So the first conjecture is false, and the second is false for 7 half-twists. We do not claim that these bands are the shortest.

## Check it in a minute

Python 3.9 or newer, standard library only:

```bash
python3 verify.py
```

The program first tests itself on known and on deliberately broken examples. Then it checks every folding with exact fractions: the pieces, the gaps between the layers, the number of half-twists, the unknotting of the core and the bounds for the length. With `-v` it also prints a separating direction for every pair; that output is stored in [certificates.txt](certificates.txt).

The finite part is also proved in Lean 4 (4.37.1, no Mathlib, no `sorry`, standard axioms only):

```bash
cd lean && lake build
```

**What rests on what.** The programs and Lean check the flat foldings. That a flat folding can be smoothed at an arbitrarily small cost is Lemma 3 of the article. It is proved there, not in Lean.

## Fold one yourself

Print a template at 100% on A4: [3](templates/template_3_half_twists.pdf), [5](templates/template_5_half_twists.pdf) or [7 half-twists](templates/template_7_half_twists.pdf). They use slightly longer strips with larger gaps, so that real paper has room. [viewer.html](viewer.html) shows the folding in 3D; download the file and open it in a browser, it works offline.

## Contents

| Path | Content |
|---|---|
| `verify.py`, `bands*.json`, `certificates.txt` | the checker, the foldings, the separating directions |
| `paper/` | the article; `check_tables.py` checks the numbers typed in its tables |
| `lean/` | definitions, proofs and controls in Lean 4 |
| `templates/`, `figures/`, `viewer.html` | templates (English, Ukrainian), figures, 3D viewer |
| `scripts/` | programs that draw the figures, the templates and the viewer |
| `search/` | the search program, the local descent, the path from the crisscross |
| `review/` | report and scripts of an AI referee |
| `docs/` | in Ukrainian: translation of the article, explanation for non-mathematicians, long proof, one-page summary |

`bands.json` has the foldings of Sections 4 and 5, `bands_short.json` those of Section 6, `bands_paper.json` those of the templates, `bands_original.json` the first ones that the search found, `bands_control.json` a known band with 2 half-twists. `verify.py`, `paper/check_tables.py`, `lean/make_lean.py`, `search/check_path.py` and the exact scripts of the referee need only the standard library. The other programs need `numpy`, `scipy`, `matplotlib` or `sympy`, and `search/band_search.cpp` a C++ compiler.

## Use of AI

The search programs, the checks, the Lean files, the proof, the figures and the text were produced with AI systems; the checks, the proof and the text with Claude (Anthropic, Opus 5.6). The author posed the problem and set the rules for the verification, and declares an understanding of some parts of the work. No human expert has checked it so far. If you find a mistake, please open an issue.

## Licence

Programs, Lean files and data: [MIT](LICENSE). Article, figures, templates and other texts: [CC BY 4.0](LICENSE-text.md).
