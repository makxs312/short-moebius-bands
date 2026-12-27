# Borromean rings from three paper bands

Data, exact checks, Lean proofs and figures for the article [paper/paper.pdf](paper/paper.pdf) by Maksym Yaromych (Yaromych Discovery Lab, [ORCID 0009-0005-3299-6695](https://orcid.org/0009-0005-3299-6695)). It continues [more-twists/](../more-twists/).

Українською: [переклад статті](docs/paper_uk.pdf), [пояснення для тих, хто не математик](docs/explanation_uk.pdf) і [аркуш A4, щоб скласти модель](docs/shablon_A4.pdf).

![The folding from two sides](paper/figures/fig1_sections.png)

Three strips of paper of width 1 are closed to bands that form the Borromean rings. How short can they be in total?

- **Upper bound:** every total length greater than 10 is possible, with bands of lengths close to 2, 2 and 6. The known general bound gives 12.
- **Lower bound:** three two-sided bands need at least 3.
- **Triangular Moebius bands** stacked over one triangle never form the Borromean rings, for any number of bands.

We do not claim that 10 is the shortest.

## Check it

Python 3.9 or newer, standard library only, a few seconds:

```bash
python3 family.py
python3 verify_link.py links/borromean_10_square.json links/borromean_10.json links/borromean_12.json
python3 verify_moves.py links/borromean_10_square.json links/borromean_10.json links/borromean_12.json
python3 controls.py
```

Lean 4.37.1, no Mathlib, no `sorry`, standard axioms only, half a minute:

```bash
cd lean && lake build
```

**What rests on what.** Programs and Lean check polygonal bands and their link. The smoothing lemma and the lower bound are proved in the article, not in Lean. See [lean/README.md](lean/README.md).

## Contents

| Path | Content |
|---|---|
| `paper/` | the article and the program that draws its figures |
| `docs/` | in Ukrainian: translation of the paper (compared with the original by `check_translation.py`) and an explanation for everyone (pictures: `pictures_uk.py`); templates to fold in English and Ukrainian (`template.py`) |
| `links/` | polygonal bands with exact coordinates and triangle moves: 10 + 28t (`borromean_10_square`, the one of the article), a second folding 10 + 64t, the first construction 12 + 22t |
| `family.py`, `verify_link.py`, `verify_moves.py`, `controls.py` | the exact checks |
| `lean/` | the same in Lean 4 |
| `NOVELTY.md`, `STACKS.md`, `SMOOTHING.md`, `SEARCH.md`, `LOWER_BOUND.md` | working notes: literature, stacks, proofs, search, lower bound |
| `stacks.cpp`, `stacks/`, `check_stacks.py`, `check_four.py`, `realise.py`, `straight.py`, `search/` | search programs and what they found; no proof depends on them except the computer-assisted Proposition on stacks |
| `make_links.py`, `find_moves.py`, `prune_moves.py`, `novelty_check.py`, `borromeo_start.py` | generators and helpers; need `numpy`, `scipy`, `snappy` |
| `REVIEW_REQUEST.md`, `review/REPORT.md` | what a referee should look at; draft report of an AI referee |

## Use of AI

The programs, the checks, the Lean files, the proofs, the figures and the text were produced with Claude (Anthropic, Opus 5.6). The first construction of length 12 and `borromeo_start.py`, from which the work started, were also made with the help of AI. The author posed the question and set the rules for the verification, and has checked and understood only the question and the conclusions. No human expert has checked it so far. If you find a mistake, please open an issue.

Licences as in the main folder: programs, Lean files and data [MIT](../LICENSE); article, figures and other texts [CC BY 4.0](../LICENSE-text.md).
