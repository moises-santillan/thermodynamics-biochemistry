# Thermodynamics, Statistical Physics and Stochastic Processes for Biochemistry

*Foundations for graduate students.* **Preprint, version 0.1.**

Moisés Santillán · [ORCID 0000-0001-8605-7451](https://orcid.org/0000-0001-8605-7451) · Cinvestav, Unidad Monterrey

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24986687.svg)](https://doi.org/10.5281/zenodo.24986687)


**Read online:** <https://moises-santillan.github.io/thermodynamics-biochemistry/>

A graduate textbook that develops thermodynamics, statistical physics, irreversible thermodynamics, stochastic processes and stochastic thermodynamics as foundations for biochemistry. Each biochemical system is analysed from four viewpoints: equilibrium thermodynamics, deterministic kinetics, the chemical master equation and the free-energy landscape. The systems include binding, enzymes, gene expression, ion channels, membranes and molecular motors.

This is a preprint and will change. Corrections and comments are welcome as [issues](https://github.com/moises-santillan/thermodynamics-biochemistry/issues).

## Contents

| Part | Chapters |
|:--|:--|
| I. Equilibrium thermodynamics | 1–3 |
| II. Statistical physics | 4–7 |
| III. Thermodynamics of chemical and biochemical processes | 8–11 |
| IV. Kinetics and irreversible thermodynamics | 12–14 |
| V. Stochastic processes and thermodynamics | 15–19 |
| VI. Applications to biochemistry | 20–23 |
| Appendices | A. units and conventions · B. mathematical tools · C. symbols · D. hints to exercises · E. course plans |

Each chapter has:

- learning objectives;
- a worked numerical example;
- a summary;
- annotated further reading;
- exercises;
- computational exercises.

## Repository layout

| Path | Contents |
|:--|:--|
| `index.qmd`, `chapters/`, `appendices/` | Book text (Quarto Markdown) |
| `references.bib` | Bibliography |
| `figures/` | Figures as editable SVG and as 300 dpi PNG; `figures/scripts/` regenerates them (see `figures/README.md`) |
| `apparatus/` | Scripts that insert learning objectives, further reading, worked examples and computational exercises into the chapters |
| `computational/` | Reference solutions to the computational exercises marked [S] |
| `_quarto.yml` | Book configuration |
| `.github/workflows/publish.yml` | Publishes the HTML book to GitHub Pages on every push to `main` |
| `CITATION.cff`, `.zenodo.json` | Citation metadata for GitHub and Zenodo |

## Building

```bash
quarto preview            # live preview while editing
quarto render --to html   # HTML into _book/
```

Chapters reference figures without a file extension: HTML uses the SVGs, and a PDF build would use the PNGs. To regenerate all figures (requires Python with numpy, scipy and matplotlib):

```bash
python figures/scripts/make_all.py
```

## How to cite

Santillán, M. (2026). *Thermodynamics, Statistical Physics and Stochastic Processes for Biochemistry: Foundations for Graduate Students* (preprint, version 0.1). <https://moises-santillan.github.io/thermodynamics-biochemistry/>

GitHub's "Cite this repository" button, which reads `CITATION.cff`, gives the same reference in BibTeX and APA formats.

## Licence

Text and figures: [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). Code: MIT. See [LICENSE.md](LICENSE.md).
//creativecommons.org/licenses/by-nc-sa/4.0/). Code: MIT. See [LICENSE.md](LICENSE.md).
rg/licenses/by-nc-sa/4.0/). Code: MIT. See [LICENSE.md](LICENSE.md).
