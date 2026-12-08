# Figures

The book has 92 figures. Each one is stored in this folder in two formats with the same name, `chNN-short-name`, where `NN` is the chapter number:

- `chNN-short-name.svg`: the editable source, used by the HTML version of the book;
- `chNN-short-name.png`: a 300 dpi raster copy, used for PDF output or for slides and documents.

Chapters refer to figures without an extension, as in `![caption](../figures/ch07-landscape)`. Each output format chooses its file through `default-image-extension` in `_quarto.yml`: `svg` for HTML and `png` for PDF.

## Editing a figure

**By hand.** The SVGs keep all text as editable `<text>` elements; labels are not converted to outlines. You can open them in Inkscape, Adobe Illustrator or Affinity Designer, or in any text editor. If you edit an SVG by hand, export a matching PNG as well, because the PDF build uses the PNG.

Regenerating the figures overwrites hand edits. To keep an edited figure, save a copy, or rename the file and update the link in the chapter.

**From the scripts.** Every figure is produced by a short Python block in `scripts/`, which writes both the SVG and the PNG:

| Script | Contents |
|:--|:--|
| `figs_part1_2.py`, `figs_part3_4.py`, `figs_part5_6.py` | The original figures, Chapters 1–23 |
| `figs_new_topics.py` | pKa, membranes, calorimetry, network thermodynamics, oscillator, sensing |
| `figs_second_pass.py` | Additional figures for Chapters 4, 10–13 and 20 |
| `figs_revision2.py` | Duplex melting, two-substrate kinetics, Hodgkin–Huxley, and the schematic illustrations |
| `figstyle.py` | Shared style (fonts, colour-blind-safe palette), diagram helpers, Gillespie simulator |
| `insert_figures.py` | Inserts figures and captions into the chapters |
| `make_all.py` | Runs everything |

Each figure's caption and the section where it appears (`anchor`) are given in its `save(...)` call. To regenerate everything and re-insert the figures, run:

```bash
python figures/scripts/make_all.py
```

This requires Python with numpy, scipy and matplotlib. Simulations use fixed random seeds, so the figures are reproducible.

## Cross-referencing

Figures have Quarto labels `#fig-<file-name>`, for example `@fig-ch07-landscape`, so they can be cited from the text.
