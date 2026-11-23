# Licences

This is a research compendium. Its code, its text and figures, and the data
it produces are released under different licences, as is usual for
compendia of this kind.

| Content | Licence |
|---|---|
| Code | [MIT](https://opensource.org/licenses/MIT) |
| Text and figures | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| Data produced by this project | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |

Copyright 2026 Pei-Yuan Xiao, Hao Li and Ben Marwick.

The input data from earlier studies, and a few files under `templates/`,
come from elsewhere and keep their own licences. They are listed in the last
two sections.

------------------------------------------------------------------------

## Code: MIT

Covers every `.R` file (`R/`, `analysis/scripts/`, `paper/_analysis.R` and
`paper/_packages.R`), the pipeline definition `_targets.R` with
`_targets.yaml`, the code chunks of `paper/manuscript.qmd` and
`paper/supplementary_1.qmd`, `Dockerfile`, `.binder/Dockerfile`,
`.dockerignore`, the GitHub Actions workflow
`.github/workflows/render-manuscript.yaml`, the package declarations
`DESCRIPTION` and `renv.lock`, and the compendium's own files under
`templates/`: `si-section-numbering.lua`, `supplement-numbering.lua` and
`template.docx` [CHECK: confirm that `template.docx` was made for this
project and is not a copy of a reference document from elsewhere].

Copyright (c) 2026 Pei-Yuan Xiao and Ben Marwick

Permission is hereby granted, free of charge, to any person obtaining a copy of
this software and associated documentation files (the "Software"), to deal in
the Software without restriction, including without limitation the rights to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, and to permit persons to whom the Software is furnished to do
so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

------------------------------------------------------------------------

## Text and figures: CC BY 4.0

Covers the prose of the manuscript and the supplementary material
(`paper/manuscript.qmd`, `paper/supplementary_1.qmd` and the documents
rendered from them, such as `paper/manuscript.docx`), every figure in
`figures/` with its assets and sources (`figures/figure_assets/`,
`figures/sources/`, `figures/sensitivity/`), `README.md` and
`data/README.md`.

[CHECK: confirm that the drawn figures `figures/fig_practical_workflow.png`,
`figures/fig_scar_pattern_indices.png`, `figures/fig_spharm_workflow.png`,
the schematic assets in `figures/figure_assets/` and the drawings in
`figures/sources/` were all made for this project, and that none of them
reproduces a published figure under another licence.]

You are free to share and adapt this material for any purpose, including
commercially, provided you give appropriate credit, link to the licence, and
indicate if changes were made. The full licence is at
<https://creativecommons.org/licenses/by/4.0/legalcode>. Credit is given by
citing the paper:

> Xiao, P.-Y., Li, H., & Marwick, B. (2026). Counting what counts: Measuring
> centripetality and controlling for scar count in core scar pattern
> analysis. Manuscript submitted to *Journal of Archaeological Science*.

------------------------------------------------------------------------

## Data produced by this project: CC BY 4.0

Covers the data that this project created:

- `data/raw/outlines.csv`, the peripheral outlines of the cores, traced for
  this study;
- everything in `results/`, the tables written by the analysis code.

The terms are those of CC BY 4.0, given in the previous section, and credit
is given by citing the same paper.

------------------------------------------------------------------------

## Input data from earlier studies

These data are redistributed here so that the analysis runs from the
repository alone. They are **not** covered by the licences above and keep
the licences of the sources they were taken from. Please cite the original
publications as well as the data sources when you reuse them.

| Data | Recorded by | Taken from | Licence |
|---|---|---|---|
| `data/raw/Scar_orientation_data.xlsx`, sheets `Ideal_model` (idealised virtual cores) and `Exp_model` (experimentally knapped cores) | Lin et al. (2024), *Journal of Archaeological Science* 167, 105998 | the research compendium of Xiao and Marwick (2026), OSF, <https://doi.org/10.17605/OSF.IO/D82C5> | CC BY 4.0, the licence of that compendium |
| `data/raw/Scar_orientation_data.xlsx`, sheet `Archeaogical_model` (Sandinggai cores), and `data/raw/SDG_core_metric.xlsx` | Xiao et al. (2027), *Journal of Archaeological Method and Theory*; core types after Li et al. (2022) | the same compendium, <https://doi.org/10.17605/OSF.IO/D82C5> | CC BY 4.0, the licence of that compendium |
| `data/raw/Liang Bua core vectors/` (scar vectors and core data of the Liang Bua cores) | Lin et al. (2024) | Lin (2024), Zenodo, <https://doi.org/10.5281/zenodo.10906321> | CC BY 4.0 [CHECK: the Zenodo record could not be reached to confirm this] |

`data/README.md` gives the full references and describes every file.

------------------------------------------------------------------------

## Third-party files under `templates/`

These are redistributed for convenience and are **not** covered by the
licences above:

| File | Origin | Licence |
|---|---|---|
| `templates/author-info-blocks.lua` | Albert Krewinkel | ISC licence, in the file header |
| `templates/pagebreak.lua` | Benct Philip Jonsson, Albert Krewinkel | ISC licence, in the file header |
| `templates/scholarly-metadata.lua` | Albert Krewinkel, Robert Winkler | ISC licence, in the file header |
| `templates/elsevier-harvard.csl` | Citation Style Language project (David Kaplan and others) | [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/), in the file |
