<samp>RESEARCH COMPENDIUM</samp>

<h1><b><i>Horses for courses: a question-guided framework integrating revised and extended measures of flake scar patterning on cores</i></b></h1>

<hr />

[![Project Status: WIP](https://www.repostatus.org/badges/latest/wip.svg)](https://www.repostatus.org/#wip)

This repository is the research compendium for the following paper:

> Xiao, PY., Li, H. & Marwick, B. Horses for courses: a question-guided framework integrating revised and extended measures of flake scar patterning on cores (In preparation).

The compendium quantifies flake scar patterning on cores: the directional indices (SPI and the fabric ratios ER and IR) revised for scar count, two new per-scar angles for centripetality and inclination (CPI and PRA), and spherical harmonic descriptors extended to scar positions. These are tested on synthetic gradients, random cores and experimentally knapped cores, and applied to the Sandinggai and Liang Bua.

------------------------------------------------------------------------

### 📁 Contents

- [:file_folder: paper](paper): Quarto source for the manuscript ([`manuscript.qmd`](paper/manuscript.qmd)), supplementary documents and the bibliography. Every in-text number is read from `results/` by [`_analysis.R`](paper/_analysis.R).

- [:file_folder: data](data):

  - `raw/` — scar orientation and core metric data, curve outlines of the cores' peripheries (`outlines/`), and the Liang Bua (Lin et al. 2024) and Shuidonggou 12 scar vectors (Cao et al. 2025).
  - `derived/`

- [:file_folder: R](R): shared functions (rarefied indices, random intervals, scar angles, spherical harmonic features).

- [:file_folder: analysis/scripts](analysis/scripts): one script per analysis unit; [`pipeline.R`](analysis/scripts/pipeline.R) runs them in order and writes every table to `results/` and every figure to `figures/`.

- [:file_folder: templates](templates): the Word reference document, the citation style (CSL) and Lua filters.

------------------------------------------------------------------------

### 🚀 How to Reproduce the Analysis

**Step 1:** Install [R](https://cran.r-project.org/) and [Quarto](https://quarto.org/).

**Step 2:** Clone the repository:

```         
git clone https://github.com/PeiyuanXiao/Core_reduction_framework.git
```

**Step 3:** Install the R packages:

``` r
install.packages(c("here", "dplyr", "tidyr", "tibble", "readr", "readxl",
                   "ggplot2", "patchwork", "scales", "ragg", "ggtext",
                   "compositions", "png", "knitr", "rmarkdown", "remotes",
                   "targets", "tarchetypes", "quarto"))
remotes::install_github("PeiyuanXiao/spharmlithic")
remotes::install_github("alekseyenko/WdStar")
```

**Step 4:** Run the `{targets}` pipeline from the project root (runs all analysis units, generates figures, and renders `paper/manuscript.docx`):

``` r
targets::tar_make()
```

Or from the command line:

```         
Rscript -e "targets::tar_make()"
```

**Step 5:** Render the supplementary documents (if needed separately):

```         
quarto render paper/supplementary_1.qmd --to docx
quarto render paper/supplementary_2.qmd --to docx
```
