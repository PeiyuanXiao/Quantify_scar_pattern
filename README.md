<samp>RESEARCH COMPENDIUM</samp>

<h1><b><i>Horses for courses: a question-guided framework integrating revised, new and extended measures of flake scar patterning on lithic cores</i></b></h1>

<hr />

[![Project Status: WIP](https://www.repostatus.org/badges/latest/wip.svg)](https://www.repostatus.org/#wip)

This repository is the research compendium for the following paper:

> Xiao, PY., Li, H. & Marwick, B. Horses for courses: a question-guided framework integrating revised, new and extended measures of flake scar patterning on lithic cores. Manuscript in preparation.

The compendium quantifies flake scar patterning on lithic cores: the directional indices (SPI and the fabric ratios ER and IR) revised for scar count, two new per-scar angles for centripetality and inclination (CPI and PRA), and spherical harmonic descriptors extended to scar starting positions. These are tested on synthetic gradients, random cores and experimentally knapped cores, and applied to the Sandinggai, Liang Bua and Shuidonggou 12 assemblages.

------------------------------------------------------------------------

### 📁 Contents

- [:file_folder: paper](paper): Quarto source for the manuscript ([`manuscript.qmd`](paper/manuscript.qmd)), the two supplementary documents and the bibliography. Every in-text number is read from `results/` by [`_analysis.R`](paper/_analysis.R).

- [:file_folder: data](data):

  - `raw/` — scar orientation and core metric data, peripheral outlines of the cores (`outlines/`), and the Liang Bua (Lin et al. 2024) and Shuidonggou 12 scar vectors.
  - `derived/` — pose repairs of the outlines.

- [:file_folder: R](R): shared functions (rarefied indices, random intervals, scar angles, spherical harmonic features, plotting palette).

- [:file_folder: analysis/scripts](analysis/scripts): one script per analysis unit; [`pipeline.R`](analysis/scripts/pipeline.R) runs them in order and writes every table to `results/` and every figure to `figures/` (neither is version controlled).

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
                   "compositions", "png", "knitr", "rmarkdown", "remotes"))
remotes::install_github("PeiyuanXiao/spharmlithic")
remotes::install_github("alekseyenko/WdStar")
```

**Step 4:** Run the pipeline from the project root:

```         
Rscript analysis/scripts/pipeline.R
```

**Step 5:** Render the manuscript and supplementary documents:

```         
quarto render paper/manuscript.qmd --to docx
quarto render paper/supplementary_1.qmd --to docx
quarto render paper/supplementary_2.qmd --to docx
```
