<samp>RESEARCH COMPENDIUM</samp>

<h1><b><i>Measuring what matters: Centripetal flaking geometry and scar-count control in core scar pattern analysis</i></b></h1>

[![Project Status: Active](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active) [![Licences: MIT + CC BY 4.0](https://img.shields.io/badge/Licences-MIT%20%2B%20CC--BY--4.0-lightgrey.svg)](LICENSE.md) [![R 4.6.1](https://img.shields.io/badge/R-4.6.1-blue.svg)](https://www.r-project.org/) [![Render manuscript](https://github.com/PeiyuanXiao/Quantify_scar_pattern/actions/workflows/render-manuscript.yaml/badge.svg)](https://github.com/PeiyuanXiao/Quantify_scar_pattern/actions/workflows/render-manuscript.yaml) [![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/PeiyuanXiao/Quantify_scar_pattern/main?urlpath=rstudio) <!-- Compendium DOI badge, to add after the Zenodo release:
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXXX)
-->

<hr />

### 📄 The Paper

This repository contains the data and code for our paper:

> **Xiao, P.-Y., Li, H., & Marwick, B. (submitted). Measuring what matters: Centripetal flaking geometry and scar-count control in core scar pattern analysis.**

The manuscript and the supplementary material are written in Quarto and are in [`paper/`](paper). Every number they report is read from [`results/`](results) by [`paper/_analysis.R`](paper/_analysis.R).

------------------------------------------------------------------------

### 👥 Authors and Affiliations

**Pei-Yuan Xiao**<sup>a,b,c</sup>[<img src="https://info.orcid.org/wp-content/uploads/2019/11/orcid_16x16.png" alt="ORCID iD" width="16" height="16"/>](https://orcid.org/0009-0000-9733-5875)✉, **Hao Li**<sup>a,d</sup>[<img src="https://info.orcid.org/wp-content/uploads/2019/11/orcid_16x16.png" alt="ORCID iD" width="16" height="16"/>](https://orcid.org/0009-0008-1504-9401)✉, **Ben Marwick**<sup>c</sup>[<img src="https://info.orcid.org/wp-content/uploads/2019/11/orcid_16x16.png" alt="ORCID iD" width="16" height="16"/>](https://orcid.org/0000-0001-7879-4531)✉

- <sup>a</sup> *Alpine Paleoecology and Human Adaptation Group (ALPHA Group), State Key Laboratory of Tibetan Plateau Earth System, Environment and Resources, Institute of Tibetan Plateau Research, Chinese Academy of Sciences, Beijing, China.*
- <sup>b</sup> *University of Chinese Academy of Sciences, Beijing, China.*
- <sup>c</sup> *Department of Anthropology, University of Washington, Seattle, WA, USA.*
- <sup>d</sup> *MOE Key Laboratory of Western China's Environmental System, Center for Excellence in Archaeological Science and Cultural Heritage, Lanzhou University, Lanzhou, China.*

**✉ Corresponding Authors:** Pei-Yuan Xiao ([xiaopeiyuan\@itpcas.ac.cn](mailto:xiaopeiyuan@itpcas.ac.cn)) \* Hao Li ([lihao\@itpcas.ac.cn](mailto:lihao@itpcas.ac.cn)) \* Ben Marwick ([bmarwick\@uw.edu](mailto:bmarwick@uw.edu))

🔧 **Maintainers:** [Pei-Yuan Xiao](mailto:xiaopeiyuan@itpcas.ac.cn) & [Ben Marwick](mailto:bmarwick@uw.edu)

------------------------------------------------------------------------

### 📁 Contents

- [:file_folder: data](data): the input data in `raw/`, described file by file in [`data/README.md`](data/README.md).
- [:file_folder: R](R): the shared functions and the target functions of the pipeline (`tar_pipeline.R`).
- [:file_folder: analysis/scripts](analysis/scripts): one script per analysis unit. Two are run by hand: `check_package_equivalence.R` checks that spharmlithic reproduces the results, and `check_xref.R` checks the cross-references of the rendered documents.
- [:file_folder: results](results): every table the analysis writes, one folder per unit.
- [:file_folder: figures](figures): the figures as 600 dpi PNG; `sources/` holds the SVG panels of the hand-drawn figures.
- [:file_folder: paper](paper): the manuscript, the supplementary material, the bibliographies and `_analysis.R`.
- [:file_folder: templates](templates): the Word reference document, the citation style and the Lua filters.
- [`_targets.R`](_targets.R) is the pipeline; [`renv.lock`](renv.lock), [`Dockerfile`](Dockerfile) and [`.binder/`](.binder) record the computational environment; [`.github/workflows/`](.github/workflows) runs the pipeline on every push that changes the analysis.

------------------------------------------------------------------------

### 🚀 How to Reproduce

The whole analysis is one [targets](https://books.ropensci.org/targets/) pipeline. `targets::tar_make()` runs every analysis unit, draws the figures and renders `paper/manuscript.docx`, rerunning only what is out of date. The supplementary material is rendered afterwards with `quarto render paper/supplementary_1.qmd`.

**1. Pull the Docker image**

``` sh
docker pull ghcr.io/peiyuanxiao/quantify_scar_pattern:latest
docker run --rm -it -e PASSWORD=choose_one -p 8787:8787 ghcr.io/peiyuanxiao/quantify_scar_pattern:latest
```

Open <http://localhost:8787> (user `rstudio`, the password you chose) and then `Quantify_scar_pattern/Quantify_scar_pattern.Rproj`. The image contains R 4.6.1, the package versions in `renv.lock`, Quarto 1.9.38 and a completed run of the pipeline.

**2. Run it in your browser**

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/PeiyuanXiao/Quantify_scar_pattern/main?urlpath=rstudio)

Binder opens the same image in RStudio in the browser. Its 2 GB of memory and single core are enough to inspect the results and rerun single targets; a full run needs option 1 or 3.

**3. Install locally**

Install R 4.6.1 and [Quarto](https://quarto.org/), clone the repository, open `Quantify_scar_pattern.Rproj` and run:

``` r
install.packages("renv")
renv::activate()     # then restart R
renv::restore(repos = c(CRAN = "https://packagemanager.posit.co/cran/2026-09-15"))
targets::tar_make()
```

The figures use Arial; on Linux, install Liberation Sans, which has the same character widths.

A full run from an empty store took about 18 minutes on one core (on Windows, where the parallel steps run one after another). The environment variable `QSP_MAX_CORES` sets the largest number of workers; every parallel task sets its own seed, so the results do not depend on it.

------------------------------------------------------------------------

### 📦 spharmlithic

All methods are implemented in the open-source R package [spharmlithic](https://github.com/PeiyuanXiao/spharmlithic) 0.2.1 (<https://doi.org/10.5281/zenodo.24550843>).

------------------------------------------------------------------------

### 📖 How to Cite

Please cite the paper given at the top of this page. The **Cite this repository** button on GitHub gives the same citation from [`CITATION.cff`](CITATION.cff). A citation of the archived compendium will be added after its release on Zenodo.

------------------------------------------------------------------------

### ⚖️ Licences

**Code:** [MIT](https://opensource.org/licenses/MIT)

**Text and figures:** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Data produced by this project:** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

[`LICENSE.md`](LICENSE.md) says which files each licence covers, and lists the input data from earlier studies and the template files that keep their own licences.
