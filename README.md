<samp>RESEARCH COMPENDIUM</samp>

<h1><b><i>Counting what counts: Measuring centripetality and controlling for scar count in core scar pattern analysis</i></b></h1>

[![Project Status: Active](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active) [![Licences: MIT + CC BY 4.0](https://img.shields.io/badge/Licences-MIT%20%2B%20CC--BY--4.0-lightgrey.svg)](LICENSE.md) [![R 4.6.1](https://img.shields.io/badge/R-4.6.1-blue.svg)](https://www.r-project.org/) [![Render manuscript](https://github.com/PeiyuanXiao/Quantify_scar_pattern/actions/workflows/render-manuscript.yaml/badge.svg)](https://github.com/PeiyuanXiao/Quantify_scar_pattern/actions/workflows/render-manuscript.yaml) [![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/PeiyuanXiao/Quantify_scar_pattern/main?urlpath=rstudio) <!-- Compendium DOI badge, to add after the Zenodo release:
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXXX)
-->

<hr />

### 📄 The Paper

This repository contains the data and code for our paper, submitted to the *Journal of Archaeological Science*:

> **Xiao, P.-Y., Li, H., & Marwick, B. (2026). Counting what counts: Measuring centripetality and controlling for scar count in core scar pattern analysis. Manuscript submitted to *Journal of Archaeological Science*.**

The paper proposes two per-scar measures of how removals relate to the core itself, the Centripetality Index (CPI) and the Plane-Relative Angle (PRA); extends the SP-SPHARM spherical harmonic descriptor to scar positions; and computes every measure used in comparisons as an average over fixed-size subsets of scars, so that it can be compared between cores with different scar counts. The measures are evaluated on synthetic gradient models, idealised virtual cores, Monte Carlo simulations and experimentally knapped cores, and applied to cores from Sandinggai and Liang Bua.

The manuscript and its supplementary material are written in Quarto and are in [`paper/`](paper). Every number they report is read from the tables in [`results/`](results) by [`paper/_analysis.R`](paper/_analysis.R), and one [targets](https://books.ropensci.org/targets/) pipeline produces those tables, the figures and the rendered manuscript.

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

- [:file_folder: data](data): the input data, all in `raw/`, read as they are and never written by the code. [`data/README.md`](data/README.md) describes every file: its contents, source, units and columns.

  - `Scar_orientation_data.xlsx`: scar start and end points of the idealised virtual cores and the experimentally knapped cores (recorded by Lin et al. 2024) and of the Sandinggai cores (Xiao et al. 2027), all three taken from the research compendium of Xiao and Marwick (2026).
  - `SDG_core_metric.xlsx`: attributes and core types of the Sandinggai cores.
  - `Liang Bua core vectors/`: scar vectors and core data of the Liang Bua cores (Lin 2024).
  - `outlines.csv`: the peripheral outline of each peripherally exploited core and of the idealised virtual cores, traced for this study.

- [:file_folder: R](R): the shared functions, sourced by every analysis unit: data readers and the result writer (`io.R`), rarefied indices, random reference intervals, scar angles (CPI and PRA), spherical harmonic features, the gradient models, and the target functions of the pipeline (`tar_pipeline.R`).

- [:file_folder: analysis/scripts](analysis/scripts): one script per analysis unit, each loading `setup.R`, writing its tables to `results/<unit>/` and, for the figure units, its figure to `figures/`. The pipeline runs them; each script's header gives its input, output and seed. Two scripts are checks that the pipeline does not run:

  - `check_package_equivalence.R` checks that the results of the paper are reproduced by the exported functions of spharmlithic 0.2.0. It writes `results/check_package_equivalence/`, whose `si_repro_table.csv` is the reproduction table of the supplementary material.
  - `check_xref.R` checks that the figure, table and section numbers of the two rendered documents are the numbers the text cites. Run it after rendering both documents.

- [:file_folder: results](results): every table the analysis writes, one folder per unit, as CSV (plus two `.rds` files of simulated data). These are the values `paper/_analysis.R` reads.

- [:file_folder: figures](figures): the figures of the paper as 600 dpi PNG. The figure units write `fig_*.png` and `sensitivity/` (the supplementary figures). `figure_assets/` contains the schematic images placed in the gradient figure, and `sources/` the SVG panels from which the drawn figures `fig_scar_pattern_indices.png` and `fig_spharm_workflow.png` were assembled; these and `fig_practical_workflow.png` are drawn by hand.

- [:file_folder: paper](paper): the manuscript (`manuscript.qmd`), the supplementary material (`supplementary_1.qmd`), the bibliographies (`references.bib`, `packages.bib`), `_analysis.R`, which derives every reported value from `results/`, and `_packages.R`, which attaches the packages the documents use.

- [:file_folder: templates](templates): the Word reference document, the citation style (CSL) and the Lua filters used in rendering.

- The reproducibility files, at the project root:

  - [`_targets.R`](_targets.R): the pipeline, defining what depends on what and what is rebuilt when.
  - [`renv.lock`](renv.lock): every R package version the analysis was run with, spharmlithic 0.2.0 and WdStar from GitHub included.
  - [`DESCRIPTION`](DESCRIPTION): the packages the pipeline and the manuscript need, for `remotes::install_deps()` and for the macOS and Windows jobs of the workflow.
  - [`Dockerfile`](Dockerfile): the computational environment as an image: R 4.6.1, the package versions of `renv.lock`, Quarto 1.9.38 and Liberation Sans (the metric twin of Arial, the font of the figures). Published, with the pipeline already run, as `ghcr.io/peiyuanxiao/quantify_scar_pattern`.
  - [`.binder/Dockerfile`](.binder/Dockerfile): the browser environment behind the Binder badge, built on that image.
  - [`.github/workflows/`](.github/workflows): runs the pipeline in the image and renders the manuscript on every push and pull request to `main` that touches the analysis.

> **Note:** paths are resolved with `here::here()` from the project root, the folder that contains `Quantify_scar_pattern.Rproj`, so the scripts run wherever the compendium is placed. Run them from that root; opening `Quantify_scar_pattern.Rproj` in RStudio ensures it.

------------------------------------------------------------------------

### 🚀 How to Reproduce

The whole analysis is one [targets](https://books.ropensci.org/targets/) pipeline. `targets::tar_make()` runs every analysis unit with its built-in checks, draws the figures and renders `paper/manuscript.docx`, in dependency order, and reruns only what is out of date. The three ways below differ in how the software is installed.

**1. Pull the Docker image**

``` sh
docker pull ghcr.io/peiyuanxiao/quantify_scar_pattern:latest
docker run --rm -it -e PASSWORD=choose_one -p 8787:8787 ghcr.io/peiyuanxiao/quantify_scar_pattern:latest
```

Docker is the only thing to install. Open <http://localhost:8787> (user `rstudio`, the password you chose) and then `Quantify_scar_pattern/Quantify_scar_pattern.Rproj`. The pipeline has already been run in the image: `targets::tar_outdated()` returns nothing, and `results/`, `figures/` and `paper/manuscript.docx` are the outputs of that run. To run it again from scratch, call `targets::tar_destroy()` and then `targets::tar_make()`. The image pins R 4.6.1, the package versions of `renv.lock` and Quarto 1.9.38; it is about 2.0 GB to download and 7.5 GB once unpacked.

**2. Run it in your browser**

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/PeiyuanXiao/Quantify_scar_pattern/main?urlpath=rstudio)

Binder opens RStudio on the same image, with the pipeline already run, and needs nothing installed. Its limits: about 2 GB of memory, one core, and nothing kept after the session ends. Every table, figure and value can be read and inspected there, and single light targets can be rerun, but a full `tar_make()` from scratch does not fit in a session. Use option 1 or 3 for that.

**3. Install locally**

``` sh
git clone https://github.com/PeiyuanXiao/Quantify_scar_pattern.git
```

You need R 4.6.1, [Quarto](https://quarto.org/) (the manuscript was rendered with 1.9.38) and the Arial font. Windows and macOS have Arial; on Linux, install Liberation Sans, which has the same character widths. Open `Quantify_scar_pattern.Rproj` in RStudio, or start R in the project folder, and run:

``` r
install.packages("renv")
renv::activate()     # then restart R (RStudio restarts it for you)
renv::restore(repos = c(CRAN = "https://packagemanager.posit.co/cran/2026-09-15"))
targets::tar_make()
```

The repository does not activate renv by itself (it has no `.Rprofile`), so `renv::activate()` comes first. It adds an `.Rprofile` and a `renv/` folder to your copy, and from the next R session on, R uses a library of its own for this project. `renv::restore()` then installs into that library the package versions recorded in `renv.lock`, spharmlithic and WdStar from GitHub included. The `repos` argument points it to a dated snapshot of Posit Package Manager that has every locked version, and that supplies binaries where it has them for your system. Without it, renv uses CRAN, the repository recorded in the lockfile, and builds from source any version of which CRAN no longer offers a binary. In a test in a Linux container with R 4.6.1, these commands installed the 120 packages in about two minutes, 116 of them as binaries, all at the versions of `renv.lock`.

------------------------------------------------------------------------

### 🔍 Working with the Pipeline

``` r
targets::tar_make()                     # run whatever is out of date
targets::tar_outdated()                 # what would be rerun
targets::tar_visnetwork()               # the dependency graph, with what is out of date
targets::tar_make(names = "fig_archaeo")   # one target and what it depends on
targets::tar_read(analysis_values)      # every value the documents report
```

The supplementary material is rendered separately, after `tar_make()`:

``` sh
quarto render paper/supplementary_1.qmd --to docx
```

A cold `tar_make()`, with an empty store, runs 54 targets. In Docker on a 16-core Windows machine with 7.7 GB of memory available to Docker, it took 69 minutes with at most 8 parallel workers (`QSP_MAX_CORES=8`), and building the whole image took 71 minutes. With its default number of workers, the unit `sh_false_pos` starts 14 processes, which needed more memory than that; 8 workers peaked at about 7.3 GB. After the first run, `tar_make()` reruns only the targets whose code or inputs changed.

Most units that run in parallel fork worker processes, which R can do on Linux and macOS only; on Windows they run one task at a time. `sens_sh_start_truncation` uses a socket cluster, which works on every system. The environment variable `QSP_MAX_CORES` sets an upper limit on the number of workers (for example `Sys.setenv(QSP_MAX_CORES = 2)` before `tar_make()`, or `docker run -e QSP_MAX_CORES=2 ...`). Every parallel task sets its own seed, so the number of workers does not change the results.

The store `_targets/` is git-ignored. The Docker image contains a complete one.

------------------------------------------------------------------------

### 📦 spharmlithic

All methods are implemented in the open-source R package [spharmlithic](https://github.com/PeiyuanXiao/spharmlithic), version 0.2.0 (<https://doi.org/10.5281/zenodo.24452386>), which `renv.lock` installs from GitHub at the tag `v0.2.0` (commit `b420411`). `analysis/scripts/check_package_equivalence.R` checks that the package reproduces the results of the paper.

------------------------------------------------------------------------

### 📖 How to Cite

If you use the data, code or methods from this compendium, please cite the paper given at the top of this page. In BibTeX:

``` bibtex
@article{xiao2026counting,
  title   = {Counting what counts: Measuring centripetality and controlling for scar count in core scar pattern analysis},
  author  = {Xiao, Pei-Yuan and Li, Hao and Marwick, Ben},
  journal = {Journal of Archaeological Science},
  year    = {2026},
  note    = {Manuscript submitted}
}
```

The **Cite this repository** button on GitHub, generated from [`CITATION.cff`](CITATION.cff), gives the same citation in APA and BibTeX. A citation of the archived compendium will be added here when it is released on Zenodo.

------------------------------------------------------------------------

### ⚖️ Licences

**Code:** [MIT](https://opensource.org/licenses/MIT)

**Text and figures:** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Data produced by this project:** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

[`LICENSE.md`](LICENSE.md) says which files each licence covers, and lists the input data from earlier studies and the template files that keep their own licences.

------------------------------------------------------------------------

### 🙏 Acknowledgements

We thank Chris Clarkson and Sam Lin for making the data of the experimentally knapped cores, the idealised virtual cores and the Liang Bua cores openly available.
