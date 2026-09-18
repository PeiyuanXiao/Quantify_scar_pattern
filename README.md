# SPHARM bispectrum analysis

Rotation-invariant SPHARM **bispectrum** of core scar patterns, plus the
core-scale **debitage parameters** that describe the same specimens directly
from their scar geometry.

Everything under `R/` runs from the project root and resolves its paths with
the `here` package. No absolute `H:\` path appears in any script.

---

## Directory structure

```
SPHARM_bispectrum_analysis/
  data/
    raw/                Scar_orientation_data.xlsx, SPHARM_direction.csv,
                        SPHARM_morphology.csv, directions_aligned_svd.csv
      outlines/         <ID>.igs -- peripheral outline curves, one per specimen
    derived/            intermediate results written by scripts
      pose_repairs.csv  recovered rigid transforms, applied when the workbook
                        is read (see "Outlines and pose repairs")
  R/
    utils/              shared layer -- sourced by everything else
    debitage_params/    one script per final parameter
    bispectrum/         bispectrum computation and the three-way tests
    outline/            figures built on the peripheral outlines
    model_processing/   TEMPORARY -- the outline/pose-repair scaffolding.
                        Delete the whole folder once every model is exported
                        in its digitising pose; nothing else needs editing.
    verify/             port verification and regression checks
  diagnostics/          the two kept diagnostic scripts (Python) + their output
  figures/              all figures
  results/              all tables, logs and reference values
  archive/              dropped scripts and their outputs -- nothing deleted
  tools/                the restructuring script and the Python reference maker
  paper/                the manuscript, its supplementary, and the code that
                        feeds them numbers
  templates/            Quarto/pandoc machinery for the manuscript: the docx
                        reference document, the CSL, and the Lua filters
  README.md
```

`data/raw/` is read-only. Nothing in this project writes to it.

The project root holds no scripts at all: everything is under `R/`,
`diagnostics/`, `archive/` or `tools/`.

---

## The six debitage parameters

Each script runs standalone, reads `data/raw/`, writes a table to
`results/params/` and a figure to `figures/params/`. `fabric.R` carries three
parameters because all three are read off one set of unit removal directions.

| Script | Parameter | Definition | Archaeological question |
|---|---|---|---|
| [`R/debitage_params/fabric.R`](R/debitage_params/fabric.R) | `SPI` | `\|mean(v_hat)\|` | Was the core worked from **one** direction? High `SPI` is the unidirectional signature. Polar, so opposed removals cancel. |
| [`R/debitage_params/fabric.R`](R/debitage_params/fabric.R) | `Elong` | `1 - lam2/lam1` of `T = mean(v_hat v_hat^T)` | Do the removals collapse onto **one axis**? Axial, so a bidirectional core scores high where `SPI` scores near zero. |
| [`R/debitage_params/fabric.R`](R/debitage_params/fabric.R) | `Iso` | `lam3/lam1` of `T = mean(v_hat v_hat^T)` | Do the removals **fill the sphere** or stay on few axes? Axial, so it resolves the opposed-pair case `SPI` cannot see. |
| [`R/debitage_params/p_gird.R`](R/debitage_params/p_gird.R) | `P_gird` | `2*(lam2 - lam3)` of `Tp = mean(r_hat r_hat^T)` | Was the core struck **all around its periphery** (a ring of start points -- discoid, Levallois) or from one or two platforms? |
| [`R/debitage_params/cpi.R`](R/debitage_params/cpi.R) | `CPI` (Centripetal Index) | `median(degrees(acos(v_par . r_par)))`, both vectors first projected into the **outline** plane, radii measured from the **outline's** area centroid | Were removals aimed at the **centre** of the flaking surface? 180 = fully centripetal, 90 = chordal. |
| [`R/debitage_params/pra.R`](R/debitage_params/pra.R) | `PRA` (Peripheral Removal Angle) | `median(degrees(asin(\|v_hat . n_hat\|)))`, `n_hat` from the **outline** plane | Is the flaking surface invaded at a **low angle** (Levallois-style) or attacked steeply from the edge? |

`CPI` and `PRA` changed basis on 2026-09-09 — see "Changed 2026-09-09" below.
Both scripts still write the old start-cloud value as `CPI_start` / `PRA_start`.

All six are SO(3) invariants: they need no alignment and cannot be
contaminated by an ill-conditioned reference axis.

**The three fabric parameters come from the `spharmlithic` package, and share
one script.** `SPI`, `Elong` and `Iso` are three readings of the same
orientation tensor, so `fabric.R` derives `v_hat` once and hands it to
[`spharmlithic`](https://github.com/PeiyuanXiao/spharmlithic): `compute_SPI()`
for `SPI` and `compute_EI()` for `Elong` and `Iso`. Nothing is reimplemented
in this project. `compute_SPI()` on unit vectors with `lengths = NULL` *is*
`|mean(v_hat)|` -- its denominator `sum(|v_i|)` is `n` when the rows are unit --
which is the Scar Pattern Index of Clarkson et al. (2006) in the unweighted,
unit-vector form of Bretzke & Conard (2012); `compute_EI()` returns
`1 - lam2/lam1` and `lam3/lam1` from the eigenvalues of `T`. **This project
called `SPI` by the name `Rbar` until 2026-09-09** -- see the rename note below.
Verified against the code this replaced over all 126 specimens: the largest
`SPI` difference is 2.2e-16, and `Iso` and all three eigenvalues are identical
to the last bit, so the Python port check below still applies unchanged.

`fabric.R` replaced `rbar.R` and `iso.R` on 2026-09-08 (both are kept in
`archive/superseded_2026-09-08/`), and `Elong` is new at the same time. It fills
a real gap: over the 58 EXP cores `Elong` separates the types slightly better
than `SPI` does (Kruskal-Wallis *p* = 8.4e-06 against 1.8e-05), and it does it
on the case `SPI` is blind to. Bidirectional cores sit at `SPI` = 0.36, no
higher than Levallois at 0.38, because opposed removals cancel -- but their
`Elong` is 0.51 against the Levallois 0.35, because the orientation tensor does
not care about sign. `Elong` and `Iso` are not redundant either: `Elong` asks
whether the directions collapse onto one axis, `Iso` whether they fill the
sphere, and a girdle fabric spread over a plane is low on both.

**`P_gird` separates the two reduction strategies.** Its job is the contrast
between *peripheral* reduction, which initiates removals all round the
circumference (Levallois and Discoid), and *polarity*-driven reduction worked
from one or more platforms (Unidirectional, Bidirectional, Multiplatform). It
is computed over all five types and the figure is built around that split. It
carries NO threshold: `PGIRD_MIN = 0.5` gated `CPI` and `PRA` until
2026-09-17 and was then retired outright, because the restriction that matters
-- to peripherally reduced cores -- is a judgement about the specimen, made by
eye and recorded as its type, and a numeric cut-off on top of that judgement
can only discard cores that read low for having few scars. See the note at the
head of `R/utils/filters.R`.

**`CPI` is measured in the ring plane, and that is deliberate.** The
parameter used to be `alpha_med`, the angle between the raw `v_hat` and
`r_hat`. Decomposing `v_hat` along the ring normal gives
`cos(alpha_raw) = cos(PRA) * cos(CPI)`, so a perfectly centripetal
removal that also dives into the plane scored `180 - PRA` rather than 180 --
the ideal discoid models sat at 151.5 with `PRA` = 28.5, and the per-scar
identity held to 0.086 deg. The raw angle therefore mixed centripetality with
the out-of-plane inclination that `PRA` already measures (Spearman with
`PRA` over the 26 EXP peripheral cores: **-0.599**). Projecting both vectors
into the plane first leaves the angle reporting centripetality alone and makes
the two near-independent (**+0.325**). Changed 2026-09-05; see "Superseded:
`alpha_med`" below for what it cost.

**`CPI` and `PRA` are restricted to the peripheral sample.** Off the
peripheral cores the start-cloud centroid sits inside a platform, `r_hat`
carries no craft meaning, and neither angle is interpretable -- so the other
three types are dropped **before anything is computed**, not merely hidden in
the figure. The sample is EXP Discoid + Levallois (n = 26) plus the five ideal
models of the same two classes. Within it the **Levallois subtypes are kept
apart, not merged**: preferential, Nubian, convergent, recurrent, laminar. The
subtype is read from the specimen ID because the Typology column folds Nubian
into preferential. `P_gird` is carried per specimen as a continuous reading and
is never thresholded; `PRA` also reports `gap = lam3/lam2` against the `<= 0.7`
bound (`GAP_MAX`), which says whether the START-CLOUD normal is identified --
not what the parameter measures against any more, so it is a note on the old
basis and nothing acts on it either.

**A second `CPI` figure: the EXP Discoid cores, scar by scar.**
`figures/params/cpi_discoid_per_scar.png`, backed by
`results/params/cpi_per_scar.csv`. Discoid reduction is held to alternate
the direction of successive removals so as to keep the flaking surface convex,
which should leave both centripetal and chordal removals on one core; a
per-core median cannot show that. The figure drops to the individual scar, uses
only the five EXP Discoid cores, and colours by specimen (a colour-blind-safe
set, deliberately not the typology palette -- nothing in this figure encodes
type). Panel a is every scar with the core's `CPI` as the bar; panel b is
the same scars as an empirical CDF per core, where a step or plateau would mark
two populations and a single steep rise marks one.

What it shows, on this sample: **a strong centripetal mode with a minority low
tail, not a clean two-population split.** The 80 scars run 84.8 - 179.7 deg,
pooled median 164.4, IQR 18.7. The bulk sits at 155 - 180, and every core also
carries a sparse tail down to 119 - 143 -- the ECDFs all show a shoulder at
roughly 20 - 33% before the steep rise. So a minority of removals on each
discoid core are markedly less centripetal than the rest, which is consistent
with the alternation account, but the two groups are not separated by a gap and
cannot be split on `CPI` alone.

One limit is intrinsic and the projection does not remove it: the angle is
measured against *each scar's own* radius, so a removal alternating in azimuth
around the ring still points at the centre and still scores high. Alternation
**in azimuth** is invisible to this parameter by construction; detecting it
would need the azimuthal position of each start point, which this parameter set
does not carry.

**`PRA` is displayed per scar.** A Levallois core carries two populations
of removals -- preparation removals that come into the ring plane steeply
(large `PRA`) and production removals that run along it (small `PRA`) -- and a
per-core median hides the split. `pra.R` therefore writes
`results/params/pra_per_scar.csv` alongside the per-core table, and the
figure draws the per-scar distribution for each subtype. `PRA` itself
remains the per-core median.

## The outline module, `R/outline/`

Figures built on `data/raw/outlines/`. Both take their sample from
`outline_frame_check()`, so a specimen is drawn if and only if its outline
currently lines up with its scars — nothing is hard-coded, and adding or
re-exporting an `.igs` changes the output without an edit. Both survive the
deletion of `R/model_processing/`: they read the workbook through
`read_scar_orientation()` and so simply see un-repaired coordinates once the
repairs are gone.

| Script | What it does |
|---|---|
| [`R/outline/01_outline_panels.R`](R/outline/01_outline_panels.R) | Every in-frame specimen twice — a 3D view of the outline with its removals, and the same seen down the outline normal. One sheet for Discoid, one per Levallois subtype. The data-inspection figure: it shows, with no statistic in the way, that Levallois preferential cores carry a ring of inward preparation removals plus one long removal across the middle, and Discoid cores carry the ring alone. |
| [`R/outline/02_outline_pipeline.R`](R/outline/02_outline_pipeline.R) | The methods figure: (a) outline → fitted plane, area centroid, normal; (b) one removal decomposed, showing PRA; (c) the same down the normal, showing CPI. Specimens listed in `PIPELINE_IDS`. |
| `R/outline/_outline_plot.R` | The drawing primitives both share. Not a runnable step. |

Two things in `_outline_plot.R` are worth knowing before editing it. The camera
is built from **each specimen's own fitted plane** and tilted `TILT_DEFAULT`
off its normal, because every core sits in its own pose and one fixed world
viewpoint renders some outlines edge-on. And the outline is drawn in two passes
around the plane patch, so it passes *through* the plane rather than floating
over it; on a near-planar core the dashed footprint is what actually conveys
the relief.

## The bispectrum module

| Script | What it does |
|---|---|
| [`R/bispectrum/01_bispectrum_features.R`](R/bispectrum/01_bispectrum_features.R) | The bispectrum itself: real `cilm` -> complex `a_lm`, Wigner-3j invariants `B(l1,l2,l3)` for direction (`lmax = 6`) and morphology (`lmax = 8`), then PERMANOVA / PERMDISP / pairwise post-hoc / PCoA. |
| [`R/bispectrum/02_bispectrum_tests.R`](R/bispectrum/02_bispectrum_tests.R) | The three-way comparison: bispectrum vs power spectrum vs the `P_gird` start-point block. PCoA ordinations, the weight-scan line plots, and the PERMANOVA / PERMDISP / Wd* grid. Needs `WdStar::WdS.test`. |

## The shared layer, `R/utils/`

Sourced with one line: `source(here::here("R", "utils", "utils.R"))`.

| File | Contents |
|---|---|
| `palette.R` | `TYPOLOGY_ORDER`, `TYPOLOGY_COLORS`, the ggplot scales and `theme_spharm()` |
| `filters.R` | the EXP convention, `block_of()`, `merge_levallois()`, `filter_exp()`, `filter_peripheral()`, and `GAP_MAX` (reported, not applied). The retired `PGIRD_MIN` gate and why it must not return are documented here. |
| `io.R` | project-relative paths, the Excel/CSV readers, `save_result()`, `save_figure()`, and the temporary pose-repair hook |
| `geometry.R` | `derive_scar_vectors()` (v / L / v_hat / c / r / r_hat), `orientation_tensor()`, `eig_desc()`, `rot_to()`, `align_svd()` |
| `iges.R` | outline curves: `read_outline()`, `outline_basis()`, `resample_arclength()`, `point_to_polyline()`, `register_starts_to_outline()` |
| `plotting.R` | `param_figure()`, the figure the three `fabric.R` parameters share |

`utils.R` then sources `R/model_processing/pose.R` **if that folder still
exists**, which replaces `io.R`'s identity hook with the real repair store. See
"Outlines and pose repairs".

## Figures

`figures/` holds **PNG only**, written at 600 dpi (400-500 for the wide
multi-panel bispectrum plates). Nothing is written as PDF.

The figures are drawn to publication standard and carry **no explanatory text**:
no subtitles, no captions, no method parentheticals in panel titles. Panels are
tagged a/b/c; the numbers, keys and axis labels are in the image and everything
else belongs in the manuscript caption. `theme_spharm()` in `R/utils/palette.R`
is the single style definition.

Colour follows the same identity everywhere: the five typology colours listed
below; within the peripheral sample Discoid keeps its red and the five
Levallois subtypes are shades of the Levallois blue, so the two-class reading
survives at a glance.

### The EXP filtering convention -- one implementation, here

* keep only IDs prefixed `EXP`
* drop Typology `Biface`
* merge `Levallois convergent / laminar / preferential / recurrent` into
  `Levallois`
* type order: Unidirectional, Bidirectional, Levallois, Discoid, Multiplatform
* colours: Levallois `#4A6E8A`, Discoid `#802520`, Unidirectional `#BA8530`,
  Multiplatform `#8A7A68`, Bidirectional `#788C4A`

**Scar length: no physical threshold.** `SCAR_LEN_MIN = 1e-10` removes only
scars whose start and end coincide exactly, because a zero-length vector has no
direction. This is what every parameter script in this project has always done.
A 2 mm cut-off existed in `deff_fdom_test.py` and `fdom_test.py` only, both now
archived; adopting it project-wide would change `P_gird`, `CPI` and
`PRA` and break the recorded values below. Decision of 2026-09-05: keep
`1e-10`.

---

## Outlines and pose repairs

> **`R/model_processing/` is temporary.** It holds `pose.R`,
> `01_outline_pose.R` and `03_pose_invariance.R` — everything that exists only
> because some models were re-posed between digitising and export. When every
> model has been exported in its digitising pose, **delete the folder**. No
> other edit is needed: `R/utils/utils.R` guards its source on the file
> existing, and `io.R`'s pose-repair hook is an identity stub without it, so
> the reader falls straight back to the workbook as delivered. `iges.R` is
> **not** part of that folder — reading outlines stays useful after the repairs
> are gone.

`data/raw/outlines/<ID>.igs` holds the **peripheral outline** of a specimen's
flaking surface, exported from PTC Creo: the closed curve the scar start points
were digitised on. It arrives as a chain of open B-spline segments of mixed
degree, which [`R/utils/iges.R`](R/utils/iges.R) reads, strings head-to-tail,
and hands back as one closed polyline. Coverage is the 26 EXP peripheral
specimens — every Levallois and Discoid core, which is exactly the `cpi.R` /
`pra.R` sample.

Two exports are not one clean loop, and both are handled rather than rejected:
`EXP15` carries a stray closed 4.5-long curve 55 units off the periphery (the
**longest closed** component is taken, strays are reported), and `EXP53`'s
periphery has one 0.571 gap on a 106.4 diagonal (gaps up to `OUTLINE_GAP_FRAC`
= 1 % of the diagonal are bridged with a chord and recorded; anything larger
still fails, because a missing stretch of periphery must not be invented).

### The frame problem

The workbook and the `.igs` only line up if the CAD model was in the **same
pose** at digitising time and at export time. Nothing in either file records
the pose, so it has to be tested geometrically.
[`R/model_processing/01_outline_pose.R`](R/model_processing/01_outline_pose.R)
is that test, and it works because the starts were digitised *on* the curve.
Over all 26 specimens the answer is binary, with nothing in the middle:

| | median start-to-curve, as a fraction of the loop diagonal | angle to the `cpi.R` ring normal |
|---|---|---|
| 13 specimens in frame as exported | **0.2 – 0.6 %** | 0.8 – 6.8° |
| 13 specimens out of frame | **16.7 – 56.6 %** | 29 – 73° |

Nearly two orders of magnitude apart, so `FRAME_OK_FRAC` is set at 3 %. The
normal column corroborates independently: where the frame is right, the
outline's own plane normal and the one `cpi.R` derives from the start cloud
alone agree to a few degrees. On `EXP12` the recorded `Norm_*` column agrees
too, at 3.6° — three independent estimates of one plane.

### Repairing a lost pose

Re-export in the digitising pose whenever that pose is still known: a measured
pose beats a fitted one. When it is not — `EXP04`'s scars were digitised by
another operator and the original pose is gone — fit it back:

```r
source(here::here("R", "utils", "utils.R"))
fit_pose_repair("EXP04_Levallois preferential")
```

`register_starts_to_outline()` runs multi-start point-to-curve ICP (rigid only:
no scale, no reflection) and `upsert_pose_repair()` writes the transform to
`data/derived/pose_repairs.csv`. `data/raw/` is never touched.
`read_scar_orientation()` applies the store on the way out and flags the
specimens it moved in `pose_repaired`; pass `apply_pose = FALSE` for the
coordinates exactly as delivered.

The method was validated on `EXP12`, where the truth is known: scrambled by ten
random rigid transforms it returned to the true pose every time, to **0.478°**,
with the nearest rival minimum 9× worse. On `EXP04` a 40-fold bootstrap of the
29 start points never left the chosen basin.

### What makes a repair admissible

Two gates, and the second one is not the obvious one.

**The fit must be good**: median residual under 3 % of the loop diagonal.

**The answer must not depend on which minimum was found.** This started as
"the runner-up must cost at least 1.4× the best", and that test was simply
wrong. A peripheral outline is roughly circular, so sliding the scar set round
the rim — or flipping the near-planar loop 180° onto itself — costs almost
nothing, and across these 26 specimens the runner-up is routinely within 1 % of
the best. But the outline is only ever used for a **centre** and a **ring
plane**, and both survive those moves: rotating the whole specimen about the
ring normal carries `r_hat` and `v_hat` round together, so every angle between
them is unchanged.

Measured on the 12 out-of-frame specimens, the two tests disagree in *both*
directions:

| | runner-up cost | CPI spread across all its minima |
|---|---|---|
| `EXP21` | 1.00× — indistinguishable | **1.1°** |
| `EXP15` | 1.75× — comfortably "unique" | **15.3°** |

So `pose_ambiguity()` takes every distinct minimum and reports what each one
actually produces — centre offset, ring-normal angle, outline-referenced CPI —
and admissibility turns on the **spread** (`POSE_CPI_SPREAD_MAX` 5°,
`POSE_NORMAL_SPREAD_MAX` 10°, `POSE_CENTRE_SPREAD_MAX` 5 % of the diagonal).
A non-unique pose is then not a defect to report but a symmetry to note.

Result over the 26: **13 in frame as exported, 9 repaired, 4 refused.** The
four are `EXP08`, `EXP28`, `EXP52` (residual 3.4–5.0 %, over the limit) and
`EXP15` (CPI varies 15.3° across its minima). They need re-exporting, not a
looser threshold.

### Why switching a repair on cannot move a result

Every parameter here is invariant under a rigid transform — `SPI` is the norm of
a mean unit vector, `Elong`/`Iso`/`P_gird` are orientation-tensor eigenvalues,
`CPI`/`PRA` are angles.
[`R/model_processing/03_pose_invariance.R`](R/model_processing/03_pose_invariance.R) asserts it
rather than assuming it (90 of 90 checks over the 9 repaired specimens), and
re-running the four parameter scripts with all 9 repairs active moved 1,212 of
15,696 table cells by at most **4.1e-13** relative — floating-point noise,
nothing else.

The one thing that is *not* invariant is `align_svd()`'s own output frame: its
`if (normal[3] < 0)` convention follows the world *z* axis, so a repair can flip
the aligned coordinates by 180° (on `EXP04`, by 86.4). It is contained, because
nothing consumes those coordinates — only the PGR eigenvalue triple taken off
them, which is invariant and is checked. `01_verify_port.R` therefore reads the
workbook with `apply_pose = FALSE`: it is testing the R port against the Python
original on the same input, and a pose repair is a change of input, not of port.

### When adding a new outline

1. Drop `<ID>.igs` into `data/raw/outlines/` — the basename must equal the
   workbook `ID` exactly.
2. Run `R/model_processing/01_outline_pose.R`.
3. On `FAIL`, re-export in the digitising pose if you can; otherwise
   `fit_pose_repair("<ID>")`, then re-run step 2 and
   `R/model_processing/03_pose_invariance.R`.

**Ask the exporter to include the scar vectors as IGES type 110 lines in the
same file.** Where they are present (as in the archaeological specimen 2001)
they duplicate the workbook rows exactly and turn the frame check from a
statistical inference into an exact match. The two EXP outlines have none, which
is why `EXP04` needed the whole apparatus above.

**Units.** Every outline so far declares IGES unit flag 10 (`CM`) while the
stated maximum coordinate disagrees with the actual coordinates by three orders
of magnitude, so the declared unit is not trustworthy. It does not matter for
anything computed here — normals, angles and same-specimen comparisons are all
scale-free — but settle it before reporting an absolute length from an `.igs`.

---

## Running order

R lives at `F:\R\R-4.6.1` (RStudio is `F:\R\rstudio.exe`); it is **not** on
`PATH`. Either open the `.Rproj` in RStudio, or call the interpreter by full
path from the project root, e.g.

```bash
"F:/R/R-4.6.1/bin/x64/Rscript.exe" R/debitage_params/p_gird.R
```

```
1.  R/debitage_params/fabric.R      )  independent of each other,
2.  R/debitage_params/p_gird.R      )  any order, seconds each
3.  R/debitage_params/cpi.R         )  (fabric.R needs the spharmlithic
4.  R/debitage_params/pra.R         )   package installed)

4b. R/debitage_params/sdg_cpi_pra.R    the SDG cores read with CPI and PRA
                                       beside the pooled EXP Discoid reference,
                                       with Kruskal-Wallis + Dunn. Needs 2-4
                                       first: it reads p_gird.csv, and it checks
                                       its own EXP values against the two
                                       per-scar tables. ~40 s.

4c. R/debitage_params/sdg_faces.R       the same cores split into their two
                                       flaking surfaces on the rim plane, with
                                       CPI and PRA compared across the split.
                                       Needs 4b first: it takes its sample from
                                       sdg_cpi_pra.csv. ~40 s.

5.  R/outline/01_outline_panels.R            needs data/raw/outlines/; ~20 s
    R/outline/02_outline_pipeline.R          the methods figure; seconds

6.  R/bispectrum/01_bispectrum_features.R    minutes
7.  R/bispectrum/02_bispectrum_tests.R       ~10 min (the weight scan dominates;
                                             trim SCAN_CODES to shorten it)

8.  R/verify/01_verify_port.R                re-runs 1-4, then compares
9.  R/verify/02_regression_checks.R          needs 1-4 and the table from 7

    while model processing lasts (R/model_processing/, seconds each):
    R/model_processing/01_outline_pose.R     run after adding any .igs
    R/model_processing/03_pose_invariance.R  run after storing any repair
```

Step 8 needs the Python reference first. Run once from a shell:

```bash
py tools/make_python_reference.py
```

That re-computes the five ported parameters (`Elong` postdates it, so the
reference does not carry it) with the **original Python code**, lifted
verbatim, and writes `results/python_reference/`. It self-checks against the
CSVs the original scripts left on disk before writing. As of the fix described
under "Renamed 2026-09-09" that check really compares every mapped column
rather than silently comparing some of them against themselves; it now reports,
across the five archived files:

| column | max abs diff vs the archived CSV |
|---|---|
| `SPI` | 1.1e-16 |
| `Iso` | 9.7e-17 |
| `P_gird` | 3.3e-16 |
| `gap` | 1.1e-16 |
| `CPI` | 0 |
| `PRA` | 7.1e-15 |
| `alpha_med` | 1.4e-14 |

All float noise from different eigen-ordering paths, so the reference is sound.
The previously documented "`0` for every column except `PRA`" was an artefact
of the merge bug, not a stronger result.

The whole chain was run end to end on 2026-09-05 under R 4.6.1. Both bispectrum
scripts reproduced their pre-restructure output **bit for bit**, permutation
p-values included (`results/bispectrum/bispectrum_permanova_summary.csv` and
`results/combined/global_test_summary.csv` are unchanged to the last digit),
which is the strongest available evidence that moving the files and pulling the
shared code into `R/utils/` changed nothing.

### Verification

`R/verify/01_verify_port.R` joins the R output to the Python reference on `ID`
and reports the maximum absolute difference per parameter, plus a separate
block for `align_svd` compared scar by scar (1877 scars, 126 specimens).
**Tolerance 1e-6.** Anything above it is printed specimen by specimen. Do not
edit the R code to close a gap -- report it.

Result of the run on 2026-09-08, after `SPI` and `Iso` moved onto
`spharmlithic`, no NA mismatches anywhere. Every figure is unchanged from the
2026-09-05 run:

| | n compared | max abs diff, R vs Python |
|---|---|---|
| `SPI` | 126 | 2.2e-16 |
| `Elong` | -- | not in the reference; added 2026-09-08 |
| `Iso` | 126 | 1.1e-15 |
| `P_gird` | 126 | 5.6e-15 |
| `CPI` | 31 | 1.8e-12 |
| `PRA` | 31 | 9.9e-14 |
| `align_svd` (worst component `S_y`) | 1877 scars | 1.0e-12 |

All at machine precision -- these are float-rounding differences between two
LAPACK call sequences, not disagreements about the maths. That `SPI` and `Iso`
hold their 2026-09-05 figures to the last digit after being rerouted through
`spharmlithic::compute_SPI()` and `compute_EI()` is the evidence that the
delegation changed nothing. `Elong` has no Python counterpart -- it postdates
`tools/make_python_reference.py` -- so `01_verify_port.R` names it as
uncompared rather than passing it silently.

`CPI` and `PRA` compare 31 rows rather than 126 because they are now
computed on the peripheral sample only. The geometry underneath them is still
checked on the full sample: `P_gird` and `gap` come out of the *same*
`ring_stats` tensor and mask, and they are verified on all 126.

`align_svd` gets its own block because it is the one piece of geometry that
travelled R -> Python -> R (`align_svd.R` in the sibling `SPHARM_analysis`
project, then `p_block_test.py`, then the form now in `R/utils/geometry.R`),
so it is the most likely place for a silent divergence. The likeliest failure
mode is not a coding error: `align_svd` fixes the sign of the fitted normal by
its z component, so a specimen whose normal is nearly horizontal can flip
between LAPACK builds. Check `normal[3]` before assuming a bug.

### Recorded values that must be reproduced

`R/verify/02_regression_checks.R` checks these and reports, without adjusting
anything. All nine passed on 2026-09-05:

| Quantity | Expected | Observed |
|---|---|---|
| `P_gird`, `IM_discoid` (ring start cloud) | 0.998 | 0.998011 |
| `P_gird`, `IM_cylindrical_bipolar` (bipolar cluster) | 0.0015 | 0.00153917 |
| `P_gird`, EXP by core type, Kruskal-Wallis | p = 6.8e-07 | 6.84479e-07 |
| `CPI`, `IM_discoid` | 179.82 | 179.820 |
| `CPI`, `IM_discoid_unifacial` | 179.58 | 179.583 |
| `CPI`, EXP Discoid vs Levallois group medians | 163.93 vs 156.25 † | 163.928 vs 156.251 |
| Bispectrum, **BIS single block**, PERMANOVA R2 | 0.2889 | 0.288914 |
| Bispectrum, **BIS single block**, PERMDISP p | 1e-4 (permutation floor) | 1e-4 |

The two `CPI` anchor values are genuinely *recorded*: they are the
`alpha_inplane` column of `archive/alpha_validity/anchor_ceiling.csv` (`CPI`
was called `alpha_inplane` until 2026-09-08), written by the CEILING block of
`archive/alpha_validity.py` well before this restructure, and
`tools/make_python_reference.py` reproduces that file at exactly 0.

† The EXP group medians are **not** previously published. They are baselines
first established on 2026-09-05, recorded so that a later change to the code
shows up here as a change. They are labelled as such in the check table.

### Superseded: `alpha_med`

Until 2026-09-05 the centripetality parameter was `alpha_med`, the angle
between the raw `v_hat` and `r_hat`, with these recorded values:

| Quantity | Value |
|---|---|
| `alpha_med`, `IM_discoid` | 151.5 |
| `alpha_med`, `IM_discoid_unifacial` | 151.7 |
| `alpha_med`, EXP Discoid vs Levallois group medians | 138.9 vs 129.9 |
| Discoid vs Levallois, Mann-Whitney | p = 0.00036 |

**Those numbers are correct for that definition and are not failures.** The
definition was replaced because it conflated two things (see above). The change
has a cost, recorded here so it is not lost: under `CPI` the EXP
Discoid vs Levallois separation weakens from **p = 0.00036 to p = 0.067**, and
the Levallois IQR roughly doubles (7.6 -> 12.0 deg). Part of what `alpha_med`
was separating the two types on was the out-of-plane inclination, not the aim.
That was accepted deliberately: the parameter is meant to express how
centripetal a core is, the inclination is `PRA`'s job, and a parameter that
separates well by mixing in a second quantity is not the one wanted here.

The superseded outputs are in `archive/superseded_alpha_med/`.

### Renamed 2026-09-08: `alpha_inplane` -> `CPI`, `theta_0` -> `PRA`

A naming change only -- no definition, no value, and no sample changed. The two
parameters now carry the names used in the manuscript: `CPI` (Centripetal
Index) and `PRA` (Peripheral Removal Angle). The scripts, their output tables
and figures, and the columns inside them follow:

| Was | Is |
|---|---|
| `R/debitage_params/alpha_inplane.R` | `R/debitage_params/cpi.R` |
| `R/debitage_params/theta_0.R` | `R/debitage_params/pra.R` |
| `results/params/alpha_inplane{,_per_scar}.csv` | `results/params/cpi{,_per_scar}.csv` |
| `results/params/theta_0{,_per_scar}.csv` | `results/params/pra{,_per_scar}.csv` |
| columns `alpha_inplane`, `alpha_IQR`, `theta_max` | `CPI`, `CPI_IQR`, `PRA_max` |
| columns `theta_0`, per-scar `theta` | `PRA` |

Everything under `archive/` keeps the old names, because those files are the
recorded ground truth the port is checked against: `anchor_ceiling.csv` still
has an `alpha_inplane` column and `alpha_theta_values.csv` a `theta0` column,
and `tools/make_python_reference.py` maps the new names onto them.
`alpha_med` is untouched -- it names a retired parameter, not a renamed one.

### Merged 2026-09-08: `rbar.R` + `iso.R` -> `fabric.R`, on `spharmlithic`

`SPI` and `Iso` are unchanged to the last bit; what changed is where they are
computed and what travels with them.

| Was | Is |
|---|---|
| `R/debitage_params/rbar.R`, `R/debitage_params/iso.R` | `R/debitage_params/fabric.R` |
| `results/params/rbar.csv`, `results/params/iso.csv` | `results/params/fabric.csv` |
| in-project `sqrt(sum(colMeans(v_hat)^2))` | `spharmlithic::compute_SPI()` |
| in-project `eig_desc(orientation_tensor(v_hat))` | `spharmlithic::compute_EI()` |
| -- | new column `Elong`, new `figures/params/elong.png` |
| -- | new `figures/params/fabric.png`, the three EXP panels together |

`fabric.csv` also carries `lam1`, `lam2`, `lam3`, which neither of the old
tables exposed. The retired scripts and the superseded tables and figures are in
`archive/superseded_2026-09-08/`; `figures/params/iso.png` keeps its name and is
regenerated by `fabric.R`, and `rbar.png` became `spi.png` in the rename below.

`fabric.R` is the only script in the project with an external package
dependency beyond CRAN. Install it once:

```r
remotes::install_github("PeiyuanXiao/spharmlithic")
```

### Changed 2026-09-09: `CPI` and `PRA` move to the outline basis

Both angles used to be measured against a ring fitted to the scar **start
cloud** — the centre was `mean(Start)`, the normal the eigenvector of the
smallest eigenvalue of `mean(r_hat r_hat^T)`. Both are now read off the
specimen's **peripheral outline** in `data/raw/outlines/<ID>.igs`: the centre
is the centroid of the enclosed area, the normal is the outline plane's.

The point is that the outline is an *independent* observation of the flaking
surface, where the old basis was derived from the same scars the parameter then
measured. Three consequences:

| | before | after |
|---|---|---|
| EXP Discoid, group median `CPI` | 163.93 | **164.91** |
| EXP Levallois, group median `CPI` | 156.25 | **159.52** |
| Specimens carrying `CPI` | 26 EXP + 5 ideal models | 26 EXP + 5 ideal models |
| `PGIRD_MIN` / `GAP_MAX` | gated the sample | reported only — an outline needs no ring. `PGIRD_MIN` was then retired outright on 2026-09-17; see `R/utils/filters.R` |

Over the 26 EXP peripheral cores the shift is small (`CPI` +1.9° median, `PRA`
−0.1°), because those cores have 12–37 scars each and their start clouds are
already good rings. Two things it buys: `EXP15` and `EXP53`, which fall below
`PGIRD_MIN` and so had no interpretable `CPI` under the old basis, now have
one; and the parameter no longer depends on which scars happened to be
digitised. One thing it costs, on the record: `CPI` and `PRA` become more
correlated with each other (Spearman 0.325 → 0.428), eroding some of the
independence the in-plane projection was introduced to create.

**The ideal models have outlines too** (since 2026-09-09), so the anchors are
measured on the same basis as everything else *and* test the change directly:
they are perfect rings, on which the two bases must coincide — and they do, to
**1.85° in `CPI` and 0.025° in `PRA`**, checked in
`R/verify/02_regression_checks.R`. The bifacial and unifacial discoid models
are one solid and share one curve; see `data/raw/outlines/_shared.csv`.

**Where the change actually earns its keep** is a partial record, which the EXP
sample does not contain. Simulated on `IM_biface` by keeping half its 24 scars
(`scratch/outline_check/04_biface_sim.R`), the start-cloud centre moves 26% of
the loop diagonal and `CPI` is wrong by a median **37°** (worst 52°) when the
surviving scars are a contiguous sector; the outline basis errs by **0.6°**. A
random half costs the start-cloud basis only 4.6°, so the damage is geometric,
not a sample-size effect. `P_gird` did not catch it either: 20 of the 24 sector
halves still cleared the `PGIRD_MIN` of the time, which is part of why that
gate was retired on 2026-09-17.

**Nothing was quietly re-baselined.** `CPI_start` and `PRA_start` carry the old
values for every specimen, `R/verify/01_verify_port.R` checks *those* against
the frozen Python reference so the port chain is intact, and
`R/verify/02_regression_checks.R` keeps the retired 2026-09-05 baselines as
live checks beside the new ones.

### Renamed 2026-09-09: `Rbar` -> `SPI`

A naming change only -- no definition, no value, and no sample changed. The
parameter is the resultant length of the unit removal directions, which *is*
the Scar Pattern Index of Clarkson et al. (2006) in the unweighted unit-vector
form of Bretzke & Conard (2012), and it is now computed by
`spharmlithic::compute_SPI()`. Carrying it under a private name while the
manuscript, the package and the literature all say SPI was the only thing
holding the three apart.

| Was | Is |
|---|---|
| column `Rbar` in `results/params/fabric.csv` | column `SPI` |
| `figures/params/rbar.png` | `figures/params/spi.png` |
| column `Rbar` in `results/python_reference/params_python.csv` | column `SPI` |
| axis label `R̄ = \|v̂\|` | `SPI = \|v̂\|` |
| `PARAM_SCRIPTS`/`PARAM_OUTPUT` key `Rbar` in `R/verify/01_verify_port.R` | key `SPI` |

Everything under `archive/` keeps `Rbar`, exactly as it keeps `alpha_inplane`
and `theta0`, because those files are the recorded ground truth the port is
checked against: `archive/psi_output/psi_pd_values.csv` and
`archive/param_matrix/param_values.csv` still have an `Rbar` column, and
`tools/make_python_reference.py` maps `SPI` onto it.

**A latent bug in that mapping surfaced during the rename and is fixed.** The
self-check in `tools/make_python_reference.py` merged the new frame with the
archived one using `suffixes=("", "_old")`, which renames only the right-hand
side on a collision. A mapping entry whose two names were equal -- `Iso`,
`P_gird`, `gap`, `alpha_med`, and `Rbar` before this rename -- therefore read
the *same* column for both sides and reported `0` no matter what the archived
file held. Only the two entries whose names differed (`CPI` -> `alpha_inplane`,
`PRA` -> `theta0`) were ever real comparisons, which is precisely why every
other column used to print a clean `0`. Each column is now merged on its own
with the archived side renamed out of the way first. The real numbers, all at
float noise, are in "Running order" above. Nothing about the reference values
changed -- only whether the check was actually looking.

### Switched 2026-09-09: the *W*d\* test now comes from `WdStar`

`R/bispectrum/02_bispectrum_tests.R` used to call `MicEco::WdS.test`. It now
calls [`WdStar::WdS.test`](https://github.com/alekseyenko/WdStar), the authors'
own implementation of the statistic that `@hamidi2019` describes.

**The swap is value-neutral, and that was checked rather than assumed.** MicEco
carried a copy of the same code: its `WdS()` statistic and its
`generic.distance.permutation.test()` are the Alekseyenko originals, the latter
byte-for-byte. Run side by side on the four-parameter block at 9999
permutations from the same seed, the two agree to **0.000e+00 on both the
statistic and the p-value**. Every `WdS_stat` and `WdS_p` in
`results/combined/global_test_summary.csv` is unchanged.

The reason to prefer `WdStar` is provenance, not numbers: it is the reference
implementation maintained by the method's authors, it is what the cited paper
describes, and `MicEco` was not used anywhere else in this project, so the
dependency is now gone rather than duplicated.

```r
remotes::install_github("alekseyenko/WdStar")
```

Two consequences worth recording:

* `WdStar::WdS.test` returns an `htest` rather than MicEco's plain list. The
  calling code reads `$statistic` and `$p.value`, which both provide, so
  nothing downstream changed. The `htest` additionally carries an
  omega-squared effect size (`$estimate`) and the between-groups df, neither of
  which is currently recorded.
* `WdStar`'s `DESCRIPTION` has no `Date` field, so `citation()` cannot read a
  year and `knitr::write_bib()` falls back to **the year the render happens
  in** -- right by accident in 2026, wrong in 2027. The bib patch block in
  `paper/supplementary.qmd` now pins it to `2026`, the release date `NEWS.md`
  gives for version 2.4.0.

Two notes on the bispectrum rows, both settled 2026-09-05:

* The pair **R2 = 0.443 / PERMDISP p = 0.772** that circulated earlier is the
  `P (start point)` row of `results/combined/global_test_summary.csv`, not the
  BIS row. The check is written against **BIS**; the P values are printed
  alongside as a recorded reference.
* The bipolar `P_gird` target is **0.0015**; the stored value is 0.00153917,
  which rounds to 0.002 at three decimals.

---

## `archive/` -- why these were dropped

Each of these tested a candidate parameter that was measured, tabulated and
then **not** carried into the final parameter set. The scripts are kept, not
deleted, because the tables they produced are the evidence for dropping the
parameter. Their output folders moved with them, keeping the original layout.

| Archived | Parameter it tested |
|---|---|
| `r_ax_test.R`, `r_ax_noise_diagnostic.py`, `r_ax_split.py` | `R_ax` axisymmetry, its shot-noise diagnostic, and its split into `G = 1 - 3*lam3` and `U_az` |
| `deff_fdom_test.py`, `fdom_test.py` | `D_eff` (effective number of directions) and `f_dom` (dominant-direction share), in a clustering and a spherical-cap form |
| `ax_test.R` | `Ax = lam2/lam1` of the direction orientation tensor |
| `p_block_test.py` | `n_plat` and the azimuthal harmonics of the P block |
| `p_block_followup.py` | `P_clus`, the clustering term of the Vollmer triple |
| `scar_level_map.py` | `rho_Ltheta`, the within-core rank correlation of scar length against inclination |

Seven further scripts were archived on 2026-09-05, after the inventory left
them unclassified. They are superseded rather than wrong, and several are
still load-bearing as **evidence**:

| Archived | What it was | Why it is still needed |
|---|---|---|
| `psi_pd_test.py` | `Psi_PD` over the whole sample | source of the recorded KW p = 6.8e-07, and of the `SPI` / `Iso` / `P_gird` definitions the R scripts were ported from |
| `psi_pd_focused.py` | `Psi_PD` on the ring domain, `alpha_IQR`, the noise ratio | one of the two sources of the superseded `alpha_med` |
| `alpha_theta_map.py` | the two-angle map | numerical authority for `PRA` and for the superseded `alpha_med` |
| `alpha_validity.py` | validity test of `alpha_med` | its CEILING block is where `CPI` was first defined, and `archive/alpha_validity/anchor_ceiling.csv` is the recorded ground truth the R port is checked against |
| `param_matrix.py` | redundancy check: Spearman, PCA, VIF, drop-one PERMANOVA | the argument that the parameters are not redundant |
| `axis_choice_sdg.py` | reference-plane choice, `z_svd` vs `z_morph` | settled question; the final parameters are all SO(3) invariant, so no reference plane is needed |
| `spharm_analysis.R` | the power-spectrum companion analysis | a **copy** of the sibling project's script that differs from it, with `here()` paths into `H:/SPHARM_analysis/analysis/...` -- it never ran from this project root |

`p_block_test.py` and `p_block_followup.py` hold the **Python `align_svd`**, and
the four value CSVs under `archive/alpha_theta_map/`, `archive/psi_output/` and
`archive/param_matrix/` are what `tools/make_python_reference.py` self-checks
against. Nothing in `archive/` should be deleted while the verification chain
depends on it.

---

## `diagnostics/` -- the two kept diagnostic scripts

Python, so they sit beside `R/` rather than inside it. Both were kept on
2026-09-05 because they are how a `P_gird` reading is checked by eye before it
is trusted as a gate.

| Script | What it shows |
|---|---|
| [`diagnostics/pgird_viz.py`](diagnostics/pgird_viz.py) | the point cloud behind the single number: six specimens spanning `P_gird` 0.998 .. 0.002 seen down the ring normal and edge-on, plus every specimen ranked against the 0.5 gate |
| [`diagnostics/plane_viz.py`](diagnostics/plane_viz.py) | whether the fitted ring plane is trustworthy: the normal refitted on bootstrap resamples, which is what `gap = lam3/lam2` measures |

Each writes to its own folder beside itself (`diagnostics/pgird_viz/`,
`diagnostics/plane_viz/`). Their `XLSX_CANDIDATES` list now prefers
`data/raw/Scar_orientation_data.xlsx`; nothing else in them was changed.

`SDG_core_metric.xlsx` was **not** brought into `data/raw/`: its only consumers
(`spharm_analysis.R`, `alpha_validity.py`, `axis_choice_sdg.py`) are all
archived. It remains at `H:/SPHARM_analysis/analysis/data/raw_data/`.
`directions_aligned_svd.csv` was **copied** in from the same place; the
original is untouched.

---

## Reversing the restructure

`tools/reorganize.sh` performed every move; `tools/reorganize_undo.sh` reverses
it. Nothing was deleted at any point.

---

## The manuscript, `paper/`

The paper is written in Quarto and rendered to Word. It targets the **Journal
of Archaeological Science**; `paper/JAS-checklist.md` records that journal's
requirements, with sources and a pre-submission checklist.

| File | What it is |
|---|---|
| [`paper/manuscript.qmd`](paper/manuscript.qmd) | The main text. IMRaD skeleton with sections numbered from the Introduction, and the Elsevier back matter (CRediT, funding, competing interest, data availability, generative-AI declaration) in the order the journal expects. |
| [`paper/supplementary.qmd`](paper/supplementary.qmd) | Supplementary material, with `Fig. S`/`Table S` numbering and the computational-environment table. |
| [`paper/_analysis.R`](paper/_analysis.R) | Reads every table under `results/` and defines the reporting helpers `f()` and `fp()`. |
| [`paper/_packages.R`](paper/_packages.R) | The packages the two documents attach for their own chunks. |
| `paper/references.bib` | Literature. |
| `paper/packages.bib` | Package citations, **regenerated** by the supplementary's setup chunk on every render. |
| [`paper/JAS-checklist.md`](paper/JAS-checklist.md) | The journal's requirements and a submission checklist. |

`templates/` holds the rendering machinery: `template.docx` (the reference
document), `elsevier-harvard.csl` (author-date citations, `et al.` from three
authors, which is the form JAS asks for), and four Lua filters --
`scholarly-metadata.lua` and `author-info-blocks.lua` build the author and
affiliation block, `pagebreak.lua` gives `\newpage`, and
`supplement-numbering.lua` turns "Table S 1" into "Table S1".

**One rule governs the whole thing: no number is typed into the prose.** Every
value the text reports is computed in `_analysis.R` and referenced inline as
`` `r name` ``, so a claim and the data behind it cannot drift apart.
`_analysis.R` *reads* `results/`; it does not rerun the analysis, because the
bispectrum tests take about ten minutes and must not be triggered by a render.
Run the scripts in the order given above first.

```bash
"F:/R/R-4.6.1/bin/x64/Rscript.exe" R/bispectrum/02_bispectrum_tests.R
```

```bash
quarto render paper/manuscript.qmd --to docx
```

`figures/` and `results/` are **not** tracked in git, so a fresh clone has to
regenerate them before either document will render.
