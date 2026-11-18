# Data

Everything the analysis reads is in `raw/`. The files are read as they are;
nothing in this folder is written by the code. Lengths and coordinates are in
millimetres.

| Path | Contents | Source |
|---|---|---|
| `raw/Scar_orientation_data.xlsx` | Scar start and end points of the idealised virtual cores, the experimentally knapped cores and the Sandinggai cores | Lin et al. (2024); Xiao and Marwick (2026) |
| `raw/SDG_core_metric.xlsx` | Attributes and core types of the Sandinggai cores | Xiao et al. (2027); core types after Li et al. (2022) |
| `raw/Liang Bua core vectors/` | Scar vectors and core data of the Liang Bua multiplatform cores | Lin et al. (2024) |
| `raw/outlines.csv` | Peripheral outline of each peripherally exploited core and of the idealised virtual cores | This study |

## `raw/Scar_orientation_data.xlsx`

One row per scar, recorded in Geomagic Wrap (Lin et al. 2024; Xiao et al.
2027; Ye et al. 2025). Three sheets:

| Sheet | Cores | Scars | Source |
|---|---:|---:|---|
| `Ideal_model` | 12 idealised virtual cores (`IM_*`) | 189 | Lin et al. (2024) |
| `Archeaogical_model` | 55 cores from Sandinggai, Layers 2-4 (`SDG_L<layer>_<number>`) | 503 | Xiao and Marwick (2026), the data of Xiao et al. (2027) |
| `Exp_model` | 59 experimentally knapped cores (`EXP01`-`EXP59`), knapped by Chris Clarkson | 1185 | Lin et al. (2024) |

| Column | Meaning |
|---|---|
| `ID` | Core ID. Experimental cores carry their technological type after the number (e.g. `EXP12_Discoid`) |
| `Scar_ID` | Scar label within the core |
| `Start_X`, `Start_Y`, `Start_Z` | Start of the scar vector: the point where the removal began (mm) |
| `End_X`, `End_Y`, `End_Z` | End of the scar vector, along the direction in which the flake travelled (mm) |
| `Typology` | Core type (`Ideal_model` and `Exp_model` only) |
| `Pos_X`-`Pos_Z`, `Norm_X`-`Norm_Z` | A point and a unit normal from the source data, constant within most cores; not used in this analysis |
| `Sequence` | Empty (`Archeaogical_model` only); not used |

The sheet name `Archeaogical_model` is spelled as in the source file.

## `raw/SDG_core_metric.xlsx`

One row per Sandinggai core (55 cores, the sample of Table 1 of Xiao et al.
2027). The core types follow the classification of the original study of
the site (Li et al. 2022).

| Column | Meaning |
|---|---|
| `Layer`, `ID` | Layer and core ID (as in `Scar_orientation_data.xlsx`) |
| `Raw_mat` | Raw material |
| `weath_deg`, `Cortex`, `Cleavage` | Weathering degree, cortex cover and cleavage-surface cover (classes) |
| `Type`, `Blank` | Artefact type and blank |
| `Length`, `Width`, `Thickness` | Dimensions (mm) |
| `Mass` | Mass (g) |
| `Surf_area`, `Volume` | Surface area (mm²) and volume (mm³) of the core model |
| `Facial`, `Fac_rel`, `Butt`, `Butt_rel` | Number of flaking surfaces and platforms, and their arrangement |
| `N_scar_1`-`N_scar_4`, `Fac_type_1`-`Fac_type_4`, `Axial_1`-`Axial_4`, `Pol_1`-`Pol_4` | Per flaking surface (up to four): scar count, surface type, axial class and scar polarity |
| `N_scar_tot` | Total scar count |
| `SDI` | Scar density: `N_scar_tot` / `Surf_area` |
| `Core_type_Li`, `Core_type_Li_merged` | Core type after Li et al. (2022), in full and merged into the types used in the analysis |
| `Organization` | Scar organisation class |

The analysis uses `ID`, `Layer`, `Raw_mat`, `Blank`, `Core_type_Li_merged`
and `Organization`.

## `raw/Liang Bua core vectors/`

The 21 multiplatform cores from Liang Bua, 10 associated with *Homo
floresiensis* (context 1E) and 11 with *Homo sapiens* (contexts 8A-8C),
from Lin et al. (2024).

- `LBA<nn>_<object>.txt` (21 files, one per core): Rhino "What" command
  output. Each object is a two-point curve. The order-2 NURBS curves are the
  scars, with the first control point at the point of percussion; the one
  polyline of each file is a reference line, not a scar. Coordinates in mm.
  Following Lin et al. (2024), the analysis keeps the scars at least 5 mm long.
- `Liang Bua core data.csv`: one row per core.

| Column | Meaning |
|---|---|
| `ID` | Core number (`LBA<nn>` of the file names) |
| `Object_ID` | Specimen number (the second part of the file name) |
| `Context` | Excavation context: 1E (Pleistocene, *H. floresiensis*), 8A-8C (Holocene, *H. sapiens*) |
| `Type` | Core type |
| `Vol`, `SA` | Volume (mm³) and surface area (mm²) of the core model |
| `Platform_n` | Number of platforms |
| `delaTorre2011` | Core class, as given in the source data |

## `raw/outlines.csv`

The peripheral outline of 50 cores: the 26 experimental and the 18 Sandinggai
peripherally exploited cores, for which the Centripetality Index (CPI) and the
Plane-Relative Angle (PRA) are computed, and the 6 idealised virtual cores
with a periphery (`IM_biface`, `IM_discoid`, `IM_discoid_unifacial`,
`IM_Levallois_convergent`, `IM_Levallois_laminar`,
`IM_Levallois_preferential`). `IM_discoid` and `IM_discoid_unifacial` are the
same model with different scar sets, so they share one outline, written once
under each ID.

A curve was traced along the periphery of each core model with the Curves
function of Geomagic Wrap (following Zhao et al. 2026) and exported as
B-spline segments; each segment was sampled at 300 points and the segments
were joined end to end into one closed loop.

The outlines are in the same coordinate system as the scar coordinates in
`Scar_orientation_data.xlsx`, so the two can be used together directly.

| Column | Meaning |
|---|---|
| `ID` | Core ID, as in `Scar_orientation_data.xlsx` |
| `point` | Order of the point along the outline, from 1 |
| `X`, `Y`, `Z` | Coordinates of the point (mm, 10 decimal places) |

Each outline is a closed loop: the points are in order along the periphery and
the last point connects back to the first, which is not repeated at the end.
132,460 points in all, 299 to 7,176 per core.

## References

Li, H., Li, Y., Yu, L., Tu, H., Zhang, Y., Sumner, A., Kuman, K., 2022.
Continuous technological and behavioral development of late Pleistocene
hominins in central South China: multidisciplinary analysis at Sandinggai.
Quaternary Science Reviews. https://doi.org/10.1016/j.quascirev.2022.107850

Lin, S.C., Clarkson, C., Julianto, I.M.A., Ferdianto, A., Jatmiko, Sutikna,
T., 2024. A new method for quantifying flake scar organisation on cores using
orientation statistics. Journal of Archaeological Science 167, 105998.
https://doi.org/10.1016/j.jas.2024.105998

Xiao, P., Li, H., Marwick, B., 2027. Characterizing core morphology and scar
patterning within a unified spherical harmonic framework. Journal of
Archaeological Method and Theory. https://doi.org/10.1007/s10816-026-09828-7

Xiao, P., Marwick, B., 2026. spharmlithic: Spherical harmonic analysis of
lithic morphology and flaking. R package version 0.1.0.
https://github.com/PeiyuanXiao/spharmlithic

Ye, Z., Lin, S.C., Marwick, B., 2025. Workflow for marking and exporting lithic
scar orientations using Geomagic Wrap and Rhino. protocols.io.
https://doi.org/10.17504/protocols.io.rm7vz1dj8lx1/v1

Zhao, Y., Li, Z., Zhang, H., Shao, X., Cai, H., Cui, Y., Li, Y., Cheng, H.,
Hou, Z., Bae, C.J., Stewart, B.A., 2026. Earliest centripetal flaking system
in eastern Eurasia reveals human behavioral complexity in late Middle
Pleistocene China. Journal of Human Evolution.
https://doi.org/10.1016/j.jhevol.2026.103841
