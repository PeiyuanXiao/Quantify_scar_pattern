"""fig_cpi_specimens.py -- plan views of the specimens shown in Figs 3 and 4
(fig-angles and fig-sandinggai of the manuscript), as schematic assets for the
R figure scripts.

    figures/figure_assets/cpi_<specimen>.png   one plan view per specimen: the
        outline in the plane of intersection, each scar as an arrow from its start
        to its end coloured by its PRA, start points, and the centre of the
        outline. Transparent background, no text and no scale bar, drawn at its
        print size (set per figure in SPECIMENS; 600 dpi) so that its line widths are
        those of the printed figure.
    figures/figure_assets/cpi_specimens.csv    one row per asset: the figure and
        position it belongs to, its print size, the print scale (mm on the page
        per mm of the core, for the 2 cm scale bar that the R scripts draw) and the
        n, mean CPI and mean PRA recomputed here, which the R scripts check
        against results/angle_summary/cpi_pra_descriptive.csv.

The scatter panels, titles, scale bars and keys of the two figures are drawn in
R (analysis/scripts/fig_angles.R and fig_sandinggai.R), with the shared theme of
R/palette.R. This script sits outside the targets pipeline, like the other
sketches in figures/figure_assets; the pipeline tracks the folder as an input.

Run from the project root:  python analysis/scripts/fig_cpi_specimens.py
Needs pandas, numpy, matplotlib and openpyxl. Reads data/raw/outlines.csv,
data/raw/Scar_orientation_data.xlsx and results/angle_summary/cpi_pra_descriptive.csv.
The geometry reproduces R/outlines.R (outline_basis) and R/geometry.R
(ring_angles); the per-core mean CPI and PRA recomputed here must equal those of
cpi_pra_descriptive.csv before anything is drawn.
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize

ROOT = Path(os.environ.get("QSP_ROOT", Path(__file__).resolve().parents[2]))
OUT_DIR = Path(os.environ.get("QSP_ASSET_DIR", ROOT / "figures" / "figure_assets"))

# ---- specimens: figure, ids in order, print size (mm), face viewed ------------------
# The face viewed: "more" (the face that carries more scars), "fewer" (the face that
# carries fewer), or None (the side of the fitted normal); one value for the
# figure, or one per specimen.
# Fig. 3 (fig-angles): experimental cores, two discoidal then two Levallois, each
# type ordered by mean PRA (about 40 deg, then about 34 deg). A discoidal core is
# viewed from the face with more scars; a Levallois core from the face with fewer,
# its main flaking surface (the other face carries the preparation of the
# striking platforms).
# Fig. 4 (fig-sandinggai): Sandinggai cores classified as centripetal, ordered by
# mean CPI (from the most regular to the most varied), each viewed from the face
# that carries more scars (the flaked face of a unifacial core). Chosen so that
# every start lies inside the outline and is not covered by a later scar.
SPECIMENS = [
    ("fig_angles", ["EXP16", "EXP17", "EXP05", "EXP14"], (35.0, 28.0),
     {"EXP16": "more", "EXP17": "more", "EXP05": "fewer", "EXP14": "fewer"}),
    ("fig_sandinggai", ["SDG_L4_1951", "SDG_L4_2004", "SDG_L3_1416", "SDG_L4_4604"], (38.0, 31.0), "more"),
]

# ---- drawing constants (the colours of R/palette.R) --------------------------------
PAD = 0.8                               # free margin round the drawing, mm
DPI = 600
MM = 1 / 25.4
COL_DARK = "#333333"
PRA_RAMP = ["#8BA2B5", "#94838C", "#9D575F"]   # the PRA bar of Fig. 1; 0, 45 and 90 deg
PRA_CMAP = LinearSegmentedColormap.from_list("pra", PRA_RAMP)
PRA_NORM = Normalize(0, 90)
OUTLINE_FILL, OUTLINE_EDGE = "#EDEDED", "#555555"
LW_OUTLINE, LW_NEAR, LW_FAR = 0.6, 1.1, 0.8    # pt
DASH_FAR = (0, (2.5, 1.5))
HEAD = 6.5                                     # arrow head size, pt
TOL = 1e-6


# ---- data -----------------------------------------------------------------------
def load():
    ol = pd.read_csv(ROOT / "data/raw/outlines.csv", dtype={"ID": str})
    xl = pd.ExcelFile(ROOT / "data/raw/Scar_orientation_data.xlsx")
    raw = pd.concat([pd.read_excel(xl, s) for s in xl.sheet_names], ignore_index=True)
    raw["ID"] = raw["ID"].astype(str).str.strip()
    desc = pd.read_csv(ROOT / "results/angle_summary/cpi_pra_descriptive.csv")
    desc["sid"] = np.where(desc.assemblage == "EXP", desc.ID.str.split("_").str[0], desc.ID)
    return ol, raw, desc


def _resample(P, K=64):
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    keep = np.r_[True, np.diff(d) > 0]
    P, d = P[keep], d[keep]
    t = np.linspace(0, d[-1], K + 1)[:K]
    return np.column_stack([np.interp(t, d, P[:, j]) for j in range(3)])


def basis(ol, id_):
    """Plane fitted to 64 arc-length landmarks of the outline, and the area centroid
    of the outline in that plane (R/outlines.R: outline_basis)."""
    P = ol[ol.ID == id_].sort_values("point")[["X", "Y", "Z"]].to_numpy(float)
    loop = np.vstack([P, P[:1]])
    L = _resample(loop)
    c0 = L.mean(0)
    _, _, vt = np.linalg.svd(L - c0)
    B = vt.copy()
    if np.dot(np.cross(B[0], B[1]), B[2]) < 0:
        B[1] = -B[1]
    uv = ((loop - c0) @ B[:2].T)[:-1]
    x, y = uv[:, 0], uv[:, 1]
    x1, y1 = np.roll(x, -1), np.roll(y, -1)
    cr = x * y1 - x1 * y
    A = cr.sum() / 2
    ca = c0 + ((x + x1) * cr).sum() / (6 * A) * B[0] + ((y + y1) * cr).sum() / (6 * A) * B[1]
    return dict(loop=loop, B=B, n=B[2], c=ca)


def scars(ol, raw, id_):
    """Starts, ends, per-scar CPI and PRA of one core (R/geometry.R: ring_angles)."""
    b = basis(ol, id_)
    g = raw[raw.ID == id_]
    S = g[["Start_X", "Start_Y", "Start_Z"]].to_numpy(float)
    E = g[["End_X", "End_Y", "End_Z"]].to_numpy(float)
    v = E - S
    Lv = np.linalg.norm(v, axis=1)
    ok = Lv > 1e-9
    S, E, v = S[ok], E[ok], v[ok] / Lv[ok, None]
    n = b["n"]

    def proj(M):
        P = M - np.outer(M @ n, n)
        return P / np.linalg.norm(P, axis=1)[:, None]

    cpi = np.degrees(np.arccos(np.clip((proj(v) * proj(S - b["c"])).sum(1), -1, 1)))
    pra = np.degrees(np.arcsin(np.clip(np.abs(v @ n), 0, 1)))
    return b, S, E, cpi, pra


# ---- one plan view --------------------------------------------------------------
def plan_view(ol, raw, row, SPEC_W, SPEC_H, face=None):
    """Draw one specimen at its print size, viewed from `face` ("more", "fewer" or
    None); returns the figure, the print scale (mm on the page per mm of the core)
    and the values to check."""
    b, S, E, cpi, pra = scars(ol, raw, row.ID)
    assert len(cpi) == row.n_cpi, row.ID
    assert abs(cpi.mean() - row.CPI_mean) < TOL and abs(pra.mean() - row.PRA_mean) < TOL, row.ID
    B, c = b["B"].copy(), b["c"]
    side = np.sign(((S + E) / 2 - c) @ B[2])            # which side of the plane each scar lies on
    # face: view the core from the face that carries more scars (the flaked face of
    # a unifacial core) or fewer (the main flaking surface of a Levallois core):
    # flip the normal and one in-plane axis (a mirror image of the other view);
    # CPI and PRA do not depend on this choice
    assert face in (None, "more", "fewer"), face
    n_near, n_far = (side > 0).sum(), (side < 0).sum()
    if (face == "more" and n_near < n_far) or (face == "fewer" and n_near > n_far):
        B[1], B[2], side = -B[1], -B[2], -side
    to2 = lambda P: (P - c) @ B[:2].T
    loop, s2, e2 = to2(b["loop"]), to2(S), to2(E)

    # print scale: the drawing (outline, starts and ends) fills the canvas less PAD
    pts = np.vstack([loop, s2, e2])
    lo, hi = pts.min(0), pts.max(0)
    scale = min((SPEC_W - 2 * PAD) / (hi[0] - lo[0]), (SPEC_H - 2 * PAD) / (hi[1] - lo[1]))
    mid = (lo + hi) / 2
    half = np.array([SPEC_W, SPEC_H]) / 2 / scale

    fig = plt.figure(figsize=(SPEC_W * MM, SPEC_H * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.fill(loop[:, 0], loop[:, 1], color=OUTLINE_FILL, ec=OUTLINE_EDGE, lw=LW_OUTLINE, zorder=1)
    for i in np.argsort(side):                          # the far side first, the near side on top
        near = side[i] > 0
        ax.annotate("", xy=e2[i], xytext=s2[i], zorder=3 if near else 2,
                    arrowprops=dict(arrowstyle="-|>", lw=LW_NEAR if near else LW_FAR,
                                    ls="-" if near else DASH_FAR,
                                    color=PRA_CMAP(PRA_NORM(pra[i])), mutation_scale=HEAD,
                                    shrinkA=0, shrinkB=0))
    nf = side > 0
    ax.scatter(s2[nf, 0], s2[nf, 1], s=9, c="white", edgecolors=COL_DARK, linewidths=0.45, zorder=4)
    ax.scatter(s2[~nf, 0], s2[~nf, 1], s=6, c="#D0D0D0", edgecolors="#888888", linewidths=0.35, zorder=2.5)
    ax.scatter([0], [0], s=11, c="black", linewidths=0, zorder=5)
    ax.set_xlim(mid[0] - half[0], mid[0] + half[0])
    ax.set_ylim(mid[1] - half[1], mid[1] + half[1])
    ax.set_aspect("equal")
    ax.axis("off")
    return fig, scale, len(cpi), cpi.mean(), pra.mean()


def main():
    ol, raw, desc = load()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    for figure, ids, (w, h), face in SPECIMENS:
        for k, sid in enumerate(ids, start=1):
            r = desc[desc.sid == sid]
            assert len(r) == 1, sid
            r = r.iloc[0]
            f = face[sid] if isinstance(face, dict) else face
            fig, scale, n, cpi_m, pra_m = plan_view(ol, raw, r, w, h, f)
            name = f"cpi_{sid}.png"
            fig.savefig(OUT_DIR / name, dpi=DPI, transparent=True)
            plt.close(fig)
            rows.append(dict(figure=figure, order=k, ID=r.ID, specimen=sid, file=name,
                             width_mm=w, height_mm=h, dpi=DPI, mm_per_mm=scale,
                             n_cpi=n, CPI_mean=cpi_m, PRA_mean=pra_m))
            print(f"{figure:15s} {k}  {sid:12s} n = {n:2d}  CPI mean {cpi_m:7.3f}  "
                  f"PRA mean {pra_m:6.3f}  scale {scale:.3f}  -> {name}")
    pd.DataFrame(rows).to_csv(OUT_DIR / "cpi_specimens.csv", index=False)
    print(f"wrote {len(rows)} plan views and cpi_specimens.csv to {OUT_DIR}")


if __name__ == "__main__":
    main()
