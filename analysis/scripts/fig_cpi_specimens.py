"""fig_cpi_specimens.py -- the two CPI/PRA figures of Section 4.2.

    figures/fig_cpi_experimental.png  experimental cores: mean against GMD of CPI
                                      and PRA, marginal box plots by type with
                                      Welch's t test, and four specimens in plan view
    figures/fig_cpi_sandinggai.png    Sandinggai peripherally exploited cores: the
                                      same scatter plots without a group comparison,
                                      and four specimens in plan view

Run from the project root:  python analysis/scripts/fig_cpi_specimens.py
Needs pandas, numpy, scipy, matplotlib and openpyxl. Reads data/raw/outlines.csv,
data/raw/Scar_orientation_data.xlsx, results/angle_summary/cpi_pra_descriptive.csv
and results/sandinggai_summary/sdg_cores.csv. This script sits outside the targets
pipeline for now; the per-core CPI and PRA it recomputes for the plan views are
checked against results/angle_summary/cpi_pra_descriptive.csv before drawing.

House style follows R/palette.R and make_theme_fig(): Arial (Liberation Sans as a
metric-compatible fallback), axis titles 7.5 pt, tick labels 6.5 pt, panel letters
10 pt bold, a grey30 frame of 0.5 pt, no grid, figures 190 mm wide at 600 dpi.
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from scipy import stats

ROOT = Path(os.environ.get("QSP_ROOT", Path(__file__).resolve().parents[2]))
OUT_DIR = Path(os.environ.get("QSP_FIG_DIR", ROOT / "figures"))

# ---- house style (R/palette.R) ------------------------------------------------
PAL_TYPE = {"Levallois": "#8D2934", "Discoid": "#B49A58"}
COL_SDG = "#226A68"
COL_DARK = "#333333"
FRAME = "#4D4D4D"                       # grey30
PRA_RAMP = ["#8BA2B5", "#94838C", "#9D575F"]   # the PRA bar of Fig. 1
FS_TITLE, FS_TICK, FS_LETTER = 7.5, 6.5, 10
MM = 1 / 25.4
FIG_W = 190 * MM
DPI = 600


def _font():
    names = {f.name for f in font_manager.fontManager.ttflist}
    for name in ("Arial", "Liberation Sans", "Arimo"):
        if name in names:
            return name
    return "DejaVu Sans"


FONT = _font()
plt.rcParams.update({
    "font.family": FONT, "font.size": FS_TITLE,
    "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": f"{FONT}:italic",
    "axes.linewidth": 0.5, "axes.edgecolor": FRAME, "axes.labelsize": FS_TITLE,
    "axes.labelpad": 2.5, "axes.grid": False,
    "xtick.labelsize": FS_TICK, "ytick.labelsize": FS_TICK,
    "xtick.color": FRAME, "ytick.color": FRAME,
    "xtick.labelcolor": "black", "ytick.labelcolor": "black",
    "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 72 / 25.4, "ytick.major.size": 72 / 25.4,      # 1 mm
    "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
    "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "legend.fontsize": FS_TITLE,
    "savefig.dpi": DPI, "pdf.fonttype": 42,
})
PRA_CMAP = LinearSegmentedColormap.from_list("pra", PRA_RAMP)
PRA_NORM = Normalize(0, 90)


def p_label(p):
    return r"$\it{p}$ " + (f"< 0.001" if p < 0.001 else f"= {p:.3f}")


def int_ticks(ax):
    from matplotlib.ticker import MaxNLocator
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6, integer=True, steps=[1, 2, 5, 10]))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=6, integer=True, steps=[1, 2, 5, 10]))


def letter(ax, s, dx=-0.17, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=FS_LETTER, fontweight="bold",
            ha="left", va="bottom")


# ---- data -----------------------------------------------------------------------
def load():
    ol = pd.read_csv(ROOT / "data/raw/outlines.csv", dtype={"ID": str})
    xl = pd.ExcelFile(ROOT / "data/raw/Scar_orientation_data.xlsx")
    raw = pd.concat([pd.read_excel(xl, s) for s in xl.sheet_names], ignore_index=True)
    raw["ID"] = raw["ID"].astype(str).str.strip()
    desc = pd.read_csv(ROOT / "results/angle_summary/cpi_pra_descriptive.csv")
    sdg = pd.read_csv(ROOT / "results/sandinggai_summary/sdg_cores.csv")
    return ol, raw, desc, sdg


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


# ---- drawing pieces ---------------------------------------------------------------
def plan_view(ax, ol, raw, row, num, title, sub, title_col="black"):
    b, S, E, cpi, pra = scars(ol, raw, row.ID)
    assert abs(cpi.mean() - row.CPI_mean) < 1e-6 and abs(pra.mean() - row.PRA_mean) < 1e-6, row.ID
    B, c = b["B"], b["c"]
    to2 = lambda P: (P - c) @ B[:2].T
    loop, s2, e2 = to2(b["loop"]), to2(S), to2(E)
    side = np.sign(((S + E) / 2 - c) @ b["n"])
    ax.fill(loop[:, 0], loop[:, 1], color="#EDEDED", ec="#555555", lw=0.6, zorder=1)
    for i in np.argsort(side):                      # the far face first, the near face on top
        near = side[i] > 0
        ax.annotate("", xy=e2[i], xytext=s2[i], zorder=3 if near else 2,
                    arrowprops=dict(arrowstyle="-|>", lw=1.1 if near else 0.8,
                                    ls="-" if near else (0, (2.5, 1.5)),
                                    color=PRA_CMAP(PRA_NORM(pra[i])), mutation_scale=6.5,
                                    shrinkA=0, shrinkB=0))
    nf = side > 0
    ax.scatter(s2[nf, 0], s2[nf, 1], s=9, c="white", edgecolors=COL_DARK, linewidths=0.45, zorder=4)
    ax.scatter(s2[~nf, 0], s2[~nf, 1], s=6, c="#D0D0D0", edgecolors="#888888", linewidths=0.35, zorder=2.5)
    ax.scatter([0], [0], s=11, c="black", zorder=5)
    pts = np.vstack([loop, s2, e2])
    lim = np.abs(pts).max() * 1.05
    ybot = pts[:, 1].min()
    ax.set_xlim(-lim, lim)
    ax.set_ylim(min(-lim, ybot - 0.25 * lim), lim)
    x1, yb = lim * 0.98, ybot - 0.13 * lim
    ax.plot([x1 - 20, x1], [yb, yb], color="black", lw=1.0, solid_capstyle="butt")
    ax.text(x1 - 20 - 0.06 * lim, yb, "2 cm", ha="right", va="center", fontsize=FS_TICK)
    ax.text(0, 1.19, f"{num}  {title}", transform=ax.transAxes, fontsize=FS_TITLE, fontweight="bold",
            color=title_col, va="bottom")
    ax.text(0, 1.02, sub, transform=ax.transAxes, fontsize=FS_TICK, va="bottom", linespacing=1.15)
    ax.set_aspect("equal")
    ax.axis("off")


def key_row(fig, cell):
    """PRA colour bar and the line key for the two faces, under the specimens."""
    sub = GridSpecFromSubplotSpec(1, 5, subplot_spec=cell, width_ratios=[0.6, 1.1, 0.25, 1.1, 0.6])
    cax = fig.add_subplot(sub[0, 1])
    cb = fig.colorbar(ScalarMappable(norm=PRA_NORM, cmap=PRA_CMAP), cax=cax, orientation="horizontal")
    cb.outline.set_linewidth(0.4)
    cb.outline.set_edgecolor("#BDBDBD")
    cb.set_ticks([0, 45, 90])
    cb.set_ticklabels(["0", "45", "90"])
    cb.ax.tick_params(length=1.5, width=0.4, pad=1, labelsize=FS_TICK)
    cax.set_title("Scar PRA (°)", fontsize=FS_TITLE, loc="left", pad=2)
    kax = fig.add_subplot(sub[0, 3])
    kax.axis("off")
    h = [Line2D([], [], color=COL_DARK, lw=1.1), Line2D([], [], color=COL_DARK, lw=0.8, ls=(0, (2.5, 1.5))),
         Line2D([], [], marker="o", ls="none", mfc="black", mec="black", ms=3)]
    kax.legend(h, ["Scar on one side of the plane", "Scar on the other side", "Centre of the outline"],
               loc="center left", fontsize=FS_TICK, handlelength=2.2, borderaxespad=0, labelspacing=0.3)


# ---- Fig. 3: experimental cores -----------------------------------------------------
EXP_SPEC = ["EXP12", "EXP07", "EXP25", "EXP15"]      # ordered by PRA GMD


def fig_experimental(ol, raw, desc):
    e = desc[desc.assemblage == "EXP"].copy()
    e["sid"] = e.ID.str.split("_").str[0]
    e["grp"] = np.where(e.type.str.startswith("Levallois"), "Levallois", "Discoid")
    groups = ["Discoid", "Levallois"]
    gname = {"Discoid": "Discoidal", "Levallois": "Levallois"}
    nn = e.grp.value_counts()
    welch = {c: stats.ttest_ind(*(e.loc[e.grp == g, c] for g in groups), equal_var=False).pvalue
             for c in ["CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD"]}
    num = {s: str(k + 1) for k, s in enumerate(EXP_SPEC)}

    fig = plt.figure(figsize=(FIG_W, 148 * MM))
    outer = GridSpec(2, 1, figure=fig, height_ratios=[3.1, 1.75], hspace=0.36,
                     left=0.075, right=0.985, top=0.93, bottom=0.03)
    top = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.26)

    def panel(cell, xc, yc, xlabel, ylabel, let):
        sub = GridSpecFromSubplotSpec(2, 2, subplot_spec=cell, height_ratios=[1, 4.2], width_ratios=[4.2, 1],
                                      hspace=0.05, wspace=0.05)
        ax = fig.add_subplot(sub[1, 0])
        axt = fig.add_subplot(sub[0, 0], sharex=ax)
        axr = fig.add_subplot(sub[1, 1], sharey=ax)
        for g in groups:
            d = e[e.grp == g]
            ax.scatter(d[xc], d[yc], s=26, c=PAL_TYPE[g], alpha=0.8, linewidths=0, zorder=3,
                       label=f"{gname[g]} (n = {nn[g]})")
        for s in EXP_SPEC:
            r = e[e.sid == s].iloc[0]
            ax.scatter(r[xc], r[yc], s=70, facecolors="none", edgecolors="black", linewidths=0.7, zorder=4)
            ax.annotate(num[s], (r[xc], r[yc]), xytext=(4.5, 3.5), textcoords="offset points",
                        fontsize=FS_TICK, fontweight="bold", zorder=5)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.margins(x=0.06, y=0.09)
        int_ticks(ax)
        bp = dict(widths=0.55, patch_artist=True, showmeans=True, showfliers=True, whis=1.5,
                  flierprops=dict(marker="o", markersize=2.2, markerfacecolor="white", markeredgecolor="black", markeredgewidth=0.5),
                  boxprops=dict(facecolor="white", edgecolor="black", linewidth=0.5),
                  medianprops=dict(color="black", linewidth=1.2),
                  whiskerprops=dict(color="black", linewidth=0.5), capprops=dict(linewidth=0),
                  meanprops=dict(marker="o", markerfacecolor="black", markeredgecolor="black", markersize=2.8))
        bt = axt.boxplot([e.loc[e.grp == g, xc] for g in groups], positions=[0, 1], orientation="horizontal", **bp)
        br = axr.boxplot([e.loc[e.grp == g, yc] for g in groups], positions=[0, 1], orientation="vertical", **bp)
        for b in (bt, br):                 # group colour as a light fill, black outline as in the other box plots
            for patch, g in zip(b["boxes"], groups):
                patch.set_facecolor(matplotlib.colors.to_rgba(PAL_TYPE[g], 0.45))
        for a in (axt, axr):
            for sp in a.spines.values():
                sp.set_visible(False)
            a.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
        axt.set_ylim(-0.7, 1.7)
        axr.set_xlim(-0.7, 1.7)
        axt.set_title(p_label(welch[xc]), loc="right", fontsize=FS_TICK, pad=1)
        axr.set_xlabel(p_label(welch[yc]), fontsize=FS_TICK, labelpad=3)
        letter(axt, let, dx=-0.16, dy=0.75)
        return ax

    ax_a = panel(top[0, 0], "CPI_mean", "CPI_GMD", "CPI mean (°)", "CPI GMD (°)", "a")
    panel(top[0, 1], "PRA_mean", "PRA_GMD", "PRA mean (°)", "PRA GMD (°)", "b")
    h, l = ax_a.get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(0.06, 0.999), ncol=2, handletextpad=0.2,
               columnspacing=1.2, markerscale=1.0)

    bot = GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1], height_ratios=[1, 0.1], hspace=0.32)
    row = GridSpecFromSubplotSpec(1, 4, subplot_spec=bot[0], wspace=0.10)
    for k, s in enumerate(EXP_SPEC):
        r = e[e.sid == s].iloc[0]
        ax = fig.add_subplot(row[0, k])
        typ = "Discoidal" if r.grp == "Discoid" else "Levallois"
        plan_view(ax, ol, raw, r, num[s], f"{s}", f"{typ}, {int(r.n_scar)} scars\n"
                  f"CPI {r.CPI_mean:.0f}° / {r.CPI_GMD:.0f}°   PRA {r.PRA_mean:.0f}° / {r.PRA_GMD:.0f}°",
                  title_col=PAL_TYPE[r.grp])
    key_row(fig, bot[1])
    return fig, welch


# ---- Fig. 4: Sandinggai ---------------------------------------------------------------
SDG_SPEC = ["SDG_L4_1951", "SDG_L4_2004", "SDG_L4_4604", "SDG_L4_4583"]   # ordered by mean CPI
SDG_TYPES = ["Unifacial_centripetal", "Bifacial_centripetal", "Core_on_flake"]
SDG_NAME = {"Unifacial_centripetal": "Unifacial centripetal", "Bifacial_centripetal": "Bifacial centripetal",
            "Core_on_flake": "Core-on-flake"}
SDG_MK = {"Unifacial_centripetal": ("s", 22), "Bifacial_centripetal": ("D", 17), "Core_on_flake": ("o", 26)}


def fig_sandinggai(ol, raw, desc, sdg):
    m = desc[desc.assemblage == "SDG"].merge(sdg[["ID", "core_type"]], on="ID")
    m["lab"] = m.ID.str.replace("SDG_", "").str.replace("_", "-")
    num = {s: str(k + 1) for k, s in enumerate(SDG_SPEC)}

    fig = plt.figure(figsize=(FIG_W, 140 * MM))
    outer = GridSpec(2, 1, figure=fig, height_ratios=[2.9, 1.75], hspace=0.38,
                     left=0.075, right=0.985, top=0.92, bottom=0.03)
    top = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.26)

    def panel(cell, xc, yc, xlabel, ylabel, let):
        ax = fig.add_subplot(cell)
        for t in SDG_TYPES:
            d = m[m.core_type == t]
            mk, sz = SDG_MK[t]
            ax.scatter(d[xc], d[yc], s=sz, marker=mk, c=COL_SDG, alpha=0.8, linewidths=0, zorder=3,
                       label=f"{SDG_NAME[t]} (n = {len(d)})")
        for s in SDG_SPEC:
            r = m[m.ID == s].iloc[0]
            ax.scatter(r[xc], r[yc], s=70, facecolors="none", edgecolors="black", linewidths=0.7, zorder=4)
            ax.annotate(num[s], (r[xc], r[yc]), xytext=(4.5, 3.5), textcoords="offset points",
                        fontsize=FS_TICK, fontweight="bold", zorder=5)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.margins(x=0.06, y=0.09)
        int_ticks(ax)
        letter(ax, let, dx=-0.13, dy=1.02)
        return ax

    ax_a = panel(top[0, 0], "CPI_mean", "CPI_GMD", "CPI mean (°)", "CPI GMD (°)", "a")
    ax_a.axhline(30, color="#9E9E9E", ls=(0, (3, 2)), lw=0.5, zorder=0)
    ax_a.text(0.98, 30.8, "even spread from edge to centre", transform=ax_a.get_yaxis_transform(),
              ha="right", va="bottom", fontsize=FS_TICK, color="#6E6E6E")
    panel(top[0, 1], "PRA_mean", "PRA_GMD", "PRA mean (°)", "PRA GMD (°)", "b")
    h, l = ax_a.get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(0.06, 0.999), ncol=3, handletextpad=0.2,
               columnspacing=1.2)

    bot = GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1], height_ratios=[1, 0.1], hspace=0.32)
    row = GridSpecFromSubplotSpec(1, 4, subplot_spec=bot[0], wspace=0.10)
    for k, s in enumerate(SDG_SPEC):
        r = m[m.ID == s].iloc[0]
        ax = fig.add_subplot(row[0, k])
        plan_view(ax, ol, raw, r, num[s], r.lab, f"{SDG_NAME[r.core_type]}, {int(r.n_scar)} scars\n"
                  f"CPI {r.CPI_mean:.0f}° / {r.CPI_GMD:.0f}°   PRA {r.PRA_mean:.0f}° / {r.PRA_GMD:.0f}°")
    key_row(fig, bot[1])
    return fig


def main():
    ol, raw, desc, sdg = load()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    f3, _ = fig_experimental(ol, raw, desc)
    f3.savefig(OUT_DIR / "fig_cpi_experimental.png", dpi=DPI, facecolor="white")
    plt.close(f3)
    f4 = fig_sandinggai(ol, raw, desc, sdg)
    f4.savefig(OUT_DIR / "fig_cpi_sandinggai.png", dpi=DPI, facecolor="white")
    plt.close(f4)


if __name__ == "__main__":
    main()
