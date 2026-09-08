"""pgird_viz.py -- what P_gird actually sees.

P_gird = 2 (lam2 - lam3) of T = mean(r_hat r_hat^T), r_hat_i = unit(S_i - mean(S)).
The index is one number; this script draws the point cloud behind it, so the
reading can be checked by eye before it is used as a gate on alpha_med.

[1] GALLERY   six real specimens spanning P_gird = 0.998 .. 0.002, each shown
    twice: looking down the fitted ring normal (e1 x e2) and edge-on (e1 x e3).
    Start points are centred on their own centroid and divided by the mean
    start-to-centroid distance, so the dashed unit circle is that mean radius and
    the six panels share one scale.  A ring sits on the circle in the top view and
    collapses to a flat band in the side view; a single-platform cloud fills the
    disc in both.
[2] RANKING   every specimen in the file ranked on P_gird, split into ideal
    models / peripheral EXP / other EXP / SDG, with the PGIRD_MIN = 0.5 gate drawn.
    Shows which core types the gate actually removes.

No new parameter: the eigen-decomposition is the one in alpha_theta_map.py:82.
Input: Scar_orientation_data.xlsx (ID, Start_*, End_*, Typology).
Output: pgird_viz/ -- 2 figures (png at 300 dpi + pdf) and the backing CSV.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUT_DIR = ROOT / "pgird_viz"
OUT_DIR.mkdir(exist_ok=True)

XLSX_CANDIDATES = [
    ROOT.parent / "data/raw/Scar_orientation_data.xlsx",   # this project (preferred)
    ROOT / "Scar_orientation_data.xlsx",
    ROOT.parent / "SPHARM_analysis/analysis/data/raw_data/Scar_orientation_data.xlsx",
    Path("H:/SPHARM_analysis/analysis/data/raw_data/Scar_orientation_data.xlsx"),
]

PGIRD_MIN = 0.5
LEVALLOIS_MERGE = {"Levallois convergent", "Levallois laminar",
                   "Levallois preferential", "Levallois recurrent"}

# the six panels: spread over the whole range, and chosen so the low end is the
# core types the gate is meant to catch (single platform, bipolar)
GALLERY = [
    ("IM_discoid",                   "ideal bifacial discoid"),
    ("EXP18_Discoid",                "EXP discoid"),
    ("EXP19_Levallois preferential", "EXP Levallois pref."),
    ("EXP15_Levallois convergent",   "EXP Levallois conv."),
    ("EXP58_Conical unidirectional", "EXP conical, 1 platform"),
    ("IM_cylindrical_bipolar",       "ideal cylindrical bipolar"),
]

C_OK, C_BAD, C_GUIDE = "#4A6E8A", "#802520", "#9A9A9A"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
    "axes.linewidth": 0.9, "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.width": 0.9, "ytick.major.width": 0.9,
    "font.size": 9, "axes.labelsize": 9.5, "legend.fontsize": 8.4,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})


def girdle_fit(S):
    """The alpha_theta_map.py ring fit, plus the eigen-frame for drawing."""
    R = S - S.mean(0)
    r = np.linalg.norm(R, axis=1)
    good = r > 1e-12
    if good.sum() < 3:
        return None
    R, r = R[good], r[good]
    U = R / r[:, None]
    lam, vec = np.linalg.eigh(U.T @ U / len(U))          # ascending
    E = vec[:, ::-1]                                      # columns e1, e2, e3
    return dict(n=int(good.sum()), lam1=float(lam[2]), lam2=float(lam[1]),
                lam3=float(lam[0]), P_gird=float(2.0 * (lam[1] - lam[0])),
                gap=float(lam[0] / lam[1]) if lam[1] > 1e-12 else np.nan,
                CV_r=float(r.std() / r.mean()),
                XYZ=(R @ E) / r.mean())                   # eigen-frame, mean r = 1


def group_of(sid, typ):
    if sid.startswith("IM_"):
        return "Ideal model"
    if sid.startswith("SDG"):
        return "SDG (archaeological)"
    return ("EXP peripheral" if typ == "Discoid" or typ in LEVALLOIS_MERGE
            else "EXP other")


# =============================================================================
# load
# =============================================================================

xlsx = next((p for p in XLSX_CANDIDATES if p.exists()), None)
if xlsx is None:
    raise SystemExit("Scar_orientation_data.xlsx not found -- stopping.")
xf = pd.ExcelFile(xlsx)
raw = pd.concat([xf.parse(s) for s in xf.sheet_names], ignore_index=True)
raw["ID"] = raw["ID"].astype(str).str.strip()

fits, rows = {}, []
for sid, g in raw.groupby("ID", sort=False):
    S0 = g[["Start_X", "Start_Y", "Start_Z"]].to_numpy(float)
    d = g[["End_X", "End_Y", "End_Z"]].to_numpy(float) - S0
    L = np.linalg.norm(d, axis=1)
    f = girdle_fit(S0[L > 1e-10])
    if f is None:
        continue
    typ = str(g["Typology"].iloc[0])
    typ = "" if typ == "nan" else typ
    fits[sid] = f
    rows.append(dict(ID=sid, Typology=typ, group=group_of(sid, typ), n=f["n"],
                     lam1=f["lam1"], lam2=f["lam2"], lam3=f["lam3"],
                     P_gird=f["P_gird"], gap=f["gap"], CV_r=f["CV_r"]))

df = pd.DataFrame(rows).sort_values("P_gird", ascending=False).reset_index(drop=True)
df["ring"] = df.P_gird >= PGIRD_MIN
df.to_csv(OUT_DIR / "pgird_values.csv", index=False)

print("=" * 78)
print(f"[0] {xlsx.name}: {len(df)} specimens with a usable start cloud")
print(df.groupby("group").agg(n=("ID", "size"), P_median=("P_gird", "median"),
                              P_min=("P_gird", "min"), P_max=("P_gird", "max"),
                              pass_gate=("ring", "sum"))
        .round(3).to_string())


# =============================================================================
# [1] gallery
# =============================================================================

missing = [s for s, _ in GALLERY if s not in fits]
if missing:
    raise SystemExit(f"gallery specimens not in the file: {missing}")

LIM = 1.85
fig, axes = plt.subplots(2, len(GALLERY), figsize=(13.6, 5.5))
th = np.linspace(0, 2 * np.pi, 400)

for j, (sid, label) in enumerate(GALLERY):
    f = fits[sid]
    X, Y, Z = f["XYZ"][:, 0], f["XYZ"][:, 1], f["XYZ"][:, 2]
    ok = f["P_gird"] >= PGIRD_MIN
    col = C_OK if ok else C_BAD

    for i, (ax, v, ylab) in enumerate(((axes[0, j], Y, "$e_2$"),
                                       (axes[1, j], Z, "$e_3$  (ring normal)"))):
        if i == 0:
            ax.plot(np.cos(th), np.sin(th), ls=(0, (4, 3)), lw=0.8,
                    color=C_GUIDE, zorder=1)
        else:
            ax.axhline(0, lw=0.8, ls=(0, (4, 3)), color=C_GUIDE, zorder=1)
        ax.scatter(X, v, s=26, color=col, alpha=.88, edgecolor="white",
                   linewidth=.5, zorder=3)
        ax.set_xlim(-LIM, LIM)
        ax.set_ylim(-LIM, LIM)
        ax.set_aspect("equal")
        ax.set_xticks([-1, 0, 1])
        ax.set_yticks([-1, 0, 1])
        if j == 0:
            ax.set_ylabel(ylab, labelpad=1)
        else:
            ax.set_yticklabels([])
        ax.set_xlabel("$e_1$", labelpad=1)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)

    if not ok:
        for ax in (axes[0, j], axes[1, j]):
            ax.set_facecolor("#F8F0EF")
    axes[0, j].set_title(f"{label}\n{sid}", fontsize=8.3, pad=7, color="#222222")
    axes[0, j].text(0.5, 0.985,
                    f"$P_{{gird}}$ = {f['P_gird']:.3f}" + ("" if ok else "\ngated out"),
                    transform=axes[0, j].transAxes, linespacing=1.3,
                    ha="center", va="top", fontsize=9.2, color=col, fontweight="bold")
    axes[1, j].text(0, -LIM * 0.99,
                    f"$\\lambda$ = {f['lam1']:.2f} / {f['lam2']:.2f} / {f['lam3']:.2f}"
                    f"\n$n$ = {f['n']} scars,  $CV_r$ = {f['CV_r']:.2f}",
                    ha="center", va="bottom", fontsize=7.6, color="#444444")

for ax, rlab in ((axes[0, 0], "top view\ndown the normal"),
                 (axes[1, 0], "side view\nedge-on")):
    ax.annotate(rlab, xy=(0, 0.5), xycoords="axes fraction", xytext=(-40, 0),
                textcoords="offset points", fontsize=8.2, rotation=90,
                ha="center", va="center", color="#222222")

fig.suptitle("What $P_{gird}$ sees: the start points of one core, centred and scaled "
             "by their mean radius (dashed = that mean radius)", fontsize=10.5, y=0.985)
fig.text(0.5, 0.012,
         "A ring sits on the dashed circle and flattens to a band edge-on "
         "($\\lambda_3 \\to 0$, $P_{gird} \\to 1$).  A one-platform or bipolar cloud keeps "
         "depth in every view ($\\lambda_2 \\approx \\lambda_3$, $P_{gird} \\to 0$), so its "
         "centroid is not a ring centre\nand the radius $\\hat{r}$ that $\\alpha$ is measured "
         f"against loses its meaning -- hence the gate at $P_{{gird}} \\geq {PGIRD_MIN}$.",
         ha="center", va="bottom", fontsize=8.2, color="#333333")
fig.subplots_adjust(left=0.078, right=0.995, top=0.840, bottom=0.150,
                    wspace=0.10, hspace=0.30)
for ext in ("png", "pdf"):
    fig.savefig(OUT_DIR / f"pgird_gallery.{ext}", dpi=300)
plt.close(fig)

print("\n" + "=" * 78)
print("[1] gallery")
print(df[df.ID.isin([s for s, _ in GALLERY])]
      [["ID", "Typology", "n", "lam1", "lam2", "lam3", "P_gird", "CV_r", "ring"]]
      .round({"lam1": 3, "lam2": 3, "lam3": 3, "P_gird": 3, "CV_r": 3})
      .to_string(index=False))


# =============================================================================
# [2] ranking
# =============================================================================

G_ORDER = ["Ideal model", "EXP peripheral", "EXP other", "SDG (archaeological)"]
G_COL = {"Ideal model": "#1A1A1A", "EXP peripheral": C_OK,
         "EXP other": "#C08A2E", "SDG (archaeological)": "#7A7A7A"}
G_MK = {"Ideal model": "*", "EXP peripheral": "o", "EXP other": "s",
        "SDG (archaeological)": "D"}
G_SZ = {"Ideal model": 200, "EXP peripheral": 46, "EXP other": 40,
        "SDG (archaeological)": 18}
RNG = np.random.default_rng(7)

fig, ax = plt.subplots(figsize=(10.6, 3.7))
ax.axvspan(-0.03, PGIRD_MIN, color=C_BAD, alpha=.07, zorder=0)
ax.axvline(PGIRD_MIN, color=C_BAD, lw=1.2, ls="--", zorder=2)
for k, gname in enumerate(G_ORDER):
    g = df[df.group == gname]
    row = len(G_ORDER) - 1 - k
    y = row + RNG.uniform(-.20, .20, len(g))
    ax.scatter(g.P_gird, y, s=G_SZ[gname], marker=G_MK[gname], color=G_COL[gname],
               alpha=.88, edgecolor="white", linewidth=.4, zorder=3)
    ax.text(1.045, row, f"{int(g.ring.sum())}/{len(g)}", va="center",
            fontsize=8.6, color=G_COL[gname])
for sid, _ in GALLERY:
    r = df[df.ID == sid].iloc[0]
    row = len(G_ORDER) - 1 - G_ORDER.index(r.group)
    ax.annotate("", xy=(r.P_gird, row + .32), xytext=(r.P_gird, row + .58),
                arrowprops=dict(arrowstyle="-|>", color="#333333", lw=.8))
ax.text(1.045, len(G_ORDER) - .55, "pass", va="center", fontsize=8.2, color="#333333")
ax.set_yticks(range(len(G_ORDER)))
ax.set_yticklabels(G_ORDER[::-1], fontsize=9)
ax.set_xlim(-0.03, 1.03)
ax.set_ylim(-0.62, len(G_ORDER) - 0.30)
ax.set_xlabel("$P_{gird} = 2(\\lambda_2 - \\lambda_3)$          "
              "0 = cluster or line   $\\rightarrow$   1 = ring")
ax.text(PGIRD_MIN - 0.015, len(G_ORDER) - 0.45, f"gate  {PGIRD_MIN}", ha="right",
        va="center", fontsize=8.6, color=C_BAD)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.set_title("Every specimen ranked on $P_{gird}$   "
             "(arrows mark the six panels above)", fontsize=10.5, pad=8)
fig.subplots_adjust(left=0.175, right=0.925, top=0.850, bottom=0.180)
for ext in ("png", "pdf"):
    fig.savefig(OUT_DIR / f"pgird_ranking.{ext}", dpi=300)
plt.close(fig)

print("\n" + "=" * 78)
print(f"[2] ranking; gate at P_gird >= {PGIRD_MIN}")
for gname in G_ORDER:
    g = df[df.group == gname]
    print(f"    {gname:<22} n = {len(g):>3}   pass {int(g.ring.sum()):>3}   "
          f"median {g.P_gird.median():.3f}   "
          f"range {g.P_gird.min():.3f}-{g.P_gird.max():.3f}")
gated = df[(~df.ring) & (df.group == "EXP peripheral")]
print("    peripheral EXP cores gated out: "
      + (", ".join(f"{r.ID} ({r.P_gird:.3f})" for _, r in gated.iterrows()) or "none"))
print(f"\n    figures + CSV -> {OUT_DIR}")
print("=" * 78)
