"""plane_viz.py -- the fitted ring plane, and whether it is trustworthy.

Companion to pgird_viz.py, same six specimens and the same palette.  The plane is
the one alpha_theta_map.py:82 fits: it passes through the start-point centroid and
its normal is the eigenvector of the smallest eigenvalue of T = mean(r_hat r_hat^T).
It exists only to give theta a reference -- theta_i = arcsin|v_hat_i . n_hat| -- so
the question the figure has to answer is not "where is the plane" but "is there a
plane at all, and is its normal pinned down".

Everything is drawn in the eigen-frame (e1, e2, e3 = n_hat) and divided by the mean
start-to-centroid distance, so the fitted plane is the horizontal plane z = 0 and the
normal is vertical in every panel.  The six panels are then directly comparable.

[A] row 1  start points, the fitted plane as a dashed disc, n_hat, and every removal
    v_hat drawn as a short segment from its own start point.  A removal lying in the
    plane is flat; theta is how far it lifts off.
[C] row 2  the normal is refit on N_BOOT resamples of the scars and the resampled
    normals are plotted orthographically around the original one.  A tight dot means
    the plane is pinned down; a smear means lam2 and lam3 are not separated and the
    normal is free to rotate -- which is exactly what gap = lam3/lam2 measures.

Colour follows the pipeline's own QC (qc_ok = P_gird >= 0.5 AND gap <= 0.7), so it
matches pgird_viz.py.  Note the two failure modes are different: EXP15 has a stable
normal and fails only because its start cloud is not a ring.

Input: Scar_orientation_data.xlsx (ID, Start_*, End_*, Typology).
Output: plane_viz/ -- 1 figure (png at 300 dpi + pdf) and the backing CSV.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RNG = np.random.default_rng(42)

ROOT = Path(__file__).resolve().parent
OUT_DIR = ROOT / "plane_viz"
OUT_DIR.mkdir(exist_ok=True)

XLSX_CANDIDATES = [
    ROOT.parent / "data/raw/Scar_orientation_data.xlsx",   # this project (preferred)
    ROOT / "Scar_orientation_data.xlsx",
    ROOT.parent / "SPHARM_analysis/analysis/data/raw_data/Scar_orientation_data.xlsx",
    Path("H:/SPHARM_analysis/analysis/data/raw_data/Scar_orientation_data.xlsx"),
]

PGIRD_MIN = 0.5         # below this the start cloud is not a ring
GAP_MAX = 0.7           # lam3/lam2 above this leaves the normal unstable
N_BOOT = 500

# same six specimens, same order, as pgird_viz.py
GALLERY = [
    ("IM_discoid",                   "ideal bifacial discoid"),
    ("EXP18_Discoid",                "EXP discoid"),
    ("EXP19_Levallois preferential", "EXP Levallois pref."),
    ("EXP15_Levallois convergent",   "EXP Levallois conv."),
    ("EXP58_Conical unidirectional", "EXP conical, 1 platform"),
    ("IM_cylindrical_bipolar",       "ideal cylindrical bipolar"),
]

C_OK, C_BAD, C_GUIDE = "#4A6E8A", "#802520", "#9A9A9A"
C_VEC = {"ok": "#7FA3BE", "bad": "#B5766D"}
TINT = "#F8F0EF"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
    "axes.linewidth": 0.9, "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.width": 0.9, "ytick.major.width": 0.9,
    "font.size": 9, "axes.labelsize": 9.5, "legend.fontsize": 8.4,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})


def plane_fit(S, D):
    """The alpha_theta_map.py ring fit, expressed in its own eigen-frame."""
    R = S - S.mean(0)
    r = np.linalg.norm(R, axis=1)
    good = r > 1e-12
    if good.sum() < 3:
        return None
    R, r, D = R[good], r[good], D[good]
    U = R / r[:, None]
    lam, vec = np.linalg.eigh(U.T @ U / len(U))          # ascending
    E = vec[:, ::-1]                                      # columns e1, e2, e3
    n_hat = vec[:, 0]
    theta = np.degrees(np.arcsin(np.clip(np.abs(D @ n_hat), 0.0, 1.0)))
    return dict(n=int(good.sum()), U=U, D=D, n_hat=n_hat, E=E,
                lam1=float(lam[2]), lam2=float(lam[1]), lam3=float(lam[0]),
                P_gird=float(2.0 * (lam[1] - lam[0])),
                gap=float(lam[0] / lam[1]) if lam[1] > 1e-12 else np.nan,
                theta0=float(np.median(theta)),
                XYZ=(R @ E) / r.mean(), VEC=D @ E)


def boot_normals(U, n_boot=N_BOOT):
    """Refit n_hat on resampled scars; sign-aligned to the full-sample normal."""
    lam, vec = np.linalg.eigh(U.T @ U / len(U))
    n0 = vec[:, 0]
    out = np.empty((n_boot, 3))
    for b in range(n_boot):
        idx = RNG.integers(0, len(U), len(U))
        Ub = U[idx]
        nb = np.linalg.eigh(Ub.T @ Ub / len(Ub))[1][:, 0]
        out[b] = nb if nb @ n0 >= 0 else -nb
    return out, n0


# =============================================================================
# load
# =============================================================================

xlsx = next((p for p in XLSX_CANDIDATES if p.exists()), None)
if xlsx is None:
    raise SystemExit("Scar_orientation_data.xlsx not found -- stopping.")
xf = pd.ExcelFile(xlsx)
raw = pd.concat([xf.parse(s) for s in xf.sheet_names], ignore_index=True)
raw["ID"] = raw["ID"].astype(str).str.strip()

fits = {}
for sid, g in raw.groupby("ID", sort=False):
    S0 = g[["Start_X", "Start_Y", "Start_Z"]].to_numpy(float)
    d = g[["End_X", "End_Y", "End_Z"]].to_numpy(float) - S0
    L = np.linalg.norm(d, axis=1)
    ok = L > 1e-10
    f = plane_fit(S0[ok], d[ok] / L[ok, None])
    if f is not None:
        fits[sid] = f

missing = [s for s, _ in GALLERY if s not in fits]
if missing:
    raise SystemExit(f"gallery specimens not in the file: {missing}")

rows = []
for sid, label in GALLERY:
    f = fits[sid]
    NB, n0 = boot_normals(f["U"])
    tilt = np.degrees(np.arccos(np.clip(np.abs(NB @ n0), 0.0, 1.0)))
    f["NB_xy"] = np.column_stack([NB @ f["E"][:, 0], NB @ f["E"][:, 1]])
    f["tilt"] = tilt
    f["qc_ok"] = (f["P_gird"] >= PGIRD_MIN) and (f["gap"] <= GAP_MAX)
    rows.append(dict(ID=sid, label=label, n=f["n"], lam1=f["lam1"], lam2=f["lam2"],
                     lam3=f["lam3"], P_gird=f["P_gird"], gap=f["gap"],
                     theta0=f["theta0"], tilt_med=float(np.median(tilt)),
                     tilt_p95=float(np.percentile(tilt, 95)), qc_ok=f["qc_ok"]))

tab = pd.DataFrame(rows)
tab.to_csv(OUT_DIR / "plane_values.csv", index=False)

print("=" * 78)
print(f"[0] {xlsx.name}; ring plane refit on {N_BOOT} bootstrap resamples per specimen")
print("    tilt = angle between a resampled normal and the full-sample normal")
print("\n" + tab[["ID", "n", "lam1", "lam2", "lam3", "P_gird", "gap", "theta0",
                  "tilt_med", "tilt_p95", "qc_ok"]]
      .rename(columns={"gap": "lam3_lam2"})
      .round({"lam1": 3, "lam2": 3, "lam3": 3, "P_gird": 3, "lam3_lam2": 3,
              "theta0": 1, "tilt_med": 1, "tilt_p95": 1}).to_string(index=False))


# =============================================================================
# figure
# =============================================================================

LIM3, VLEN = 1.55, 0.42
fig = plt.figure(figsize=(13.8, 6.5))
th = np.linspace(0, 2 * np.pi, 200)
disc_r = 1.28

for j, (sid, label) in enumerate(GALLERY):
    f = fits[sid]
    ok = f["qc_ok"]
    col, vcol = (C_OK, C_VEC["ok"]) if ok else (C_BAD, C_VEC["bad"])
    X, Y, Z = f["XYZ"][:, 0], f["XYZ"][:, 1], f["XYZ"][:, 2]
    V = f["VEC"]

    # --- [A] 3D: points, the fitted plane, n_hat, and the removals ------------
    ax = fig.add_subplot(2, len(GALLERY), j + 1, projection="3d")
    if not ok:
        ax.set_facecolor(TINT)
    for pane in (ax.xaxis, ax.yaxis, ax.zaxis):
        pane.set_pane_color((1, 1, 1, 0))
        pane._axinfo["grid"]["color"] = (0.90, 0.90, 0.90, 1)
        pane._axinfo["grid"]["linewidth"] = 0.5

    # the fitted plane, drawn as a rim + spokes so nothing is hidden behind a surface
    ax.plot(disc_r * np.cos(th), disc_r * np.sin(th), np.zeros_like(th),
            color=C_GUIDE, lw=0.9, ls=(0, (4, 3)), zorder=1)
    for a in np.arange(0, np.pi, np.pi / 6):
        ax.plot([-disc_r * np.cos(a), disc_r * np.cos(a)],
                [-disc_r * np.sin(a), disc_r * np.sin(a)], [0, 0],
                color=C_GUIDE, lw=0.4, alpha=.45, zorder=1)

    # every removal, from its own start point
    for k in range(len(X)):
        ax.plot([X[k], X[k] + VLEN * V[k, 0]], [Y[k], Y[k] + VLEN * V[k, 1]],
                [Z[k], Z[k] + VLEN * V[k, 2]], color=vcol, lw=1.0, alpha=.85, zorder=2)
    ax.scatter(X, Y, Z, s=17, color=col, alpha=.95, edgecolor="white",
               linewidth=.4, depthshade=False, zorder=3)

    # the normal
    ax.plot([0, 0], [0, 0], [0, 1.42], color="#1A1A1A", lw=1.6, zorder=4)
    ax.scatter([0], [0], [1.42], s=34, marker="^", color="#1A1A1A",
               depthshade=False, zorder=4)
    ax.text(0.10, 0.10, 1.46, "$\\hat{n}$", fontsize=9.5, color="#1A1A1A")

    ax.set_xlim(-LIM3, LIM3); ax.set_ylim(-LIM3, LIM3); ax.set_zlim(-LIM3, LIM3)
    ax.set_box_aspect((1, 1, 1), zoom=1.22)
    ax.view_init(elev=20, azim=-62)
    # the vertical scale is carried by the theta_0 annotation; bare ticks only clutter
    ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
    ax.set_title(f"{label}\n{sid}", fontsize=8.3, pad=-2, color="#222222")
    ax.text2D(0.5, -0.055,
              f"$P_{{gird}}$ = {f['P_gird']:.3f}   $\\lambda_3/\\lambda_2$ = {f['gap']:.3f}"
              f"\n$\\theta_0$ = {f['theta0']:.0f}$\\degree$",
              transform=ax.transAxes, ha="center", va="top", fontsize=8.2,
              color=col, fontweight="bold", linespacing=1.35)

    # --- [C] bootstrap normals ------------------------------------------------
    ax2 = fig.add_subplot(2, len(GALLERY), len(GALLERY) + j + 1)
    if not ok:
        ax2.set_facecolor(TINT)
    for deg in (30, 60, 90):
        ax2.plot(np.sin(np.radians(deg)) * np.cos(th),
                 np.sin(np.radians(deg)) * np.sin(th),
                 color=C_GUIDE, lw=0.7, ls=(0, (4, 3)), zorder=1)
        if j == 0:
            ax2.text(0, np.sin(np.radians(deg)), f"{deg}$\\degree$", fontsize=6.6,
                     color=C_GUIDE, ha="center", va="bottom", zorder=1)
    ax2.scatter([0], [0], s=38, marker="+", color="#1A1A1A", linewidth=1.1, zorder=2)
    ax2.scatter(f["NB_xy"][:, 0], f["NB_xy"][:, 1], s=9, color=col, alpha=.30,
                linewidth=0, zorder=3)
    ax2.set_xlim(-1.12, 1.12); ax2.set_ylim(-1.12, 1.12)
    ax2.set_aspect("equal")
    ax2.set_xticks([]); ax2.set_yticks([])
    for s in ("top", "right", "bottom", "left"):
        ax2.spines[s].set_visible(False)
    ax2.text(0, -1.10,
             f"tilt: median {np.median(f['tilt']):.1f}$\\degree$, "
             f"95th pct {np.percentile(f['tilt'], 95):.1f}$\\degree$",
             ha="center", va="bottom", fontsize=7.8, color="#444444")

fig.text(0.020, 0.720, "[A]  the fitted plane\nstart points, plane, $\\hat{n}$, and\n"
         "every removal $\\hat{v}$ lifting off it",
         fontsize=8.4, rotation=90, ha="center", va="center", color="#222222")
fig.text(0.020, 0.270, "[C]  is the normal pinned down?\n"
         f"{N_BOOT} bootstrap refits of $\\hat{{n}}$,\nseen looking down $\\hat{{n}}$",
         fontsize=8.4, rotation=90, ha="center", va="center", color="#222222")

fig.suptitle("The fitted ring plane and its stability   "
             "(drawn in the eigen-frame, so the plane is horizontal and "
             "$\\hat{n}$ vertical in every panel)", fontsize=10.5, y=0.975)
fig.text(0.5, 0.010,
         "[A] The plane is fitted from the start directions alone -- no landmark, no "
         "alignment.  $\\theta$ is how far a removal lifts out of it.\n"
         "[C] Each dot is $\\hat{n}$ refit on a resample of that core's scars, projected "
         "onto the plane; the cross is the full-sample normal.  A tight cluster means the "
         "plane is determined.\nWhen $\\lambda_2 \\approx \\lambda_3$ the normal is free to "
         "rotate and smears into a band -- that is what the "
         f"$\\lambda_3/\\lambda_2 \\leq {GAP_MAX}$ screen is for.\n"
         "Red = failed the pipeline QC.  EXP15 fails on $P_{gird}$ only: its normal is "
         "stable, its start cloud simply is not a ring.",
         ha="center", va="bottom", fontsize=8.2, color="#333333", linespacing=1.5)
fig.subplots_adjust(left=0.050, right=0.995, top=0.905, bottom=0.150,
                    wspace=0.06, hspace=0.30)
for ext in ("png", "pdf"):
    fig.savefig(OUT_DIR / f"plane_stability.{ext}", dpi=300)
plt.close(fig)

print("\n" + "=" * 78)
print("[1] reading the figure")
for _, r in tab.iterrows():
    verdict = ("plane determined" if r.tilt_p95 < 10 else
               "plane usable" if r.tilt_p95 < 30 else "normal free to rotate")
    print(f"    {r.ID:<30} gap = {r.gap:.3f}  tilt p95 = {r.tilt_p95:5.1f} deg  -> {verdict}")
print(f"\n    figure + CSV -> {OUT_DIR}")
print("=" * 78)
