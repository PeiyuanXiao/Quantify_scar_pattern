"""tools/make_python_reference.py -- freeze the OLD Python results as the
port-verification reference.

The five debitage parameters were originally computed in Python. This script
re-computes them with the original code, lifted verbatim from the scripts named
against each function below, and writes the values to

    results/python_reference/params_python.csv       one row per specimen
    results/python_reference/align_svd_python.csv    one row per scar

R/verify/01_verify_port.R then recomputes the same quantities in R and reports
the maximum absolute difference per parameter. Nothing in this file is new
maths: if a number here disagrees with the R port, the disagreement is real.

Before writing, the script cross-checks itself against the CSVs the original
scripts actually left on disk (diagnostics/pgird_viz/, and
archive/alpha_theta_map|psi_output|param_matrix/). Those checks must pass at 0 for this file to be a fair
reference at all.

Run:  py tools/make_python_reference.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
XLSX = ROOT / "data" / "raw" / "Scar_orientation_data.xlsx"
OUT_DIR = ROOT / "results" / "python_reference"
OUT_DIR.mkdir(parents=True, exist_ok=True)

LEN_MIN = 1e-10      # zero-length scars only -- no physical length threshold
RAD_MIN = 1e-12
PGIRD_MIN = 0.5
GAP_MAX = 0.7


# --- verbatim from the original scripts --------------------------------------

def direction_stats(D):
    """psi_pd_test.py:119 / param_matrix.py:97 -- SPI and Iso.

    The first return value was called `Rbar` everywhere until 2026-09-09 and
    is called `SPI` from then on. Same quantity, same code: the resultant
    length of the unit removal directions, which is the unit-vector Scar
    Pattern Index of Clarkson et al. (2006). The archived CSVs this file
    cross-checks against still carry the `Rbar` column name, so the mappings
    below name the new column on the left and the archived one on the right.
    """
    tau = np.sort(np.linalg.eigvalsh(D.T @ D / len(D)))[::-1]
    return float(np.linalg.norm(D.mean(0))), float(tau[2] / tau[0])


def unit_rows(A):
    """alpha_validity.py:111."""
    return A / np.linalg.norm(A, axis=1, keepdims=True)


def ring_stats(S, D):
    """P_gird, gap, PRA and both centripetality definitions in one ring fit.

    alpha_med -- ring_stats() in alpha_theta_map.py:83. SUPERSEDED: it takes the
                 angle between the raw v_hat and r_hat, so it reports
                 cos(alpha_raw) = cos(PRA) * cos(CPI) and mixes centripetality
                 with the out-of-plane inclination that PRA already measures.
                 Kept here as the provenance of the earlier recorded values, no
                 longer ported to R.
    CPI       -- the CEILING block of alpha_validity.py:277-286, which projects
                 BOTH vectors into the ring plane first. This is the definition
                 R/debitage_params/cpi.R ports. Called `alpha_inplane` in the
                 archived outputs, and `PRA` was `theta0`/`theta_0` there.
    """
    R = S - S.mean(0)
    r = np.linalg.norm(R, axis=1)
    good = r > RAD_MIN
    if good.sum() < 3:
        return None
    U, V = R[good] / r[good, None], D[good]
    lam, vec = np.linalg.eigh(U.T @ U / len(U))     # ascending
    n_hat = vec[:, 0]
    alpha = np.degrees(np.arccos(np.clip((U * V).sum(1), -1.0, 1.0)))
    pra = np.degrees(np.arcsin(np.clip(np.abs(V @ n_hat), 0.0, 1.0)))

    Vp = unit_rows(V - np.outer(V @ n_hat, n_hat))
    Up = unit_rows(U - np.outer(U @ n_hat, n_hat))
    cpi = np.degrees(np.arccos(np.clip((Vp * Up).sum(1), -1.0, 1.0)))

    lam3, lam2, lam1 = float(lam[0]), float(lam[1]), float(lam[2])
    return dict(n_used=int(good.sum()), lam1=lam1, lam2=lam2, lam3=lam3,
                P_gird=2.0 * (lam2 - lam3),
                gap=(lam3 / lam2) if lam2 > 1e-12 else np.nan,
                alpha_med=float(np.median(alpha)),
                CPI=float(np.median(cpi)),
                PRA=float(np.median(pra)))


def rot_to(a, b):
    """p_block_test.py:60."""
    a = a / np.linalg.norm(a)
    b = b / np.linalg.norm(b)
    c = a @ b
    if c < -1 + 1e-10:
        perp = np.array([1., 0, 0]) if abs(a[0]) < 0.9 else np.array([0., 1, 0])
        v = perp - (perp @ a) * a
        v /= np.linalg.norm(v)
        return 2 * np.outer(v, v) - np.eye(3)
    if c > 1 - 1e-10:
        return np.eye(3)
    v = np.cross(a, b)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K * ((1 - c) / (v @ v))


def align_svd(g):
    """p_block_test.py:74, minus the Norm_* fallback the R form does not have.

    Replicates align_svd.R: normal -> z, centroid -> origin, main axis -> x.
    """
    S0 = g[["Start_X", "Start_Y", "Start_Z"]].to_numpy(float)
    E0 = g[["End_X", "End_Y", "End_Z"]].to_numpy(float)
    d = E0 - S0
    L = np.linalg.norm(d, axis=1)
    ok = L > LEN_MIN
    D = np.zeros_like(d)
    D[ok] = d[ok] / L[ok, None]
    if ok.sum() < 3:
        return None
    normal = np.linalg.svd(D[ok], full_matrices=False)[2][2]
    normal = normal / np.linalg.norm(normal)
    if normal[2] < 0:
        normal = -normal
    R1 = rot_to(normal, np.array([0., 0, 1]))
    S, E, Dr = S0 @ R1.T, E0 @ R1.T, D @ R1.T
    ctr = np.concatenate([S, E]).mean(0)
    S = S - ctr
    main = np.linalg.svd(Dr[:, :2], full_matrices=False)[2][0]
    if main @ Dr[:, :2].mean(0) < 0:
        main = -main
    th = np.arctan2(main[1], main[0])
    c, s = np.cos(-th), np.sin(-th)
    R2 = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.]])
    return S @ R2.T, Dr @ R2.T, L


def block_of(sid):
    if sid.startswith("IM_"):
        return "IM"
    if sid.startswith("SDG"):
        return "SDG"
    return "EXP"


# --- load ---------------------------------------------------------------------

if not XLSX.exists():
    raise SystemExit(f"{XLSX} not found -- run tools/reorganize.sh first.")

xf = pd.ExcelFile(XLSX)
raw = pd.concat([xf.parse(s) for s in xf.sheet_names], ignore_index=True)
raw["ID"] = raw["ID"].astype(str).str.strip()

param_rows, align_rows, skipped_align = [], [], []

for sid, g in raw.groupby("ID", sort=False):
    S0 = g[["Start_X", "Start_Y", "Start_Z"]].to_numpy(float)
    d = g[["End_X", "End_Y", "End_Z"]].to_numpy(float) - S0
    L = np.linalg.norm(d, axis=1)
    ok = L > LEN_MIN
    S, D = S0[ok], d[ok] / L[ok, None]
    typ = str(g["Typology"].iloc[0]) if "Typology" in g.columns else ""
    typ = "" if typ == "nan" else typ

    SPI, Iso = (direction_stats(D) if len(D) else (np.nan, np.nan))
    rs = ring_stats(S, D) if len(S) else None

    param_rows.append(dict(
        ID=sid, block=block_of(sid), Typology=typ,
        n_scar=len(L), n_kept=int(ok.sum()),
        n_good=(rs["n_used"] if rs else 0),
        SPI=SPI, Iso=Iso,
        P_gird=(rs["P_gird"] if rs else np.nan),
        gap=(rs["gap"] if rs else np.nan),
        alpha_med=(rs["alpha_med"] if rs else np.nan),
        CPI=(rs["CPI"] if rs else np.nan),
        PRA=(rs["PRA"] if rs else np.nan)))

    al = align_svd(g)
    if al is None:
        skipped_align.append(sid)
        continue
    aS, aD, aL = al
    for i in range(len(aL)):
        align_rows.append(dict(ID=sid, scar=i + 1,
                               S_x=aS[i, 0], S_y=aS[i, 1], S_z=aS[i, 2],
                               D_x=aD[i, 0], D_y=aD[i, 1], D_z=aD[i, 2],
                               L=aL[i]))

params = pd.DataFrame(param_rows)
aligned = pd.DataFrame(align_rows)

# --- self-check against the CSVs the original scripts left on disk ------------

def cross_check(rel, mapping, key="ID"):
    """max |new - old| for each mapped column of a legacy output file.

    FIXED 2026-09-09. This used to merge the two frames with
    suffixes=("", "_old"), which renames only the RIGHT side on a name
    collision: a column present in both came back as the left (new) frame's
    column under the bare name, and the archived one as `<name>_old`. A mapping
    entry whose two names were equal -- {"Iso": "Iso"}, {"P_gird": "P_gird"},
    {"gap": "gap"}, {"alpha_med": "alpha_med"}, and {"Rbar": "Rbar"} before the
    SPI rename -- therefore read the SAME column for both sides and reported 0
    no matter what the archived file contained. Only the two mappings whose
    names differed (CPI -> alpha_inplane, PRA -> theta0) were ever real checks,
    which is exactly why every other column printed a clean 0.

    Each column is now merged on its own with the archived side renamed out of
    the way first, so a name collision is impossible and every entry is a real
    comparison.
    """
    p = ROOT / rel
    if not p.exists():
        print(f"  {rel:<45} absent -- skipped")
        return
    old = pd.read_csv(p)
    bits, n = [], 0
    for new_col, old_col in mapping.items():
        if old_col not in old.columns:
            bits.append(f"{new_col}: column absent")
            continue
        m = params[[key, new_col]].merge(
            old[[key, old_col]].rename(columns={old_col: "__archived"}),
            on=key, how="inner")
        n = len(m)
        a = pd.to_numeric(m[new_col], errors="coerce").to_numpy(float)
        b = pd.to_numeric(m["__archived"], errors="coerce").to_numpy(float)
        both = ~(np.isnan(a) | np.isnan(b))
        diff = np.max(np.abs(a[both] - b[both])) if both.any() else np.nan
        bits.append(f"{new_col}: {diff:.3e}")
    print(f"  {rel:<45} n = {n:3d}   " + ",  ".join(bits))


print("=" * 78)
print("[1] self-check: this extraction vs the CSVs the original scripts wrote")
print("    (all of these must be 0 -- the code below is the same code)")
cross_check("diagnostics/pgird_viz/pgird_values.csv",
            {"P_gird": "P_gird", "gap": "gap"})
cross_check("archive/alpha_theta_map/alpha_theta_values.csv",
            {"alpha_med": "alpha_med", "PRA": "theta0",
             "P_gird": "P_gird", "gap": "gap"})
cross_check("archive/psi_output/psi_pd_values.csv",
            {"SPI": "Rbar", "Iso": "Iso", "P_gird": "P_gird"})
cross_check("archive/alpha_validity/anchor_ceiling.csv",
            {"CPI": "alpha_inplane", "alpha_med": "alpha_med",
             "PRA": "theta0"})
cross_check("archive/param_matrix/param_values.csv",
            {"SPI": "Rbar", "Iso": "Iso", "P_gird": "P_gird",
             "alpha_med": "alpha_med"})

# --- write --------------------------------------------------------------------

params.to_csv(OUT_DIR / "params_python.csv", index=False)
aligned.to_csv(OUT_DIR / "align_svd_python.csv", index=False)

print()
print("=" * 78)
print("[2] written")
print(f"    results/python_reference/params_python.csv     "
      f"{len(params)} specimens "
      f"({', '.join(f'{k} {v}' for k, v in params.block.value_counts().items())})")
print(f"    results/python_reference/align_svd_python.csv  "
      f"{len(aligned)} scars, {aligned.ID.nunique()} specimens")
if skipped_align:
    print(f"    align_svd skipped ({len(skipped_align)} specimens with < 3 usable "
          f"scars): {', '.join(skipped_align)}")
print()
print("    in-domain counts: "
      f"P_gird >= {PGIRD_MIN}: {int((params.P_gird >= PGIRD_MIN).sum())}; "
      f"also gap <= {GAP_MAX}: "
      f"{int(((params.P_gird >= PGIRD_MIN) & (params.gap <= GAP_MAX)).sum())}")
