#!/usr/bin/env python3
"""ESH1 auxiliary, DESCRIPTIVE ONLY (FROZEN_CRITERIA.md: NOT EVALUABLE for a graded word):
 (1) DES Y3 x eRASS1 (Grandis et al. 2024, arXiv 2402.08455) fig. raw_gt.pdf: |raw g_t| in 5 z x 5 richness bins, no error bars, raw.
     Read: the log-slope of g_t between the anchor band (0.5-1.4 Mpc) and the outer band (1.9-3.05 Mpc), physical at h 0.7
     (R [h^-1 Mpc] / 0.7), per panel and richness bin; positive points only. g_t's radial shape is Delta Sigma's shape for a stack
     whose Sigma_cr weighting is radius independent (member contamination, 1-5 % at 1 Mpc, ignored).
 (2) KiDS team (Kleinebreil et al. 2024, arXiv 2402.08456) fig. comp_KiDS_DES_means.pdf: (DS_DES - DS_KiDS) / DS_DES for 125 eRASS1
     clusters seen by both surveys, per KiDS tomographic bin. Read: inverse-variance mean at R <= 1.0 h^-1 Mpc and at R >= 1.6 h^-1 Mpc
     (2.3 Mpc physical and beyond).
    python3 -I esh1_aux.py <src_2402.08455 dir> <src_2402.08456 Images dir>
Writes esh1_aux.json, esh1_aux.out."""
import os, sys, json, math, importlib.util, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("pdfvec", os.path.join(os.path.dirname(HERE), "OCS1_independent_outer_cluster_shear", "tools", "pdfvec.py"))
PV = importlib.util.module_from_spec(spec); spec.loader.exec_module(PV)
import fitz
LOG = []; RES = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
# ---------------- (1) DES raw g_t
f = os.path.join(sys.argv[1], "raw_gt.pdf")
COL = {"3-16": (0.001, 0.0, 0.014), "16-26": (0.232, 0.06, 0.438), "26-38": (0.55, 0.161, 0.506), "38-55": (0.869, 0.288, 0.409), "55-250": (0.995, 0.624, 0.427)}
ZL = ["0.10-0.19", "0.19-0.27", "0.27-0.35", "0.35-0.48", "0.48-0.80"]
Y = PV.LogAxis([162.1, 113.18, 64.27], [1e-4, 1e-3, 1e-2]); P(f"DES raw_gt y calibration residual {Y.res:.1e} dex")
RES["DES"] = {}
for k in range(5):
    x1 = 111.98 + 133.92 * k; X = PV.LogAxis([x1, x1 + 67.21], [1.0, 10.0]); lo, hi = x1 - 70, x1 + 67.21 + 5
    for lab, col in COL.items():
        mk = [m for m in PV.markers(f, 0, fill=col, nitems=10, kind="l", tol=0.003) if lo <= m[0] <= hi and m[1] < 165]
        R = np.array([float(X(m[0])) for m in mk]) / 0.7; g = np.array([float(Y(m[1])) for m in mk])
        a = (R >= 0.5) & (R <= 1.4); o = (R >= 1.9) & (R <= 3.05)
        if a.sum() == 0 or o.sum() == 0: continue
        la, lo_ = np.mean(np.log10(g[a])), np.mean(np.log10(g[o])); ra, ro = np.mean(np.log10(R[a])), np.mean(np.log10(R[o]))
        sl = (lo_ - la) / (ro - ra)
        RES["DES"][f"{ZL[k]}|{lab}"] = dict(n=len(mk), anc=R[a].round(3).tolist(), out=R[o].round(3).tolist(), slope=sl, g_out=(10 ** lo_), g_anc=(10 ** la))
        P(f"DES z {ZL[k]} lambda {lab:6s}: {len(mk):2d} pts; anchor R {R[a].round(2).tolist()} outer R {R[o].round(2).tolist()} Mpc; g_t slope anchor->outer {sl:+.2f}")
hl = [v["slope"] for k_, v in RES["DES"].items() if k_.endswith("55-250") or k_.endswith("38-55")]
RES["DES_rich_mean_slope"] = float(np.mean(hl)); RES["DES_rich_slopes"] = hl
P(f"DES richest two bins (lambda > 38), all z: mean slope {np.mean(hl):+.2f} (range {min(hl):+.2f} to {max(hl):+.2f}); no errors published -> NOT EVALUABLE, descriptive only")
# ---------------- (2) KiDS team: DES vs KiDS on the same clusters
f2 = os.path.join(sys.argv[2], "comp_KiDS_DES_means.pdf"); pg = fitz.open(f2)[0]
XK = PV.LinAxis([83.64, 129.02, 174.4, 219.78, 265.16, 310.54, 355.92], [0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25])
YK = PV.LinAxis([229.3, 196.8, 164.3, 131.81, 99.31, 66.82], [-2.0, -1.5, -1.0, -0.5, 0.0, 0.5])
P(f"\nKiDS-team comparison axis residuals x {XK.res:.1e}, y {YK.res:.1e}")
TOMO = {"tomo3": (0.122, 0.467, 0.706), "tomo4": (1.0, 0.498, 0.055), "tomo5": (0.173, 0.627, 0.173)}
RES["KiDS_team"] = {}
allin = []; allout = []
for t, col in TOMO.items():
    line = [d for d in pg.get_drawings() if d["type"] == "s" and d.get("color") and max(abs(a - b) for a, b in zip(d["color"], col)) < 0.003 and len(d["items"]) == 5][0]
    V = [(it[1].x, it[1].y) for it in line["items"]] + [(line["items"][-1][2].x, line["items"][-1][2].y)]
    bars = PV.vbars(f2, 0, color=col, tol=0.003)
    rows = []
    for x, y in V:
        b = [bb for bb in bars if abs(bb[0] - x) < 0.6]
        if not b: continue
        b = max(b, key=lambda q: q[2] - q[1]); s = 0.5 * (float(YK(b[1])) - float(YK(b[2])))
        rows.append(dict(R=float(XK(x)), v=float(YK(y)), s=s))
    RES["KiDS_team"][t] = rows
    P(f"{t}: " + "; ".join(f"R {r['R']:.2f} {r['v']:+.2f}+-{r['s']:.2f}" for r in rows))
    allin += [r for r in rows if r["R"] <= 1.0]; allout += [r for r in rows if r["R"] >= 1.6]
def ivm(rs):
    w = np.array([1 / r["s"] ** 2 for r in rs]); v = np.array([r["v"] for r in rs]); m = float((w * v).sum() / w.sum()); s = float(1 / math.sqrt(w.sum())); return m, s
mi, si = ivm(allin); mo, so = ivm(allout)
RES["KiDS_team_summary"] = dict(inner=dict(m=mi, s=si), outer=dict(m=mo, s=so))
P(f"(DS_DES - DS_KiDS)/DS_DES, inverse-variance over tomo bins: R <= 1.0 h^-1 Mpc {mi:+.3f} +- {si:.3f}; R >= 1.6 h^-1 Mpc (>= 2.3 Mpc) {mo:+.3f} +- {so:.3f}"
  f" (negative = KiDS above DES). Diagonal errors, tomo bins share DES sources (not independent): descriptive only.")
# ---------------- reference slopes in the same two bands, from esh1_grade.py's H-A (all 63, HSC) read-out
G = json.load(open(os.path.join(HERE, "esh1_results.json")))["sets"]["H_all63"]
def sl(g):
    o, a = g["out"], g["anc"]; ro = math.exp(np.mean(np.log(o["pts"]))); ra = math.exp(np.mean(np.log(a["pts"])))
    return math.log10(o["d"] / a["d"]) / math.log10(ro / ra), math.log10(o["p"] / a["p"]) / math.log10(ro / ra)
sd, sb = sl(G["cells"]["canonical|0.034|0.672"]); _, sw = sl(G["lcdm"]["WL_paper"]); _, sc = sl(G["lcdm"]["cat_M500"])
RES["ref_slopes_HSC_all63"] = dict(data=sd, formB=sb, lcdm_wl=sw, lcdm_cat=sc)
P(f"\nReference, same bands, HSC all-63 stack (esh1_results.json): data slope {sd:+.2f}; form B {sb:+.2f}; LCDM-WL {sw:+.2f}; LCDM-cat {sc:+.2f}."
  f" Record's graded KiDS M3 (bins 6-7): data -0.39 +- 0.33, form B -1.34 (OCS1).")
json.dump(RES, open(os.path.join(HERE, "esh1_aux.json"), "w"), indent=1)
open(os.path.join(HERE, "esh1_aux.out"), "w").write("\n".join(LOG) + "\n")
