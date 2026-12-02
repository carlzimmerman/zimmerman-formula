#!/usr/bin/env python3
"""DR4HIS1 Milky Way rows, check H2 and the twin: a second, independent evaluation of every class A label (M6 and M7,
frozen curve and post hoc diagnostic curve, both footings, every R0), written from the seals' text alone. It does not
import MWB1 or mw_score.py; it reads the sealed JSONs, the two measurement files and mw_rows.json (for the labels to
compare against).

Seal text implemented (CFG553 FROZEN_CRITERIA.md section 4; S3 FROZEN_CRITERIA.md line 139 adopts it verbatim):
  - scalar: d(m, B) = 0 if m in B, else the distance to the nearest band edge in units of sigma_m;
    FRAMEWORK-SUPPORTED d(m,F) <= 2 and d(m,R) >= 3; FRAMEWORK-EXCLUDED d(m,F) >= 3 and d(m,R) <= 2;
    BOTH EXCLUDED d(m,F) >= 3 and d(m,R) >= 3; NOT DIAGNOSTIC otherwise.
  - vector: chi2 with per-point errors plus each stated systematic as a fully correlated rank-1 term, the 2 % V_c model
    floor in quadrature, minimised over s in [s-, s+] (linear interpolation in s between the five tabulated values);
    p = chi2 survival at N points; consistent p >= 0.0455, excluded p < 0.0027; labels as the scalar rule.
  - R0: verdict unchanged when the radii are rescaled R_model = R_meas * 8.122 / R0 for the analysis's own R0 and
    8.122, 8.178, 8.275, 8.34, else NOT DIAGNOSTIC (R0 dependent).
  - slope: CFG532's estimator, a weighted straight-line fit of ln V on ln R inside the window, weights (V/sigma)^2.
Independent choices here (not MWB1's): s minimised continuously (bounded Brent plus the two ends) instead of on a
201-point grid; the slope by numpy.polyfit; chi2 through a Cholesky solve.

  nice -n 15 python3 -B mw_h2_check.py          -> mw_h2.out   (H2: must agree with mw_rows.json everywhere)
  nice -n 15 python3 -B mw_h2_check.py --twin   -> mw_twin.out (CFG553's vector 'excluded' inequality reversed,
                                                                 p < 0.0027 -> p >= 0.0027; H2 must FAIL)
"""
import json, os, socket, sys


def _no_net(*a, **k):
    raise OSError("network disabled")


socket.socket = _no_net
socket.create_connection = _no_net

import numpy as np  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402
from scipy.stats import chi2 as chi2dist  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TWIN = "--twin" in sys.argv
OUT = os.path.join(HERE, "mw_twin.out" if TWIN else "mw_h2.out")
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)


C553 = json.load(open(os.path.join(REPO, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json")))
S3 = json.load(open(os.path.join(REPO, "rebuild_2026_10_22/S3_v3_mw_seals/SEALED_V3_MW_DR4.json")))
ROWS = json.load(open(os.path.join(HERE, "mw_rows.json")))
SV = ["B1_s-", "B1_s-/2", "B1_s1", "B1_s+/2", "B1_s+"]
S_LIST = np.array(C553["settings"]["s_list"])


# ---- model tables: (s values, R grid, V[s, R], slope tables)
def tab553(model, foot):
    blk = (lambda v: C553["predictions"]["footing_independent"]["NFW"][v]) if model == "NFW" else \
          (lambda v: C553["predictions"][foot][model][v])
    R = np.array(C553["grids"]["P2_R"])
    V = np.array([blk(v)["P2"]["Vc"] for v in SV])
    b = C553["bands"][foot][model]
    sl = {q: np.array(b[q]["at_s"]) for q in ("P2_slope_15_22", "P2_slope_15_27.5")}
    return S_LIST, R, V, sl


S3KEY = {"v3": ("v3", "P2_Vc_anticentre_wedge", "P2_slope_15_22", "P2_slope_15_27p5"),
         "v3_mean": ("v3", "P2_Vc_azimuthal_mean", "P2_slope_15_22", "P2_slope_15_27p5"),
         "v3_gamma0": ("v3", "P2_Vc_gamma0_exact", "P2_slope_15_22_gamma0", "P2_slope_15_27p5_gamma0"),
         "v3_isolated": ("v3_isolated", "P2_Vc", "P2_slope_15_22", "P2_slope_15_27p5"),
         "NFW": ("NFW_Ou24", "P2_Vc", "P2_slope_15_22", "P2_slope_15_27p5")}


def tabS3(model, foot):
    top, vk, k22, k27 = S3KEY[model]
    src = S3[top] if top == "NFW_Ou24" else S3[top][foot]
    ks = sorted(src.keys(), key=float)
    R = np.arange(5, 28).astype(float)
    V = np.array([[src[k][vk][f"R{int(r)}"] for r in R] for k in ks])
    sl = {"P2_slope_15_22": np.array([src[k][k22] for k in ks]), "P2_slope_15_27.5": np.array([src[k][k27] for k in ks])}
    return np.array([float(k) for k in ks]), R, V, sl


def chi2min(tab, R, V, st, nf):
    s, Rg, Vg, _ = tab
    Vr = np.array([np.interp(R, Rg, row) for row in Vg])          # (5, N): linear in R

    def c2(x):
        M = np.array([np.interp(x, s, Vr[:, j]) for j in range(len(R))])
        u = nf * V
        C = np.diag(st ** 2 + (0.02 * M) ** 2) + np.outer(u, u)
        L = np.linalg.cholesky(C)
        z = np.linalg.solve(L, V - M)
        return float(z @ z)
    r = minimize_scalar(c2, bounds=(s[0], s[-1]), method="bounded", options={"xatol": 1e-6})
    return min(r.fun, c2(s[0]), c2(s[-1]))


def slope_fit(R, V, st, lo, hi):
    m = (R >= lo) & (R <= hi)
    coef, cov = np.polyfit(np.log(R[m]), np.log(V[m]), 1, w=V[m] / st[m], cov="unscaled")
    return coef[0], float(np.sqrt(cov[0, 0]))


def dist(m, sg, lo, hi):
    return 0.0 if lo <= m <= hi else min(abs(m - lo), abs(m - hi)) / sg


def lab(consF, exclF, consR, exclR):
    if consF and exclR:
        return "FRAMEWORK-SUPPORTED"
    if exclF and consR:
        return "FRAMEWORK-EXCLUDED"
    if exclF and exclR:
        return "BOTH EXCLUDED"
    return "NOT DIAGNOSTIC"


def evaluate(A, tabF, tabR, twin_rule=False):
    R0own = float(A["R0_kpc"])
    r0s = [R0own] + [r for r in (8.122, 8.178, 8.275, 8.34) if abs(r - R0own) > 1e-9]
    per = []
    for r0 in r0s:
        R = np.array(A["curve"]["R"]) * 8.122 / r0
        V = np.array(A["curve"]["V"]); st = np.array(A["curve"]["sigma_stat"]); nf = A["curve"]["norm_frac"]
        k = (R >= 5.0) & (R <= 27.0)
        R, V, st = R[k], V[k], st[k]
        N = len(R)
        pF = chi2dist.sf(chi2min(tabF, R, V, st, nf), N)
        pR = chi2dist.sf(chi2min(tabR, R, V, st, nf), N)
        excl = (lambda p: p >= 0.0027) if twin_rule else (lambda p: p < 0.0027)     # the twin reverses this inequality
        out = {"P2_vector": lab(pF >= 0.0455, excl(pF), pR >= 0.0455, excl(pR))}
        for q, (lo, hi) in (("P2_slope_15_22", (15.0, 22.0)), ("P2_slope_15_27.5", (15.0, 27.5))):
            m, sg = slope_fit(R, V, st, lo, hi)
            bF, bR = tabF[3][q], tabR[3][q]
            dF, dR = dist(m, sg, bF.min(), bF.max()), dist(m, sg, bR.min(), bR.max())
            out[q] = lab(dF <= 2, dF >= 3, dR <= 2, dR >= 3)
        per.append(out)
    return {q: (per[0][q] if len({p[q] for p in per}) == 1 else "NOT DIAGNOSTIC (R0 dependent)") for q in per[0]}


def main():
    P("DR4HIS1 Milky Way, " + ("TWIN (CFG553 vector rule's 'excluded' inequality reversed for RM-phi vs NFW)" if TWIN else "check H2")
      + ": independent re-evaluation of every class A label from the seals' text. kappa = 1/2 FITTED; footings never pooled; self-built only.")
    scored = ROWS["scored"]
    n_cmp = n_bad = 0
    for ctag, rec in scored.items():
        if ctag == "counts":
            continue
        A = json.load(open(os.path.join(REPO, rec["file"])))
        P(f"\n== {ctag}: {rec['file']}")
        for seal, tabfun, key in (("CFG553", tab553, "CFG553"), ("S3", tabS3, "S3")):
            for foot in ("canonical", "alt"):
                for pair, rows in rec[key][foot]["pairs"].items():
                    F, Rv = pair.split(" vs ")
                    if seal == "CFG553" and pair == "RMv vs NFW":
                        continue                       # form B's rows (MW1, MW4, MW5): not a class A history row here
                    twin_here = TWIN and seal == "CFG553" and pair == "RMphi vs NFW"
                    mine = evaluate(A, tabfun(F, foot), tabfun(Rv, foot), twin_rule=twin_here)
                    for q, l2 in mine.items():
                        l1 = rows[q]["final"]
                        n_cmp += 1
                        same = l1 == l2
                        n_bad += (not same)
                        P(f"   {seal:<6} {foot:<9} {pair:<20} {q:<17} primary: {l1:<32} second: {l2:<32} {'agree' if same else 'DISAGREE'}")
    P(f"\n{n_cmp} labels compared; {n_bad} disagree.")
    if TWIN:
        P("TWIN " + ("BITES: H2 fails under the reversed inequality, as it must" if n_bad else "DOES NOT BITE: H2 still passes; the check is blind"))
    else:
        P("H2 " + ("PASS" if n_bad == 0 else "FAIL"))
    open(OUT, "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
