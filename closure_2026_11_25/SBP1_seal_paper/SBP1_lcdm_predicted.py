#!/usr/bin/env python3
"""SBP1 v1.1: a LambdaCDM Milky Way rotation curve with NO parameter fitted to the rotation curve, scored on Ou+24's
Gaia DR3 points (37) with CFG553's 2 % model floor, beside form B's sealed curves. Post hoc and informational.

Halo: NFW with M200 from independent (non-rotation-curve) mass estimates and c200 from a cosmological
concentration-mass relation; then (i) no contraction, (ii) Cautun et al. 2020 (hydro-calibrated), (iii) Gnedin et al. 2004,
(iv) Blumenthal et al. 1986. Baryons: CFG553's census (B1 variants s-, s1, s+), recovered as
V_bar^2 = V_NFWfit^2 - V_halo,fit^2 from the sealed NFW model; enclosed baryon mass taken spherical, M_b(<r) = r V_bar^2 / G,
held constant beyond 27 kpc. Every input constant is listed in INPUTS with its source. Run from the repository root.
kappa = 1/2 FITTED; not theory closed. Nothing here says the data favour the framework."""
import json, math, os, sys
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
G = 4.30091e-6; H0 = 67.7; h = H0 / 100; RHO = 3 * (H0 / 1e3) ** 2 / (8 * math.pi * G)   # CFG514/CFG553 conventions
INPUTS = json.load(open(os.path.join(HERE, "SBP1_lcdm_inputs.json")))
MUT = os.environ.get("SBP1_MUTATE") == "1"

d = json.load(open(os.path.join(ROOT, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json")))
ou = json.load(open(os.path.join(ROOT, "closure_2026_11_25/SB1_self_built_dr4_curve/ou24_table1.json")))["rows"]
R2 = np.array(d["grids"]["P2_R"]); R = np.array([r["R"] for r in ou]); V = np.array([r["vc"] for r in ou])
SP = np.array([r["sig_plus"] for r in ou]); SM = np.array([r["sig_minus"] for r in ou])

def nfw_M(M200, c, r):
    r200 = (3 * M200 / (4 * math.pi * 200 * RHO)) ** (1 / 3); rs = r200 / c; m = math.log(1 + c) - c / (1 + c)
    x = np.asarray(r) / rs
    return M200 * (np.log1p(x) - x / (1 + x)) / m, r200

def chi2(M):
    s = np.hypot(np.where(M > V, SP, SM), 0.02 * M); return float(np.sum(((M - V) / s) ** 2))

def c200(M200):
    cm = INPUTS["c_M"]; return 10 ** (cm["a"] + cm["b"] * math.log10(M200 * cm["h_pivot"] / cm["pivot_Msun_over_h"]))

def cautun_dm(M200, c, Mb, r_out):
    """Cautun+20 Eq. 10: M_DM(<r) = A chi^B M_DM^DMO(<r), chi = M_tot^DMO(<r) / (M_DM(<r) + M_b(<r)); solved by fixed point."""
    p = INPUTS["contraction"]["cautun20"]; Mt0 = nfw_M(M200, c, r_out)[0]; Mdm0 = (1 - p["f_b_cosmic"]) * Mt0; m = Mdm0.copy()
    for _ in range(200):
        m = 0.5 * m + 0.5 * p["A"] * (Mt0 / (m + Mb(r_out))) ** p["B"] * Mdm0
    return m

def baryon_profile(var):
    N = d["predictions"]["footing_independent"]["NFW"][var]; f = N["NFW_fit"]
    Mh, _ = nfw_M(f["M200"], f["c"], R2)
    Vb2 = np.array(N["P2"]["Vc"]) ** 2 - G * Mh / R2
    Mb = np.maximum(R2 * Vb2 / G, 0.0)
    Mb = np.maximum.accumulate(Mb)                         # enclosed mass cannot fall
    return lambda r: np.interp(np.asarray(r), R2, Mb, left=0.0, right=Mb[-1]) * np.where(np.asarray(r) < R2[0], (np.asarray(r) / R2[0]) ** 3, 1.0)

def contracted_dm(M200, c, Mb, A, w, r_out):
    """final enclosed dark mass at radii r_out: initial NFW (all mass) contracts, shells conserve r M(xbar)."""
    Mi = lambda r: nfw_M(M200, c, r)[0]; r200 = nfw_M(M200, c, 1.0)[1]
    fb = float(Mb(r200)) / M200
    xbar = lambda r: A * r200 * (r / r200) ** w
    ri_grid = np.geomspace(0.05, r200, 400); rf = []
    for ri in ri_grid:
        lhs = ri * Mi(xbar(ri))
        g = lambda r_f: r_f * (Mb(xbar(r_f)) + (1 - fb) * Mi(xbar(ri))) - lhs
        try: rf.append(brentq(g, 1e-4, ri * 1.5))
        except ValueError: rf.append(np.nan)
    rf = np.array(rf); Mdm = (1 - fb) * Mi(ri_grid); ok = np.isfinite(rf)
    return np.interp(r_out, rf[ok], Mdm[ok]), fb

out = {"inputs": INPUTS, "rows": []}; lines = []
for var in ("B1_s-", "B1_s1", "B1_s+"):
    Mb = baryon_profile(var)
    for M200 in INPUTS["M200_list"]:
        if MUT: M200 *= 2.0
        c = c200(M200)
        Mh0, _ = nfw_M(M200, c, R)
        cases = {"none": Mh0 * (1 - float(Mb(nfw_M(M200, c, 1.0)[1])) / M200)}
        cases["cautun20"] = cautun_dm(M200, c, Mb, R)
        for nm in ("gnedin04", "blumenthal86"):
            p = INPUTS["contraction"][nm]; cases[nm], fb = contracted_dm(M200, c, Mb, p["A"], p["w"], R)
        for nm, Mdm in cases.items():
            Vt = np.sqrt(G * (Mb(R) + Mdm) / R)
            row = dict(baryons=var, M200=M200, c200=c, contraction=nm, chi2=chi2(Vt), V_R0=float(np.interp(8.178, R, Vt)), V_20=float(np.interp(20.0, R, Vt)))
            out["rows"].append(row)
            lines.append(f"{var:7s} M200 {M200:.2e} c {c:4.1f} {nm:12s} chi2 {row['chi2']:8.1f}  V(R0) {row['V_R0']:5.1f}  V(20) {row['V_20']:5.1f}")
tag = "_MUTATE" if MUT else ""
json.dump(out, open(os.path.join(HERE, f"SBP1_lcdm_predicted{tag}.json"), "w"), indent=1)
open(os.path.join(HERE, f"SBP1_lcdm_predicted{tag}.out"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
