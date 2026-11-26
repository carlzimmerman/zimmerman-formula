#!/usr/bin/env python3
"""SBP1 v1.1: form B's sealed curves (CFG553 RM-v, both footings) and the NFW fitted to DR3, scored against Ou+24's
Gaia DR3 curve (Table 1, 37 points). Post hoc and informational: no frozen rule scores DR3; the NFW was fitted to these
data and form B was not. Run from the repository root.
    python3 -B closure_2026_11_25/SBP1_seal_paper/SBP1_dr3_compare.py
kappa = 1/2 FITTED; not theory closed. Nothing here says the data favour the framework."""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
d = json.load(open(os.path.join(ROOT, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json")))
ou = json.load(open(os.path.join(ROOT, "closure_2026_11_25/SB1_self_built_dr4_curve/ou24_table1.json")))["rows"]
R2 = np.array(d["grids"]["P2_R"]); R = np.array([r["R"] for r in ou]); V = np.array([r["vc"] for r in ou])
SP = np.array([r["sig_plus"] for r in ou]); SM = np.array([r["sig_minus"] for r in ou])
VARS = ("B1_s-", "B1_s-/2", "B1_s1", "B1_s+/2", "B1_s+"); FLOOR = 0.02    # CFG553's V_c model floor (2 %)
NPAR = {"NFW": 2, "RMv": 0}

def model(fo, m, b):
    src = d["predictions"]["footing_independent"]["NFW"] if m == "NFW" else d["predictions"][fo][m]
    return np.interp(R, R2, np.array(src[b]["P2"]["Vc"]))

def chi2(M, floor):
    s = np.hypot(np.where(M > V, SP, SM), floor * M)
    return float(np.sum(((M - V) / s) ** 2))

out = {"n_points": len(R), "floor": FLOOR, "rows": {}}
lines = ["SBP1 v1.1 DR3 comparison (post hoc, informational; the NFW was fitted to these data, form B was not)"]
for lab, fo, m in (("form B canonical", "canonical", "RMv"), ("form B alt", "alt", "RMv"), ("NFW fitted to DR3", "canonical", "NFW")):
    r = {b: dict(chi2_floor=chi2(model(fo, m, b), FLOOR), chi2_stat=chi2(model(fo, m, b), 0.0)) for b in VARS}
    best = min(VARS, key=lambda b: r[b]["chi2_floor"])
    v8 = float(np.interp(8.178, R2, np.array((d["predictions"]["footing_independent"]["NFW"] if m == "NFW" else d["predictions"][fo][m])["B1_s1"]["P2"]["Vc"])))
    out["rows"][lab] = dict(n_fitted_params=NPAR[m], central=r["B1_s1"], best_variant=best, best=r[best], all=r, aic_floor_central=r["B1_s1"]["chi2_floor"] + 2 * NPAR[m], v_at_R0_central=v8)
    lines.append(f"{lab:18s} params {NPAR[m]}  central: chi2(2% floor) {r['B1_s1']['chi2_floor']:6.1f}  stat-only {r['B1_s1']['chi2_stat']:7.0f}  "
                 f"best ({best}): {r[best]['chi2_floor']:6.1f}  AIC(central) {out['rows'][lab]['aic_floor_central']:6.1f}")
json.dump(out, open(os.path.join(HERE, "SBP1_dr3_compare.json"), "w"), indent=1)
open(os.path.join(HERE, "SBP1_dr3_compare.out"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
