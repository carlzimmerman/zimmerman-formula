#!/usr/bin/env python3
"""STF1 primary grader (FROZEN_CRITERIA.md, c8f248fbda). Mpc units, KD1's own conventions.

Rows S1-S7 and A1-A5 at the adopted point (mu_K 0.05, 0.1) and the candidates (1e7, 1e8, 1e9 per Mpc), both footings.
Usage: python3 stf1_grade.py [--mu LIST] [--out PREFIX]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import argparse, json, math

C_KMS = 299792.458
G_SI = 6.67430e-11
MPC_M = 3.0856775814913673e22
MSUN = 1.98847e30
AU = 1.495978707e11

# KD1 kd1.json (QX15 main theta), read before this script; copied, not refitted
FOOT = {
    "canonical": dict(omega_d=0.12094000633665247, h=0.6740779913310114, w_fold=68.75),
    "alt": dict(omega_d=0.12092857774222121, h=0.6739978899187015, w_fold=74.8),
}
KD1_KNOWN = {"canonical": dict(mu_B1a=198.254232363749, mu_B1b=8890113.53538235),
             "alt": dict(mu_B1a=198.24486482353313, mu_B1b=8889273.437013572)}

a34 = 1 / 3401.0
a_bbn = 1 / (1 + 1e5 / (8.617333262e-5 * 2.7255))
a_rec = 1 / 1091.0
RHO_FOLD = (1.4e-24, 2.9e-22)  # kg/m^3, X14 F5(c)
L_FOLD_MPC = (0.011, 0.156)
M_THETA = 4.0  # (1 + x)^2 upper bracket, X14


def background(f):
    p = FOOT[f]
    h = p["h"]
    Om_d = p["omega_d"] / h ** 2
    I0 = 3 * (100 * h / C_KMS) ** 2 * Om_d  # Mpc^-2 (kd1.py:134)
    Om_r = 2.47e-5 * (1 + 0.2271 * 3.046) / h ** 2  # kd1.py:137
    return h, Om_d, I0, Om_r


def grade(f, mu, I0_scale=1.0):
    h, Om_d, I0, Om_r = background(f)
    I0 *= I0_scale
    w0 = I0 / (4 * mu ** 2)
    r = {"mu": mu}
    # S1 BBN stiff phase
    r["S1_stiff_over_rad_BBN"] = Om_d * w0 / (Om_r * a_bbn ** 2)
    r["S1"] = r["S1_stiff_over_rad_BBN"] <= 0.067
    # S2 cold at z 3400 (KD1 wa)
    r["S2_w_z3400"] = w0 / (w0 + a34 ** 3)
    r["S2"] = r["S2_w_z3400"] <= 0.01
    # S3 forest: c_s^2 = 2 w c^2 at z 2
    r["S3_cs_z2_kms"] = C_KMS * math.sqrt(2 * w0 * 3.0 ** 3)
    r["S3"] = r["S3_cs_z2_kms"] <= 13.0
    # S4 primary CMB
    r["S4i_stiff_over_rad_z1090"] = Om_d * w0 / (Om_r * a_rec ** 2)
    r["S4ii_k_over_kJ_sq"] = (0.30 / (a_rec * mu)) ** 2
    r["S4"] = r["S4i_stiff_over_rad_z1090"] <= 0.01 and r["S4ii_k_over_kJ_sq"] <= 1e-3
    # S5 CMB lensing Jeans line (GL1)
    r["S5"] = mu >= 631.0
    # S6 growth, z 0-3, k_max 10 per Mpc comoving (worst at z 3)
    r["S6_k_over_kJ_sq_max"] = max((10.0 / (mu / (1 + z))) ** 2 for z in (0.0, 1.0, 2.0, 3.0))
    r["S6"] = r["S6_k_over_kJ_sq_max"] <= 1e-3
    # S7 caustic condition (X14): halts iff q_K >= 1 and c_s(rho_fold) >= w_fold somewhere
    mu_si = mu / MPC_M
    halts = False
    qk = [math.sqrt(M_THETA) * mu * l for l in L_FOLD_MPC]
    cs = [math.sqrt(4 * math.pi * G_SI * rho) / mu_si / 1e3 for rho in RHO_FOLD]  # km/s
    for q in qk:
        for c in cs:
            if q >= 1 and c >= FOOT[f]["w_fold"]:
                halts = True
    r["S7_qK"] = qk
    r["S7_cs_fold_kms"] = cs
    r["S7"] = not halts
    # action-only rows
    r["A1"] = mu <= 0.063
    r["A2"] = mu <= 79.43
    r["A3"] = mu <= 0.1
    r["A4"] = mu <= 0.63
    r["A5_rho_1AU_kgm3"] = mu_si ** 2 * MSUN / (4 * math.pi * AU)
    r["S_all"] = all(r[k] for k in ("S1", "S2", "S3", "S4", "S5", "S6", "S7"))
    r["A_all"] = all(r[k] for k in ("A1", "A2", "A3", "A4"))
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mu", default="0.05,0.1,1e7,1e8,1e9")
    ap.add_argument("--out", default="stf1_grade")
    ap.add_argument("--plant-I0", type=float, default=1.0, help="twin T1 only")
    a = ap.parse_args()
    mus = [float(x) for x in a.mu.split(",")]
    res = {"lane": "STF1", "criteria": "c8f248fbda", "footings": {}}
    lines = []
    P = lambda s: (print(s), lines.append(s))
    P("STF1 primary grader. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
    for f in FOOT:
        h, Om_d, I0, Om_r = background(f)
        # C1 known answers
        w0maxa = 0.01 * a34 ** 3 / 0.99
        w0maxb = 0.067 * Om_r * a_bbn ** 2 / Om_d
        muBa, muBb = math.sqrt(I0 / (4 * w0maxa)), math.sqrt(I0 / (4 * w0maxb))
        mu_forest = math.sqrt(I0 * 27 / 2) * C_KMS / 13.0
        c1 = dict(mu_B1a=muBa, mu_B1b=muBb, mu_forest=mu_forest,
                  ok=abs(muBa / KD1_KNOWN[f]["mu_B1a"] - 1) < 0.01 and abs(muBb / KD1_KNOWN[f]["mu_B1b"] - 1) < 0.01
                  and abs(mu_forest / 17.0 - 1) < 0.01)
        P(f"[{f}] I0 {I0:.5e} Mpc^-2  Omega_d {Om_d:.5f}  Omega_r {Om_r:.4e}  a_BBN {a_bbn:.4e}")
        P(f"[{f}] C1 lines: z3400 mu >= {muBa:.3f}, BBN mu >= {muBb:.4e}, forest mu >= {mu_forest:.2f} per Mpc "
          f"-> {'PASS' if c1['ok'] else 'FAIL'}")
        rows = [grade(f, m, a.plant_I0) for m in mus]
        res["footings"][f] = dict(C1=c1, rows=rows)
        for r in rows:
            W = lambda k: "PASSES" if r[k] else "FAILS"
            P(f"[{f}] mu_K {r['mu']:.3g}: S1 BBN {r['S1_stiff_over_rad_BBN']:.3e} {W('S1')} | "
              f"S2 w(z3400) {r['S2_w_z3400']:.3e} {W('S2')} | S3 c_s(z2) {r['S3_cs_z2_kms']:.3e} km/s {W('S3')} | "
              f"S4 stiff/rad(z1090) {r['S4i_stiff_over_rad_z1090']:.3e}, (k/kJ)^2 {r['S4ii_k_over_kJ_sq']:.3e} {W('S4')} | "
              f"S5 {W('S5')} | S6 (k/kJ)^2 {r['S6_k_over_kJ_sq_max']:.3e} {W('S6')} | "
              f"S7 qK {r['S7_qK'][0]:.3g}/{r['S7_qK'][1]:.3g}, c_s(fold) {r['S7_cs_fold_kms'][0]:.3g}-{r['S7_cs_fold_kms'][1]:.3g} km/s {W('S7')}")
            P(f"[{f}] mu_K {r['mu']:.3g}: action-only A1 KiDS {W('A1')}, A2 capture {W('A2')}, A3 S4 guard {W('A3')}, "
              f"A4 iter_5 {W('A4')}; A5 standing-clock rho at 1 AU {r['A5_rho_1AU_kgm3']:.3e} kg/m^3 (reported)")
        cands = [r for r in rows if r["mu"] >= 1e7]
        prim = [r["mu"] for r in cands if r["S_all"]]
        act = [r["mu"] for r in cands if r["S_all"] and r["A_all"]]
        res["footings"][f]["PRIMARY_word"] = "REPAIRED" if prim else "NOT REPAIRED"
        res["footings"][f]["PRIMARY_points"] = prim
        res["footings"][f]["ACTION_ONLY_word"] = "REPAIRED" if act else "NOT REPAIRED"
        P(f"[{f}] S rows at candidates pass at mu_K {prim}; ACTION_ONLY passes at {act}")
    with open(a.out + ".json", "w") as fh:
        json.dump(res, fh, indent=1)
    with open(a.out + ".out", "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
