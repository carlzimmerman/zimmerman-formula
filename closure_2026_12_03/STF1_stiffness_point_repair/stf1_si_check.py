#!/usr/bin/env python3
"""STF1 second path (C2): SI units from G, c, k_B and the footing's omega_d, h; imports nothing from stf1_grade.py.

Energy densities are built directly: rho_d(a) = omega_d * rho_crit100 / a^3, the dust's stiff energy density is
P-like: an n = 1 polytrope has P = K_p rho^2 with c_s^2 = 2 K_p rho = 4 pi G rho / mu^2, so its extra energy density
(u = P for Gamma = 2) is rho c_s^2 / 2. Radiation from T_CMB with N_eff 3.046 (Stefan-Boltzmann).
Then compares every number with stf1_grade.json (1 % rule) and its words.
Usage: python3 stf1_si_check.py [--grade stf1_grade.json] [--plant-a4] [--out stf1_si_check]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import argparse, json, math

G = 6.67430e-11; c = 2.99792458e8; kB = 1.380649e-23; hbar = 1.054571817e-34
Mpc = 3.0856775814913673e22; Msun = 1.98847e30; AU = 1.495978707e11
TCMB = 2.7255
OMEGA_D = {"canonical": 0.12094000633665247, "alt": 0.12092857774222121}
H = {"canonical": 0.6740779913310114, "alt": 0.6739978899187015}
WFOLD = {"canonical": 68.75e3, "alt": 74.8e3}

rho_crit100 = 3 * (100e3 / Mpc) ** 2 / (8 * math.pi * G)  # kg/m^3 per h^2
sigma_rad = math.pi ** 2 * kB ** 4 / (15 * hbar ** 3 * c ** 3)  # J m^-3 K^-4 (photon a_rad)
rho_gam0 = sigma_rad * TCMB ** 4 / c ** 2  # kg/m^3
rho_r0 = rho_gam0 * (1 + 7 / 8 * (4 / 11) ** (4 / 3) * 3.046)


def a_of_T(T_eV):
    return (kB * TCMB / 1.602176634e-19) / T_eV  # no g_s change, as the record's a_BBN


def numbers(f, mu_mpc, plant_a4=False):
    mu = mu_mpc / Mpc
    rho_d0 = OMEGA_D[f] * rho_crit100
    out = {}
    def stiff_over_rad(a):
        rho = rho_d0 / a ** 3
        cs2 = 4 * math.pi * G * rho / mu ** 2
        u = rho * cs2 / 2 / c ** 2  # Gamma = 2: u = P = rho c_s^2 / 2, divided by c^2 to mass units
        if plant_a4:
            u = u * a ** 2  # twin T3: stiff energy planted as a^-4 (radiation-like)
        return u / (rho_r0 / a ** 4)
    a_bbn = a_of_T(1e5); a_rec = 1 / 1091.0
    out["S1_stiff_over_rad_BBN"] = stiff_over_rad(a_bbn)
    rho34 = rho_d0 * 3401.0 ** 3
    w34 = 2 * math.pi * G * rho34 / (mu ** 2 * c ** 2)
    out["S2_w_z3400"] = w34 / (1 + w34)
    out["S3_cs_z2_kms"] = math.sqrt(4 * math.pi * G * rho_d0 * 27) / mu / 1e3
    out["S4i_stiff_over_rad_z1090"] = stiff_over_rad(a_rec)
    out["S4ii_k_over_kJ_sq"] = (0.30 / Mpc / (a_rec * mu)) ** 2
    out["S6_k_over_kJ_sq_max"] = (10.0 / Mpc / (mu / 4.0)) ** 2
    out["S7_qK"] = [2 * mu * 11 * 3.0856775814913673e19, 2 * mu * 156 * 3.0856775814913673e19]
    out["S7_cs_fold_kms"] = [math.sqrt(4 * math.pi * G * r) / mu / 1e3 for r in (1.4e-24, 2.9e-22)]
    out["A5_rho_1AU_kgm3"] = mu ** 2 * (G * Msun / AU) / (4 * math.pi * G)
    w = {}
    w["S1"] = out["S1_stiff_over_rad_BBN"] <= 0.067
    w["S2"] = out["S2_w_z3400"] <= 0.01
    w["S3"] = out["S3_cs_z2_kms"] <= 13.0
    w["S4"] = out["S4i_stiff_over_rad_z1090"] <= 0.01 and out["S4ii_k_over_kJ_sq"] <= 1e-3
    w["S5"] = mu_mpc >= 631.0
    w["S6"] = out["S6_k_over_kJ_sq_max"] <= 1e-3
    w["S7"] = not any(q >= 1 and cs * 1e3 >= WFOLD[f] for q in out["S7_qK"] for cs in out["S7_cs_fold_kms"])
    return out, w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grade", default="stf1_grade.json")
    ap.add_argument("--plant-a4", action="store_true")
    ap.add_argument("--out", default="stf1_si_check")
    a = ap.parse_args()
    g = json.load(open(a.grade))
    lines = []; P = lambda s: (print(s), lines.append(s))
    P(f"STF1 C2 second path (SI), against {a.grade}; plant_a4={a.plant_a4}")
    P(f"rho_crit/h^2 {rho_crit100:.5e} kg/m^3; rho_r0 {rho_r0:.5e} kg/m^3")
    nbad = 0; worst = 0.0
    for f, F in g["footings"].items():
        for r in F["rows"]:
            num, w = numbers(f, r["mu"], a.plant_a4)
            for k, v in num.items():
                vs = v if isinstance(v, list) else [v]
                rs = r[k] if isinstance(r[k], list) else [r[k]]
                for x, y in zip(vs, rs):
                    d = abs(x / y - 1)
                    worst = max(worst, d)
                    if d > 0.01:
                        nbad += 1
                        P(f"[{f}] mu {r['mu']:.3g} {k}: SI {x:.4e} vs primary {y:.4e} (rel {d:.2e}) MISMATCH")
            for k, v in w.items():
                if v != r[k]:
                    nbad += 1
                    P(f"[{f}] mu {r['mu']:.3g} {k}: word SI {v} vs primary {r[k]} MISMATCH")
            P(f"[{f}] mu {r['mu']:.3g}: S1 {num['S1_stiff_over_rad_BBN']:.4e} S3 {num['S3_cs_z2_kms']:.4e} km/s "
              f"S4i {num['S4i_stiff_over_rad_z1090']:.4e} A5 {num['A5_rho_1AU_kgm3']:.4e}; words "
              + " ".join(f"{k}:{'P' if v else 'F'}" for k, v in w.items()))
    P(f"C2: {nbad} mismatches; worst relative difference {worst:.2e} -> {'PASS' if nbad == 0 else 'FAIL'}")
    open(a.out + ".out", "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
