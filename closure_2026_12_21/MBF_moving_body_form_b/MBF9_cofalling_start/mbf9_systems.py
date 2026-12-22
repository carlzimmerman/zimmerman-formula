#!/usr/bin/env python3
"""MBF9: COPIED from ../MBF5_hosted_numerics/mbf5_systems.py (never edited there) and cut to the part A systems
(wide binary, Pal 3, Pal 4); adds the co-falling radii R (r_t, r_t,law of the bare law), the plunge t_f, L*/r_M and the
pericentre pulse (CANDIDATES sections 2-3). MUTATE switch: MBF9_MUTATE=1. MBF5's header follows.

MBF5: named systems of the hosted addendum (H3) mapped onto the scaled problem (G = M = a0 = 1).

Per system and footing: r_M = sqrt(G M / a0), v_M = (G M a0)^(1/4), t_M = r_M / v_M, x_e = g_ext / a0, W = w_rel / v_M,
rho_G r_M^3 / M, Plummer a / r_M, graded radii / r_M.
Milky Way field and phantom: PAL1's convention (closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py lines 31-37 and
70-97, copied): Hernquist baryons M_b = 6.0e10 Msun (E_mid), a_H = 3 kpc; the law nu(y) = 1/2 + sqrt(1/4 + 1/y) with the
actual-field environment e_N = 0.000160 (canonical) / 0.000110 (alt), averaged over directions as in PAL1's g_law.
rho_G(R) = [1/(4 pi G R^2)] d/dR [R^2 (g_law(R) - g_N(R))]  (the law's phantom density, spherical).
Writes mbf5_systems.json / .out (MUTATE: MBF5_MUTATE=1 replaces the law by Newton in the Milky Way field; the checks
against PAL1's printed x_e must then fail).
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MBF9_MUTATE", "0") == "1"
G, Msun, kpc, PC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16
AU = 1.495978707e11
MYR = 3.15576e13
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
EN = {"canonical": 0.000160, "alt": 0.000110}
A_H = 3.0 * kpc
LSTAR_PC = {"canonical": 21.682, "alt": 22.849}          # MBF3 mbf3_core.py line 27 (kpc there)
# MBF5 RESULT.md section 3, multi-stream t_f at the graded radius (Myr): WB 10 kAU, Pal 3 r_h, Pal 4 r_h
TF_MBF5_MYR = {("WB", "canonical"): 0.375, ("WB", "alt"): 0.434, ("Pal3", "canonical"): 26.4, ("Pal3", "alt"): 25.2,
               ("Pal4", "canonical"): 25.1, ("Pal4", "alt"): 21.8}
GRADED = {"WB": 1e4, "Pal3": None, "Pal4": None}         # WB in AU; clusters at r_h
MB_MW = 6.0e10
MU = np.linspace(-1.0, 1.0, 2001)
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
out = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.append(s)


def nu(y):
    y = np.maximum(np.asarray(y, float), 1e-14)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def g_law(gN, a0, eN):
    if MUT:
        return float(gN)
    x = float(gN) / a0
    if eN == 0.0:
        return float(nu(x)) * x * a0
    gm = np.sqrt(x * x + eN * eN + 2 * x * eN * MU)
    return float(TRAPZ(nu(gm) * (x + eN * MU), MU) / 2.0) * a0


def gN_mw(R):
    return G * MB_MW * Msun / (R + A_H) ** 2


def mw_field(fo, R_kpc):
    a0 = A0[fo]
    R = R_kpc * kpc
    g = g_law(gN_mw(R), a0, EN[fo])
    # phantom density: (1/(4 pi G R^2)) d/dR [R^2 (g - gN)], centred difference in ln R
    h = 1e-3
    def q(Rx):
        return Rx * Rx * (g_law(gN_mw(Rx), a0, EN[fo]) - gN_mw(Rx))
    dq = (q(R * math.exp(h)) - q(R * math.exp(-h))) / (2 * h * R)
    rho = dq / (4 * math.pi * G * R * R)
    return g, rho


# H3 table (masses Msun, r_h pc, R_GC kpc, w_rel km/s); x_e printed by the addendum where it gives one
SYS = {
    "WB": dict(M=1.5, kind="point", rgr_au=[5e3, 1e4, 2e4], RGC=8.2, w=229.8, gext=[1.778e-10]),
    "Pal3": dict(M=1.85e4, kind="plummer", rh=20.2, RGC=98.2, w=150.0, peri=44.6),
    "Pal4": dict(M=1.53e4, kind="plummer", rh=15.9, RGC=104.1, w=152.0, peri=69.8,
                 xe_add={"canonical": 0.092, "alt": 0.084}),
}


def law_s(gN):
    """law S in units a0 = 1: g^2/(1 + g) = gN."""
    return 0.5 * (gN + math.sqrt(gN * gN + 4.0 * gN))


def r_t_law(kind, a, xe):
    """outer radius (r_M units) where the isolated law field of the enclosed baryons equals x_e; None if never."""
    if kind == "point":
        return math.sqrt(1.0 + xe) / xe
    rr = np.geomspace(1e-3, 1e4, 200001)
    gN = rr ** 3 / (rr * rr + a * a) ** 1.5 / rr ** 2
    gl = 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN))
    above = np.nonzero(gl >= xe)[0]
    if len(above) == 0:
        return None
    i = above[-1]
    # linear interpolation in ln r between i and i+1
    x0, x1 = math.log(rr[i]), math.log(rr[i + 1])
    y0, y1 = gl[i] - xe, gl[i + 1] - xe
    return math.exp(x0 + (x1 - x0) * y0 / (y0 - y1))


def main():
    res = {}
    P("MBF9 systems (MBF5's mapping): scaled numbers (G = M = a0 = 1)" + ("   *** MUTATE: Newton in place of the law ***" if MUT else ""))
    for fo, a0 in A0.items():
        for name, s in SYS.items():
            GM = G * s["M"] * Msun
            rM = math.sqrt(GM / a0)
            vM = (GM * a0) ** 0.25
            tM = rM / vM
            g_mw, rho_ph = mw_field(fo, s["RGC"])
            rhoG_s = rho_ph * rM ** 3 / (s["M"] * Msun)
            d = dict(M=s["M"], kind=s["kind"], r_M_pc=rM / PC, r_M_au=rM / AU, v_M_kms=vM / 1e3, t_M_Myr=tM / MYR,
                     W=s["w"] * 1e3 / vM, rhoG_kgm3=rho_ph, rhoG_Msun_pc3=rho_ph * PC ** 3 / Msun, rhoG_scaled=rhoG_s,
                     g_mw_RGC=g_mw, x_mw_RGC=g_mw / a0, RGC=s["RGC"], w_kms=s["w"])
            if s["kind"] == "point":
                d["xe_list"] = [ge / a0 for ge in s["gext"]]
                d["gext_list"] = s["gext"]
                d["rgr_scaled"] = [r * AU / rM for r in s["rgr_au"]]
                d["rgr_au"] = s["rgr_au"]
                if "w_sens" in s:
                    d["W_sens"] = s["w_sens"] * 1e3 / vM
            else:
                xe_conv = g_mw / a0
                d["xe_PAL1conv"] = xe_conv
                d["xe"] = s.get("xe_add", {}).get(fo, xe_conv)
                d["xe_source"] = "addendum H3" if "xe_add" in s else "PAL1 convention at R_GC"
                g_p, rho_p = mw_field(fo, s["peri"])
                d["xe_peri"] = g_p / a0
                d["rhoG_peri_scaled"] = rho_p * rM ** 3 / (s["M"] * Msun)
                d["a_scaled"] = s["rh"] * PC / rM
                d["rgr_pc"] = [s["rh"], 2 * s["rh"]] if name.startswith("Pal") else [s["rh"]]
                d["rgr_scaled"] = [r * PC / rM for r in d["rgr_pc"]]
                # T3 key: max internal Newton field of the Plummer body over g_ext
                d["max_gNint_over_gext"] = 0.3849 / d["a_scaled"] ** 2 / d["xe"]
            # MBF9 additions
            xe_g = d["xe_list"][0] if s["kind"] == "point" else d["xe"]
            d["xe_graded"] = xe_g
            d["mu_e"] = xe_g / (1.0 + xe_g)
            d["r_t"] = 1.0 / math.sqrt(xe_g)
            d["r_t_law_bare"] = r_t_law(s["kind"], d.get("a_scaled", 0.0), xe_g)
            rg = d["rgr_scaled"][1] if s["kind"] == "point" else d["rgr_scaled"][0]
            d["r_graded"] = rg
            tf_formula = 2.3 * math.sqrt(2.0 * rg / xe_g)
            tf_mbf5 = TF_MBF5_MYR[(name, fo)] / d["t_M_Myr"]
            d["tf_formula"] = tf_formula
            d["tf_mbf5"] = tf_mbf5
            d["t_f"] = max(tf_formula, tf_mbf5)
            d["Lstar_scaled"] = LSTAR_PC[fo] * PC / rM
            if s["kind"] == "point":
                d["p2_factor"] = 1.2
                d["t_peri"] = d["t_f"]
            else:
                d["p2_factor"] = d["xe_peri"] / d["xe"]
                gp, _ = mw_field(fo, s["peri"])
                vc = math.sqrt(gp * s["peri"] * kpc)
                d["Vc_peri_kms"] = vc / 1e3
                d["t_peri"] = (s["peri"] * kpc / vc) / (tM)
                d["t_peri_Myr"] = (s["peri"] * kpc / vc) / MYR
            P(f"    MBF9 {name} {fo}: x_e {xe_g:.4f}, mu_e {d['mu_e']:.4f}, r_t {d['r_t']:.4f}, r_t,law(bare) "
              f"{d['r_t_law_bare'] if d['r_t_law_bare'] is None else round(d['r_t_law_bare'], 4)}, r_graded {rg:.4f}, "
              f"t_f formula {tf_formula:.3f} / MBF5 {tf_mbf5:.3f} -> t_f {d['t_f']:.3f} t_M, L*/r_M {d['Lstar_scaled']:.4f}, "
              f"p2 factor {d['p2_factor']:.4f} for {d['t_peri']:.2f} t_M")
            res[f"{name}|{fo}"] = d
            P(f"[{fo}] {name}: r_M {d['r_M_pc']:.4g} pc ({d['r_M_au']:.4g} AU), v_M {d['v_M_kms']:.4g} km/s, "
              f"t_M {d['t_M_Myr']:.4g} Myr, W {d['W']:.4g}, rho_G {d['rhoG_Msun_pc3']:.3e} Msun/pc^3 "
              f"(scaled {rhoG_s:.3e}), x_MW(R_GC) {d['x_mw_RGC']:.4f}"
              + (f", x_e {d['xe']:.4f} ({d['xe_source']}; PAL1 conv {d['xe_PAL1conv']:.4f}; peri {d['xe_peri']:.4f}),"
                 f" a/r_M {d['a_scaled']:.3f}, r_gr/r_M {[round(x, 3) for x in d['rgr_scaled']]},"
                 f" max gN_int/g_ext {d['max_gNint_over_gext']:.3f}" if s["kind"] != "point" else
                 f", x_e {[round(x, 4) for x in d['xe_list']]}, r_gr/r_M {[round(x, 4) for x in d['rgr_scaled']]}"))
    # checks against PAL1's printed x_e (Pal 4 0.092 / 0.084, Pal 14 0.141 / 0.128)
    ok = True
    for name, ref in (("Pal4", {"canonical": 0.092, "alt": 0.084}),):
        for fo in A0:
            v = res[f"{name}|{fo}"]["xe_PAL1conv"]
            good = abs(v - ref[fo]) < 0.0015
            ok &= good
            P(f"CHECK x_e PAL1 convention {name} {fo}: {v:.4f} vs printed {ref[fo]} -> {'PASS' if good else 'FAIL'}")
    P("ALL CHECKS", "PASS" if ok else "FAIL")
    suf = "_MUTATE" if MUT else ""
    json.dump(dict(systems=res, checks_pass=ok, mutate=MUT), open(os.path.join(HERE, f"mbf9_systems{suf}.json"), "w"),
              indent=1)
    open(os.path.join(HERE, f"mbf9_systems{suf}.out"), "w").write("\n".join(out) + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
