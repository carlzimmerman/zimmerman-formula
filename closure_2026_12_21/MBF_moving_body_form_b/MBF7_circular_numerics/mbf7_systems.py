#!/usr/bin/env python3
"""MBF7: inputs of the circular addendum (C3), mapped onto MBF5's scaled problem (G = M = a0 = 1).

Reads (never edits) ../MBF5_hosted_numerics/mbf5_systems.json for x_e, rho_G, r_M, t_M, v_M, Plummer a / r_M, and
MBF5's stored effect (ii) multi-stream runs (../MBF5_hosted_numerics/runs/) for the plunge's t_f.
Per system and footing it prints:
  Omega = sqrt(g_ext / R_GC), P = 2 pi / Omega, w = Omega R_GC (C2), in physical units and in t_M, v_M units;
  the plunge's t_f two ways: C5's definition (first time f_EFE < 0.5 at the graded radius) and MBF5's settle time
  (first time after which f stays within 0.02 of its final value, the t_f the addendum's C1(c) table used);
  Omega t_f and sqrt(r / R0) (C1(c, d)); the boost periods P_b = N t_f,plunge (C5 definition), Omega_b and
  R0_b = g_ext / Omega_b^2 for N in {20, 6, 2} (wide binary at 10 kAU, Pal 4 at r_h).
Checks: Omega t_f (MBF5 settle t_f) and sqrt(r / R0) against the addendum's printed C1 tables (to a factor 1.35);
x_e against C3's printed values. MUTATE (MBF7_MUTATE=1): Omega = g_ext / R_GC (sqrt dropped); the checks must fail.
Writes mbf7_systems.json / .out (or *_MUTATE.*).
"""
import glob
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
MBF5 = os.path.join(HERE, "..", "MBF5_hosted_numerics")
MUT = os.environ.get("MBF7_MUTATE", "0") == "1"
KPC, PC, AU, MYR, KMS = 3.0857e19, 3.0857e16, 1.495978707e11, 3.15576e13, 1e3
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOT = ("canonical", "alt")
# C3 of the circular addendum
C3 = {
    "WB": dict(RGC=8.2, rgr_au=[5e3, 1e4, 2e4], gext=1.778e-10),
    "Pal4": dict(RGC=104.1, xe_print={"canonical": 0.092, "alt": 0.084}),
    "Pal3": dict(RGC=98.2, xe_print={"canonical": 0.0979, "alt": 0.0887}),
    "Draco": dict(RGC=82.0, xe_print={"canonical": 0.1176, "alt": 0.1064}),
}
# the addendum's printed C1(c) and C1(d) tables
OMTF_PRINT = {"WB": 0.011, "Pal3": 0.045, "Pal4": 0.04, "Draco": 0.17}
SQRT_PRINT = {"WB": 2e-3, "Pal4": 1.2e-2, "Draco": 5.6e-2}
out = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.append(s)


def mbf5_series(name, fo, xe):
    """MBF5's stored effect (ii) MS S-EFE xlo run for the system (point masses share the pt_g1778 run)."""
    pre = "pt_g1778" if name == "WB" else name
    pat = os.path.join(MBF5, "runs", f"{pre}_{fo}_ii_MS_efe_sp1_xe{xe:.4g}_W0_xlo_rout2000.json")
    fs = [f for f in glob.glob(pat) if "MUTATE" not in f]
    if len(fs) != 1:
        raise SystemExit(f"MBF5 run not found uniquely: {pat}")
    return json.load(open(fs[0])), os.path.basename(fs[0])


def tf_c5(series, key):
    for s in series:
        if s["f_efe"][key]["avg"] < 0.5:
            return s["t"]
    return None


def tf_settle(series, key):
    fin = series[-1]["f_efe"][key]["avg"]
    tf = series[-1]["t"]
    for s in reversed(series):
        if abs(s["f_efe"][key]["avg"] - fin) > 0.02:
            break
        tf = s["t"]
    return tf


def main():
    S5 = json.load(open(os.path.join(MBF5, "mbf5_systems.json")))["systems"]
    res = {}
    ok = True
    P("MBF7 systems (circular addendum C3), scaled units G = M = a0 = 1" + ("   *** MUTATE: Omega = g/R ***" if MUT else ""))
    for fo in FOOT:
        a0 = A0[fo]
        for name, c in C3.items():
            s5 = S5[f"{name}|{fo}"]
            rM, tM, vM = s5["r_M_pc"] * PC, s5["t_M_Myr"] * MYR, s5["v_M_kms"] * KMS
            if name == "WB":
                xe = c["gext"] / a0
                rgr = [r * AU / rM for r in c["rgr_au"]]
                rgr_lab = [f"{int(r / 1e3)} kAU" for r in c["rgr_au"]]
                kind = "point"
                a_s = None
            else:
                xe = s5["xe"]
                rgr = s5["rgr_scaled"]
                rgr_lab = [f"{r:g} pc" for r in s5["rgr_pc"]]
                kind = "plummer"
                a_s = s5["a_scaled"]
                good = abs(xe - c["xe_print"][fo]) < 0.0015
                ok &= good
                P(f"CHECK x_e {name} {fo}: {xe:.4f} vs C3 {c['xe_print'][fo]} -> {'PASS' if good else 'FAIL'}")
            g = xe * a0
            R0 = c["RGC"] * KPC
            Om = g / R0 if MUT else math.sqrt(g / R0)
            Per = 2 * math.pi / Om
            w = Om * R0
            Om_s = Om * tM
            d = dict(kind=kind, xe=xe, g_ext=g, RGC_kpc=c["RGC"], Omega_s=Om, P_Myr=Per / MYR, w_kms=w / KMS,
                     Omega_scaled=Om_s, P_scaled=2 * math.pi / Om_s, W_scaled=w / vM, R0_scaled=R0 / rM,
                     rhoG_scaled=s5["rhoG_scaled"], a_scaled=a_s, rgr_scaled=rgr, rgr_lab=rgr_lab,
                     r_M_pc=s5["r_M_pc"], t_M_Myr=s5["t_M_Myr"], v_M_kms=s5["v_M_kms"],
                     rin=(0.3 if kind == "point" else 0.05 * a_s))
            ser, fname = mbf5_series(name, fo, xe)
            keys = list(ser["final"]["f_efe"].keys())
            tfs = {}
            for r, lab in zip(rgr, rgr_lab):
                key = min(keys, key=lambda k: abs(float(k) - r))
                if abs(float(key) - r) > 1e-3 * r:
                    raise SystemExit(f"graded radius {r} not in {fname}")
                t5 = tf_c5(ser["series"], key)
                tsx = tf_settle(ser["series"], key)
                tfs[lab] = dict(r=r, tf_c5=t5, tf_settle=tsx,
                                Omega_tf_c5=None if t5 is None else Om_s * t5, Omega_tf_settle=Om_s * tsx,
                                sqrt_r_over_R0=math.sqrt(r / (R0 / rM)))
            d["tf"] = tfs
            d["mbf5_run"] = fname
            res[f"{name}|{fo}"] = d
            P(f"[{fo}] {name}: x_e {xe:.4f}, g_ext {g:.4e} m/s^2, R_GC {c['RGC']} kpc; Omega {Om:.4e} 1/s, "
              f"P {Per / MYR:.1f} Myr, w {w / KMS:.1f} km/s; scaled: Omega {Om_s:.4e} / t_M, P {2 * math.pi / Om_s:.1f} t_M, "
              f"W {w / vM:.2f} v_M, R0 {R0 / rM:.4g} r_M, rho_G {s5['rhoG_scaled']:.3e}, r_in {d['rin']:.4g} r_M")
            for lab, t in tfs.items():
                P(f"    {lab} (r = {t['r']:.4g} r_M): plunge t_f (C5, f<0.5) "
                  + ("none" if t["tf_c5"] is None else f"{t['tf_c5']:.3g} t_M = {t['tf_c5'] * s5['t_M_Myr']:.3g} Myr")
                  + f"; settle t_f (MBF5) {t['tf_settle']:.3g} t_M = {t['tf_settle'] * s5['t_M_Myr']:.3g} Myr; "
                  + "Omega t_f (C5) " + ("-" if t["Omega_tf_c5"] is None else f"{t['Omega_tf_c5']:.4f}")
                  + f", (settle) {t['Omega_tf_settle']:.4f}; sqrt(r/R0) {t['sqrt_r_over_R0']:.3e}")
    # checks against the addendum's printed C1 tables (canonical; the table is per system)
    P("CHECKS against C1(c) (Omega t_f, with MBF5's settle t_f at the compared radius) and C1(d) (sqrt(r/R0)):")
    comp = {"WB": "10 kAU", "Pal3": None, "Pal4": None, "Draco": None}
    for name, ref in OMTF_PRINT.items():
        d = res[f"{name}|canonical"]
        lab = comp[name] or d["rgr_lab"][0]
        v = d["tf"][lab]["Omega_tf_settle"]
        good = ref / 1.35 <= v <= ref * 1.35
        ok &= good
        P(f"  Omega t_f {name} canonical at {lab}: {v:.4f} vs printed {ref} -> {'PASS' if good else 'FAIL'}")
    for name, ref in SQRT_PRINT.items():
        d = res[f"{name}|canonical"]
        lab = comp[name] or d["rgr_lab"][0]
        v = d["tf"][lab]["sqrt_r_over_R0"]
        good = ref / 1.35 <= v <= ref * 1.35
        ok &= good
        P(f"  sqrt(r/R0) {name} at {lab}: {v:.3e} vs printed {ref} -> {'PASS' if good else 'FAIL'}")
    # boost periods (C2): P_b = N t_f,plunge (C5 definition), canonical, WB at 10 kAU and Pal 4 at r_h
    boost = {}
    for name, lab in (("WB", "10 kAU"), ("Pal4", "15.9 pc")):
        d = res[f"{name}|canonical"]
        tf = d["tf"][lab]["tf_c5"]
        for N in (20, 6, 2):
            Pb = N * tf
            Omb = 2 * math.pi / Pb
            R0b = d["xe"] / Omb ** 2
            r = d["tf"][lab]["r"]
            boost[f"{name}|N{N}"] = dict(N=N, tf_plunge=tf, P_b=Pb, Omega_b=Omb, R0_b=R0b, r=r,
                                         R0b_over_r=R0b / r, Omega_b_tf=Omb * tf)
            P(f"BOOST {name} N={N}: t_f,plunge {tf:.3g} t_M, P_b {Pb:.4g} t_M, Omega_b {Omb:.4g} / t_M, "
              f"R0_b {R0b:.4g} r_M ({R0b / r:.3g} x graded r), 3 P_b {3 * Pb:.4g} t_M")
    P("ALL CHECKS", "PASS" if ok else "FAIL")
    suf = "_MUTATE" if MUT else ""
    json.dump(dict(systems=res, boost=boost, checks_pass=ok, mutate=MUT),
              open(os.path.join(HERE, f"mbf7_systems{suf}.json"), "w"), indent=1)
    open(os.path.join(HERE, f"mbf7_systems{suf}.out"), "w").write("\n".join(out) + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
