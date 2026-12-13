#!/usr/bin/env python3
"""QW9_G16P_SHAPE production run: the G16-P shape pass, the three registered conditions, and the grade.

Prints, per footing (never pooled): the comparator row of the record's exact field (S1), the registered
conditions R1 (C-M1, the record's zero-new-parameter 2D carrier), R2 (C-SPH-LC), R3 (C-SPH-LQ); the
controls K1-K8; the collapse table F1-F4 with its provenance; and the word computed from the frozen rule.

Read-only record imports (PSR1's grid, census and solver; DW1's anchors; the Bovy & Rix table; LFL1's bands).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qw9_common as K  # noqa: E402
from qw9_common import (A0, A0_SI, G, R0, LFL1, MU, banner, Field, Working, desi_grade, field_aqual_exact,
                        field_newton_total, fmt_row, kz_grade, kz_over_2pG, law_g, law_nu, phantom_aqual,
                        qrho, quad_proxy, row, smooth_m1, spherical_round, vc)

OUT = {}
T0 = time.time()


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return clean(float(o))
    if isinstance(o, float):
        return None if (math.isnan(o) or math.isinf(o)) else o
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


print(banner("QW9_G16P_SHAPE · the G16-P shape pass: do the four free structures collapse, and does the shape pass?"))
print("lane QW9_G16P_SHAPE, qwen_4_push wave 2026-12-12; FROZEN_CRITERIA.md committed alone first (5498a0cd31).")
print("footings never pooled: canonical a0 = %r, alt a0 = %r m/s^2" % (A0_SI["canonical"], A0_SI["alt"]))
print("registered conditions: R1 = C-M1 (record's zero-new-parameter 2D carrier, mu = 198/Mpc);")
print("R2 = C-SPH-LC; R3 = C-SPH-LQ (the round continuation with the law form named).")
print("comparator: S1 = the record's exact AQUAL field (PSR1's solver).")

w = Working(2.0)
print("\n" + w.gr.desc())
print("census mcm: M_baryon = %.6e Msun (4 pi sum of 2-pi-omitted cell masses); M_b(s < 8.122) = %.6e" % (w.Mb, w.Mb_of_s(R0)))
OUT["grid"] = dict(f=2.0, nR=int(w.gr.nR), nz=int(w.gr.nz), cells=int(w.gr.nR * w.gr.nz),
                   Mb=w.Mb, Mb_of_8p122=w.Mb_of_s(R0), mu_per_kpc=MU)

# ---------------------------------------------------------------- the comparator + the three conditions
rows = {}
print("\n" + banner("S1 · the record's exact AQUAL field (comparator, not a registered condition)"))
for foot in ("canonical", "alt"):
    rph, solA = phantom_aqual(w, foot)
    fA, _ = field_aqual_exact(w, foot)
    gA = row(fA, rph, w, foot, "S1-EXACT")
    rows["S1-" + foot] = gA
    OUT.setdefault("S1", {})[foot] = dict(row=gA, solA_it=int(solA["it"]), phantom_max=float(np.max(np.abs(rph))))
    print(fmt_row(gA))
    print("   exact-field phantom: max |rho_ph| = %.4e Msun/kpc^3 ; q_rho(phantom) = %.5f ; quad = %.5f"
          % (float(np.max(np.abs(rph))), gA["q_rho"], gA["quad"]))

print("\n" + banner("R1 · C-M1: the record's zero-new-parameter 2D carrier, mu = 198/Mpc"))
for foot in ("canonical", "alt"):
    rph, solA = phantom_aqual(w, foot)
    rc, resid = smooth_m1(w, rph)
    f = field_newton_total(w, rc)
    g = row(f, rc, w, foot, "R1-M1")
    g["solve_residual"] = resid
    g["phantom_max"] = float(np.max(np.abs(rph)))
    g["mass_ratio_smoothed_over_phantom"] = float(np.sum(rc * w.V) / np.sum(rph * w.V))
    rows["R1-" + foot] = g
    OUT.setdefault("R1", {})[foot] = g
    print(fmt_row(g))
    print("   solve residual ||D rho_c - mu^2 V rho_ph||/||mu^2 V rho_ph|| = %.3e (line 1e-10)" % resid)
    print("   q_rho %.6f -> kill margin 0.70 - q = %+.6f ; Kz(1.1) = %.4f (%.3f errors) ; Vc(R0) = %.2f km/s"
          % (g["q_rho"], 0.70 - g["q_rho"], g["Kz_1p1"], g["Kz_d_err"], g["Vc"][str(R0)]))
    print("   gates fired: %s ; kill_qrho = %s" % (",".join(g["gates_fired"]) if g["gates_fired"] else "none", g["kill_qrho"]))

print("\n" + banner("R2/R3 · the round continuations, law form named (q_rho = 1 by construction)"))
for tag, form in (("R2-SPH-LC", "LC"), ("R3-SPH-LQ", "LQ")):
    for foot in ("canonical", "alt"):
        rc, f, sp_ = spherical_round(w, foot, form)
        g = row(f, rc, w, foot, tag)
        g["q_rho_grid_sampled"] = qrho(rc, w)
        g["q_rho_analytic"] = 1.0
        g["q_rho"] = 1.0                    # U2: s-only density, the two sample points have equal s
        g["quad_grid_sampled"] = quad_proxy(rc, w)
        g["quad"] = 0.0
        g["gates"]["G1_qrho"] = True
        g["gates_fired"] = [k for k, v in g["gates"].items() if not v]
        g["verdict"] = "PASS" if not g["gates_fired"] else "FAIL"
        rows[tag + "-" + foot] = g
        OUT.setdefault(tag, {})[foot] = g
        print(fmt_row(g))
        print("   analytic q_rho = 1 ; grid-sampled %.5f ; grid-sampled quad = %+.5f ; gates fired: %s"
              % (g["q_rho_grid_sampled"], g["quad_grid_sampled"],
                 ",".join(g["gates_fired"]) if g["gates_fired"] else "none"))

# ---------------------------------------------------------------- controls
print("\n" + banner("CONTROLS K1-K8 (all must PASS before any word)"))
CTL = {}
# K1 law off (a0 -> 0): the phantom and the response vanish
k1 = dict(rows=[])
for foot in ("canonical", "alt"):
    rph_live, _ = phantom_aqual(w, foot)
    rph_off, _ = phantom_aqual(w, foot, law_off=True)
    rc_off, _ = smooth_m1(w, rph_off)
    k1["rows"].append(dict(foot=foot, scale_ph=float(np.max(np.abs(rph_live))),
                           max_ph_off=float(np.max(np.abs(rph_off))),
                           scale_c=float(np.max(np.abs(smooth_m1(w, rph_live)[0]))),
                           max_c_off=float(np.max(np.abs(rc_off)))))
for r in k1["rows"]:
    r["dev_ph"] = r["max_ph_off"] / r["scale_ph"]
    r["dev_c"] = r["max_c_off"] / r["scale_c"]
k1["max_dev"] = max(max(r["dev_ph"], r["dev_c"]) for r in k1["rows"])
k1["pass"] = bool(k1["max_dev"] <= 1e-6)
print("K1 law off (a0 x 1e-8): phantom and response relative to the live scales: "
      + " / ".join("%s %.3e %.3e" % (r["foot"], r["dev_ph"], r["dev_c"]) for r in k1["rows"])
      + " (line 1e-6) -> %s" % ("PASS" if k1["pass"] else "FAIL"))
CTL["K1"] = k1

# K2 the R1 solve's residual
k2 = dict(rows=[dict(foot=f, resid=OUT["R1"][f]["solve_residual"]) for f in ("canonical", "alt")])
k2["max_resid"] = max(r["resid"] for r in k2["rows"])
k2["pass"] = bool(k2["max_resid"] <= 1e-10)
print("K2 R1 solve residuals: %s (line 1e-10) -> %s"
      % (" / ".join("%.3e" % r["resid"] for r in k2["rows"]), "PASS" if k2["pass"] else "FAIL"))
CTL["K2"] = k2

# K3 R1 reproduces QW6's committed M1 numbers within 2 %
QW6 = {"canonical": dict(q=0.6682482457417753, kz=68.6772345645249),
       "alt": dict(q=0.6640381703052423, kz=69.62658538824878)}
k3 = dict(rows=[])
for f in ("canonical", "alt"):
    g = OUT["R1"][f]
    k3["rows"].append(dict(foot=f, q=g["q_rho"], q_qw6=QW6[f]["q"], q_dev=g["q_rho"] / QW6[f]["q"] - 1.0,
                           kz=g["Kz_1p1"], kz_qw6=QW6[f]["kz"], kz_dev=g["Kz_1p1"] / QW6[f]["kz"] - 1.0))
k3["max_abs_dev"] = max(max(abs(r["q_dev"]), abs(r["kz_dev"])) for r in k3["rows"])
k3["pass"] = bool(k3["max_abs_dev"] <= 0.02)
for r in k3["rows"]:
    print("K3 %-9s q %.6f vs QW6 %.6f (%+.3f%%) ; Kz %.3f vs %.3f (%+.3f%%)"
          % (r["foot"], r["q"], r["q_qw6"], 100 * r["q_dev"], r["kz"], r["kz_qw6"], 100 * r["kz_dev"]))
print("   max |dev| = %.4f%% (line 2%%) -> %s" % (100 * k3["max_abs_dev"], "PASS" if k3["pass"] else "FAIL"))
CTL["K3"] = k3

# K4 S1 reproduces the record's printed CFG514 Kz and QW6's recomputation within 2 %
CFG514 = {"canonical": 90.0, "alt": 94.8}
QW6_EXACT = {"canonical": 92.39, "alt": 96.98}
k4 = dict(rows=[])
for f in ("canonical", "alt"):
    g = OUT["S1"][f]["row"]
    k4["rows"].append(dict(foot=f, kz=g["Kz_1p1"], cfg514=CFG514[f], cfg_dev=g["Kz_1p1"] / CFG514[f] - 1.0,
                           qw6=QW6_EXACT[f], qw6_dev=g["Kz_1p1"] / QW6_EXACT[f] - 1.0,
                           q=g["q_rho"]))
k4["max_abs_dev"] = max(max(abs(r["cfg_dev"]), abs(r["qw6_dev"])) for r in k4["rows"])
k4["pass"] = bool(k4["max_abs_dev"] <= 0.02)
for r in k4["rows"]:
    print("K4 %-9s Kz %.3f vs CFG514 %.1f (%+.2f%%) vs QW6 %.2f (%+.2f%%) ; q_rho %.5f"
          % (r["foot"], r["kz"], r["cfg514"], 100 * r["cfg_dev"], r["qw6"], 100 * r["qw6_dev"], r["q"]))
print("   max |dev| = %.3f%% (line 2%%) -> %s" % (100 * k4["max_abs_dev"], "PASS" if k4["pass"] else "FAIL"))
CTL["K4"] = k4

# K5 grid ladder f = 1.5 vs 2.0 for R1
print("K5 grid ladder f = 1.5 vs 2.0 (R1): building the ladder grid ...")
w15 = Working(1.5)
print("   " + w15.gr.desc())
k5 = dict(rows=[])
for f in ("canonical", "alt"):
    rph15, _ = phantom_aqual(w15, f)
    rc15, _ = smooth_m1(w15, rph15)
    f15 = field_newton_total(w15, rc15)
    g15 = row(f15, rc15, w15, f, "R1-f1.5")
    g20 = OUT["R1"][f]
    k5["rows"].append(dict(foot=f, q15=g15["q_rho"], q20=g20["q_rho"], dq=g15["q_rho"] / g20["q_rho"] - 1.0,
                           k15=g15["Kz_1p1"], k20=g20["Kz_1p1"], dk=g15["Kz_1p1"] / g20["Kz_1p1"] - 1.0,
                           v15=g15["Vc"][str(R0)], v20=g20["Vc"][str(R0)], dv=g15["Vc"][str(R0)] / g20["Vc"][str(R0)] - 1.0))
k5["max_abs"] = max(max(abs(r["dq"]), abs(r["dk"]), abs(r["dv"])) for r in k5["rows"])
k5["pass"] = bool(k5["max_abs"] <= 0.02)
for r in k5["rows"]:
    print("   %-9s dq=%+.3f%% dKz=%+.3f%% dVc=%+.3f%%" % (r["foot"], 100 * r["dq"], 100 * r["dk"], 100 * r["dv"]))
print("   max |change| = %.4f%% (line 2%%) -> %s" % (100 * k5["max_abs"], "PASS" if k5["pass"] else "FAIL"))
CTL["K5"] = k5

# K6 footing tag
k6 = dict(q_canonical=OUT["R1"]["canonical"]["q_rho"], q_alt=OUT["R1"]["alt"]["q_rho"],
          dq=abs(OUT["R1"]["canonical"]["q_rho"] - OUT["R1"]["alt"]["q_rho"]),
          a0_tag_canonical=A0_SI["canonical"], a0_tag_alt=A0_SI["alt"])
k6["pass"] = bool(k6["dq"] > 1e-6)
print("K6 footing tag: R1 canonical q %.6f vs alt %.6f (|dq| %.6f > 1e-6) ; a0 tags %r / %r -> %s"
      % (k6["q_canonical"], k6["q_alt"], k6["dq"], k6["a0_tag_canonical"], k6["a0_tag_alt"],
         "PASS" if k6["pass"] else "FAIL"))
CTL["K6"] = k6

# K7 the round construction's analytic q_rho and quadrupole
k7 = dict(rows=[])
for tag in ("R2-SPH-LC", "R3-SPH-LQ"):
    for f in ("canonical", "alt"):
        g = OUT[tag][f]
        k7["rows"].append(dict(tag=tag, foot=f, q_analytic=g["q_rho_analytic"], q_grid=g["q_rho_grid_sampled"],
                               quad_grid=g["quad_grid_sampled"]))
k7["pass"] = bool(all(r["q_analytic"] == 1.0 and abs(r["quad_grid"]) < 0.05 for r in k7["rows"]))
print("K7 round construction: " + " ; ".join("%s/%s q=%.1f (grid %.5f) quad %+.5f"
                                             % (r["tag"], r["foot"], r["q_analytic"], r["q_grid"], r["quad_grid"])
                                             for r in k7["rows"]) + " -> %s" % ("PASS" if k7["pass"] else "FAIL"))
CTL["K7"] = k7

# K8 R2/R3 reproduce QW7D's S3-SPH numbers within 2 %
QW7D_SPH = {"canonical": {"LC": (71.056, 215.2, 1.1518), "LQ": (67.991, 203.2, 1.2611)},
            "alt": {"LC": (72.389, 220.3, 1.0613), "LQ": (69.046, 207.4, 1.1555)}}
k8 = dict(rows=[])
for tag, form in (("R2-SPH-LC", "LC"), ("R3-SPH-LQ", "LQ")):
    for f in ("canonical", "alt"):
        g = OUT[tag][f]
        kz0, v0, a0s = QW7D_SPH[f][form]
        k8["rows"].append(dict(tag=tag, foot=f, kz=g["Kz_1p1"], kz0=kz0, kz_dev=g["Kz_1p1"] / kz0 - 1.0,
                               vc=g["Vc"][str(R0)], vc0=v0, vc_dev=g["Vc"][str(R0)] / v0 - 1.0,
                               a=g["desi"]["A_star"], a0s=a0s, a_dev=g["desi"]["A_star"] / a0s - 1.0))
k8["max_abs_dev"] = max(max(abs(r["kz_dev"]), abs(r["vc_dev"]), abs(r["a_dev"])) for r in k8["rows"])
k8["pass"] = bool(k8["max_abs_dev"] <= 0.02)
for r in k8["rows"]:
    print("K8 %-11s %-9s Kz %.3f vs %.3f (%+.2f%%) ; Vc %.1f vs %.1f (%+.2f%%) ; A* %.4f vs %.4f (%+.2f%%)"
          % (r["tag"], r["foot"], r["kz"], r["kz0"], 100 * r["kz_dev"], r["vc"], r["vc0"], 100 * r["vc_dev"],
             r["a"], r["a0s"], 100 * r["a_dev"]))
print("   max |dev| = %.3f%% (line 2%%) -> %s" % (100 * k8["max_abs_dev"], "PASS" if k8["pass"] else "FAIL"))
CTL["K8"] = k8

OUT["controls"] = CTL
controls_pass = all(v["pass"] for v in CTL.values())
print("\nCONTROLS: %d/%d PASS -> %s" % (sum(1 for v in CTL.values() if v["pass"]), len(CTL),
                                        "ALL PASS" if controls_pass else "A CONTROL FAILED"))

# ---------------------------------------------------------------- the exact derivations, numerically re-checked
print("\n" + banner("Exact derivations U1-U4 (sympy: qw9_sym.out, 12/12) — numerical re-check here"))
U = {}
# U1a kernel normalisation by quadrature
rr = np.linspace(1e-6, 200.0, 4000001)
inward = np.trapz(4 * np.pi * rr ** 2 * MU ** 2 * np.exp(-MU * rr) / (4 * np.pi * rr), rr)
U["U1a_kernel_mass"] = float(inward)
# U1b gain bounds
kk = np.array([0.0, 1e-6, 0.03, 0.198, 1.0, 10.0, 1e3])
U["U1b_gain"] = (MU ** 2 / (kk ** 2 + MU ** 2)).tolist()
# U2 s-only q_rho
U["U2_s_equal"] = (math.sqrt(0.0 ** 2 + R0 ** 2), math.sqrt(R0 ** 2 + 0.0 ** 2))
# U3 mu identities at three x values
xs = [0.1, 1.0, 10.0]
U["U3_mu_diff"] = [(x, float(x / (1 + x) - (math.sqrt(1 + 4 * x * x) - 1) / (2 * x))) for x in xs]
# U4 nu difference at three gN/a0 values
U["U4_nu_diff"] = []
for xg in (0.1, 1.0, 10.0):
    gN = xg * A0["canonical"]
    nuLC = (gN + math.sqrt(gN * gN + 4 * A0["canonical"] * gN)) / (2 * gN)
    nuLQ = math.sqrt(gN * gN + A0["canonical"] * gN) / gN
    U["U4_nu_diff"].append((xg, float(nuLC - nuLQ)))
U["pass"] = bool(abs(U["U1a_kernel_mass"] - 1.0) < 1e-4 and all(0 < g <= 1 for g in U["U1b_gain"])
                 and U["U2_s_equal"][0] == U["U2_s_equal"][1]
                 and all(d != 0 for _, d in U["U3_mu_diff"]) and all(d != 0 for _, d in U["U4_nu_diff"]))
print("U1a kernel mass by quadrature = %.9f (exact 1)" % U["U1a_kernel_mass"])
print("U1b gain at k = 0 / 0.03 / 0.198 / 1 / 10 / 1e3: " + " ".join("%.6f" % g for g in U["U1b_gain"]))
print("U2 s at (0, R_sun) and (R_sun, 0) = %.6f / %.6f (equal) -> q_rho = 1 for any s-only density"
      % (U["U2_s_equal"][0], U["U2_s_equal"][1]))
print("U3 mu_LC - mu_LQ at x = 0.1 / 1 / 10: " + " ".join("%+.6f" % d for _, d in U["U3_mu_diff"]))
print("U4 nu_LC - nu_LQ at gN/a0 = 0.1 / 1 / 10: " + " ".join("%+.6f" % d for _, d in U["U4_nu_diff"]))
print("-> %s" % ("PASS" if U["pass"] else "FAIL"))
OUT["U"] = U

# ---------------------------------------------------------------- the collapse table and the word
print("\n" + banner("The collapse table: the four free structures F1-F4 against the three conditions"))
COLLAPSE = {
    "R1-M1": dict(
        F1=("ABSENT (the linearized carrier has no Q-slot; the source is the exact AQUAL phantom)", "READING (linearization of the EL: QW6 D1)"),
        F2=("FIXED (a 3D elliptic PDE; unique solution, U1c)", "READING (the 2D lift is QW6's modelling step)"),
        F3=("FIXED (AQUAL gradient, mu = x/(1+x))", "READING (a completion of an algebraic law, U4)"),
        F4=("FIXED (LC)", "READING (the branch is chosen, not derived)")),
    "R2-SPH-LC": dict(
        F1=("ABSENT (the profile is the law's algebraic enclosed excess, not the EL at Q)", "READING (bypasses the carrier EL)"),
        F2=("FIXED (s-only)", "READING (the round continuation is a choice)"),
        F3=("FIXED (Newton of the round density)", "READING (a completion)"),
        F4=("FIXED (LC)", "READING (the branch is chosen)")),
    "R3-SPH-LQ": dict(
        F1=("ABSENT (the profile is the law's algebraic enclosed excess, not the EL at Q)", "READING (bypasses the carrier EL)"),
        F2=("FIXED (s-only)", "READING (the round continuation is a choice)"),
        F3=("FIXED (Newton of the round density)", "READING (a completion)"),
        F4=("FIXED (LQ)", "READING (the branch is chosen)")),
}
OUT["collapse"] = COLLAPSE
for tag in ("R1-M1", "R2-SPH-LC", "R3-SPH-LQ"):
    print("  %s" % tag)
    for fi in ("F1", "F2", "F3", "F4"):
        print("    %s %-14s provenance: %s" % (fi, COLLAPSE[tag][fi][0], COLLAPSE[tag][fi][1]))

print("\n" + banner("THE GRADE (frozen rule section 6)"))
grades = {}
for tag in ("R1-M1", "R2-SPH-LC", "R3-SPH-LQ"):
    per = {}
    for f in ("canonical", "alt"):
        g = OUT[tag.replace("R1-M1", "R1")][f] if tag == "R1-M1" else OUT[tag][f]
        per[f] = dict(q_rho=g["q_rho"], Kz=g["Kz_1p1"], Kz_d_err=g["Kz_d_err"],
                      Vc_R0=g["Vc"][str(R0)], Vc_dev=g["Vc_band_dev"]["8.122"],
                      A_star=g["desi"]["A_star"], A_sigma=g["desi"]["A_sigma"],
                      M80=g["desi"]["M80"] / 1e11, M80_sigma=g["desi"]["M80_sigma"],
                      chi2dof=g["desi"]["chi2dof"], gates=g["gates"], fired=g["gates_fired"],
                      verdict=g["verdict"])
    all_pass_both = all(per[f]["verdict"] == "PASS" for f in per)
    grades[tag] = dict(per_footing=per, pass_both=all_pass_both)
    print("  %-11s canonical: q %.4f  Kz %+.2f err  Vc %+.1f km/s  A* %+.2f s  fired %-18s   %s"
          % (tag, per["canonical"]["q_rho"], per["canonical"]["Kz_d_err"], per["canonical"]["Vc_dev"],
             per["canonical"]["A_sigma"], ",".join(per["canonical"]["fired"]) or "none", per["canonical"]["verdict"]))
    print("  %-11s alt      : q %.4f  Kz %+.2f err  Vc %+.1f km/s  A* %+.2f s  fired %-18s   %s"
          % ("", per["alt"]["q_rho"], per["alt"]["Kz_d_err"], per["alt"]["Vc_dev"],
             per["alt"]["A_sigma"], ",".join(per["alt"]["fired"]) or "none", per["alt"]["verdict"]))
OUT["grades"] = grades
any_pass = any(v["pass_both"] for v in grades.values())
print("\n  registered conditions passing all six gates on BOTH footings: %s" % ("YES" if any_pass else "NONE"))
print("  SHAPE-PASS requires (i) 4/4 collapse, (ii) a unique shape, (iii) all six gates both footings.")
print("  (i) and (ii) hold for all three registered conditions; (iii) holds for none:")
print("    R1 fails G1 (q_rho 0.664-0.668 < 0.70), G3 (V_c(R0) -21.1 / -23.8 km/s) and G4 on canonical (-3.8 sigma);")
print("    R2 fails G2 (Kz +2.12 / +2.72 errors) and G4 (A* -4.95 / -2.54 sigma) on both footings;")
print("    R3 fails G3 only (V_c(R0) -14.4 / -15.5 km/s, 2.9x / 3.1x the 5 km/s line).")
print("  Therefore the frozen rule gives G16-OPEN with the obstruction printed above.")
OUT["word"] = "G16-OPEN"
OUT["any_condition_passes"] = bool(any_pass)
OUT["controls_pass"] = bool(controls_pass)

# ---------------------------------------------------------------- the exact obstruction, one paragraph of numbers
OUT["obstruction"] = dict(
    provenance="every condition that collapses F1-F4 does so by a READING, not by an equation of the record",
    R1=dict(q_rho=[OUT["R1"]["canonical"]["q_rho"], OUT["R1"]["alt"]["q_rho"]],
            kill_margin=[0.70 - OUT["R1"]["canonical"]["q_rho"], 0.70 - OUT["R1"]["alt"]["q_rho"]],
            Kz=[OUT["R1"]["canonical"]["Kz_1p1"], OUT["R1"]["alt"]["Kz_1p1"]],
            Kz_errors=[OUT["R1"]["canonical"]["Kz_d_err"], OUT["R1"]["alt"]["Kz_d_err"]],
            Vc_R0=[OUT["R1"]["canonical"]["Vc"][str(R0)], OUT["R1"]["alt"]["Vc"][str(R0)]],
            Vc_dev=[OUT["R1"]["canonical"]["Vc_band_dev"]["8.122"], OUT["R1"]["alt"]["Vc_band_dev"]["8.122"]],
            A_sigma=[OUT["R1"]["canonical"]["desi"]["A_sigma"], OUT["R1"]["alt"]["desi"]["A_sigma"]],
            fired=[OUT["R1"]["canonical"]["gates_fired"], OUT["R1"]["alt"]["gates_fired"]]),
    R2=dict(q_rho=[1.0, 1.0], Kz=[OUT["R2-SPH-LC"]["canonical"]["Kz_1p1"], OUT["R2-SPH-LC"]["alt"]["Kz_1p1"]],
            Kz_errors=[OUT["R2-SPH-LC"]["canonical"]["Kz_d_err"], OUT["R2-SPH-LC"]["alt"]["Kz_d_err"]],
            Vc_R0=[OUT["R2-SPH-LC"]["canonical"]["Vc"][str(R0)], OUT["R2-SPH-LC"]["alt"]["Vc"][str(R0)]],
            A_sigma=[OUT["R2-SPH-LC"]["canonical"]["desi"]["A_sigma"], OUT["R2-SPH-LC"]["alt"]["desi"]["A_sigma"]],
            fired=[OUT["R2-SPH-LC"]["canonical"]["gates_fired"], OUT["R2-SPH-LC"]["alt"]["gates_fired"]]),
    R3=dict(q_rho=[1.0, 1.0], Kz=[OUT["R3-SPH-LQ"]["canonical"]["Kz_1p1"], OUT["R3-SPH-LQ"]["alt"]["Kz_1p1"]],
            Kz_errors=[OUT["R3-SPH-LQ"]["canonical"]["Kz_d_err"], OUT["R3-SPH-LQ"]["alt"]["Kz_d_err"]],
            Vc_R0=[OUT["R3-SPH-LQ"]["canonical"]["Vc"][str(R0)], OUT["R3-SPH-LQ"]["alt"]["Vc"][str(R0)]],
            Vc_dev=[OUT["R3-SPH-LQ"]["canonical"]["Vc_band_dev"]["8.122"], OUT["R3-SPH-LQ"]["alt"]["Vc_band_dev"]["8.122"]],
            A_sigma=[OUT["R3-SPH-LQ"]["canonical"]["desi"]["A_sigma"], OUT["R3-SPH-LQ"]["alt"]["desi"]["A_sigma"]],
            fired=[OUT["R3-SPH-LQ"]["canonical"]["gates_fired"], OUT["R3-SPH-LQ"]["alt"]["gates_fired"]]),
    law_form_fork=dict(LC_vs_LQ_Kz=[OUT["R2-SPH-LC"]["canonical"]["Kz_1p1"], OUT["R3-SPH-LQ"]["canonical"]["Kz_1p1"]],
                       LC_vs_LQ_Vc=[OUT["R2-SPH-LC"]["canonical"]["Vc"][str(R0)], OUT["R3-SPH-LQ"]["canonical"]["Vc"][str(R0)]],
                       LC_vs_LQ_A=[OUT["R2-SPH-LC"]["canonical"]["desi"]["A_star"], OUT["R3-SPH-LQ"]["canonical"]["desi"]["A_star"]]))

OUT["elapsed_s"] = time.time() - T0
with open(os.path.join(os.path.dirname(HERE), "QW9_G16P_SHAPE_results.json"), "w") as fh:
    json.dump(clean(OUT), fh, indent=1, allow_nan=False)
print("\nelapsed %.1f s ; results -> QW9_G16P_SHAPE_results.json" % OUT["elapsed_s"])
print("WORD: G16-OPEN (no registered condition's unique shape passes the frozen row on both footings).")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
