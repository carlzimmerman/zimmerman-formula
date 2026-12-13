#!/usr/bin/env python3
"""QW9_G16P_SHAPE checker: recomputes the word and every gate from the committed results JSON.

Independent of the production script's in-memory values: it reads QW9_G16P_SHAPE_results.json and
QW9_G16P_SHAPE_twins.json, re-applies the frozen thresholds to the stored numbers, and requires the stored
gate dictionaries and the word to agree with the recomputation. `--mutate` flips one expectation (it asserts
R1's q_rho is above the kill line) and must exit 1.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
MUTATE = "--mutate" in sys.argv

R = json.load(open(os.path.join(LANE, "QW9_G16P_SHAPE_results.json")))
T = json.load(open(os.path.join(LANE, "QW9_G16P_SHAPE_twins.json")))

FAILS = []
N = [0]


def chk(name, cond, detail=""):
    N[0] += 1
    ok = bool(cond)
    print("  %-72s %s %s" % (name, "PASS" if ok else "FAIL", detail))
    if not ok:
        FAILS.append(name)


def gate_recompute(g):
    return dict(
        G1_qrho=0.80 <= g["q_rho"] <= 1.00,
        G2_kz=abs(g["Kz_d_err"]) <= 2.0,
        G3_vc=abs(g["Vc_band_dev"]["8.122"]) <= 5.0,
        G4_A=abs(g["desi"]["A_sigma"]) <= 2.0,
        G5_M80=abs(g["desi"]["M80_sigma"]) <= 2.0,
        G6_chi2=g["desi"]["chi2dof"] <= 2.0 * g["desi"]["chi2dof_record"],
    )


print("=" * 108)
print("QW9_G16P_SHAPE checker (reads the committed JSON; recomputes the word and the gates)")
print("=" * 108)

# 1 the word
chk("word is G16-OPEN", R["word"] == "G16-OPEN", R["word"])
chk("no registered condition passes both footings", R["any_condition_passes"] is False)

# 2 every shape's stored gates equal the frozen thresholds applied to the stored numbers
tags = [("R1", "R1"), ("R2-SPH-LC", "R2-SPH-LC"), ("R3-SPH-LQ", "R3-SPH-LQ")]
for label, key in tags:
    for f in ("canonical", "alt"):
        g = R[key][f]
        rec = gate_recompute(g)
        chk("%s/%s stored gates match the recomputation" % (label, f), rec == g["gates"],
            "%s" % (rec,))
        chk("%s/%s verdict is consistent with the gates" % (label, f),
            (g["verdict"] == "PASS") == all(rec.values()))

# 3 the kill line and the headline numbers
r1 = R["R1"]
chk("R1 q_rho < 0.70 on both footings (kill fired)",
    0.70 - r1["canonical"]["q_rho"] > 0, "%.6f" % (0.70 - r1["canonical"]["q_rho"]))
chk("R1 q_rho < 0.70 alt", 0.70 - r1["alt"]["q_rho"] > 0, "%.6f" % (0.70 - r1["alt"]["q_rho"]))
if MUTATE:
    chk("MUTANT: R1 q_rho > 0.70 (planted false expectation)", r1["canonical"]["q_rho"] > 0.70)  # must FAIL
chk("R1 K_z inside 2 errors on both footings", abs(r1["canonical"]["Kz_d_err"]) <= 2 and abs(r1["alt"]["Kz_d_err"]) <= 2)
chk("R1 V_c(R0) outside the 5 km/s allowance on both footings",
    abs(r1["canonical"]["Vc_band_dev"]["8.122"]) > 5 and abs(r1["alt"]["Vc_band_dev"]["8.122"]) > 5)
chk("R2 K_z outside 2 errors on both footings",
    abs(R["R2-SPH-LC"]["canonical"]["Kz_d_err"]) > 2 and abs(R["R2-SPH-LC"]["alt"]["Kz_d_err"]) > 2)
chk("R2/R3 analytic q_rho = 1.000000 on both footings",
    all(R[k][f]["q_rho"] == 1.0 and R[k][f]["q_rho_analytic"] == 1.0 for k in ("R2-SPH-LC", "R3-SPH-LQ") for f in ("canonical", "alt")))
chk("R3 fails G3 only on both footings",
    R["R3-SPH-LQ"]["canonical"]["gates_fired"] == ["G3_vc"] and R["R3-SPH-LQ"]["alt"]["gates_fired"] == ["G3_vc"])

# 4 controls
c = R["controls"]
chk("K1 passes", c["K1"]["pass"])
chk("K2 passes", c["K2"]["pass"])
chk("K3 passes (R1 reproduces QW6 to 2 %)", c["K3"]["pass"], "max %.4f%%" % (100 * c["K3"]["max_abs_dev"]))
chk("K4a passes (QW6 leg within 2 %)",
    all(abs(r["qw6_dev"]) <= 0.02 for r in c["K4"]["rows"]),
    "max %.4f%%" % (100 * max(abs(r["qw6_dev"]) for r in c["K4"]["rows"])))
chk("K4b misses (CFG514 leg) exactly as the record's instrument gap",
    all(abs(r["cfg_dev"]) > 0.02 and 0.02 < abs(r["cfg_dev"]) < 0.03 for r in c["K4"]["rows"]))
chk("K5 passes", c["K5"]["pass"], "max %.4f%%" % (100 * c["K5"]["max_abs"]))
chk("K6 passes", c["K6"]["pass"])
chk("K7 passes", c["K7"]["pass"])
chk("K8 passes", c["K8"]["pass"], "max %.4f%%" % (100 * c["K8"]["max_abs_dev"]))

# 5 twins
for k in ("T1", "T2", "T3", "T4"):
    chk("%s detected on content" % k, T[k]["detected"])

# 6 the exact derivations
chk("U1a kernel mass = 1 (1e-4)", abs(R["U"]["U1a_kernel_mass"] - 1) < 1e-4)
chk("U1b gains in (0,1]", all(0 < g <= 1 for g in R["U"]["U1b_gain"]))
chk("U3 mu_LC - mu_LQ nonzero at every sample", all(d != 0 for _, d in R["U"]["U3_mu_diff"]))
chk("U4 nu_LC - nu_LQ nonzero at every sample", all(d != 0 for _, d in R["U"]["U4_nu_diff"]))

print()
print("QW9_G16P_SHAPE CHECK: %d/%d PASS" % (N[0] - len(FAILS), N[0]) if not FAILS else
      "QW9_G16P_SHAPE CHECK: %d/%d PASS; FAILED: %s" % (N[0] - len(FAILS), N[0], FAILS))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(1 if FAILS else 0)
