#!/usr/bin/env python3
"""QW10_G16_VC checker: re-read the committed results JSON and recompute the word and every deciding number.

  python3 qw10_check.py            -> QW10_G16_VC_CHECK.out, exit 0 iff all checks PASS
  python3 qw10_check.py --mutate   -> one expectation flipped (the word must read SHAPE-PASS): must exit 1

kappa = 1/2, 5.41 and L* FITTED.  qwen_4_push wave 2026-12-12.
"""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import qw10_common as C  # noqa: E402

MUT = "--mutate" in sys.argv
LOG = []
OK = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def check(cond, msg):
    OK.append(bool(cond))
    P("[%s] %s" % ("PASS" if cond else "FAIL", msg))
    return bool(cond)


res = json.load(open(os.path.join(LANE, "QW10_G16_VC_results.json")))
d = C.load_sealed()
s_list = C.s_axis(d)
at = {f: np.array(d["bands"][f]["RMv"]["P2_Vc_R0"]["at_s"]) for f in C.FOOTS}
q9 = json.load(open(os.path.join(C.REPO, C.QW9_REL)))
sa = res["s_axis"]
P("=" * 112)
P("QW10_G16_VC CHECK%s  (word in the JSON: %s)" % ("  *** MUTATE ***" if MUT else "", res["word"]))
P("=" * 112)

# --- the s axis, rebuilt from the JSON's own components and the sealed file
Mb1 = d["baryon_variants"]["B1_s1"]["Mb_grid"]
s_M1 = (sa["Mb_total"] - C.GAS_NOM) / (Mb1 - C.GAS_NOM)
x = np.array([sa["m_eff_rec"][v] for v in C.VAR])
s_M2 = float(np.interp(sa["M_eff_R0"], x, s_list))
s_M3p = sa["M_stars"] / C.CENSUS_STARS
check(abs(s_M1 - sa["s_M1"]) <= 1e-12, "C1  s_M1 rebuilds from the JSON components: %.10f vs %.10f" % (s_M1, sa["s_M1"]))
check(abs(s_M2 - sa["s_M2"]) <= 1e-12, "C2  s_M2 rebuilds from M_eff(R0) and the sealed sequence: %.10f vs %.10f" % (s_M2, sa["s_M2"]))
check(abs(s_M3p - sa["s_M3p"]) <= 1e-12, "C3  s_M3' rebuilds: %.10f vs %.10f" % (s_M3p, sa["s_M3p"]))
check(sa["spread"] <= 0.02, "C4  the three s measures agree: spread %.6f <= 0.02" % sa["spread"])
check(abs(sa["s_rec"] - s_M1) <= 1e-12, "C5  s_rec is the primary measure M1: %.10f" % sa["s_rec"])
check(0.98 <= sa["s_rec"] <= 1.02, "C6  the record's own baryon scale lies at the band's CENTRAL value: s_rec = %.8f in [0.98, 1.02]" % sa["s_rec"])
check(abs(sa["s_rec"] - s_list[0]) > 0.02, "C7  ... and NOT at the floor: |s_rec - s_list[0]| = %.6f > 0.02" % abs(sa["s_rec"] - s_list[0]))
check(sa["s_M3_prereg"] < s_list[0], "C8  the pre-registered M3 (spherical enclosed against the effective sequence) has no in-band solution: s = %.6f < floor" % sa["s_M3_prereg"])
check(abs(sa["plane_spherical_ratio"] - 1.2083) <= 5e-3, "C9  the plane/spherical ratio at R0 is a geometry factor: %.4f" % sa["plane_spherical_ratio"])

# --- the models reproduce QW9 and the comparator
for f in C.FOOTS:
    check(abs(res["models"][f]["R3"]["Vc"] - q9["R3-SPH-LQ"][f]["Vc"]["8.122"]) / q9["R3-SPH-LQ"][f]["Vc"]["8.122"] <= 1e-9,
          "C10 [%s] R3 V_c(R0) reproduces QW9 exactly: %.9f" % (f, res["models"][f]["R3"]["Vc"]))
    band = float(np.interp(sa["s_rec"], s_list, at[f]))
    check(abs(band - res["comparator"][f]["band_at_s_rec"]) <= 1e-9,
          "C11 [%s] band(s_rec) rebuilds from the sealed at_s: %.6f" % (f, band))
    check(abs(res["comparator"][f]["gap_like_for_like"] - (res["models"][f]["R3"]["Vc"] - band)) <= 1e-9,
          "C12 [%s] the like-for-like gap = V_R3 - band(s_rec) = %+.4f km/s" % (f, res["comparator"][f]["gap_like_for_like"]))
    check(abs(res["comparator"][f]["gap_frozen"] - (res["models"][f]["R3"]["Vc"] - at[f][0])) <= 1e-9,
          "C13 [%s] the frozen (floor) gap = V_R3 - at_s[0] = %+.4f km/s" % (f, res["comparator"][f]["gap_frozen"]))
    check(abs(res["comparator"][f]["gap_like_for_like"]) > 5.0,
          "C14 [%s] G3 fires on the like-for-like reading: %.2fx the 5 km/s" % (f, abs(res["comparator"][f]["gap_like_for_like"]) / 5.0))
    check(abs(res["comparator"][f]["gap_frozen"]) > 5.0,
          "C15 [%s] G3 fires on QW9's floor reading too: %.2fx the 5 km/s" % (f, abs(res["comparator"][f]["gap_frozen"]) / 5.0))

# --- the decompositions
for f in C.FOOTS:
    dec = res["decomposition"][f]
    check(abs(dec["T_shape"] + dec["T_comparator"] + dec["T_baryon"] - dec["frozen_gap"]) <= 1e-9,
          "C16 [%s] three-term identity: %+.4f %+.4f %+.4f = %+.4f" % (f, dec["T_shape"], dec["T_comparator"], dec["T_baryon"], dec["frozen_gap"]))
    check(abs(dec["T_kernel"] + dec["T_nuarg"] + dec["T_resid"] - dec["lfl_gap"]) <= 1e-9,
          "C17 [%s] secondary identity: %+.4f %+.4f %+.4f = %+.4f" % (f, dec["T_kernel"], dec["T_nuarg"], dec["T_resid"], dec["lfl_gap"]))
    check(dec["T_baryon"] > 8.0,
          "C18 [%s] the floor's baryon-scale credit is > 8 km/s: %+.4f" % (f, dec["T_baryon"]))
    check(abs(dec["T_resid"]) / 226.4 <= 0.01,
          "C19 [%s] the reconstruction residual is <= 1 %%: %+.4f km/s" % (f, dec["T_resid"]))

# --- the row's other five gates and the word
for f in C.FOOTS:
    g = q9["R3-SPH-LQ"][f]["gates"]
    check(all(g[k] for k in ("G1_qrho", "G2_kz", "G4_A", "G5_M80", "G6_chi2")),
          "C20 [%s] the other five gates pass in QW9's committed JSON" % f)
check(all(res["controls"][k] for k in res["controls"]), "C21 all K1-K9 controls pass")
check(res["controls_pass"] is True, "C22 controls_pass is true (a word is allowed)")
word_expected = "SHAPE-PASS" if MUT else "VC-MISS"
check(res["word"] == word_expected, "C23 the word is %s" % word_expected)
check(all(res["gates"][f]["G3_vc_like_for_like"] is False for f in C.FOOTS), "C24 G3 like-for-like is False on both footings")
check(all(res["gates"][f]["G3_vc_floor_reading"] is False for f in C.FOOTS), "C25 G3 floor reading is False on both footings")
for f in C.FOOTS:
    ch = res["comparator"][f]["gap_charity"]
    check(ch < -5.0, "C26 [%s] even at maximum charity (the band's whole s-span + 5 km/s) R3 is short by %+.4f km/s (%.2fx)"
          % (f, ch, abs(ch) / 5.0))

# --- the artefact hygiene
runout = open(os.path.join(LANE, "QW10_G16_VC_RUN.out")).read()
check("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word." in runout,
      "C27 the run output carries the termination line")
check("/Users/" not in runout, "C28 no absolute machine path in the run output")

n = len(OK)
P("")
P("QW10_G16_VC CHECK: %d/%d checks PASS.%s" % (sum(OK), n, "" if not MUT else "  (a MUTATE run: a FAIL is the expected DETECTION)"))
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(LANE, "QW10_G16_VC_CHECK_MUTATE.out" if MUT else "QW10_G16_VC_CHECK.out"), "w").write("\n".join(LOG) + "\n")
sys.exit(0 if all(OK) else 1)
