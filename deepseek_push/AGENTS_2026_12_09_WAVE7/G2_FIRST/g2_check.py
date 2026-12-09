#!/usr/bin/env python3
"""G2_FIRST: the post-run checks.  Reads the Lean outputs and numbers.json and asserts the
facts the report quotes.  Exit 0 only if every one holds."""

import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OK = []


def check(name, cond, msg=""):
    OK.append((name, bool(cond), msg))
    print(f"  {'PASS' if cond else 'FAIL'} {name} {msg}")


# ---- the Lean certificate -----------------------------------------------------------
lean = open(os.path.join(HERE, "G2_FIRST_lean.out")).read()
axlines = [ln for ln in lean.splitlines() if ln.startswith("'G2First.")]
check("lean_exit", "error" not in lean.lower(), "no 'error' in G2_FIRST_lean.out")
check("lean_audit_lines", len(axlines) == 23, f"{len(axlines)} theorems audited")
check("lean_axioms", all(ln.rstrip().endswith("[propext, Classical.choice, Quot.sound]") for ln in axlines),
      "every theorem: exactly the allowed axioms")
check("lean_no_sorry", not any("sorryAx" in ln for ln in axlines), "no sorryAx")
mut = open(os.path.join(HERE, "G2_FIRST_MUTATE_lean.out")).read()
check("mutant_bites", "error" in mut.lower() and "linarith failed" in mut.lower(),
      "the flipped Pal 4 claim fails at linarith")

# ---- numbers.json -------------------------------------------------------------------
D = json.load(open(os.path.join(HERE, "numbers.json")))
q = D["binary"]["q_band"]
check("q_band", 0.1010 < q[0] < 0.1012 and 0.1250 < q[1] < 0.1252, f"q = {q[0]:.4f}-{q[1]:.4f}")
gs = D["binary"]["g_self"]
check("g_self", abs(gs / 2.22e-11 - 1) < 5e-3, f"g_self = {gs:.4e}")
check("S_brief_at_gpri", abs(D["bandpass"]["S_at_binary"]["GPRI 1.9e-10"] - 0.07592) < 1e-4,
      "brief's screen on the binary's GPRI q = 0.0759")
check("brief_max_on_band", abs(max(D["bandpass"]["S_at_binary"].values()) - 0.12239) < 1e-4,
      "max over the band 0.1224 < 0.14")
check("q_for_014", 0.1274 < D["bandpass"]["q_for_S_014"] < 0.1276, "14 % needs q = 0.1275 > 0.1251")
need = D["required_S"]["need"]["canonical"]
check("S_need_8", abs(need["0.08"]["S_20_30"] - 0.4782) < 1e-3, "8 % needs S 0.478")
check("S_need_16", abs(need["0.16"]["S_20_30"] - 0.9564) < 1e-3, "16 % needs S 0.956")
check("brief_S014", abs(D["required_S"]["brief_S014_gives"]["canonical"] - 0.02342) < 1e-4,
      "S = 0.14 gives 2.34 %")
p4 = D["pal4"]["q_overall"]
check("pal4_q", abs(p4[0] - 0.46038) < 1e-4 and abs(p4[1] - 4.80121) < 1e-4,
      f"Pal 4 q = {p4[0]:.4f}-{p4[1]:.4f} (ALT1 control 8.9e-16)")
check("pal4_S_low", D["pal4"]["S_brief"]["0.4603817442460363"] > 0.999, "S(Pal 4 low) = 0.9998")
check("pal4_S_top", abs(D["pal4"]["S_brief"]["4.801213022010675"] - 0.18838) < 1e-4, "S(Pal 4 top) = 0.1884")
qa = D["planets"]["q_cassini"]
check("cassini_q", 3.0e7 < qa < 3.2e7, f"q_Cassini = {qa:.3e}")
check("cassini_S", D["S_at"]["brief"]["cassini"] < 1e-50, "S(Cassini) < 1e-50")
for f in ("canonical", "alt"):
    s = D["bins"][f"grid_summary_{f}"]
    check(f"grid_no_G6_{f}", s["n_chi2_le_14_and_G6"] == 0,
          f"{s['n_chi2_le_14']} points at p>=0.05, {s['n_chi2_le_14_and_G6']} of them keep Pal 4")
    c = D["pool"][f]["calibrated"]
    check(f"pool_brief_below_{f}", not c["B_brief"]["in_band"], f"brief pooled {c['B_brief']['gamma']:.4f}")
    check(f"pool_G6safe_below_{f}", not c["G6_safe"]["in_band"], f"Pal4-safe pooled {c['G6_safe']['gamma']:.4f}")
    check(f"pool_G2_inband_{f}", c["G2_2030"]["in_band"], f"G2-fitting pooled {c['G2_2030']['gamma']:.4f}")
    check(f"pool_PQ_inband_{f}", c["PQ"]["in_band"], f"bare law pooled {c['PQ']['gamma']:.4f}")
    check(f"pool_PQ_control_{f}", abs(c["PQ"]["gamma"] - D["pool"][f]["cw1_PQ"]) < 0.03,
          f"PQ vs CW1 {D['pool'][f]['cw1_PQ']}")
    # the squeeze itself: G2 in band => Pal 4 over the allowance
    sel = D["bins"]["selected_full"]
    sG2 = sel[f"{f}|bestG2"]
    check(f"squeeze_{f}", c["G2_2030"]["in_band"] and sG2["S_p4lo"] > D["pal4"]["G6_allowance"]["S_max"][f],
          f"G2 in band and S(Pal4 low) {sG2['S_p4lo']:.3f} > allowance {D['pal4']['G6_allowance']['S_max'][f]:.3f}")

bad = [o for o in OK if not o[1]]
print(f"\n{len(OK)-len(bad)}/{len(OK)} checks pass")
sys.exit(1 if bad else 0)
