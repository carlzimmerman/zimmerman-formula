#!/usr/bin/env python3
"""DR4CP1 information after the run (DEPARTURES.md D-CP1-01; changes no word).  Why TWn and TWm failed: the ladder's slope is
not identified when the cells' true contamination does not vary (Newton and TP6-only skies), so the fit runs away.  Printed:
TWn / TWt medians and the count of runaway fits (|s| > 10); the mutated-cell twin re-run on skies WITH a contamination spread
(TWc companions, TWb boost + companions).
  CP1_SCR=<scratch> caffeinate -i nice -n 17 python3 -I -B cp1_info.py
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cp1_run as RN  # noqa: E402
sys.path.pop(0)

S, NAMES = {}, {}
for smp in ("U", "V"):
    S[smp], NAMES[smp], _ = RN.prep(smp)
cells = [(smp, f"cell{i}") for smp in ("U", "V") for i in range(len(NAMES[smp]))]
Varr = np.array([RN.cell_stats(S[a][b])[0] for a, b in cells])
jm = [i for i, (smp, cn) in enumerate(cells) if smp == "V" and NAMES["V"][int(cn[4:])] == "r1g1"][0]
out, lines = {}, []
P = lambda s="": (print(s, flush=True), lines.append(s))
P("DR4CP1 information (D-CP1-01; changes no word). " + RN.HDR)
for hyp, nm in (("H0", "TWn"), ("TP6_canonical", "TWt"), ("CMP", "TWc"), ("BCMP", "TWb")):
    R0s, ss, caught, run = [], [], 0, 0
    for k in range(RN.N_TW):
        L, R = [], []
        for smp, cn in cells:
            d = S[smp][cn]
            l_, _, r_ = RN.lr_of(d["tw"][hyp][k] - d["Nm"], d["w"]); L.append(float(l_)); R.append(float(r_))
        L, R = np.array(L), np.array(R)
        ft = RN.fit_line(L, R, Varr)
        R0s.append(ft["par"][0]); ss.append(ft["par"][1]); run += int(abs(ft["par"][1]) > 10)
        R2 = R.copy(); R2[jm] += 5 * math.sqrt(Varr[jm, 1, 1])
        caught += int(RN.fit_line(L, R2, Varr)["resid"][jm] >= 3)
    R0s, ss = np.array(R0s), np.array(ss)
    ok = np.abs(ss) <= 10
    out[nm] = dict(median_R0=float(np.median(R0s)), median_s=float(np.median(ss)), runaway=run, mean_R0_nonrunaway=float(R0s[ok].mean()),
                   sd_R0_nonrunaway=float(R0s[ok].std(ddof=1)), mean_s_nonrunaway=float(ss[ok].mean()), mutated_caught=caught)
    P(f"  {nm} ({hyp}): runaway fits (|s| > 10) {run}/100; median R0 {np.median(R0s):+.4f}, median s {np.median(ss):+.3f}; without runaways "
      f"mean R0 {R0s[ok].mean():+.4f} (SD {R0s[ok].std(ddof=1):.4f}), mean s {ss[ok].mean():+.3f}; mutated V r1g1 (+5 sigma on R) caught {caught}/100")
json.dump(out, open(os.path.join(RN.K.HERE, "cp1_info.json"), "w"), indent=1)
open(os.path.join(RN.K.HERE, "cp1_info.out"), "w").write("\n".join(lines) + "\n")
