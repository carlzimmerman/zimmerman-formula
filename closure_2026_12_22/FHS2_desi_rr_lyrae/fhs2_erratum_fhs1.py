#!/usr/bin/env python3
"""FHS2, for FHS1's record: what the Keck list's speed offset (AMENDMENT_A1.md: 44 km/s too low) does to FHS1's published numbers.
FHS1's own program and lists, unchanged except for that shift.  python3 -B fhs2_erratum_fhs1.py -> fhs2_erratum_fhs1.json / .out
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import fhs2 as Q, numpy as np
F = Q.F; np.seterr(all="ignore"); say = F.Out(); ch = F.prior(); RAW = F.load_all(); PM = F.pm_sample(RAW); G = json.load(open(os.path.join(Q.ONE, "fhs1_stars.json")))["models"]; L = RAW["RL"]; R2 = Q.lists(); R = {}
say("FHS1 again with every Keck RR Lyrae speed raised by 44 km/s. f = star speed / speed the model needs, bias factor and error as in FHS1")
for m in ("B_canonical", "B_alt", "H"):
    b, sf = G[m]["bias"], G[m]["s_f"]; T = F.table(m); R[m] = {}
    for shift in (0.0, Q.KECK):
        a = F.one_fit(F.rv_sample(dict(RAW, RL=dict(L, v=L["v"] + shift))), PM, T, ch); c = F.one_fit(F.rv_sample(dict(RAW, RL=dict(R2["RL"], v=R2["RL"]["v"] + shift))), PM, T, ch); f, g = a["f"] / b, c["f"] / b; R[m][f"{shift:+.0f}"] = dict(f=f, z=(f - 1) / sf, word=F.word(f, sf), radial_flow=a["vr0"], f_confirmed_only=g, word_confirmed_only=F.word(g, sf))
        say(f"  {m:12s} shift {shift:+3.0f}: f {f:.3f} (z {(f - 1) / sf:+.2f}, {F.word(f, sf)}), radial flow {a['vr0']:+.0f} km/s | without the five Keck stars in no catalogue: f {g:.3f} ({F.word(g, sf)})")
R["moved"] = [m for m in ("B_canonical", "B_alt", "H") if R[m]["+0"]["word"] != R[m]["+44"]["word"]]; say("words of FHS1 that move: " + (", ".join(R["moved"]) or "none")); Q.save(R, say, "fhs2_erratum_fhs1")
