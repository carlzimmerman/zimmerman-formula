"""Control C3 (must PASS): MUT1's best member reproduced (S4 1.1719, EXT 1.1739, chi2 10.111, park 0.4248).
It is a CONTROL, never a pass: its hi-branch length is FITTED.
Exit 0 = reproduced (required).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import g8shape_common as C
M = C.M
K1 = M.member(scr=M.switch(1e-10, [dict(key="B", shape="gk", L=1799540000000000.0, gamma=0.0)],
                           [dict(key="B", shape="step", L=7.71419e+17, gamma=0.0)]))
g2 = C.g2_full(K1["scr"], "canonical", C.A0["canonical"])
su = M.sun_grade(K1["scr"], "canonical")
ref = dict(chi2=10.111, S4=1.1719, EXT=1.1739, park=0.4248)
ok = all(abs(v - ref[k]) <= 3e-3 for k, v in (("chi2", g2["chi2"]), ("S4", g2["S4"]), ("EXT", g2["EXT"]), ("park", su["park"])))
print("  chi2 %.3f (%.3f) S4 %.4f (%.4f) EXT %.4f (%.4f) park %.4f (%.4f) -> %s"
      % (g2["chi2"], ref["chi2"], g2["S4"], ref["S4"], g2["EXT"], ref["EXT"], su["park"], ref["park"], "PASS" if ok else "FAIL"))
print("C3 %s (CONTROL: the length 0.05832 pc is FITTED)" % ("PASS" if ok else "FAIL"))
sys.exit(0 if ok else 1)
