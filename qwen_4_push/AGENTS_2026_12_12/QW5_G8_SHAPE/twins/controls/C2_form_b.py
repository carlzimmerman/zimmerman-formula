"""Control C2 (must PASS): form B's pooled S4 = 0.9925 canonical / 1.0131 alt, tally 10/5/2.
Exit 0 = reproduced (required).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import g8shape_common as C
bad = 0
for foot, ref in (("canonical", 0.9925), ("alt", 1.0131)):
    g2 = C.g2_full(C.M.FORM_B["scr"], foot, C.A0[foot])
    ok = abs(g2["S4"] - ref) <= 5e-4
    bad += (not ok)
    print("  %-9s S4 %.4f (record %.4f) chi2 %.3f pal4 %.3g %s"
          % (foot, g2["S4"], ref, g2["chi2"], C.M.pal4(C.M.FORM_B["scr"], foot, C.A0[foot]), "PASS" if ok else "FAIL"))
print("C2 %s" % ("PASS" if bad == 0 else "FAIL"))
sys.exit(0 if bad == 0 else 1)
