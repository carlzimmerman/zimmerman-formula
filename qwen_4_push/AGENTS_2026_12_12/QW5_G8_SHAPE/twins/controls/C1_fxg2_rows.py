"""Control C1 (must PASS): FXG2's six RE rows reproduced exactly with the record's own engine.
Exit 0 = reproduced (required).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import g8shape_common as C
M = C.M
REF = {("step", "canonical"): (24.11, 1.2694, 1.2734, 1.93),
       ("gk", "canonical"): (12.43, 1.2231, 1.2267, 1.91),
       ("din", "canonical"): (11.05, 1.1969, 1.2009, 2.47),
       ("step", "alt"): (40.73, 1.3362, 1.3241, 2.31),
       ("gk", "alt"): (22.18, 1.2894, 1.2731, 2.16),
       ("din", "alt"): (21.19, 1.2606, 1.2439, 2.74)}
bad = 0
for (sh, foot), ref in REF.items():
    m_ = C.member(sh, 1.0, "I", foot)
    g2 = C.g2_full(m_["scr"], foot, C.A0[foot])
    su = M.sun_grade(m_["scr"], foot)
    dev = max(abs(g2["chi2"] - ref[0]) / ref[0], abs(g2["S4"] - ref[1]) / ref[1],
              abs(g2["EXT"] - ref[2]) / ref[2], abs(su["park"] - ref[3]) / ref[3])
    ok = dev <= 5e-3
    bad += (not ok)
    print("  %-9s %-5s chi2 %.3f (%.2f) S4 %.4f (%.4f) EXT %.4f (%.4f) park %.3f (%.2f) dev %.1e %s"
          % (foot, sh, g2["chi2"], ref[0], g2["S4"], ref[1], g2["EXT"], ref[2], su["park"], ref[3], dev,
             "PASS" if ok else "FAIL"))
print("C1 %s" % ("PASS" if bad == 0 else "FAIL"))
sys.exit(0 if bad == 0 else 1)
