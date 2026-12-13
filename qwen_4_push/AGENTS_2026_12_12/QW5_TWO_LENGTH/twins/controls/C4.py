#!/usr/bin/env python3
"""C4 (must PASS): the EFE radius recomputed at the two environments."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import two_length_common as TL
ok = True
def chk(name, cond, detail):
    global ok
    print("  %-52s %s  %s" % (name, "PASS" if cond else "FAIL", detail)); ok = ok and cond
r1 = TL.re_kAU(1.5, TL.GE_WB_PRIMARY); r2 = TL.re_kAU(1.5, TL.GE_WB_G1)
chk("r_e(1.5 Msun, 1.9e-10) = 6.84313 kAU", abs(r1 - 6.84313) < 1e-4, "%.6f kAU" % r1)
chk("r_e(1.5 Msun, 1.778e-10) = 7.07401 kAU", abs(r2 - 7.07401) < 1e-4, "%.6f kAU" % r2)
lo = min(TL.re_pc(m, ge) for m in TL.P4_MASS for ge in (0.1346 * TL.A0["canonical"], 0.1178 * TL.A0["alt"]))
hi = max(TL.re_pc(m, ge) for m in TL.P4_MASS for ge in (0.0747 * TL.A0["canonical"], 0.0678 * TL.A0["alt"]))
chk("r_e(P4) band 10.7416-28.7799 pc", abs(lo - 10.74155) < 1e-3 and abs(hi - 28.77988) < 1e-3, "[%.5f, %.5f] pc" % (lo, hi))
print("C4:", "PASS" if ok else "FAIL")
print(TL.TERMINATION)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
