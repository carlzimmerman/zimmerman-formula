#!/usr/bin/env python3
"""C3 (must PASS): MUT1's published numbers reproduced (the control member; never a pass)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import two_length_common as TL
ok = True
def chk(name, cond, detail):
    global ok
    print("  %-52s %s  %s" % (name, "PASS" if cond else "FAIL", detail)); ok = ok and cond
ka = TL.MUT1_HI_PC * TL.PC / TL.AU / 1e3
chk("MUT1 hi 0.05832 pc = 12.02936 kAU", abs(ka - 12.02936) < 1e-4, "%.6f kAU" % ka)
chk("MUT1 S4 1.1719 inside canonical band", TL.BAND["canonical"][0] <= 1.1719 <= TL.BAND["canonical"][1], "1.1719 in %s" % (TL.BAND["canonical"],))
chk("MUT1 EXT 1.1739 inside canonical band", TL.BAND["canonical"][0] <= 1.1739 <= TL.BAND["canonical"][1], "1.1739 in %s" % (TL.BAND["canonical"],))
chk("MUT1 span floor/hi = 371.74", abs(21.68 / TL.MUT1_HI_PC - 371.7421) < 1e-3, "%.4f" % (21.68 / TL.MUT1_HI_PC))
print("C3:", "PASS" if ok else "FAIL")
print(TL.TERMINATION)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
