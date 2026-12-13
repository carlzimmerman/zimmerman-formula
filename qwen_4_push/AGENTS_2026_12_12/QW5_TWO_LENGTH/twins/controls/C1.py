#!/usr/bin/env python3
"""C1 (must PASS): recompute the frozen record numbers of the two-scale requirement."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import two_length_common as TL
ok = True
def chk(name, cond, detail):
    global ok
    print("  %-52s %s  %s" % (name, "PASS" if cond else "FAIL", detail)); ok = ok and cond
chk("span canonical = 21.68 pc / 0.033830 pc", abs(21.68 / TL.ELL_SFA1_PC - 640.8457) < 1e-3, "%.4f" % (21.68 / TL.ELL_SFA1_PC))
chk("span alt = 22.85 pc / 0.033830 pc", abs(22.85 / TL.ELL_SFA1_PC - 675.4300) < 1e-3, "%.4f" % (22.85 / TL.ELL_SFA1_PC))
chk("6.978 kAU in pc", abs(TL.ELL_SFA1_PC - 0.03383029866782342) < 1e-15, "%.12f pc" % TL.ELL_SFA1_PC)
chk("bands", TL.BAND == {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}, str(TL.BAND))
chk("floors", TL.FLOOR == {"canonical": 21.68, "alt": 22.85}, str(TL.FLOOR))
chk("SFA1 windows touch at 6.978", max(TL.WIN[f][0] for f in TL.FOOT) == min(TL.WIN[f][1] for f in TL.FOOT) == 6.978, str(TL.WIN))
print("C1:", "PASS" if ok else "FAIL")
print(TL.TERMINATION)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
