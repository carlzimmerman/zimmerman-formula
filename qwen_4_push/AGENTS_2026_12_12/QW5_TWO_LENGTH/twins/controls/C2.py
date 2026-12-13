#!/usr/bin/env python3
"""C2 (must PASS): the law's MOND radius, an independent comparison with FXG2's K2."""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import two_length_common as TL
ok = True
def chk(name, cond, detail):
    global ok
    print("  %-52s %s  %s" % (name, "PASS" if cond else "FAIL", detail)); ok = ok and cond
r1c = TL.rm_kAU(1.0, TL.A0["canonical"]); r1a = TL.rm_kAU(1.0, TL.A0["alt"])
chk("r_M(1 Msun) canonical = FXG2's 7.9605 kAU", abs(r1c - 7.9605) < 1e-4, "%.6f kAU" % r1c)
chk("r_M(1 Msun) alt = FXG2's 7.2413 kAU", abs(r1a - 7.2413) < 1e-4, "%.6f kAU" % r1a)
chk("r_M(1.5 Msun) canonical", abs(TL.rm_kAU(1.5, TL.A0["canonical"]) - 9.749601) < 1e-5, "%.6f kAU" % TL.rm_kAU(1.5, TL.A0["canonical"]))
print("C2:", "PASS" if ok else "FAIL")
print(TL.TERMINATION)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
