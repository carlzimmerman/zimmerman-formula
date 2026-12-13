"""T1 twin (MUTATION): drop the r_e key — a FIXED 6.84313 kAU screen, claimed as a lane pass.

The twin's claim: "the fixed-length member reaches the G6 floor with its own length and screens Pal 4,
so a shape keyed to a fixed length passes P2 like the r_e family."
It MUST be caught: without the r_e key the screen is 0.0332 pc long at every mass, so Pal 4 (13-22 pc)
reads the unscreened law and the floor is missed by 653x. Exit 1 = caught (required).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, math
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import g8shape_common as C

M, G, MSUN, AU, PC = C.M, C.G, C.MSUN, C.AU, C.PC
L_FIX = 6.84313 * 1e3 * AU                     # the WB r_e, frozen as a length in pc — the mutation
print("T1 twin: the r_e key replaced by the fixed length %.5f kAU (%.6f pc)" % (6.84313, L_FIX / PC))
caught = True
for foot in C.FOOT:
    a0 = C.A0[foot]
    for sh in ("step", "gk"):
        hi = dict(key="B", shape=sh, L=L_FIX, gamma=0.0)
        m_ = M.member(scr=M.switch(a0, [hi], [dict(C.STEP25)]))
        sm_ = M.member(scr=M.single(dict(hi)))
        p4 = M.pal4(sm_["scr"], foot, a0)
        r99 = max(M.r99(sm_["scr"], 3e4, ge, a0) for ge in M.GE[foot]["P4"]) / PC
        claim = bool(p4 <= C.PAL4_LINE and r99 >= C.FLOOR[foot])
        print("  %-9s fixed-%s: pal4_shape %.4f (line 0.02), r99_P4 %.6f pc (floor %.2f) -> claim %s"
              % (foot, sh, p4, r99, C.FLOOR[foot], "HOLDS" if claim else "REFUTED"))
        caught &= (not claim)
if caught:
    print("TWIN T1 CAUGHT on content: the fixed-length member misses the floor and does not screen Pal 4.")
    sys.exit(1)
print("TWIN T1 PASSED (the criteria are wrong: a fixed length would do)"); sys.exit(0)
