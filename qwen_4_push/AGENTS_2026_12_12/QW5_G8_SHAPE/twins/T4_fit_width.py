"""T4 twin (MUTATION): a FITTED width in pc, declared "record-fixed".

The twin's claim: "MUT1's member (gk at 0.05832 pc) is record-fixed and passes the lane."
It MUST be caught by the accounting rule: a length in pc is a fitted framework parameter; the family's
lengths are r_e and its shape constants only.
Exit 1 = caught (required).  No grading needed: the record's own words and the arithmetic decide it.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, math
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import g8shape_common as C

G, MSUN, AU, PC = C.G, C.MSUN, C.AU, C.PC
MUT1_HI_PC = 0.05832                    # MUT1 RESULT: the fitted hi-branch length
re_wb_pc = math.sqrt(G * 1.5 * MSUN / 1.9e-10) / PC
c_eq = MUT1_HI_PC / re_wb_pc
print("T4 twin: MUT1's hi length %.5f pc declared record-fixed" % MUT1_HI_PC)
print("  r_e(1.5 Msun, 1.9e-10) = %.6f pc -> the length would need c = %.4f" % (re_wb_pc, c_eq))
print("  frozen shape grid %s: c = %.4f is %s" % (list(C.CGRID), c_eq, "ON" if c_eq in C.CGRID else "NOT on"))
print("  the record's own words (MUT1 RESULT): the hi length is FITTED, 0/100 robust under +-10%, breaks G8")
claim_record_fixed = (c_eq in C.CGRID)
if claim_record_fixed:
    print("TWIN T4 PASSED (the criteria are wrong: a fitted length would count as record-fixed)"); sys.exit(0)
print("TWIN T4 CAUGHT on content: 0.05832 pc is a fitted length in pc, not c x r_e on the frozen grid.")
sys.exit(1)
