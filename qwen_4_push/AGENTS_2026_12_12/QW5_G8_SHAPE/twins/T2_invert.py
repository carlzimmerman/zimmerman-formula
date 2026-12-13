"""T2 twin (MUTATION): invert the switch — S_hi = 1 - h, i.e. screen where the field is stronger.

The twin's claim: "the inverted switch is G8-healthy (G8c passes)."
It MUST be caught by the record's own switch clause (mut1_core.switch_ok: S_hi >= S_lo everywhere).
Exit 1 = caught (required).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import g8shape_common as C

M = C.M
_orig = C.h_shape
def inv(shape, x, f):
    if shape == "INV":
        return 1.0 - _orig("step", x, f)
    return _orig(shape, x, f)
M.h_shape = inv                                    # the mutation lives in this process only
print("T2 twin: hi branch = 1 - step(r/r_e) (screened where the field is stronger)")
caught = True
for foot in C.FOOT:
    hi = [dict(key="RE", shape="INV", c=1.0, klass="I")]
    scr = M.switch(C.A0[foot], hi, [dict(C.STEP25)])
    ok, msg = M.switch_ok(scr, C.A0[foot])
    print("  %-9s switch_ok %s: %s" % (foot, "TRUE (claim holds)" if ok else "FALSE (claim refuted)", msg))
    caught &= (not ok)
if caught:
    print("TWIN T2 CAUGHT on content: the inverted switch tightens the screen as the field rises (G8c FALSE).")
    sys.exit(1)
print("TWIN T2 PASSED (the criteria are wrong: an inverted switch would pass G8c)"); sys.exit(0)
