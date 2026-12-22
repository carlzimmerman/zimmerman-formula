#!/usr/bin/env python3
"""OVL1, disc test D5 once more with the halo the rows use (post hoc, information, changes no word).   nice -n 5 python3 -W ignore -B ovl1_discs_response.py [threshold] -> ovl1_discs_response[_threshold].out
The rows let each counted halo answer to its galaxy (M_c -> M_c (0.45 + 0.38 (h + 1.16)^0.53), h = 5.41 (y/c - 1), y from the theory); the disc test took the counted halo as it is. Here every disc's c/p outside 2 R_d gets the same answer. All else is `ovl1_discs.py`, executed unchanged; first its own case, which must return the committed numbers.
Not redone: the bends themselves (ovl1_bend) still belong to the uncontracted halo at the same c/p. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = [sys.argv[0]] + [q for q in sys.argv[1:] if q == "threshold"]; src = open(os.path.join(HERE, "ovl1_discs.py")).read(); i = src.index("for f in FEET:\n    J_ = json.load"); j = src.index('P("\\nWORD D5 (reported)'); loop = src[i:j]; pre = src[:i].replace("__file__", repr(os.path.join(HERE, "ovl1_discs.py")))
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(compile(pre, "ovl1_discs.py", "exec"), globals())
OUT.clear(); P(f"OVL1 disc test D5 with the halo's answer to its galaxy{f', threshold s = {THR:.5f} a0' if TAG else ''}. Post hoc, information; changes no word; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
old = json.load(open(os.path.join(HERE, f"ovl1_discs{TAG}.json"))); RES.clear(); P("\n== The committed case again (counted halo as it is)"); rng = np.random.default_rng(14); exec(loop, globals())
d = max(abs(RES[k][0] - old[k][0]) for k in RES if k.startswith("fit5")); check("committed_case_returned", d < 0.02, f"bends found over forecast agree with ovl1_discs{TAG}.json within {d:.4f} (the resampling draws differ)")
def kappa_g(f, g, dex):
    r = x[None] * Rd[:, None] * 1e-3; b = GSI * MB[:, None] * (1 - (1 + x) * np.exp(-x)) / r ** 2; M, c, R = halo(MB, dex); T = SH[g]; a = np.clip((c - cg[0]) / (cg[1] - cg[0]), 0, len(cg) - 1.001); i = a.astype(int); a = (a - i)[:, None]; u = np.clip((np.log(r / R[:, None]) - math.log(xg[0])) / math.log(xg[1] / xg[0]), 0, len(xg) - 1.001); j = u.astype(int); u = u - j; i = i[:, None]
    m = (T[i, j] * (1 - a) + T[i + 1, j] * a) * (1 - u) + (T[i, j + 1] * (1 - a) + T[i + 1, j + 1] * a) * u; cc = GSI * 5.41 / 6.41 * M[:, None] * m / r ** 2; a0 = A0[f]; k = cc + THR * a0; y = np.where(b + cc >= law(np.maximum(b - THR * a0, 0), a0), b + cc, k * a0 / np.maximum(a0 - np.minimum(k, 0.999999 * a0), 1e-300)); h = 5.41 * np.maximum(y / cc - 1, 0)
    return np.where(r < R[:, None], cc * (0.45 + 0.38 * (h + 1.16) ** 0.53) / (law(b, a0) - b), 0).max(1)
P("\n== The same with the halo's answer"); rng = np.random.default_rng(14); exec(loop, globals()); P(f"\nWould-be words (information): " + "; ".join(f"{f}: {v}" for f, v in WORD5.items()) + f"\nchecks failed: {BAD}")
open(os.path.join(HERE, f"ovl1_discs_response{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
