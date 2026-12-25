#!/usr/bin/env python3
"""WBM15, after the second program (no vote): the two programs' made-up skies differ most in strong bends (first: 289 pairs with D over 100 in the mix; second: 25). Does Gaia's own quality number (RUWE, cut at 1.4) rise with D in our skies as in the real stars?
python3 -B wbm15_ruwe_check.py -> wbm15_ruwe_check.out"""
from wbm15_count import *
D = W.level(F, F["bin"], F["used"])["D1"][A2]; q = [np.load(f) for f in sorted(glob.glob(os.path.join(O, "skyr_C_[0-9][0-9][0-9].npz")))]; mD = np.concatenate([a["D1"] for a in q])[:, have]; mR = np.concatenate([a["ruwe"] for a in q])[:, have]
for a, b in zip(np.r_[0, 5, ED[:-1]], np.r_[5, LINE, ED[1:]]):
    m, r = (D > a) & (D <= b), (mD > a) & (mD <= b) & np.isfinite(mR); print("D %5.1f to %-6.4g real stars %5d: RUWE 16, 50, 84 per cent %s | made up %7.1f a sky: %s" % (a, b, m.sum(), np.quantile(ru[m], [.16, .5, .84]).round(2) if m.any() else "-", r.sum() / len(mD), np.quantile(mR[r], [.16, .5, .84]).round(2)))
J2 = json.load(open(os.path.join(HERE, "second_program", "s2_result.json")))
def dig(x, k):
    if isinstance(x, dict):
        for a, b in x.items():
            if a == k: yield b
            else: yield from dig(b, k)
print("second program, of the made-up bending pairs fast:", [round(v, 3) for v in dig(J2, "bend_that_are_fast")])
