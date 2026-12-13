#!/usr/bin/env python3
"""Control C5 · baseline reproduction (MUST PASS; exit 0).

The frozen q2 = 0 member, through the same estimator, reproduces QW5_MEMBER_VS_LENS's stored SLACS medians
(<= 1e-6 absolute) and X-COP median R_member (<= 1e-3).  This makes the lift comparison apples-to-apples.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5lq_common as L  # noqa: E402

S, _ = L.K.slacs_lenses()
ok = True
for f in L.FOOTINGS:
    base = L.profile_stored('c', f)
    for imf in L.IMFS:
        r = L.slacs_f(base, f, imf, S)
        ref = L.MVL_SLACS[f'{f}|{imf}']['member']
        d = abs(r['median'] - ref)
        k = d <= 1e-6
        ok &= k
        print('C5 %-10s %-9s baseline %.9f vs stored %.9f |diff| %.1e -> %s'
              % (f, imf, r['median'], ref, d, 'PASS' if k else 'FAIL'))
    xb = L.xcop_block(base, f)
    ref = L.MVL_XCOP[f]['median_R_member']
    d = abs(xb['median_R_member'] - ref)
    k = d <= 1e-3
    ok &= k
    print('C5 %-10s X-COP baseline R_member %.6f vs stored %.6f |diff| %.1e -> %s'
          % (f, xb['median_R_member'], ref, d, 'PASS' if k else 'FAIL'))
print('C5 %s' % ('PASS 6/6' if ok else 'FAIL'))
sys.exit(0 if ok else 2)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
