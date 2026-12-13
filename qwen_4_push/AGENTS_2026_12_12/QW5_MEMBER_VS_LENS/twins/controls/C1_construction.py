#!/usr/bin/env python3
"""CONTROL C1 (must PASS): the profile used is the committed member, and its charge is the record's.

(i) the stored inner coefficients c_k reproduce the stored Q_profile at the eight committed radii to
    <= 1e-12 relative (the profile used is the committed member itself);
(ii) Q_member(u) = Q_rec(u) at the twelve record shell edges and at u_m to <= 1e-9 absolute, every cell;
(iii) the exact origin coefficients are c2 = c4 = 0 (the frozen q2 = 0 hole).
Exit 0 = pass.  A failure means an implementation error (the lane stops).

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5mvl_common as K  # noqa: E402

ok = True
for key in K.KEYS:
    m = K.member_stored(*key.split('|'))
    st = K.STORED['cells'][key]
    qp = np.array(st['Q_profile'], float)
    qmine = np.array([float(m['Q'](np.array([row[0]]))[0]) for row in qp])
    rq = float(np.max(np.abs(qmine / qp[:, 1] - 1.0)))
    worst = 0.0
    for e in list(K.SHELL_EDGES) + [K.UM_FRAC]:
        u = float(e) * m['x_ta']
        worst = max(worst, abs(float(m['Q'](np.array([u]))[0]) - float(m['Q_rec'](np.array([u]))[0])))
    o2 = abs(m['c'][2]) <= 1e-12 and abs(m['c'][4]) <= 1e-12
    good = bool(rq <= 1e-12 and worst <= 1e-9)
    ok &= good and o2
    print('C1 %-12s Q_profile rel %.1e (1e-12) ; edge identity %.2e (1e-9) ; c2 %.1e c4 %.1e -> %s'
          % (key, rq, worst, m['c'][2], m['c'][4], 'PASS' if (good and o2) else 'FAIL'))
print('C1 construction control: %s' % ('PASS (6/6)' if ok else 'FAIL'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)
