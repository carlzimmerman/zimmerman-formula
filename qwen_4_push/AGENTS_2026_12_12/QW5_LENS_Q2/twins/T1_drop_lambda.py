#!/usr/bin/env python3
"""Twin T1 · drop_Lambda_subtraction (MUST FAIL on content; exit 1 = caught).

The background offset left in: kappa_exc = kappa_member + kappa_bg instead of the same-Lambda contrast
kappa_exc = kappa_member.  The frozen gate is |kappa_exc - kappa_member| <= 1e-9; the twin must trip it.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5lq_common as L  # noqa: E402

cell, basis, mem = L.make_member('c', 'canonical', -0.02)
prof = L.profile_of(cell, mem)
rM, Mb, a0 = prof['rM'], prof['Mb'], prof['a0']
uR = 100.0 * L.KPC / rM
o = L.obs(prof, uR, Mb, rM, a0)
shift = float(abs(o['kappa_bg']))
wrong = o['kappa_member'] + o['kappa_bg']
dev = float(abs(wrong - o['kappa_member']))
threshold = 1e-9
caught = bool(dev > threshold)
print('T1 drop_Lambda_subtraction  c|canonical  R = 100 kpc (u = %.5f)' % uR)
print('   kappa_member = %.9e ; kappa_bg = %+.9e ; wrong kappa_exc = kappa_member + kappa_bg = %.9e'
      % (o['kappa_member'], o['kappa_bg'], wrong))
print('   gate |wrong kappa_exc - kappa_member| = %.6e (threshold %.1e) ; shift |kappa_bg| = %.6e'
      % (dev, threshold, shift))
print('   -> %s' % ('CAUGHT (exit 1)' if caught else 'NOT CAUGHT (exit 0) - criteria wrong'))
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
