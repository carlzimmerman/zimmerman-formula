#!/usr/bin/env python3
"""Twin T2 · flip_Lambda_sign (MUST FAIL on content; exit 1 = caught).

The background taken with Lambda -> -Lambda: kappa_exc = kappa_member + |kappa_bg|.  The frozen gate is
|kappa_exc - kappa_member| <= 1e-9; the shift is twice T1's.  The Lambda-odd slope d psi'/d Lambda flips
sign (+0.250000 r -> -0.250000 r, QW4_LENSING_HALF K1a), printed but not used to move any number.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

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
wrong = o['kappa_member'] + shift
wrong_t1 = o['kappa_member'] - shift
dev = float(abs(wrong - o['kappa_member']))
shift_vs_t1 = float(abs(wrong - wrong_t1))
threshold = 1e-9
caught = bool(dev > threshold)
print('T2 flip_Lambda_sign  c|canonical  R = 100 kpc (u = %.5f)' % uR)
print('   kappa_member = %.9e ; |kappa_bg| = %.9e ; wrong kappa_exc = kappa_member + |kappa_bg| = %.9e'
      % (o['kappa_member'], shift, wrong))
print('   gate |wrong kappa_exc - kappa_member| = %.6e (threshold %.1e) ; displacement from T1\'s'
      ' kappa_member - |kappa_bg| = %.6e = 2 x %.6e' % (dev, threshold, shift_vs_t1, shift))
print('   d psi\'/d Lambda = +0.250000 r flips to -0.250000 r (QW4 K1a, exact)')
print('   -> %s' % ('CAUGHT (exit 1)' if caught else 'NOT CAUGHT (exit 0) - criteria wrong'))
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
