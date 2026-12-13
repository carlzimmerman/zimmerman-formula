#!/usr/bin/env python3
"""QW5_CERT_MOTION twins: each twin FAILS on content, each control COMPILES.

Generated FRESH from QW5CertMotion.lean by explicit string mutations (never hand-edited):

  T1 velocity sign      L1 conclusion  V = -Qt/Qu   ->  V = +Qt/Qu
  T2 surface-law sign    L3 conclusion  Udot*Qu - 4 pi U^2 N Udot  ->  Udot*Qu + 4 pi U^2 N Udot
  T3 flux hypothesis     L4's (hJ : J <= 0) removed, conclusion kept
  T4 force-law sign      L5 conclusion  ... - T/u^2  ->  ... + T/u^2

Controls are byte copies of the unmutated module (four of them, one per twin).
Run: python3 -B scripts/qw5cm_make_twins.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import hashlib
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
SRC = (LANE / 'QW5CertMotion.lean').read_text()
TW = LANE / 'twins'
CT = TW / 'controls'
TW.mkdir(exist_ok=True)
CT.mkdir(exist_ok=True)

TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')

MUTATIONS = {}

# T1: velocity sign in L1's conclusion
old = 'theorem velocity_of_continuity {Qt Qu V : ℝ} (hQu : Qu ≠ 0) (h : Qt + V * Qu = 0) :\n    V = -Qt / Qu := by'
new = 'theorem velocity_of_continuity {Qt Qu V : ℝ} (hQu : Qu ≠ 0) (h : Qt + V * Qu = 0) :\n    V = Qt / Qu := by'
assert old in SRC
MUTATIONS['QW5CM_T1_velocity_sign'] = SRC.replace(old, new)

# T2: surface-law sign in L3's conclusion
old = '    Udot * Qu - 4 * Real.pi * U ^ 2 * N * Udot = 0 := by'
new = '    Udot * Qu + 4 * Real.pi * U ^ 2 * N * Udot = 0 := by'
assert old in SRC
MUTATIONS['QW5CM_T2_surface_sign'] = SRC.replace(old, new)

# T3: remove the J <= 0 hypothesis from L4, keep the conclusion
old = 'theorem z_inequality_flux {u z a J b p Q C : ℝ} (hu : 0 < u) (hz : 0 ≤ z) (hcap : |p| < 1)\n    (hQC : Q - C = u * z) (h3 : u * a - 2 * z / u = b ^ 2 * (Q - C) / (1 - |p|) - J)\n    (hJ : J ≤ 0) :'
new = 'theorem z_inequality_flux {u z a J b p Q C : ℝ} (hu : 0 < u) (hz : 0 ≤ z) (hcap : |p| < 1)\n    (hQC : Q - C = u * z) (h3 : u * a - 2 * z / u = b ^ 2 * (Q - C) / (1 - |p|) - J) :'
assert old in SRC
MUTATIONS['QW5CM_T3_flux_hypothesis'] = SRC.replace(old, new)

# T4: force-law sign in L5's conclusion
old = '    -(1 + Q) / u ^ 2 + p / (1 - |p|) = p / (1 - |p|) - T / u ^ 2 := by'
new = '    -(1 + Q) / u ^ 2 + p / (1 - |p|) = p / (1 - |p|) + T / u ^ 2 := by'
assert old in SRC
MUTATIONS['QW5CM_T4_force_sign'] = SRC.replace(old, new)

for name, text in MUTATIONS.items():
    (TW / f'{name}.lean').write_text(text)

# controls: byte copies of the unmutated module
h = hashlib.sha256(SRC.encode()).hexdigest()
print('QW5CertMotion.lean sha256', h)
for i in range(1, 5):
    (CT / f'QW5CM_Control{i}.lean').write_text(SRC)
    print('control QW5CM_Control%d.lean written' % i)
print('\n'.join(sorted(p.name for p in TW.glob('*.lean'))))
print(TERM)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
