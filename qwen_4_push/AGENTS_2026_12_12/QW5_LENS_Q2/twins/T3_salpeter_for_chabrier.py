#!/usr/bin/env python3
"""Twin T3 · Salpeter_for_Chabrier (MUST FAIL on content; exit 1 = caught).

The Chabrier comparison computed with Salpeter's stellar masses (the mixed-IMF reading).  The frozen gate
is the IMF-diagonal one, |f_pred(same IMF) - f_pred(mixed IMF)| <= 1e-9; the twin must trip it.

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
S, _ = L.K.slacs_lenses()
correct = L.slacs_f(prof, 'canonical', 'Chabrier', S)     # Chabrier masses, Chabrier comparison
mixed = L.slacs_f(prof, 'canonical', 'Salpeter', S)       # Salpeter masses fed to the Chabrier comparison
dev = abs(correct['median'] - mixed['median'])
threshold = 1e-9
caught = bool(dev > threshold)
print('T3 Salpeter_for_Chabrier  c|canonical')
print('   Chabrier mass column -> f_DM(<R_E) = %.9f' % correct['median'])
print('   Salpeter mass column used for the Chabrier comparison -> %.9f' % mixed['median'])
print('   gate |f_same - f_mixed| = %.6e f_DM = %.6f points (threshold %.1e)'
      % (dev, 100.0 * dev, threshold))
print('   -> %s' % ('CAUGHT (exit 1)' if caught else 'NOT CAUGHT (exit 0) - criteria wrong'))
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
