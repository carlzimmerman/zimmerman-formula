#!/usr/bin/env python3
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(q / 'scripts' for q in Path(__file__).resolve().parents if (q / 'scripts').is_dir())))
import qw7ic_common as C

LENS, SHA = C.Q5.slacs_lenses()

def verdict(gate_ok, msg):
    """A TWIN is CAUGHT (exit 1) when the frozen gate FIRES, i.e. when gate_ok is False."""
    print(msg)
    print('GATE ' + ('PASSES -> twin NOT caught (STATEMENT FALSE)' if gate_ok else 'FIRES -> twin caught (exit 1)'))
    sys.exit(0 if gate_ok else 1)

# T1  the IMF is swapped WITHOUT the identity: the record's Chabrier f = 1 ceiling (41.89%) is declared
#     IMF-independent and therefore reused as the Salpeter arm.  The naive test would CREDIT a pass
#     (41.89% >= 31.0%); the frozen identity check must reject it.
f_shared = 0.418865                      # the record's f = 1 ceiling, Chabrier column, c|canonical
naive_ok = f_shared >= C.TARGET_SAL
res = C.identity_residual(f_shared, f_shared)
print('T1  f_Salpeter := f_Chabrier = %.5f (the IMF is swapped, the identity is not applied)' % f_shared)
print('    naive test "does the Salpeter arm reach 31.0%%?": %.5f >= %.4f -> %s (would CREDIT a pass)'
      % (f_shared, C.TARGET_SAL, 'YES' if naive_ok else 'no'))
print('    frozen identity residual_A = f_Chab - (1-(1-f_Salp)/1.75) = %+0.5f (band %.2f) -> %s'
      % (res, C.BAND, C.pair_verdict(f_shared, f_shared)))
verdict(abs(res) <= C.BAND, 'T1 gate |identity residual| <= 0.05:')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
