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

# C8  the identity check must ACCEPT the true data pair: it is not a rubber stamp that rejects everything.
res = C.identity_residual(C.TARGET_CHAB, C.TARGET_SAL)
print('C8  data pair (0.605 Chabrier, 0.310 Salpeter): residual_A = %+0.7f -> %s'
      % (res, C.pair_verdict(C.TARGET_CHAB, C.TARGET_SAL)))
verdict(abs(res) <= C.BAND, 'C8 gate |residual_A| <= 0.05:')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
