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

# C9  the DEFINITION-B relation must ACCEPT the model's own f = 1 pair (it is a real relation, not a stamp).
f1c, f1s = 0.418865, 0.301943
fB = C.salp_from_chab_B(f1c)
print('C9  model f = 1 pair (%.5f Chabrier, %.5f Salpeter): B image %.5f, residual %+0.5f -> %s'
      % (f1c, f1s, fB, f1s - fB, 'CONSISTENT' if abs(f1s - fB) <= C.BAND else 'INCONSISTENT'))
verdict(abs(f1s - fB) <= C.BAND, 'C9 gate |residual_B| <= 0.05:')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
