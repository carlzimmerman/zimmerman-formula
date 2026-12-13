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

# C11  the ordering control: the budget bound must EXCEED the witnessed class maximum, and the class
#      maximum must exceed the target (a ceiling that cannot hold its own witness is a bug).
fmax = 0.823570
print('C11 budget bound 5.41/6.41 = %.6f ; witnessed class maximum (alt, m|alt s=0.070) = %.6f ; target 0.310'
      % (C.BUDGET, fmax))
print('    budget >= witnessed maximum: %s ; witnessed maximum >= target: %s'
      % (C.BUDGET >= fmax, fmax >= C.TARGET_SAL))
verdict(C.BUDGET >= fmax and fmax >= C.TARGET_SAL, 'C11 gate budget >= max >= target:')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
