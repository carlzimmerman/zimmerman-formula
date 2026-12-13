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

# T3  the Chabrier arm 30.478% treated as a physical f_DM: the identity-floor check must reject it.
f_c = 0.30477638825728637                # QW6 alt Chabrier, n = 2.5 (the committed 30.478%)
fs = C.salp_from_chab(f_c)
print('T3  f_Chabrier = %.6f treated as physical (the QW6 alt Chabrier arm, 30.478%%)' % f_c)
print('    identity floor 1 - 1/1.75 = %.7f ; measured %.6f -> %s' % (C.FLOOR, f_c, C.floor_verdict(f_c)))
print('    the Salpeter partner it implies: f_Salpeter = 1 - 1.75(1 - f_Chab) = %+0.6f' % fs)
print('    a negative Salpeter fraction means M_*,Salpeter > M_E: no non-negative dark fraction exists.')
verdict(C.floor_verdict(f_c) == 'ABOVE-FLOOR', 'T3 gate f_Chabrier >= 1 - 1/1.75:')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
