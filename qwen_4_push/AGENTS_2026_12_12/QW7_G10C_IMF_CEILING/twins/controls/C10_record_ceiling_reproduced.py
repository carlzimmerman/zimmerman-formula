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

# C10  the record's f = 1 ceiling reproduced through the lane's own projector (K4 in one cell).
key = 'c|canonical'
v, foot = key.split('|')
m = C.Q5.member_stored(v, foot)
inner, der, meta = C.f1_profile(m, 1.0)
R = C.radii(m, foot, 'chabrier', LENS)
got = C.med(C.f_of_m(C.project_lane(m, inner, der, R)))
ref = 0.4188649580
print('C10 f = 1 %s Chabrier: lane %.10f vs astra committed %.10f (diff %.2e)' % (key, got, ref, abs(got - ref)))
verdict(abs(got - ref) <= 1e-6, 'C10 gate |lane - astra| <= 1e-6:')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
