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

# T2  f = 1 with an UNCONCENTRATED profile: the whole 5.41 share is spread over the whole inner region
#     (Plummer scale = L = 0.12 x_ta) and the claim "f = 1 means f_DM = 1" must be rejected.
key = 'c|canonical'
v, foot = key.split('|')
m = C.Q5.member_stored(v, foot)
inner, der, meta = C.f1_profile(m, 1.0, scale=float(m['u1']))
R = C.radii(m, foot, 'salpeter', LENS)
f_spread = C.med(C.f_of_m(C.project_lane(m, inner, der, R)))
inner0, der0, meta0 = C.f1_profile(m, 1.0)
f_record = C.med(C.f_of_m(C.project_lane(m, inner0, der0, R)))
print('T2  f = 1, Plummer scale = L = %.4f (unconcentrated): Salpeter f_DM = %.5f' % (meta['scale'], f_spread))
print('    the same f = 1 at the record scale 1/eta = %.6f gives %.5f; |p| at the record scale %0.4f'
      % (meta0['scale'], f_record, C.TC.solve_cell(m, inner0)['grids'][-1]['max_abs_p']))
print('    "f = 1 => f_DM = 1" is FALSE: the saturating fraction is the 5.41 charge share, and the')
print('    resulting f_DM depends on WHERE inside L the charge sits (%.5f vs %.5f).' % (f_spread, f_record))
verdict(f_spread >= 0.80, 'T2 gate f_DM(unconcentrated f=1) >= 0.80, i.e. the twin claim f=1 => f_DM=1:')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
