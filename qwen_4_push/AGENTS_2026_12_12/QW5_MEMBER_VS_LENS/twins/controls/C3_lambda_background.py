#!/usr/bin/env python3
"""CONTROL C3 (must PASS): the same-Lambda background.

(i) kappa_bg = -Lambda_nd D_eff L/6 reproduces the frozen QW4_LENSING_HALF values (-2.3215000734e-02
    canonical, -3.3905328634e-02 alt) to <= 1e-9 relative;
(ii) the mass route 4 pi G D_eff rho_Lambda L/c^2 is exactly -6 x the potential route (the diagnostic that
     fixes which route the record's kappa uses);
(iii) a uniform column rho_Lambda L contributes DeltaSigma = 0: the member's DeltaSigma is invariant when the
      column is added, to <= 1e-12 of its own value.
Exit 0 = pass.  A failure means an implementation error (the lane stops).

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5mvl_common as K  # noqa: E402

FROZEN = {'canonical': -2.3215000734e-02, 'alt': -3.3905328634e-02}
ok = True
for f in K.FOOTINGS:
    kb = K.kappa_bg(K.A0[f])
    rel = abs(kb / FROZEN[f] - 1.0)
    r6 = K.kappa_bg_mass(K.A0[f]) / kb
    good = bool(rel <= 1e-9 and abs(r6 + 6.0) <= 1e-9 * 6.0)
    ok &= good
    print('C3 %-10s kappa_bg = %.12e (frozen %.12e, rel %.2e) ; mass/potential = %+.9f -> %s'
          % (f, kb, FROZEN[f], rel, r6, 'PASS' if good else 'FAIL'))
m = K.member_stored('c', 'canonical')
u = 0.20 * m['x_ta']
o = K.lens_observables(m, u, m['Mb'], m['rM'], m['a0'])
col = K.rho_Lambda(m['a0']) * K.LPATH
# add the uniform column to Sigma and to Sigma_bar; DeltaSigma must be unchanged
scale = m['Mb'] * K.MSUN / m['rM'] ** 2
m2d = o['m2d']
sig_tot = o['Sigma_kg'] + col
sbar_tot = (1.0 + m2d) / (np.pi * u ** 2) * scale + col
ds_tot = sbar_tot - sig_tot
d = abs(ds_tot - o['DS_Msun_kpc2'] * K.MSUN / K.KPC ** 2)
rel = d / abs(o['DS_Msun_kpc2'] * K.MSUN / K.KPC ** 2)
good = bool(rel <= 1e-12)
ok &= good
print('C3 uniform column rho_Lambda L = %.7f kg/m^2 ; DeltaSigma with and without the column: %.12e vs %.12e'
      % (col, ds_tot, o['DS_Msun_kpc2'] * K.MSUN / K.KPC ** 2))
print('   |DeltaSigma_column - DeltaSigma|/|DeltaSigma| = %.2e (1e-12) -> %s' % (rel, 'PASS' if good else 'FAIL'))
print('C3 Lambda-background control: %s' % ('PASS (3/3)' if ok else 'FAIL'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)
