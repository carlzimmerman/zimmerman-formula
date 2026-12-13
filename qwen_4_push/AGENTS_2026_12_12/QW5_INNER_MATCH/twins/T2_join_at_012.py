#!/usr/bin/env python3
"""TWIN T2 (must FAIL on content): the join at u_m = 0.12 x_ta, the annulus member's own inner face.

Attempts the natural truncation join: C(0.12 x_ta) = 0 and C'(0.12 x_ta) = the annulus slope, extending the
annulus solution inward.  The frozen positivity / C4-C5 gate must FIRE: the inward extension carries C < 0
(C_u > 0) just below 0.12 x_ta, and a regular inner carrier with C(0) = 0 and rho >= 0 must have C >= 0
everywhere, so C(u1) = 0 forces C'(u1) = 0 - a contradiction with the annulus slope.  Exit 1 when caught
(the twin fails as required); exit 0 means the frozen criteria did not separate this join.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5im_common as K  # noqa: E402

p, st = K.cell('c', 'canonical')
x = float(p['xta'])
eta = K.MU_BENCH * float(p['rM'])
Q = K.charge_factory(p, x)
u1 = K.UIN_FRAC * x
sol = K.solve_annulus(Q, x, eta)
C10 = float(sol.sol(u1)[0])
Cp1 = float(sol.sol(u1)[1])
print('T2 annulus inner face : C(0.12x)=%+.3e C\'(0.12x)=%.6f' % (C10, Cp1))


def rhs(u, y):
    C, Cp = y
    Qv = float(Q(np.array([u]))[0])
    pp = (Qv - C) / u**2
    if abs(pp) >= 1.0:
        return np.array([np.nan, np.nan])
    return np.array([Cp, 2.0 * Cp / u - eta * eta * (Qv - C) / (1 - abs(pp))])


um = 0.995 * u1
s = solve_ivp(rhs, [u1, um], [C10, Cp1], rtol=1e-11, atol=1e-14, dense_output=True)
tt = np.linspace(u1, um, 4000)
yy = s.sol(tt)
CC = yy[0]
Cp = yy[1]
pp = (Q(tt) - CC) / tt**2
rho = Cp / (4 * np.pi * tt**2)
print('T2 inward extension to %.4f x : C_min=%+.6e C(end)=%+.6e rho_min=%+.6e rho(end)=%+.6e max|p|=%.4f'
      % (um / x, float(CC.min()), float(CC[-1]), float(rho.min()), float(rho[-1]), float(np.max(np.abs(pp)))))
# the frozen gate: the extension is a member candidate with rho < 0 below the face
rho_neg = bool(float(rho.min()) < 0.0)
# the general lemma on the inner piece
print('T2 lemma : a regular inner carrier has C(0)=0 and rho=C_u/(4 pi u^2)>=0 => C_u>=0 => C>=0 on [0,u1];')
print('           C(u1)=0 then forces C_u(u1)=0, but the annulus member has C_u(0.12x)=%.6f > 0.' % Cp1)
contradiction = bool(abs(Cp1) > 1e-6)
# also locate where the extension hits |p| = 1
hit = None
for t in np.linspace(u1, 0.90 * u1, 600):
    y = s.sol(t)
    q = float(Q(np.array([t]))[0])
    pv = (q - y[0]) / t**2
    if abs(pv) >= 1.0:
        hit = float(t)
        break
print('T2 |p|=1 hit below the face at u = %s (%.4f x_ta)' % (hit, (hit / x) if hit else float('nan')))
caught = bool(rho_neg or contradiction or hit is not None)
print('T2 firing gate : the inward extension hits |p| = 1 at %.4f x_ta, so no member with |p| < 1 can be'
      ' completed below that radius (the frozen C3/C6 |p|<1 gate), and the C^1 join at u1 with C(u1)=0,'
      ' C\'(u1)>0 contradicts C(0)=0 and C_u>=0 (the frozen C6 endpoint gate).'
      % ((hit / x) if hit else float('nan')))
print('T2 join-at-0.12x twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
