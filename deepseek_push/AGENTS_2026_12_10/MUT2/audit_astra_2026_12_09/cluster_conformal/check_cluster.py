"""Replay the promoted candidate's G13 and isolate the conformal proxy."""
import json
import math
from pathlib import Path
import sys

from sympy import symbols, expand

repo = Path.cwd()
mut2 = repo / 'deepseek_push/AGENTS_2026_12_10/MUT2'
sys.path[:0] = [str(mut2), str(repo / 'closure_2026_12_09/MUT1_lagrangian_mutation_search')]
import mut2_charge as charge

candidate = json.loads((mut2 / 'member_chameleon_best.json').read_text())
sector = candidate['charge']
assert candidate['matter']['disformal'] == 0
assert sector['profile'] == 'yukawa'
beta_sq = sector['beta'] ** 2
mass = sector['m']
eps = charge.eps_of(sector, charge.RHO_CL)
assert math.isclose(beta_sq, 1.5) and eps == 1.0

# Coefficient of the linearized conformal perturbation of the null potential.
t, psi, phi, conformal = symbols('t psi phi conformal')
time_metric = expand(-(1 + 2*t*psi)*(1 + 2*t*conformal))
space_metric = expand((1 - 2*t*phi)*(1 + 2*t*conformal))
null_potential = -(time_metric.coeff(t) + space_metric.coeff(t)) / 2
assert expand(null_potential - psi - phi) == 0

proxy = charge.yukawa_g13(beta_sq, mass, eps)
outer, mid = charge.grade_yukawa_g13(proxy)
# This removes only the unsupported direct fifth-force projection. It is not
# a solve for the scalar stress tensor and its backreaction on the metric.
no_direct = {h: {band: (base,0.) for band,(base,delta) in bands.items()} for h,bands in proxy.items()}
outer_zero, mid_zero = charge.grade_yukawa_g13(no_direct)
control, control_mid = charge.grade_yukawa_g13(charge.yukawa_g13(0., mass, eps))
assert outer_zero == control and mid_zero == control_mid
assert all(abs(z) <= 2 for z in list(outer.values()) + list(mid.values()))
assert all(abs(z) > 2 for z in list(outer_zero.values()) + list(mid_zero.values()))
print('Conformal null potential at first order:', null_potential)
print('Proxy outer/mid:', outer, mid)
print('Without direct projection outer/mid:', outer_zero, mid_zero)
print('Source-shell proxy versus true point-source Yukawa force at mr=3:',1.,4*math.exp(-3))
