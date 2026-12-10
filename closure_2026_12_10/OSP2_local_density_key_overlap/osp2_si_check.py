#!/usr/bin/env python3
"""OSP2 SI check: two cells recomputed from SI constants, sharing no code with osp2.py (reads osp2.json only to compare).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""
import json
from math import pi, log10
from pathlib import Path

here = Path(__file__).resolve().parent
res = json.loads((here / 'osp2.json').read_text())
kd = json.loads((here.parents[1] / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json').read_text())['footings']

Gn = 6.67430e-11                      # m^3 kg^-1 s^-2
pc_m = 3.0856775814913673e16          # m
Mpc_m = pc_m * 1e6
Ms = 1.988409870698051e30             # kg
H100 = 100e3 / Mpc_m                  # s^-1
lines, ok = [], True


def say(s):
    print(s)
    lines.append(s)


def mean_baryon(foot, z):
    om_b = kd[foot]['setting']['omega_b']
    return om_b * 3.0 * H100 * H100 / (8.0 * pi * Gn) * (1.0 + z) ** 3


# cell 1: canonical, forest / KiDS M_b 1e12, b = 1: the four interval edges and the overlap
f_lo, f_hi = 0.1 * mean_baryon('canonical', 2.0), 10.0 * mean_baryon('canonical', 3.0)
k_lo = mean_baryon('canonical', 0.1)
k_hi = 3.0 * 1e12 * Ms / (4.0 * pi * (1e3 * pc_m) ** 3)
c = res['T1']['canonical']
ref = (c['large']['forest']['rho'][0], c['large']['forest']['rho'][1],
       c['small']['KiDS|1e+12|b1']['rho'][0], c['small']['KiDS|1e+12|b1']['rho'][1])
mine = (f_lo, f_hi, k_lo, k_hi)
for name, a, b in zip(('forest lo', 'forest hi', 'KiDS lo', 'KiDS hi'), mine, ref):
    rel = abs(a / b - 1)
    ok &= rel < 1e-6
    say(f"cell 1 canonical {name}: SI {a:.6e} kg/m^3, osp2 {b:.6e}, rel {rel:.1e}")
ov = max(f_lo, k_lo) <= min(f_hi, k_hi)
ok &= ov == (res['T2']['canonical|forest|KiDS|1e+12|b1']['T2'] == 'CLOSED')
say(f"cell 1 overlap (SI): {ov}; osp2 word {res['T2']['canonical|forest|KiDS|1e+12|b1']['T2']}")

# cell 2: alt, z 3400 / KiDS M_b 1e12, b = 1: gap in dex and the slope a key needs
rho3400 = mean_baryon('alt', 3400.0)
gap = log10(rho3400 / k_hi)
from math import log
slope = log(198.25 / 0.765) / log(rho3400 / k_hi)
cell = res['T2']['alt|z3400|KiDS|1e+12|b1']
for name, a, b in (('gap dex', gap, cell['gap_dex']), ('slope', slope, cell['slope'])):
    rel = abs(a / b - 1)
    ok &= rel < 1e-6
    say(f"cell 2 alt z3400/KiDS 1e12 b1 {name}: SI {a:.6f}, osp2 {b:.6f}, rel {rel:.1e}")
say('SI CHECK ' + ('PASS' if ok else 'FAIL'))
(here / 'osp2_si_check.out').write_text('\n'.join(lines) + '\n')
