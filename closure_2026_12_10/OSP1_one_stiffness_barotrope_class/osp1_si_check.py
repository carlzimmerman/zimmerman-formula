#!/usr/bin/env python3
"""OSP1 SI check: two T1 primary cells recomputed in SI with no code shared with osp1.py.

Method: brute-force radial grid (1e6 points, numpy trapezoid), the enthalpy relation inverted by hand.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41, L* FITTED.
"""
import json
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
root = here.parents[1]
Gn = 6.6743e-11                       # m^3 kg^-1 s^-2 (CODATA 2018)
pc = 3.0856775814913673e16            # m (IAU)
kpc_m, Mpc_m = 1e3 * pc, 1e6 * pc
Msun_kg = 1.988409870698051e30        # IAU nominal GM_sun / G
share = 5.41
lines = []

settings = json.loads((root / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json').read_text())['footings']
main = json.loads((here / 'osp1.json').read_text())['T1']


def one_cell(footing, a0_si, v_kms, edge_over_n2):
    # mean cold density at z = 2: omega_d x critical density for H = 100 km/s/Mpc, times (1+2)^3
    H100 = 100e3 / Mpc_m
    rho_cold_z2 = settings[footing]['setting']['omega_d'] * 3 * H100 ** 2 / (8 * np.pi * Gn) * 3.0 ** 3
    v = v_kms * 1e3
    Mb = v ** 4 / (Gn * a0_si)
    Mphantom = share * Mb
    Redge = (1 + share) * v * v / a0_si
    rcore = kpc_m
    cforest = 13e3
    rho_top = rho_cold_z2 * (1101.0 / 3.0) ** 3
    rho_edge = edge_over_n2 * rho_cold_z2
    r = np.concatenate([np.linspace(0.0, rcore, 400001)[:-1], np.geomspace(rcore, Redge, 600001)])
    depth = np.where(r >= rcore, v * v * np.log(Redge / np.maximum(r, rcore)),
                     v * v * (np.log(Redge / rcore) + 0.5 * (1.0 - (r / rcore) ** 2)))
    # c_s^2 = cforest^2 (rho/rho2)^(1/3)  =>  enthalpy = 3 cforest^2 [(rho/rho2)^(1/3) - (rho_e/rho2)^(1/3)]
    rho = rho_cold_z2 * ((rho_edge / rho_cold_z2) ** (1.0 / 3.0) + depth / (3.0 * cforest ** 2)) ** 3
    rho = np.minimum(rho, rho_top)
    integrand = 4 * np.pi * r ** 2 * (rho - rho_edge)
    Mexcess = float(np.sum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(r)))
    return Mexcess / Mphantom, Mexcess / Msun_kg, Redge / kpc_m


ok_all = True
for foot, a0, v, m in (('canonical', 9.3603e-11, 120, 1), ('alt', 1.1312e-10, 80, 10)):
    ratio, mexc, R = one_cell(foot, a0, v, m)
    ref = main[f'{foot}|rin1kpc|z1100|v{v}|ne{m}']['ratio']
    rel = abs(ratio / ref - 1)
    ok = rel < 1e-3
    ok_all &= ok
    lines.append(f"{foot} v {v} km/s, edge {m} n_2: R3 = {R:.3f} kpc, excess cold mass = {mexc:.5e} Msun, "
                 f"M_c/M_ph = {ratio:.6e}; osp1.py {ref:.6e}; rel {rel:.1e} (line 1e-3): {'PASS' if ok else 'FAIL'}")
lines.append('SI CHECK: ' + ('PASS' if ok_all else 'FAIL'))
print('\n'.join(lines))
(here / 'osp1_si_check.out').write_text('\n'.join(lines) + '\n')
raise SystemExit(0 if ok_all else 1)
