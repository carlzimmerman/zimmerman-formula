"""DJN1 addendum A1 numbers block (FROZEN_CRITERIA_A1.md, section Numbers). SI; footings never pooled.

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Run:  python3 djn1_a1_numbers.py            -> djn1_a1_numbers.out, djn1_a1_numbers.json
      python3 djn1_a1_numbers.py MUTATE     -> djn1_a1_numbers_MUTATE.out (a0 doubled must move C_0 / B)
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
G = 6.67430e-11                 # m^3 kg^-1 s^-2
C = 299792458.0                 # m/s
KPC = 3.0856775814913673e19     # m
MSUN = 1.988409870698051e30     # kg (IAU nominal)
FOOTINGS = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}   # a0, m/s^2

# record bounds on the stiffness mu (per Mpc); each verified by opening the file at the line given
MU_BOUNDS = [
    (0.765, 'KiDS host wells, upper bound (second of the pair 1.00 / 0.765)', 'closure_2026_12_10/OSP2_local_density_key_overlap/RESULT.md:25'),
    (1.00, 'KiDS host wells, upper bound (first of the pair 1.00 / 0.765)', 'closure_2026_12_10/OSP2_local_density_key_overlap/RESULT.md:25'),
    (5.62, 'SPARC wells, upper bound (second of the pair 7.08 / 5.62)', 'closure_2026_12_10/OSP2_local_density_key_overlap/RESULT.md:26'),
    (7.08, 'SPARC wells, upper bound (first of the pair 7.08 / 5.62)', 'closure_2026_12_10/OSP2_local_density_key_overlap/RESULT.md:26'),
    (17.0, 'forest, lower bound (17.02 in the table; 17.0 in the text)', 'closure_2026_12_10/OSP2_local_density_key_overlap/RESULT.md:10,21'),
    (198.0, 'z 3400, lower bound (198.25 in the table)', 'closure_2026_12_10/OSP2_local_density_key_overlap/RESULT.md:22'),
    (8.89e6, 'BBN, lower bound', 'closure_2026_12_10/OSP2_local_density_key_overlap/RESULT.md:23'),
]
CS = [13.0, 80.0, 300.0, 400.0]       # km/s
RADII = [30.0, 99.5, 300.0]           # kpc
B_MSUN = 6e10


def phantom_mass(a0, R_kpc, B_kg):
    R = R_kpc * KPC
    A = a0 * R**2 / G
    return (math.sqrt(B_kg**2 + 4 * B_kg * A) - B_kg) / 2


def law_residual(a0, R_kpc, B_kg, C0):
    R = R_kpc * KPC
    gN = G * B_kg / R**2
    g = G * (B_kg + C0) / R**2
    return abs(gN - g**2 / (a0 + g)) / gN


def run(mutate=False):
    out = []
    data = {'mu_bounds': [], 'charge_change_per_efold': [], 'phantom_mass': {}}
    hdr = "# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
    out.append('# DJN1 A1 numbers' + (' (MUTATE: a0 doubled)' if mutate else ''))
    out.append(hdr)
    if not mutate:
        out.append('## 1 / mu and pi / mu in kpc (mu per Mpc; footing-free)')
        for mu, what, src in MU_BOUNDS:
            l1 = 1000.0 / mu
            out.append(f'mu = {mu:g} per Mpc ({what}; {src}): 1/mu = {l1:.6g} kpc, pi/mu = {math.pi * l1:.6g} kpc')
            data['mu_bounds'].append({'mu_per_Mpc': mu, 'what': what, 'source': src,
                                      'inv_mu_kpc': l1, 'pi_over_mu_kpc': math.pi * l1})
        out.append('## relative charge change per e-fold of m: (c_s / c)^2 / 2 (footing-free)')
        for cs in CS:
            r = (cs * 1e3 / C)**2 / 2
            out.append(f'c_s = {cs:g} km/s: {r:.6e}')
            data['charge_change_per_efold'].append({'c_s_km_s': cs, 'rel_change': r})
    out.append(f'## phantom mass C_0 = [sqrt(B^2 + 4 B A) - B] / 2, A = a0 R^2 / G, B = {B_MSUN:g} Msun (illustrative)')
    B = B_MSUN * MSUN
    k0_ok = True
    for name, a0 in FOOTINGS.items():
        a0u = 2 * a0 if mutate else a0
        data['phantom_mass'][name] = []
        for R in RADII:
            c0 = phantom_mass(a0u, R, B)
            res = law_residual(a0u, R, B, c0)
            k0_ok &= res < 1e-12
            out.append(f'{name} a0 = {a0u:.5e} m/s^2, R = {R:g} kpc: C_0 = {c0 / MSUN:.6e} Msun, '
                       f'C_0/B = {c0 / B:.6f}, K0 law residual {res:.2e}')
            data['phantom_mass'][name].append({'a0': a0u, 'R_kpc': R, 'C0_Msun': c0 / MSUN, 'C0_over_B': c0 / B,
                                               'K0_residual': res})
    out.append(f'K0 (C_0 satisfies g_N = g^2/(a0 + g) to 1e-12, every row): {"PASS" if k0_ok else "FAIL"}')
    if mutate:
        moved = True
        for name, a0 in FOOTINGS.items():
            for R in RADII:
                r0 = phantom_mass(a0, R, B) / B
                r1 = phantom_mass(2 * a0, R, B) / B
                moved &= abs(r1 - r0) > 1e-6 * r0
                out.append(f'{name} R = {R:g} kpc: C_0/B {r0:.6f} -> {r1:.6f} (a0 doubled)')
        out.append(f'MUTATE (a0 doubled moves C_0/B in every row): {"BITES" if moved else "DOES NOT BITE"}')
    out.append('done')
    return out, data


if __name__ == '__main__':
    mutate = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
    lines, data = run(mutate)
    if mutate:
        with open(os.path.join(HERE, 'djn1_a1_numbers_MUTATE.out'), 'w') as fh:
            fh.write('\n'.join(lines) + '\n')
    else:
        with open(os.path.join(HERE, 'djn1_a1_numbers.out'), 'w') as fh:
            fh.write('\n'.join(lines) + '\n')
        with open(os.path.join(HERE, 'djn1_a1_numbers.json'), 'w') as fh:
            json.dump(data, fh, indent=1)
    print('\n'.join(lines))
