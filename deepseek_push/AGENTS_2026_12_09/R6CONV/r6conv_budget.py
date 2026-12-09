#!/usr/bin/env python3
"""R6CONV part A: the energy and charge budget of a caustic conversion member.

Reads only committed files:
  closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_grade.json
      -> C_law(R_k) ("Claw", Msun), D_k, R_fold, R_k per (mass, z)
  fable52_push/COL1_clock_collapse/col1_lib.py  (constants, law_g)
  closure_2026_11_29/TFD3_.../direct_summary.json (retained fraction)

Computes, per cell and footing:
  Phi3/c^2 = g(R3) R3 / c^2          (potential depth at the third caustic)
  f_energy = (M_pass/DeltaM) * Phi3/c^2, the operator-independent ceiling on the
             fraction of rule 6's charge that a rest-mass-creating member can deliver
  v_req/c  = sqrt(2 DeltaM / M_pass) the crossing speed needed for f = 1
  DeltaM/M_b versus X = 5.41         (the CMB charge budget)

No network, nothing written outside this folder. kappa = 1/2 and 5.41 FITTED.
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))

import sys
sys.path.insert(0, os.path.join(ROOT, 'fable52_push', 'COL1_clock_collapse'))
import col1_lib as L

C_KMS = 299792.458
MSUN = 1.98892e30
KPC_M = L.KPC_M
G_SI = 6.67430e-11
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
X_SHARE = 5.41           # FITTED to the CMB (rule 2 / rule 5)
SUPPLY = 59.5            # M_b, the patch's cold charge (NOGO1 H6; CSD1 section 2b)

MASSES = ['8', '9', '9.4', '10', '10.45', '10.7', '10.9', '11.2', '11.5']
REDSHIFTS = ['0', '2.2', '3', '4.4']


def R3_fraction(z):
    """XJ1 (A5): third caustic 0.535 R_fold today, 0.51 at z 2.2 to 0.47 at z 4.4."""
    z = min(max(z, 0.0), 4.4)
    if z <= 2.2:
        return 0.535 + (0.510 - 0.535) * z / 2.2
    return 0.510 + (0.470 - 0.510) * (z - 2.2) / 2.2


def g_law(gN, a0):
    return 0.5 * (gN + math.sqrt(gN * gN + 4.0 * gN * a0))


def main():
    csd = json.load(open(os.path.join(
        ROOT, 'closure_2026_11_14', 'CSD1_charge_delivery_at_the_caustic', 'csd1_grade.json')))
    tfd = json.load(open(os.path.join(
        ROOT, 'closure_2026_11_29', 'TFD3_energy_angular_momentum_exchange', 'direct_summary.json')))

    # TFD3 retained fractions (mass inside R3 / required, mean over Gyr 4-8), ramp 3.538 Gyr
    tfd_rows = [r for r in tfd if r['ramp_Gyr'] == 3.538]
    tfd_frac = {r['foot']: r['R3_late_min_median_max'] for r in tfd_rows}

    out = {'inputs': {'X_share': X_SHARE, 'supply_over_Mb': SUPPLY,
                      'a0': A0, 'c_kms': C_KMS,
                      'R3_fraction': {z: R3_fraction(float(z)) for z in REDSHIFTS}},
           'cells': {}, 'summary': {}}

    for foot in ('canonical', 'alt'):
        table = csd['tables'][f'S-seed_{foot}']
        rows = []
        for M in MASSES:
            for z in REDSHIFTS:
                if z not in table.get(M, {}):
                    continue
                r = table[M][z]
                k3 = r['k3']
                R3_kpc = k3['R']
                Claw = k3['Claw']                     # Msun, C_law(R_3)
                D3 = k3['D']
                Mb = 10.0 ** float(M)
                # independent re-derivation of C_law from the law (FLD1's Mph)
                gN = L.G * Mb * R3_kpc / (R3_kpc * R3_kpc + 1.0) ** 1.5   # (km/s)^2/kpc
                g = g_law(gN, L.a0_of(foot))
                Mph = (g - gN) * R3_kpc * R3_kpc / L.G                    # Msun
                # potential depth at R3, SI
                g_si = g * 1e6 / KPC_M                                    # m/s^2
                R_si = R3_kpc * KPC_M
                phi_c2 = g_si * R_si / (C_KMS * 1e3) ** 2
                v_esc_kms = math.sqrt(2.0 * g_si * R_si) / 1e3
                DeltaM_over_Mb = (1.0 - D3) * Claw / Mb
                M_pass_over_DeltaM = SUPPLY / DeltaM_over_Mb
                f_energy = M_pass_over_DeltaM * phi_c2
                v_req_c = math.sqrt(2.0 * DeltaM_over_Mb / SUPPLY)
                # actual infall speed: a shell falling from R_ta to R3 through the law's own field
                Rta = r['R_ta']
                npt = 4000
                rr = np.linspace(R3_kpc, Rta, npt)
                gN_r = L.G * Mb * rr / (rr * rr + 1.0) ** 1.5
                g_r = 0.5 * (gN_r + np.sqrt(gN_r * gN_r + 4.0 * gN_r * L.a0_of(foot)))
                dphi = np.trapz(g_r, rr)                            # (km/s)^2
                v_infall_kms = math.sqrt(2.0 * dphi)
                f_infall = (0.5 * v_infall_kms ** 2 / C_KMS ** 2) * M_pass_over_DeltaM
                rows.append({
                    'log_Mb': M, 'z': z, 'R_fold_kpc': r['R_fold'], 'R3_kpc': R3_kpc,
                    'R3_over_Rfold': R3_kpc / r['R_fold'],
                    'C_law_R3_Msun': Claw, 'C_law_over_Mb': Claw / Mb,
                    'C_law_recomputed_Msun': Mph, 'recompute_rel_err': abs(Mph - Claw) / Claw,
                    'D3': D3, 'DeltaM_over_Mb': DeltaM_over_Mb,
                    'g_R3_SI': g_si, 'g_over_a0': g_si / A0[foot],
                    'phi_over_c2': phi_c2, 'v_esc_kms': v_esc_kms,
                    'M_pass_over_DeltaM': M_pass_over_DeltaM,
                    'f_energy_ceiling': f_energy,
                    'R_ta_kpc': Rta, 'v_infall_kms': v_infall_kms,
                    'f_infall_delivered': f_infall,
                    'v_req_over_c': v_req_c,
                    'v_req_over_v_esc': v_req_c * C_KMS / v_esc_kms,
                    'budget_ratio_DeltaM_to_5.41': DeltaM_over_Mb / X_SHARE,
                })
        out['cells'][foot] = rows

        best = max(rows, key=lambda d: d['f_energy_ceiling'])
        worst = min(rows, key=lambda d: d['f_energy_ceiling'])
        z0 = [d for d in rows if d['z'] == '0']
        out['summary'][foot] = {
            'f_energy_ceiling_min': worst['f_energy_ceiling'],
            'f_energy_ceiling_max': best['f_energy_ceiling'],
            'f_energy_ceiling_max_cell': f"{best['log_Mb']} z{best['z']}",
            'orders_short_at_best': -math.log10(best['f_energy_ceiling']),
            'phi_over_c2_min': min(d['phi_over_c2'] for d in rows),
            'phi_over_c2_max': max(d['phi_over_c2'] for d in rows),
            'v_esc_kms_min': min(d['v_esc_kms'] for d in rows),
            'v_esc_kms_max': max(d['v_esc_kms'] for d in rows),
            'v_req_over_c_min': min(d['v_req_over_c'] for d in rows),
            'v_req_over_c_max': max(d['v_req_over_c'] for d in rows),
            'DeltaM_over_Mb_z0_min': min(d['DeltaM_over_Mb'] for d in z0),
            'DeltaM_over_Mb_z0_max': max(d['DeltaM_over_Mb'] for d in z0),
            'cells_z0_above_5.41': sum(1 for d in z0 if d['DeltaM_over_Mb'] > X_SHARE),
            'cells_z0_total': len(z0),
            'recompute_rel_err_max': max(d['recompute_rel_err'] for d in rows),
            'tfd3_retained_median': tfd_frac[foot][1],
            'tfd3_retained_max': tfd_frac[foot][2],
            'tfd3_shortfall_factor': 1.0 / tfd_frac[foot][1],
        }

    # global bookkeeping of a charge-creating member against the CMB
    # if every halo with M_b in the grid created (1-D3) C_law(R3) at z=0,
    # the cosmic cold/baryon ratio would move from 5.41 to 5.41 + f_b * DeltaM/M_b.
    out['cmb_bookkeeping'] = {
        'note': ('created charge per unit baryon inside R3, z=0, exceeds the entire '
                 'primordial allowance 5.41 for every mass in the grid'),
        'canonical': {}, 'alt': {}}
    for foot in ('canonical', 'alt'):
        z0 = [d for d in out['cells'][foot] if d['z'] == '0']
        out['cmb_bookkeeping'][foot] = {
            d['log_Mb']: {
                'DeltaM_over_Mb': d['DeltaM_over_Mb'],
                'ratio_to_5.41': d['DeltaM_over_Mb'] / X_SHARE,
                'ratio_if_fb_0.5': (X_SHARE + 0.5 * d['DeltaM_over_Mb']) / X_SHARE,
            } for d in z0
        }

    json.dump(out, open(os.path.join(HERE, 'r6conv_budget.json'), 'w'), indent=1)

    # console table
    for foot in ('canonical', 'alt'):
        print(f'== {foot}')
        print('logMb   z   R3_kpc  C_law/Mb  D3     dM/Mb  Phi/c2     v_esc  f_ceiling  v_inf  f_infall  v_req/c  dM/5.41')
        for d in out['cells'][foot]:
            print(f"{d['log_Mb']:>5} {d['z']:>4} {d['R3_kpc']:8.1f} {d['C_law_over_Mb']:9.3f} {d['D3']:6.4f} "
                  f"{d['DeltaM_over_Mb']:7.2f} {d['phi_over_c2']:.3e} {d['v_esc_kms']:7.1f} "
                  f"{d['f_energy_ceiling']:.3e} {d['v_infall_kms']:7.1f} {d['f_infall_delivered']:.3e} {d['v_req_over_c']:8.3f} {d['budget_ratio_DeltaM_to_5.41']:7.2f}")
        s = out['summary'][foot]
        print(json.dumps(s, indent=1))
    print('recompute rel err max (both footings):',
          max(out['summary'][f]['recompute_rel_err_max'] for f in ('canonical', 'alt')))


if __name__ == '__main__':
    main()
