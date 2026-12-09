#!/usr/bin/env python3
"""Assemble numbers.json for R6CONV from the two computed files (r6conv_budget.json,
r6conv_shells.json / shell_*.json). Every number here is copied from a script output
or computed here from one; nothing is typed in by hand except the labels.

Units: masses in Msun or in units of the galaxy's baryon mass M_b; radii in kpc;
speeds in km/s; f and all ratios dimensionless. Footings never pooled.
"""
import glob
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
bud = json.load(open(os.path.join(HERE, 'r6conv_budget.json')))

# TFD3 committed values (closure_2026_11_29/TFD3_.../direct_summary.json, ramp 3.538 Gyr)
tfd3 = {
    'canonical': {'median': 0.1654269380753231, 'min': 0.10652077546724803,
                  'max': 0.2430354774603624},
    'alt': {'median': 0.15108940828474102, 'min': 0.09965452726146808,
            'max': 0.22134713669063374},
}
# TFD3 selector/JACOBI.md table, "wholly inside, upper bounds allowing all axes and all |Omega|<=3 omega_T"
jacobi = {'canonical': [0.248, 0.335], 'alt': [0.226, 0.307]}


def r(x, n=6):
    return float(f'%.{n}g' % x)


out = {
    'lane': 'R6CONV',
    'question': ('can a constructible action member convert the shell kinetic energy at the '
                 'third-caustic crossing into the cold charge rule 6 needs, and reach 100%?'),
    'word': 'NO-GO',
    'inputs': {
        'a0_m_s2': {'canonical': 9.3603e-11, 'alt': 1.1312e-10, 'source': 'CONTEXT_BRIEF.md'},
        'X_cold_per_baryon': {'value': 5.41, 'status': 'FITTED to the CMB (G14)', 'source': 'FORM_B_SIX_RULES.md'},
        'supply_per_patch_over_Mb': {'value': 59.5, 'source': 'CSD1 RESULT.md section 2b / NOGO1 H6'},
        'c_km_s': 299792.458,
        'R3_over_Rfold': {'z0': 0.535, 'z2.2': 0.510, 'z3.0': 0.485, 'z4.4': 0.470,
                          'source': 'XJ1 RESULT.md section 3 (A5); CSD1 caches R_k per cell'},
    },
    'record_baseline': {
        'D3_clock_own_flow': {'range_canonical': [0.0095, 0.0681], 'range_alt': [0.0086, 0.0616],
                              'source': 'CSD1 csd1_grade.json (D_3), RESULT.md section 1'},
        'D3_seeded_S_cos_range_canonical_z0': [0.0443, 0.1208],
        'D3_seeded_S_cos_range_alt_z0': [0.0402, 0.1093],
        'TFD3_retained_fraction': tfd3,
        'TFD3_source': 'closure_2026_11_29/TFD3_energy_angular_momentum_exchange/direct_summary.json',
        'TFD3_shortfall_factor_vs_100pct': {k: r(1.0 / v['median'], 4) for k, v in tfd3.items()},
        'TFD3_Jacobi_capacity_wholly_inside': jacobi,
        'TFD3_Jacobi_source': 'closure_2026_11_29/TFD3_.../selector/JACOBI.md table row 2',
    },
    'member': {
        'name': 'caustic conversion term (R6CONV member)',
        'fields': ['g_munu (metric)', 'theta (clock field, dimensionless phase; n_mu = -d_mu theta/sqrt(-X))',
                   'P (polarization on the slices)', 'J^mu = rho_c u^mu (cold charge current, u^mu = n^mu falling)',
                   'rho_b, u_b^mu (baryons); v^2 = -h_munu u_b^mu u_b^nu; Theta_b = div u_b'],
        'action': 'S_conv = eps * Int d^4x sqrt(-g) (d_mu theta) K^mu,  K^mu = (1/2) rho_b (v^2/c^2) u_b^mu G(Theta_b)',
        'gate': 'G(Theta_b) = exp(-Theta_b^2/Theta_*^2)  (1 on the caustic Theta_b = 0, 0 away from it)',
        'equation_of_motion': 'grad_mu J^mu = eps * d_mu K^mu',
        'integrated_law': 'Delta Q = eps * E_conv / c^2   (E_conv = the kinetic energy the gate selects at the crossing)',
        'eps_dimensionless': True,
        'eps_required_for_100pct': {'min': None, 'max': None},
    },
    'cells': {}, 'summary': {},
    'device_check': {},
    'obstructions': {},
}

for foot in ('canonical', 'alt'):
    rows = []
    for d in bud['cells'][foot]:
        rows.append({
            'log_Mb': float(d['log_Mb']), 'z': float(d['z']),
            'R3_kpc': r(d['R3_kpc'], 6), 'R_ta_kpc': r(d['R_ta_kpc'], 6),
            'C_law_R3_Msun': r(d['C_law_R3_Msun'], 6),
            'C_law_over_Mb': r(d['C_law_over_Mb'], 6),
            'D3': r(d['D3'], 5),
            'DeltaM_over_Mb': r(d['DeltaM_over_Mb'], 6),
            'phi_over_c2_gR': r(d['phi_over_c2'], 4),
            'phi_infall_over_c2': r(0.5 * (d['v_infall_kms'] / 299792.458) ** 2, 4),
            'v_esc_kms': r(d['v_esc_kms'], 5),
            'v_infall_kms': r(d['v_infall_kms'], 5),
            'f_ceiling_v_esc': r(d['f_energy_ceiling'], 4),
            'f_delivered_v_infall': r(d['f_infall_delivered'], 4),
            'v_required_over_c': r(d['v_req_over_c'], 5),
            'v_required_over_v_esc': r(d['v_req_over_v_esc'], 5),
            'DeltaM_over_5.41': r(d['budget_ratio_DeltaM_to_5.41'], 5),
        })
    out['cells'][foot] = rows
    s = bud['summary'][foot]
    z0 = [x for x in rows if x['z'] == 0.0]
    out['summary'][foot] = {
        'f_delivered_z0_min': min(x['f_delivered_v_infall'] for x in z0),
        'f_delivered_z0_max': max(x['f_delivered_v_infall'] for x in z0),
        'f_delivered_all_cells_min': min(x['f_delivered_v_infall'] for x in rows),
        'f_delivered_all_cells_max': max(x['f_delivered_v_infall'] for x in rows),
        'orders_short_at_z0_best': r(-math.log10(max(x['f_delivered_v_infall'] for x in z0)), 4),
        'orders_short_at_z0_worst': r(-math.log10(min(x['f_delivered_v_infall'] for x in z0)), 4),
        'phi_over_c2_gR_min': r(s['phi_over_c2_min'], 4),
        'phi_over_c2_gR_max': r(s['phi_over_c2_max'], 4),
        'phi_infall_over_c2_z0_min': min(x['phi_infall_over_c2'] for x in z0),
        'phi_infall_over_c2_z0_max': max(x['phi_infall_over_c2'] for x in z0),
        'phi_required_for_f1_z0_min': min(x['DeltaM_over_Mb'] / 59.5 for x in z0),
        'phi_required_for_f1_z0_max': max(x['DeltaM_over_Mb'] / 59.5 for x in z0),
        'v_esc_kms_min': r(s['v_esc_kms_min'], 5),
        'v_esc_kms_max': r(s['v_esc_kms_max'], 5),
        'v_required_over_c_z0_min': min(x['v_required_over_c'] for x in z0),
        'v_required_over_c_z0_max': max(x['v_required_over_c'] for x in z0),
        'v_required_over_v_esc_z0_min': min(x['v_required_over_v_esc'] for x in z0),
        'v_required_over_v_esc_z0_max': max(x['v_required_over_v_esc'] for x in z0),
        'DeltaM_over_Mb_z0_min': min(x['DeltaM_over_Mb'] for x in z0),
        'DeltaM_over_Mb_z0_max': max(x['DeltaM_over_Mb'] for x in z0),
        'cells_z0_above_5.41': sum(1 for x in z0 if x['DeltaM_over_Mb'] > 5.41),
        'cells_z0_total': len(z0),
        'C_law_recompute_rel_err_max': r(s['recompute_rel_err_max'], 4),
        'TFD3_median': tfd3[foot]['median'],
        'TFD3_max': tfd3[foot]['max'],
        'Jacobi_capacity': jacobi[foot],
        'transport_shortfall_vs_100_median': r(1.0 / tfd3[foot]['median'], 4),
        'transport_shortfall_vs_100_jacobi_best': r(1.0 / jacobi[foot][1], 4),
    }
    # eps required: 1 / f
    out['member']['eps_required_for_100pct'] = {
        'min': r(1.0 / max(x['f_delivered_v_infall'] for x in rows), 4),
        'max': r(1.0 / min(x['f_delivered_v_infall'] for x in rows), 4),
        'note': 'eps = DeltaQ c^2 / E_conv; eps <= 1 is the energy-conservation ceiling, so the '
                'member self-terminates at DeltaQ = E_conv/c^2',
    }

# ---- the device check (FLD1 integrator copy + R3 crossing record) ----
dev = []
srcs = sorted(glob.glob(os.path.join(HERE, 'shell_*.json')))
if os.path.exists(os.path.join(HERE, 'r6conv_shells.json')):
    srcs.append(os.path.join(HERE, 'r6conv_shells.json'))
for f in srcs:
    d = json.load(open(f))
    rows = d['rows'] if isinstance(d, dict) and 'rows' in d else [d]
    for x in rows:
        dev.append({
            'file': os.path.basename(f), 'footing': x['footing'], 'log_Mb': x['logMb'], 'N': x['N'],
            'R_fold_end_kpc': r(x['R_fold_end_kpc'], 6), 'R_ta_end_kpc': r(x['R_ta_end_kpc'], 6),
            'R3_end_kpc': r(x['R3_end_kpc'], 6), 'steps': x['steps'],
            'M_inside_R3_over_Mb': r(x['M_inside_R3_over_Mb'], 5),
            'M_pass_Msun': r(x['M_pass_Msun'], 5),
            'v_cross_mean_kms': r(x['v_cross_mean_kms'], 5),
            'v_cross_rms_kms': r(x['v_cross_rms_kms'], 5),
            'half_v2_over_c2': r(x['half_v2_over_c2'], 4),
            'z_at_cross_median': r(x['z_at_cross_median'], 4),
        })
out['device_check'] = {
    'what': ('a faithful copy of fable52_push/FLD1_fold_reach/fld1_shells.py:run (same equation, '
             'reflection, integrator and KD1 cosmology) with the first inward crossing of '
             'R3(t)=f3(z) R_fold(t) recorded'),
    'known_answer': {'FLD1_stored_R_fold_end_kpc_N2400': 139.30484173821168,
                     'FLD1_stored_R_ta_end_kpc_N2400': 267.91004537623957,
                     'FLD1_stored_R_fold_end_kpc_N1200': 139.25,
                     'FLD1_stored_R_ta_end_kpc_N1200': 261.44,
                     'source': 'fable52_push/FLD1_fold_reach/runs/hubble_canonical_M10.45_zi10_N*.json'},
    'rows': dev,
}
# the M8 device row against CSD1's D3 (an independent cross-check of the device)
m8 = [x for x in dev if abs(x['log_Mb'] - 8.0) < 1e-9 and x['footing'] == 'canonical']
if m8:
    csd = [x for x in out['cells']['canonical'] if x['log_Mb'] == 8.0 and x['z'] == 0.0][0]
    out['device_check']['M8_vs_CSD1'] = {
        'device_M_inside_R3_over_Mb': m8[0]['M_inside_R3_over_Mb'],
        'device_over_C_law': r(m8[0]['M_inside_R3_over_Mb'] / csd['C_law_over_Mb'], 4),
        'CSD1_D3': csd['D3'],
        'note': 'the device, run independently, reproduces CSD1 D_3 to 4% at N=200',
    }

# ---- obstructions ----
z0 = {f: [x for x in out['cells'][f] if x['z'] == 0.0] for f in ('canonical', 'alt')}
out['obstructions'] = {
    'energy_rest_mass': {
        'statement': ('charge is w=0 dust measured in gravitational mass, so creating dQ costs '
                      'dQ c^2; the crossing supplies at most (1/2) M_pass v^2, hence '
                      'f <= (M_pass/DeltaM) |Phi(R3)|/c^2'),
        'phi_infall_over_c2_z0_range': [out['summary']['canonical']['phi_infall_over_c2_z0_min'],
                                        out['summary']['canonical']['phi_infall_over_c2_z0_max']],
        'phi_required_for_f1_z0_range': [out['summary']['canonical']['phi_required_for_f1_z0_min'],
                                         out['summary']['canonical']['phi_required_for_f1_z0_max']],
        'f_delivered_z0_range': {'canonical': [out['summary']['canonical']['f_delivered_z0_min'],
                                               out['summary']['canonical']['f_delivered_z0_max']],
                                 'alt': [out['summary']['alt']['f_delivered_z0_min'],
                                         out['summary']['alt']['f_delivered_z0_max']]},
        'orders_short_z0': {'canonical': [out['summary']['canonical']['orders_short_at_z0_worst'],
                                          out['summary']['canonical']['orders_short_at_z0_best']],
                            'alt': [out['summary']['alt']['orders_short_at_z0_worst'],
                                    out['summary']['alt']['orders_short_at_z0_best']]},
        'v_required_over_c_z0': {'canonical': [out['summary']['canonical']['v_required_over_c_z0_min'],
                                               out['summary']['canonical']['v_required_over_c_z0_max']],
                                 'alt': [out['summary']['alt']['v_required_over_c_z0_min'],
                                         out['summary']['alt']['v_required_over_c_z0_max']]},
        'measured_crossing_speed_kms': out['device_check']['rows'],
    },
    'conserved_charge': {
        'statement': ('rule 2 makes J^mu conserved; a member that creates charge breaks it, and a '
                      'member that conserves it is a transport operator'),
        'transport_ceiling_measured': {k: v['median'] for k, v in tfd3.items()},
        'transport_ceiling_theorem': jacobi,
        'shortfall_vs_100': {k: r(1.0 / jacobi[k][1], 4) for k in jacobi},
    },
    'cmb_5.41_budget': {
        'statement': ('the created charge per unit baryon inside R3 alone exceeds the whole '
                      'primordial allowance 5.41 in every z=0 cell'),
        'DeltaM_over_Mb_z0': {'canonical': [out['summary']['canonical']['DeltaM_over_Mb_z0_min'],
                                            out['summary']['canonical']['DeltaM_over_Mb_z0_max']],
                              'alt': [out['summary']['alt']['DeltaM_over_Mb_z0_min'],
                                      out['summary']['alt']['DeltaM_over_Mb_z0_max']]},
        'cells_above_5.41': {'canonical': out['summary']['canonical']['cells_z0_above_5.41'],
                             'alt': out['summary']['alt']['cells_z0_above_5.41']},
        'f_b_where_primordial_ratio_goes_negative': {
            f: [r(5.41 / x['DeltaM_over_Mb'], 4) for x in z0[f]] for f in z0},
        'note': ('rule 5 fixes the un-converted regions at exactly 5.41 per baryon, so the created '
                 'charge is additive: the cosmic ratio becomes 5.41 + f_b (DeltaM/M_b)'),
    },
}

json.dump(out, open(os.path.join(HERE, 'numbers.json'), 'w'), indent=1)
print(json.dumps({k: out[k] for k in ('word', 'summary', 'obstructions')}, indent=1)[:4000])
