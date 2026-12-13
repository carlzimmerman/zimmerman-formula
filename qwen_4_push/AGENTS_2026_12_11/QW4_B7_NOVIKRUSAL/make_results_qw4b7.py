#!/usr/bin/env python3
"""Assemble QW4_B7_NOVIKRUSAL_results.json from the captured run outputs.

Every number here is read from novikov_verify.json (written by novikov_verify.py) or from the .out files of
build_qw4b7.py; none is hand-typed. Carl's decision (2026-12-11). Information only; adopts nothing; changes no
gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
V = json.load(open(os.path.join(HERE, 'novikov_verify.json')))
build = open(os.path.join(HERE, 'qw4b7_build.out')).read()
ax = open(os.path.join(HERE, 'qw4b7_axioms.out')).read()
tw = open(os.path.join(HERE, 'qw4b7_twins.out')).read()

def search(pat, text, default=None):
    m = re.search(pat, text)
    return m.group(1) if m else default

res = {
  'lane': 'QW4_B7_NOVIKRUSAL',
  'task': 'Claude B7 item 1: the Novikov/Kruskal extension through the bifurcation sphere; the PG clock cannot reach it (BHS1 A10)',
  'criteria_commit': '427eb60aaa',
  'scope': {
    'Lambda': 0, 'M': '> 0', 'r': '> 0', 'covers': ['r > 0', 'the black-hole horizon r = 2M', 'the bifurcation sphere U = V = 0'],
    'does_not_cover': ['r = 0 (the singularity: Omega M 0 = 0, curvature 48 M^2/r^6 diverges)', 'Lambda > 0 bifurcation spheres (OPEN)'],
    'record_form': 'ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2, f = 1 - 2M/r (BHS1H.A5.fS M 0, proved equal at QW4B7.fS_eq_record)',
  },
  'words': {
    'extension': 'EXTENSION PROVED (scope)',
    'clock_regular': 'CLOCK REGULAR ACROSS BIFURCATION PROVED (scope)',
    'clock_stationary': 'CLOCK REGULAR ACROSS BIFURCATION AND STATIONARY REFUTED',
    'reading_A': 'STATIONARY POINT OF THE ACTION WITH A REGULAR CLOCK PROVED (scope)',
    'open': ['OPEN (Lambda > 0 bifurcation spheres)', 'OPEN (Lean form of the manifold / implicit-function / Gaussian-normal steps)'],
  },
  'targets': {
    'T1': {'lean': ['phi_hasDerivAt', 'phi_strictMonoOn', 'phi_inj'], 'status': 'PROVED'},
    'T2': {'lean': ['Omega_pos', 'Omega_two_M', 'Omega_one_two'], 'status': 'PROVED'},
    'T3': {'lean': ['Omega_mul_phi'], 'status': 'PROVED'},
    'T4': {'lean': ['kruskal_metric'], 'status': 'PROVED'},
    'T5': {'lean': ['hasDerivAt_Uk_t', 'hasDerivAt_Vk_t', 'hasDerivAt_Uk_r', 'hasDerivAt_Vk_r', 'Uk_mul_Vk', 'Uk_at_B', 'Vk_at_B'], 'status': 'PROVED'},
    'T6': {'lean': ['kruskal_det', 'kruskal_det_ne_zero'], 'status': 'PROVED'},
    'T7': {'lean': ['xiU', 'xiV', 'xi_zero'], 'status': 'PROVED'},
    'T8': {'lean': ['xi_norm'], 'status': 'PROVED'},
    'T9': {'lean': ['xiT', 'xiT_bifurcation', 'no_unit_rate_clock'], 'status': 'PROVED'},
    'T10': {'lean': ['invariant_clock_gradient_zero'], 'status': 'PROVED'},
    'T11': {'lean': ['TK', 'TK_partials', 'TK_timelike', 'TK_Q_at_B_ne_one'], 'status': 'PROVED'},
    'T12': {'lean': ['eg_clock_term_ne_zero'], 'status': 'PROVED'},
    'T13': {'script': 'novikov_verify.py Part 3', 'status': 'PROVED (paper derivation; identities verified exactly by script)'},
    'T14': {'script': 'novikov_verify.py Part 4', 'status': 'PROVED (paper + exact sample) for regularity, Q = 1, A = 0; non-stationarity by the exact sample'},
    'T15': {'script': 'paper', 'status': 'PROVED (scope: P = 0, lambda = 0, Lambda = 0; paper-grade continuity)'},
    'T16': {'script': 'assembly', 'status': 'Reading S REFUTED; Reading A PROVED with the Novikov clock and REFUTED with the record clock'},
  },
  'numbers': {
    'source_file': 'novikov_verify.py -> novikov_verify.json (exact sympy arithmetic)',
    'all_residuals': {k: V[k] for k in ('tortoise_deriv_is_inv_f', 'null_residuals', 'UV_residual', 'ratio_residual',
                                        'metric_identity_residuals', 'metric_identity_rational_residual',
                                        'Omega_phi_residual', 'jacobian_residual', 'xi_norm_residual', 'Lxi_g_residual',
                                        'cycloid_geodesic_residual', 'novikov_gtautau_residual', 'novikov_gtauR_residual',
                                        'novikov_gRR_residual', 'xiT_at_B', 'invariant_clock_grad', 'Gamma_tautautau',
                                        'eg_term_at_Q1')},
    'Ric_schwarzschild_4d': V['Ric_schwarzschild_4d'],
    'metric_identity_samples_r_3M_4M_6M': V['metric_identity_samples'],
    'Omega_2M_over_M2': V['Omega_at_2M_over_M2'],
    'Omega_2M_M1': V['Omega_at_2M_M1'],
    'jacobian_at_2M_M1': V['jacobian_at_2M_M1'],
    'phi_prime_at_2M_M1': V['phi_prime_at_2M_M1'],
    'TK_Q2_at_B_M1': V['TK_Q2_at_B_M1'],
    'TK_Q_at_B_M1': V['TK_Q_at_B_M1'],
    'dr_dw_at_B': V['dr_dw_at_B'],
    'dr_dw_at_B_M1': V['dr_dw_at_B_M1'],
    'r_series_coeffs': V['r_series'],
    'dgRR_dtau_sample_exact': V['dgRR_dtau_sample_exact'],
    'dgRR_dtau_sample': V['dgRR_dtau_sample'],
    'gRR_sample': V['gRR_sample'],
    'tau_linear_coeff_M1': V['tau_linear_coeff_M1'],
    'Lambda_sample_rh': [V['Lambda_sample_rh_36'], V['Lambda_sample_rh_38']],
    'Lambda_sample_kappa': [V['Lambda_sample_kappa_37'], V['Lambda_sample_kappa_39']],
  },
  'thresholds': {
    'exact_residuals_must_be_zero': all(str(x) == '0' or (isinstance(x, list) and all(str(y) == '0' for y in x)) or x is True
                                        for x in [V['tortoise_deriv_is_inv_f'], V['null_residuals'], V['UV_residual'], V['ratio_residual'],
                                                  V['metric_identity_residuals'], V['metric_identity_rational_residual'], V['Omega_phi_residual'],
                                                  V['jacobian_residual'], V['xi_norm_residual'], V['Lxi_g_residual'], V['cycloid_geodesic_residual'],
                                                  V['novikov_gtautau_residual'], V['novikov_gtauR_residual'], V['novikov_gRR_residual'],
                                                  V['xiT_at_B'], V['invariant_clock_grad'], V['Gamma_tautautau'], V['eg_term_at_Q1']]),
    'dgRR_dtau_abs_gt_1e-6': abs(V['dgRR_dtau_sample']) > 1e-6,
    'verify_ok': V['verify_ok'],
    'residuals_not_zero': V['residuals_not_zero'],
  },
  'lean': {
    'record_modules_in_closure': int(search(r'record modules in the import closure: (\d+)', build, 0)),
    'lane_modules': int(search(r'lane modules: (\d+)', build, 0)),
    'axiom_audit': search(r'AUDIT QW4B7: theorems (\d+), non-standard (\d+)', ax, 'missing'),
    'standard_axioms_only': 'non-standard 0' in ax and 'sorryAx' not in ax,
    'sorry_code_lines': int(search(r'sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: (\d+)', build, -1)),
    'twins_failing': search(r'twins failing as required: (\d+)/(\d+)', build, 'missing'),
    'controls_compiling': search(r'controls compiling as required: (\d+)/(\d+)', build, 'missing'),
    'anchors': search(r'anchors: (\d+) record sources, (\w+)', build, 'missing'),
    'peak_child_rss_mib': float(search(r'peak child resident memory: ([\d.]+) MiB', build, 0)),
    'build_ok': 'QW4_B7_NOVIKRUSAL BUILD OK' in build,
    'toolchain': search(r'toolchain: (.+)', build, 'missing'),
    'mathlib_rev': search(r'Mathlib revision \(lake-manifest.json\): (\w+)', build, 'missing'),
  },
  'twins': [l for l in tw.splitlines() if l.startswith('twin ') or l.startswith('control ')],
  'citations': {
    'BHS1_A10': ['BHS1H.A10.no_limit_Tp', 'BHS1H.A10.no_limit_Tm', 'BHS1H.A10.bifurcation_path', 'BHS1H.A10.kruskal_UV', 'BHS1H.A10.Tp_kruskal', 'BHS1H.A10.Tm_kruskal'],
    'S18_INTEGRATED': ['bifurcation_excluded_from_pg_scope (result dd358485a1)'],
    'record_form': ['BHS1H.A5.fS', 'BHS1H.A5.Q_one', 'BHS1H.A5.gcf', 'FEQ1.Eg', 'FEQ1.Etau', 'FEQ1.EP', 'FEQ1.Elam', 'FEQ1.MBg'],
  },
  'no_footing_used': 'no a0 enters this lane; footings are not pooled because they are not used',
  'termination_line': 'qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.',
}
json.dump(res, open(os.path.join(HERE, 'QW4_B7_NOVIKRUSAL_results.json'), 'w'), indent=1, sort_keys=False)
print('wrote QW4_B7_NOVIKRUSAL_results.json')
print('verify_ok', res['thresholds']['verify_ok'], '| build_ok', res['lean']['build_ok'], '| twins', res['lean']['twins_failing'], '| controls', res['lean']['controls_compiling'])

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
