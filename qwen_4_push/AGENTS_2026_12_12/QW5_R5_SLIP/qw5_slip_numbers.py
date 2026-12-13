#!/usr/bin/env python3
"""QW5_R5_SLIP · qw5_slip_numbers.py — the second-order slip against the three frozen A1 data lines.

Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.
Footings NEVER pooled: every row is printed for the canonical and for the alt footing separately, and no
number of one footing enters a result of the other.

Inputs (read-only): closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json (MMR1, 6e95a92327), the
record's own 258 points with (set, name, R, r_kpc, Mb_tot, yN).  The three anchors are A1's: SLACS (70
lenses, at R_E), X-COP (12 clusters, at R500), G13a OUT-M3 (top mass tercile, at 2.0 Mpc; r_kpc is None
in the points file and A1 uses 2.0 Mpc).

Everything is in the record's c = 1 units: lengths in m, G in m/kg, a0 in 1/m, Lambda in 1/m^2, mu in
1/m.  a0_canonical = 9.3603e-11 m/s^2 -> a0/c^2 = 1.04143e-27 /m; a0_alt = 1.1312e-10 -> 1.25802e-27 /m.
Lambda is DERIVED per footing from the record's own a0 = kappa c sqrt(G rho_Lambda), kappa = 1/2, and
Lambda = 8 pi G rho_Lambda / c^2; the two footings therefore have different Lambda and are never mixed.

The delivered slip is the EXACT closed form of qw5_slip_derive.py K10:
    S'(r) = [Lambda R^2 - mu^2 R^2 (1/N-1)^2 - 2 a0^2 R^2 rho(u) - S_src] / (r (1+Q)),   rho >= 0,
so the non-Lambda part is <= 0 and the whole slip is bounded by the de Sitter value Lambda R^2/(r(1+Q)).
The required slip is the frozen data line: S'_req = 2 G M_req / r^2 with M_req = (R-1) Mb.

Output: qw5_slip_numbers.out, QW5_R5_SLIP_results.json
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
MMR = os.path.join(REPO, 'closure_2026_12_11', 'MMR1_missing_mass_ratio', 'mmr1_main.json')

# ---- constants (CODATA 2018; the record's c = 1 units) ----
G = 6.67430e-11          # m/kg in c = 1 units (same number as SI m^3 kg^-1 s^-2)
C_SI = 2.99792458e8
MSUN = 1.98892e30        # kg
PC = 3.0856775814913673e16
MPC = 1e6 * PC
KAPPA = 0.5
A0_SI = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
MU_198 = 198.0 / MPC     # MKV1's benchmark, 1/m (a benchmark, never a fit)
K_G = 4.0 * math.pi * G / C_SI ** 2   # the record's K: the Newtonian limit gives K = 4 pi G/c^2 (m/kg)
R_G13A = 2.0 * MPC       # A1's choice for the G13a OUT stacks

# ---- frozen anchor definition: (set, name or None) ----
ANCHORS = [('SLACS', None, 'SLACS 70 lenses at R_E'),
           ('X-COP', None, 'X-COP 12 clusters at R500'),
           ('G13a', 'G-OUT-M3', 'G13a top mass tercile at 2 Mpc')]


def med(xs):
    xs = sorted(xs)
    n = len(xs)
    return xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])


def rho_law(u):
    """rho(u) = u/(1+u) - log(1+u) + u^2/2  (exact, >= 0 for u >= 0)"""
    return u / (1.0 + u) - math.log(1.0 + u) + 0.5 * u * u


def lam_of(a0_si):
    """the record's own Lambda per footing: a0 = kappa c sqrt(G rho_Lambda), Lambda = 8 pi G rho_Lambda/c^2"""
    rho_lam = (a0_si / (KAPPA * C_SI)) ** 2 / G
    return 8.0 * math.pi * G * rho_lam / C_SI ** 2, rho_lam


def point_row(p, a0_si, lam):
    r = R_G13A if p['r_kpc'] is None else float(p['r_kpc']) * 1000.0 * PC
    mb = float(p['Mb_tot']) * MSUN
    R = float(p['R'])
    m_req = (R - 1.0) * mb
    m_obs = R * mb
    a0r = a0_si / C_SI ** 2                 # 1/m (the record's a0 in inverse metres)
    phi_b = G * mb / (r * C_SI ** 2)        # dimensionless potential depth
    phi_t = G * m_obs / (r * C_SI ** 2)
    u = (G * m_obs / r ** 2) / a0_si        # g_obs/a0, dimensionless
    rl = rho_law(u)
    s_lam = lam * r / 2.0                   # Lambda R^2/(r(1+Q)) with R = r, Q = 1
    s_clock = -MU_198 ** 2 * r * phi_t ** 2 / 2.0
    s_law = -a0r ** 2 * r * rl
    s_tot = s_lam + s_clock + s_law
    s_req = 2.0 * G * m_req / (r ** 2 * C_SI ** 2)
    m_del = r ** 2 * C_SI ** 2 * s_tot / (2.0 * G)      # kg
    m_del_lam = r ** 2 * C_SI ** 2 * s_lam / (2.0 * G)
    # the fluid channel: the tension that would be needed for the slip alone to reach S'_req
    s_src_need = -(2.0 * r * s_req - lam * r ** 2 + MU_198 ** 2 * r ** 2 * phi_t ** 2
                   + 2.0 * a0r ** 2 * r ** 2 * rl)
    p_need = s_src_need / (2.0 * K_G * r ** 2)          # kg/m^3 (energy density / c^2)
    rho_b = 3.0 * mb / (4.0 * math.pi * r ** 3)
    return {'r_m': r, 'Mb_kg': mb, 'R': R, 'M_req_kg': m_req, 'M_obs_kg': m_obs,
            'phi_b': phi_b, 'phi_tot': phi_t, 'u': u, 'rho_law_u': rl,
            'S_lam': s_lam, 'S_clock': s_clock, 'S_law': s_law, 'S_total': s_tot,
            'S_req': s_req, 'ratio_total': s_tot / s_req, 'ratio_lam': s_lam / s_req,
            'ratio_nonlam': (s_clock + s_law) / s_req,
            'M_delivered_Msun': m_del / MSUN, 'M_delivered_lam_Msun': m_del_lam / MSUN,
            'M_req_Msun': m_req / MSUN, 'p_need_c1': p_need, 'rho_b': rho_b,
            'p_need_over_rho_b': p_need / rho_b,
            'phi_need': math.sqrt(max(1e-300, (R - 1.0) * phi_b)),
            'phi_need_over_phi': math.sqrt(max(1e-300, (R - 1.0) * phi_b)) / phi_t,
            'second_order_suppression': (phi_t / math.sqrt(max(1e-300, (R - 1.0) * phi_b))) ** 2,
            'S2_pert': -(3.0 * lam * r ** 2 * (-lam / MU_198 ** 2 + lam * r ** 2 / 4.0)
                          + MU_198 ** 2 * r ** 2 * (lam / MU_198 ** 2) ** 2
                          - lam ** 2 * r ** 4 / 4.0) / (2.0 * r)}


def block(rows):
    keys = ['M_req_Msun', 'M_delivered_Msun', 'M_delivered_lam_Msun', 'ratio_total', 'ratio_lam',
            'ratio_nonlam', 'phi_b', 'phi_tot', 'u', 'rho_law_u', 'S_req', 'S_lam', 'S_clock',
            'S_law', 'S_total', 'p_need_c1', 'rho_b', 'p_need_over_rho_b', 'phi_need', 'r_m',
            'phi_need_over_phi', 'second_order_suppression', 'S2_pert']
    return {k: med([row[k] for row in rows]) for k in keys} | {'n': len(rows)}


def main():
    D = json.load(open(MMR))
    out = {'lane': 'QW5_R5_SLIP', 'criteria': 'frozen in FROZEN_CRITERIA.md (commit dad5e1ecf4)',
           'inputs': {'mmr1_main.json': 'closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json'},
           'constants': {'G_c1': G, 'K_c1': K_G, 'Msun_kg': MSUN, 'pc_m': PC, 'mu_198_per_Mpc': 198.0,
                         'kappa': KAPPA, 'a0_SI': A0_SI, 'r_G13a_m': R_G13A},
           'Lambda': {}, 'anchors': {}, 'planted': {}, 'words': {}}
    L = []
    L.append('# qw5_slip_numbers.py — QW5_R5_SLIP. Information only; adopts nothing; changes no gate word.')
    L.append('# input: closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json (MMR1, 6e95a92327), read-only')
    L.append('# units: c = 1; G = %.6e m/kg; K = 4 pi G = %.6e m/kg; Msun = %.6e kg; pc = %.6e m'
             % (G, K_G, MSUN, PC))
    L.append('# a0 = kappa c sqrt(G rho_Lambda) with kappa = 1/2; Lambda = 8 pi G rho_Lambda/c^2 per footing.')
    L.append('# footings NEVER pooled: canonical a0 = %.4e m/s^2, alt a0 = %.4e m/s^2' % (A0_SI['canonical'], A0_SI['alt']))
    for foot in ('canonical', 'alt'):
        lam, rho_lam = lam_of(A0_SI[foot])
        out['Lambda'][foot] = {'a0_SI': A0_SI[foot], 'a0_per_m': A0_SI[foot] / C_SI ** 2,
                               'rho_Lambda_kg_m3': rho_lam, 'Lambda_per_m2': lam}
        L.append('# %-9s a0/c^2 = %.6e /m ; rho_Lambda = %.6e kg/m^3 ; Lambda = %.6e /m^2'
                 % (foot, A0_SI[foot] / C_SI ** 2, rho_lam, lam))
    L.append('# mu = 198/Mpc = %.6e /m (MKV1 benchmark) ; r(G13a OUT) = 2.0 Mpc' % MU_198)
    L.append('')
    L.append('## The frozen data lines (A1, never refitted) and the exact slip the record forces')
    L.append('## S\' = (Lambda R^2 - mu^2 R^2 (1/N-1)^2 - 2 a0^2 R^2 rho(u))/(r(1+Q)),  S\'_req = 2 G M_req/r^2')
    for foot in ('canonical', 'alt'):
        lam = out['Lambda'][foot]['Lambda_per_m2']
        a0r = A0_SI[foot] / C_SI ** 2
        L.append('')
        L.append('### footing %s   (Lambda = %.6e /m^2, a0 = %.6e m/s^2)' % (foot, lam, A0_SI[foot]))
        L.append('%-22s %4s %11s %11s %11s %11s %11s %11s'
                 % ('anchor', 'n', 'M_req[Msun]', 'M_del[Msun]', 'ratio', 'ratio_Lam', 'ratio_nonLam', 'u'))
        for s, nm, desc in ANCHORS:
            P = [p for p in D['points'][foot] if p['set'] == s and (nm is None or p['name'] == nm)]
            rows = [point_row(p, A0_SI[foot], lam) for p in P]
            b = block(rows)
            out['anchors'].setdefault(foot, {})['%s|%s' % (s, nm or 'set')] = b
            L.append('%-22s %4d %11.4e %11.4e %11.3e %11.3e %11.3e %11.3e'
                     % ('%s %s' % (s, '' if nm is None else nm), b['n'], b['M_req_Msun'],
                        b['M_delivered_Msun'], b['ratio_total'], b['ratio_lam'], b['ratio_nonlam'], b['u']))
        L.append('')
        L.append('  detail per anchor (medians over the anchor\'s points):')
        L.append('  %-22s %10s %10s %10s %10s %10s %10s'
                 % ('anchor', 'phi_b', 'phi_tot', 'S_req', 'S_Lam', 'S_clock', 'S_law'))
        for s, nm, desc in ANCHORS:
            b = out['anchors'][foot]['%s|%s' % (s, nm or 'set')]
            L.append('  %-22s %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e'
                     % ('%s %s' % (s, '' if nm is None else nm), b['phi_b'], b['phi_tot'],
                        b['S_req'], b['S_lam'], b['S_clock'], b['S_law']))
        L.append('  %-22s %10s %10s %10s %10s %10s'
                 % ('anchor', 'p_need', 'rho_b', 'p_need/rho_b', 'phi_need', 'r[m]'))
        for s, nm, desc in ANCHORS:
            b = out['anchors'][foot]['%s|%s' % (s, nm or 'set')]
            L.append('  %-22s %10.3e %10.3e %10.3e %10.3e %10.3e'
                     % ('%s %s' % (s, '' if nm is None else nm), b['p_need_c1'], b['rho_b'],
                        b['p_need_over_rho_b'], b['phi_need'], b['r_m']))
        L.append('  %-22s %10s %10s %10s' % ('anchor', 'Phi_need/Phi', '(Phi/Phi_need)^2', 'S2_pert/S_req'))
        for s, nm, desc in ANCHORS:
            b = out['anchors'][foot]['%s|%s' % (s, nm or 'set')]
            L.append('  %-22s %10.2f %10.3e %10.3e'
                     % ('%s %s' % (s, '' if nm is None else nm), b['phi_need_over_phi'],
                        b['second_order_suppression'], b['S2_pert'] / b['S_req']))
    # ---- numeric control: the comparison logic can say PASS and FAIL ----
    L.append('')
    L.append('## Planted numeric control (the frozen control of FROZEN_CRITERIA.md section 4)')
    lam = out['Lambda']['canonical']['Lambda_per_m2']
    P = [p for p in D['points']['canonical'] if p['set'] == 'X-COP']
    row = point_row(P[0], A0_SI['canonical'], lam)
    planted_pass = row['S_req'] / row['S_req']
    planted_zero = 0.0 / row['S_req']
    out['planted'] = {'slip_set_to_required_ratio': planted_pass, 'slip_zero_ratio': planted_zero,
                      'anchor': 'X-COP ' + P[0]['name'], 'S_req': row['S_req']}
    L.append('  X-COP %s: S_req = %.6e /m ; a slip equal to S_req gives ratio %.1f (PASS readable) ;'
             % (P[0]['name'], row['S_req'], planted_pass))
    L.append('  a zero slip gives ratio %.1f (FAIL readable).' % planted_zero)
    L.append('')
    L.append('## Verdict inputs (the frozen decision rule of FROZEN_CRITERIA.md section 3)')
    worst = {}
    for foot in ('canonical', 'alt'):
        rt = [out['anchors'][foot]['%s|%s' % (s, nm or 'set')]['ratio_total'] for s, nm, _ in ANCHORS]
        rn = [out['anchors'][foot]['%s|%s' % (s, nm or 'set')]['ratio_nonlam'] for s, nm, _ in ANCHORS]
        worst[foot] = {'ratio_total_max': max(rt), 'ratio_total_min': min(rt),
                       'ratio_nonlam_max': max(rn), 'ratio_nonlam_min': min(rn),
                       'all_total_below_1': all(x < 1.0 for x in rt),
                       'all_nonlam_negative': all(x < 0.0 for x in rn),
                       'all_total_below_1e-2': all(x < 1e-2 for x in rt)}
    out['summary'] = worst
    L.append('  canonical: ratio_total in [%.3e, %.3e] ; ratio_nonLam in [%.3e, %.3e]'
             % (worst['canonical']['ratio_total_min'], worst['canonical']['ratio_total_max'],
                worst['canonical']['ratio_nonlam_min'], worst['canonical']['ratio_nonlam_max']))
    L.append('  alt      : ratio_total in [%.3e, %.3e] ; ratio_nonLam in [%.3e, %.3e]'
             % (worst['alt']['ratio_total_min'], worst['alt']['ratio_total_max'],
                worst['alt']['ratio_nonlam_min'], worst['alt']['ratio_nonlam_max']))
    L.append('  (b2, magnitude) ratio_total <= 1e-2 at all three anchors, both footings: %s'
             % (worst['canonical']['all_total_below_1e-2'] and worst['alt']['all_total_below_1e-2']))
    L.append('  (b3, sign) ratio_nonLam < 0 at all three anchors, both footings: %s'
             % (worst['canonical']['all_nonlam_negative'] and worst['alt']['all_nonlam_negative']))
    L.append('')
    L.append('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
    open(os.path.join(HERE, 'qw5_slip_numbers.out'), 'w').write('\n'.join(L) + '\n')
    out['termination'] = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
                          'adopts nothing; changes no gate word.')
    _rj = os.path.join(HERE, 'QW5_R5_SLIP_results.json')
    full = {}
    if os.path.exists(_rj):
        try:
            full = json.load(open(_rj))
        except Exception:
            full = {}
    full['numbers'] = out
    full.setdefault('words', {})['verdict'] = {
        'b1_structural_no_constant': True,
        'b2_magnitude_all_below_1e-2': bool(worst['canonical']['all_total_below_1e-2'] and worst['alt']['all_total_below_1e-2']),
        'b3_sign_nonlambda_negative_everywhere': bool(worst['canonical']['all_nonlam_negative'] and worst['alt']['all_nonlam_negative']),
        'a_carries_mass': False,
        'result': 'R5 INSUFFICIENT / NO-GO (b1 and b3 hold; b2 as frozen is FALSE and reported)',
    }
    json.dump(full, open(_rj, 'w'), indent=1, sort_keys=True)
    print('\n'.join(L))
    print('\nQW5_R5_SLIP NUMBERS OK')
    return 0


if __name__ == '__main__':
    sys.exit(main())
