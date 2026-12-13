#!/usr/bin/env python3
"""QW4_A1_CENTRES · a1_numbers.py — C0, M1, M1' and M2(b) of FROZEN_CRITERIA.md (+ addendum A1).

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Inputs (read-only, commits in SOURCES.md): closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json
(the record's own 258 points: set, name, R, sig, r_kpc, Mb_tot, yN) and MMR1 RESULT.md's printed per-set values
and G13a stack values. Output: a1_numbers.json and a1_numbers.out.

C0   the record is read correctly: per-set median R (G13a: each of the three OUTER stacks) equals MMR1's printed
     value to <= 5e-3.
M1   the clock sector, generous: q = (R-1) * rho_bar_b / rho_clock_max, rho_clock_max = mu^2/(2K),
     rho_bar_b = 3 Mb/(4 pi r^3); median and 16-84 range per set per footing; mu_req = mu_198 sqrt(q).
M1'  the clock sector, well-normalised: Q = 1/(1+Phi) so the reachable slot is mu^2 Phi^2/(2K(1+Phi)^2) with
     Phi = -G Mb/(r c^2); q_well = q / (Phi/(1+Phi))^2; mu_req_well = mu_198 sqrt(q_well).
M2b  the G13a direction test: R at MID and OUTER, per mass tercile, from MMR1's printed stack values.

No network. Repo-relative paths only in the output. r for the G13a OUTER stacks: 2.0 Mpc (MMR1 prints "~2 Mpc");
that set carries r_kpc = None in the points file and the choice is stated in the report.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
MMR = os.path.join(REPO, 'closure_2026_12_11', 'MMR1_missing_mass_ratio', 'mmr1_main.json')

# ---- constants (CODATA 2018; frozen in FROZEN_CRITERIA.md section 3) ----
G = 6.67430e-11
c = 2.99792458e8
K = 4.0 * math.pi * G
PC = 3.0856775814913673e16
MSUN = 1.98892e30
MPC = 1e6 * PC
MU_198 = 198.0 / MPC                     # MKV1's conditional benchmark, 1/m
MU_172H = 3.8669e-4 / MPC                # MKV1 C6 arithmetic, 1/m (1.72 H0/c)
RHO_MAX_198 = MU_198 ** 2 / (2 * K)
RHO_MAX_172H = MU_172H ** 2 / (2 * K)

# ---- MMR1 RESULT.md printed values (the C0 reference) ----
PRINTED = {
    'canonical': {'SPARC': 0.98, 'KiDS-ISO': 1.05, 'SLACS': 1.86, 'KiDS-G11a': 1.06, 'X-COP': 1.64},
    'alt': {'SPARC': 0.90, 'KiDS-ISO': 0.96, 'SLACS': 1.79, 'KiDS-G11a': 0.96, 'X-COP': 1.52},
}
# G13a's printed OUTER row is the three terciles M1/M2/M3, compared element-wise (no median is printed for it)
PRINTED_G13A = {'canonical': (0.60, 0.91, 1.56), 'alt': (0.55, 0.83, 1.43)}
G13A_NAMES = ('G-OUT-M1', 'G-OUT-M2', 'G-OUT-M3')

# MMR1 RESULT.md printed G13a stacks (canonical / alt): MID- and OUT- terciles T1..T3
G13A_STACKS = {
    'MID': {'T1': (1.16, 1.16), 'T2': (1.75, 1.75), 'T3': (2.27, 2.27)},
    'OUT': {'T1': (0.60, 0.55), 'T2': (0.91, 0.83), 'T3': (1.56, 1.43)},
}
R_G13A_KPC = 2000.0

# the anchored rows M1/M1' is graded on (the frozen anchors), and the controls it must not degrade
ANCHOR_ROWS = [('SLACS', None), ('X-COP', None), ('G13a', 'G-OUT-M3')]
CONTROL_ROWS = [('SPARC', None), ('KiDS-ISO', None), ('KiDS-G11a', None), ('G13a', 'G-OUT-M1'),
                ('G13a', 'G-OUT-M2')]


def med(xs):
    xs = sorted(xs)
    n = len(xs)
    if n == 0:
        return float('nan')
    return xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])


def pct(xs, q):
    xs = sorted(xs)
    if not xs:
        return float('nan')
    i = min(len(xs) - 1, max(0, int(round(q * (len(xs) - 1)))))
    return xs[i]


def radius_m(p):
    if p['set'] == 'G13a':
        return R_G13A_KPC * 1000.0 * PC
    return float(p['r_kpc']) * 1000.0 * PC


def point_eval(p):
    r = radius_m(p)
    mb = float(p['Mb_tot']) * MSUN
    rho_bar = 3.0 * mb / (4.0 * math.pi * r ** 3)
    dR = float(p['R']) - 1.0
    q = dR * rho_bar / RHO_MAX_198
    phi = G * mb / (r * c * c)
    qw = q / (phi / (1.0 - phi)) ** 2 if phi < 1.0 else float('inf')
    return {'r_m': r, 'Mb_kg': mb, 'rho_bar': rho_bar, 'dR': dR, 'q': q, 'phi': phi, 'q_well': qw,
            'M_req': dR * mb, 'M_max': RHO_MAX_198 * 4.0 * math.pi * r ** 3 / 3.0}


def block(evs):
    q = [e['q'] for e in evs]
    qw = [e['q_well'] for e in evs]
    mq, mq_w = med(q), med(qw)
    return {
        'n': len(evs),
        'median_R': med([e['dR'] + 1.0 for e in evs]),
        'median_rho_bar_b': med([e['rho_bar'] for e in evs]),
        'median_phi': med([e['phi'] for e in evs]),
        'q_median': mq, 'q_16': pct(q, 0.16), 'q_84': pct(q, 0.84),
        'q_well_median': mq_w, 'q_well_16': pct(qw, 0.16), 'q_well_84': pct(qw, 0.84),
        'q_positive': bool(mq > 0),
        'mu_req_per_Mpc': 198.0 * math.sqrt(mq) if mq > 0 else 0.0,
        'mu_req_well_per_Mpc': 198.0 * math.sqrt(mq_w) if mq_w > 0 else 0.0,
        'M_req_median_Msun': med([e['M_req'] for e in evs]) / MSUN,
        'M_clock_max_median_Msun': med([e['M_max'] for e in evs]) / MSUN,
        'M_req_over_M_max_median': med([e['M_req'] / e['M_max'] for e in evs if e['M_max'] > 0]),
    }


def main():
    D = json.load(open(MMR))
    out = {'lane': 'QW4_A1_CENTRES', 'criteria': ['50ee7d60ea', '68ce4d20cb'],
           'inputs': {'mmr1_main.json': 'closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json'},
           'constants': {'G': G, 'c': c, 'K': K, 'pc_m': PC, 'Msun_kg': MSUN,
                         'mu_198_per_Mpc': 198.0, 'mu_172H_per_Mpc': 3.8669e-4,
                         'rho_clock_max_198': RHO_MAX_198, 'rho_clock_max_172H': RHO_MAX_172H,
                         'r_G13a_outer_kpc': R_G13A_KPC},
           'C0': {}, 'M1': {}, 'M1prime': {}, 'M2b': {}, 'words': {}}

    # ---------- C0 ----------
    c0_ok = True
    rows = []
    for foot in ('canonical', 'alt'):
        P = D['points'][foot]
        for s, printed in PRINTED[foot].items():
            sub = [p for p in P if p['set'] == s]
            m = med([p['R'] for p in sub])
            d = abs(m - printed)
            good = d <= 5e-3
            c0_ok &= good
            rows.append({'footing': foot, 'set': s, 'n': len(sub), 'median_R': m, 'printed': printed,
                         'abs_diff': d, 'pass': good})
        sub = [p for p in P if p['set'] == 'G13a']
        vals = sorted(p['R'] for p in sub)
        for nm, pr, v in zip(G13A_NAMES, PRINTED_G13A[foot], vals):
            d = abs(v - pr)
            good = d <= 5e-3
            c0_ok &= good
            rows.append({'footing': foot, 'set': nm, 'n': 1, 'median_R': v, 'printed': pr,
                         'abs_diff': d, 'pass': good})
    out['C0'] = {'rows': rows, 'pass': c0_ok}

    # ---------- M1 / M1' ----------
    for foot in ('canonical', 'alt'):
        P = D['points'][foot]
        ev = {p['name']: point_eval(p) for p in P}
        by_set = {}
        for s in sorted(set(p['set'] for p in P)):
            by_set[s] = block([ev[p['name']] for p in P if p['set'] == s])
        out['M1'][foot] = by_set
        out['M1prime'][foot] = {n: block([ev[n]]) for n in G13A_NAMES}

    def pick(foot, s, name):
        return out['M1'][foot][s] if name is None else out['M1prime'][foot][name]

    anchors = {f: {('%s|%s' % (s, nm or 'set')): pick(f, s, nm) for s, nm in ANCHOR_ROWS}
               for f in ('canonical', 'alt')}
    controls = {f: {('%s|%s' % (s, nm or 'set')): pick(f, s, nm) for s, nm in CONTROL_ROWS}
                for f in ('canonical', 'alt')}
    out['M1_anchor_rows'] = anchors
    out['M1_control_rows'] = controls
    gen_pass = any(anchors[f][k]['q_median'] <= 1.0 for f in anchors for k in anchors[f])
    well_fail_everywhere = all(anchors[f][k]['q_well_median'] > 1.0 for f in anchors for k in anchors[f])
    out['words']['M1_generous'] = 'PASS' if gen_pass else 'FAIL (mechanism not viable)'
    out['words']['M1_well'] = 'NOT REFUTED' if not well_fail_everywhere else 'REFUTED at every anchor'
    out['M1']['verdict_generous_PASS'] = bool(gen_pass)
    out['M1']['verdict_well_REFUTED'] = bool(well_fail_everywhere)

    # ---------- M2b ----------
    pairs = []
    contradiction = False
    for t in ('T1', 'T2', 'T3'):
        mid_c, mid_a = G13A_STACKS['MID'][t]
        o_c, o_a = G13A_STACKS['OUT'][t]
        fall_c, fall_a = o_c < mid_c, o_a < mid_a
        contradiction |= not (fall_c and fall_a)
        pairs.append({'tercile': t, 'R_mid': [mid_c, mid_a], 'R_out': [o_c, o_a],
                      'falls_outward_canonical': fall_c, 'falls_outward_alt': fall_a})
    out['M2b'] = {'pairs': pairs, 'all_fall_outward': not contradiction,
                  'note': 'MID/OUT printed in MMR1 RESULT.md section "R per set" (T1,T2,T3 = low, mid, top '
                          'mass tercile); IN-Mall 2.47 / 2.26 lies above every MID value, so the inner-to-mid '
                          'step falls too.'}
    out['words']['M2b'] = ('REFUTED for keys monotone increasing in radius' if not contradiction
                           else 'no contradiction')

    # ---------- M2a: within-object turning points (the frozen (a) test) ----------
    # The committed points file holds ONE radius per object (MMR1 evaluates each set at its own radius), so the
    # frozen test has no qualifying object. Reported as NOT EVALUABLE, not as a pass.
    groups = {}
    for foot in ('canonical',):
        for p in D['points'][foot]:
            groups.setdefault((p['set'], p['name']), set()).add(round(float(p['r_kpc']), 6) if p['r_kpc'] else None)
    multi = {k: len(v) for k, v in groups.items() if len(v) >= 3}
    out['M2a'] = {'objects': len(groups), 'objects_with_3_or_more_radii': len(multi),
                  'verdict': 'NOT EVALUABLE' if not multi else 'EVALUABLE',
                  'note': 'the record evaluates each set at one radius per object; the within-object ordering '
                          'test of M2(a) has no qualifying object and is NOT EVALUABLE (a disclosed outcome, '
                          'not a pass). Its logic is exercised by the planted controls below.'}
    mono = ([0.1, 0.3, 0.6, 0.8, 1.0], [1.30, 1.20, 1.10, 1.02, 0.95])
    turn = ([0.1, 0.3, 0.6, 0.8, 1.0], [0.95, 1.20, 1.30, 1.10, 1.00])

    def has_turning(seq):
        r, R = seq
        return any((R[i] > R[i - 1] and R[i] > R[i + 1]) or (R[i] < R[i - 1] and R[i] < R[i + 1])
                   for i in range(1, len(R) - 1))
    out['M2a']['planted_monotone_key_passes'] = not has_turning(mono)
    out['M2a']['planted_turning_point_fails'] = has_turning(turn)
    out['M2a']['controls_pass'] = bool(out['M2a']['planted_monotone_key_passes']
                                       and out['M2a']['planted_turning_point_fails'])
    out['words']['C0'] = 'PASS' if c0_ok else 'FAIL'

    with open(os.path.join(HERE, 'a1_numbers.json'), 'w') as f:
        json.dump(out, f, indent=1, sort_keys=True)

    # ---------- console capture ----------
    L = []
    L.append('# a1_numbers.py — QW4_A1_CENTRES. Information only; adopts nothing; changes no gate word.')
    L.append('# inputs: closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json (MMR1, 6e95a92327)')
    L.append('# constants: G=6.67430e-11 c=2.99792458e8 K=4piG pc=3.0856775814913673e16 Msun=1.98892e30')
    L.append('# mu_198 = 198/Mpc (MKV1 conditional benchmark); mu_172H = 3.8669e-4/Mpc (MKV1 C6 arithmetic)')
    L.append('# rho_clock_max(mu) = mu^2/(2K): at mu_198 %.6e kg/m^3; at mu_172H %.6e kg/m^3'
             % (RHO_MAX_198, RHO_MAX_172H))
    L.append('# r for the G13a OUTER stacks: 2.0 Mpc (MMR1 prints "~2 Mpc"; r_kpc is None in the points file)')
    L.append('')
    L.append('## C0  reading the record (printed value vs this script, tol 5e-3)')
    L.append('%-10s %-12s %4s %10s %10s %10s %s'
             % ('footing', 'set', 'n', 'computed', 'printed', '|diff|', 'check'))
    for r in rows:
        L.append('%-10s %-12s %4d %10.4f %10.4f %10.2e %s'
                 % (r['footing'], r['set'], r['n'], r['median_R'], r['printed'], r['abs_diff'],
                    'PASS' if r['pass'] else 'FAIL'))
    L.append('C0: %s' % ('PASS' if c0_ok else 'FAIL'))
    L.append('')
    L.append('## M1  clock sector, generous saturation: q = (R-1) rho_bar_b / (mu^2/2K) at mu = 198/Mpc')
    L.append("## M1' well-normalised: q_well = q / (phi/(1-phi))^2, phi = G Mb/(r c^2), Q = 1/(1+Phi)")
    L.append('%-10s %-14s %4s %9s %11s %11s %11s %12s %12s'
             % ('footing', 'set|stack', 'n', 'med R', 'med q', 'q_16', 'q_84', 'med q_well', 'mu_req_well'))
    for f in ('canonical', 'alt'):
        for s in sorted(out['M1'][f]):
            b = out['M1'][f][s]
            L.append('%-10s %-14s %4d %9.4f %11.3e %11.3e %11.3e %12.3e %12.3e'
                     % (f, s, b['n'], b['median_R'], b['q_median'], b['q_16'], b['q_84'],
                        b['q_well_median'], b['mu_req_well_per_Mpc']))
        for n in G13A_NAMES:
            b = out['M1prime'][f][n]
            L.append('%-10s %-14s %4d %9.4f %11.3e %11.3e %11.3e %12.3e %12.3e'
                     % (f, n, b['n'], b['median_R'], b['q_median'], b['q_16'], b['q_84'],
                        b['q_well_median'], b['mu_req_well_per_Mpc']))
    L.append('')
    L.append('## M1 anchor rows: the mass the clock would have to supply and the most it can supply (mu_198)')
    L.append('%-10s %-16s %12s %12s %12s %12s %12s'
             % ('footing', 'row', 'med R', 'M_req [Msun]', 'M_max [Msun]', 'M_req/M_max', 'mu_req_well'))
    for f in ('canonical', 'alt'):
        for k in sorted(anchors[f]):
            b = anchors[f][k]
            L.append('%-10s %-16s %12.4f %12.4e %12.4e %12.3e %12.3e'
                     % (f, k, b['median_R'], b['M_req_median_Msun'], b['M_clock_max_median_Msun'],
                        b['M_req_over_M_max_median'], b['mu_req_well_per_Mpc']))
    L.append('')
    L.append('## M1 controls (must not be degraded by any mechanism; printed here as the clock ratio)')
    for f in ('canonical', 'alt'):
        for k in sorted(controls[f]):
            b = controls[f][k]
            L.append('  %-9s %-16s med R %8.4f  q_median %11.3e  q_well %11.3e'
                     % (f, k, b['median_R'], b['q_median'], b['q_well_median']))
    L.append('')
    L.append('## M1 verdicts')
    L.append('generous (q <= 1 at an anchor?):           %s' % out['words']['M1_generous'])
    L.append('well-normalised (q_well <= 1 anywhere?):  %s' % out['words']['M1_well'])
    for f in ('canonical', 'alt'):
        for k in sorted(anchors[f]):
            b = anchors[f][k]
            ratio = (b['mu_req_well_per_Mpc'] / 198.0) if b['mu_req_well_per_Mpc'] else float('nan')
            L.append('  %-9s %-16s mu_req(generous) %10.3e /Mpc ; mu_req(well) %10.3e /Mpc ; x mu_198 %10.3e'
                     % (f, k, b['mu_req_per_Mpc'], b['mu_req_well_per_Mpc'], ratio))
    L.append('')
    L.append('## M2b  G13a direction test (MMR1 printed stacks; canonical / alt)')
    for p in pairs:
        L.append('tercile %-3s  MID %.2f / %.2f  OUT %.2f / %.2f  falls outward: %s / %s'
                 % (p['tercile'], p['R_mid'][0], p['R_mid'][1], p['R_out'][0], p['R_out'][1],
                    p['falls_outward_canonical'], p['falls_outward_alt']))
    L.append('M2b: %s' % out['words']['M2b'])
    L.append('')
    L.append('## M2a  within-object ordering test (the frozen (a))')
    L.append('objects in the points file: %d ; objects with 3 or more distinct radii: %d -> %s'
             % (out['M2a']['objects'], out['M2a']['objects_with_3_or_more_radii'], out['M2a']['verdict']))
    L.append('planted monotone key passes: %s ; planted turning point fails: %s ; controls: %s'
             % (out['M2a']['planted_monotone_key_passes'], out['M2a']['planted_turning_point_fails'],
                'PASS' if out['M2a']['controls_pass'] else 'FAIL'))
    L.append('')
    L.append('# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
             'adopts nothing; changes no gate word.')
    txt = '\n'.join(L) + '\n'
    open(os.path.join(HERE, 'a1_numbers.out'), 'w').write(txt)
    print(txt)
    return 0


if __name__ == '__main__':
    sys.exit(main())
