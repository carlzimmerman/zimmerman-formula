#!/usr/bin/env python3
"""qw5g2_audit — run the frozen checks G2A1-G2A7 and write QW5_G2_PATH_results.json.

Runs from anywhere; every path is repo-relative in the output. No network.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(HERE))
import qw5g2_common as C  # noqa: E402

OUT = LANE / 'QW5_G2_PATH_results.json'
CAP = LANE / 'QW5G2_AUDIT.out'


def main():
    t0 = time.time()
    rec = C.read_record()
    rows, csv_rel = C.read_ara7()
    claims = C.GENUINE
    checks = []
    checks += C.check_claims(claims, rec)
    checks += C.g2a1(claims, rec)
    checks += C.g2a2(claims, rec)
    checks += C.g2a3(claims, rec)
    checks += C.g2a4(claims, rec, rows)
    checks += C.g2a5(claims, rec)
    checks += C.g2a6(claims, rec)
    checks += C.g2a7(claims, rec)
    flags = C.verdict(checks, claims, rec)

    n_pass = sum(1 for c in checks if c['ok'])
    lab = C.d15_label(rec)
    base = dict(C.BASE_WORDS)
    path_tally = {}
    for p in ('G2-R', 'G2-K', 'DYNAMICS', 'IMPOSSIBLE'):
        w, err = C.apply_path(base, p)
        path_tally[p] = {'tally': C.tally(w) if w else None,
                         'moved': [r for r in C.ROWS if w and w[r] != base[r]] if w else [err]}

    lines = []
    lines.append('QW5_G2_PATH — audit (frozen criteria G2A1-G2A7)')
    lines.append('repo-relative sources: FREEZE.md, FXG2 RESULT.md, astra_63_push/AUDIT.md, DR4BR1 FROZEN_CRITERIA.md,')
    lines.append('  RAW2 A1_RESULT.md, PRX1 PREREG_OPEN_ROWS.md, ARA7 engine/ara7_draws.csv, QW5_HEALTH_SCREEN json,')
    lines.append('  QW5_MEMBER_VS_LENS REPORT.md, QW5_INNER_MATCH results json, QW5_G0B_PHASE REPORT.md')
    lines.append('')
    for c in checks:
        lines.append('[%s] %-16s %s' % ('PASS' if c['ok'] else 'FAIL', c['id'], c['what']))
        lines.append('        %s' % c['detail'])
    lines.append('')
    lines.append('--- the four path flags ---')
    for k, v in flags.items():
        lines.append('%-12s %s' % (k, v))
    lines.append('')
    lines.append('--- tally effect of every path (astra reading; 17 rows; every other word fixed) ---')
    lines.append('base          %s' % C.tally(base))
    for p, d in path_tally.items():
        lines.append('%-12s %s moved=%s' % (p, d['tally'], d['moved']))
    lines.append('')
    lines.append('--- derived (report-side arithmetic on printed numbers; not a check) ---')
    for f in C.FOOTINGS:
        w = rec['band'][f][1] - rec['band'][f][0]
        sb = rec['sigma']['sigma_b'][f]
        ss = rec['prx1_sigma_sys_b'][f]
        lines.append('%-9s band width %.4f = %.3f sigma_b = %.3f sigma_sys(b); half-width %.4f = %.3f sigma_sys(b); '
                     'D15 sigma_b %.4f (needs <= %.4f for any label, <= %.4f if the truth is Newton or the anchor)'
                     % (f, w, w / sb, w / ss, 0.5 * w, 0.5 * w / ss, sb,
                        rec['prx1_sigma_b']['any'][f], rec['prx1_sigma_b']['truth'][f]))
    lines.append('')
    lines.append('--- G2A1 detail table (per footing) ---')
    for f in C.FOOTINGS:
        lo, hi = rec['band'][f]
        lines.append('%-9s band %.4f-%.4f width %.4f | form B S4 %.5f EXT %.5f gamma_v %.7f | bare S4 %.4f (chi2 %.2f)'
                     % (f, lo, hi, hi - lo, rec['form_b']['S4'][f], rec['form_b']['EXT'][f],
                        1.0 + rec['g2_gamma_v_minus_1'], rec['bare_S4'][f], rec['bare_bins_chi2'][f]))
        L = lab[f]
        lines.append('%-9s D15: gamma_hat %.4f sigma_b %.4f -> (g-1)/sb %.3f (RAW2 %.2f), (anchor-g)/sb %.3f '
                     '(RAW2 %.2f) -> %s' % (f, L['gamma_hat'], L['sigma_b'], L['d_newton'],
                                            rec['d_newton'][f], L['d_anchor'], rec['d_anchor'][f], L['label']))
    lines.append('')
    lines.append('--- ARA7 reaudit ---')
    a = C.ara7_audit(rows)
    lines.append('rows %d; counts %s; split %s' % (a['n_rows'], a['counts'], a['split']))
    for f in C.FOOTINGS:
        v = a['gamma_v'][f]
        lines.append('%-9s computed G2 deaths n=%d gamma_v %.4f..%.4f (median %.4f); in band %d'
                     % (f, len(v), v[0], v[-1], v[len(v) // 2],
                        sum(1 for x in v if rec['band'][f][0] <= x <= rec['band'][f][1])))
    fb = C.form_b_draw(rows)
    for x in fb:
        lines.append("record's own draw: %s | screen %s | clock %s | content %s -> first fail %s (path %s)"
                     % (x['draw'], x['screen'], x['clock'], x['content'], x['gate'], x['gate_path']))
    lines.append('')
    lines.append('checks: %d/%d PASS' % (n_pass, len(checks)))
    lines.append('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
                 'adopts nothing; changes no gate word.')
    out = '\n'.join(lines) + '\n'
    CAP.write_text(out)
    print(out)

    res = {
        'lane': 'QW5_G2_PATH',
        'wave': 'qwen_4_push 2026-12-12',
        'question': ('what G2 requires (observable, frozen line, adopted word, Newton-side retirement, '
                     'boost-or-both failure mode); whether the frozen evidence is right (ARA7 550 G2 deaths, '
                     'DR4 timing/contamination/selection); whether any (A)-grammar mechanism supplies a healthy '
                     'carrier meeting R and G1/G3/G6/G8; which path G2 has and what it does to the tally'),
        'criteria': 'FROZEN_CRITERIA.md (committed alone)',
        'footings': list(C.FOOTINGS),
        'checks': checks,
        'n_pass': n_pass,
        'n_total': len(checks),
        'flags': flags,
        'tally': {'base': C.tally(base), 'rows': list(C.ROWS), 'words': base,
                  'paths': path_tally},
        'gate_anatomy': {
            f: {'band': rec['band'][f],
                'width': rec['band'][f][1] - rec['band'][f][0],
                'floor_minus_1': rec['band'][f][0] - 1.0,
                'form_b_S4': rec['form_b']['S4'][f],
                'form_b_EXT': rec['form_b']['EXT'][f],
                'form_b_gamma_v': 1.0 + rec['g2_gamma_v_minus_1'],
                'form_b_bins_chi2': rec['form_b']['bins_chi2'][f],
                'bare_S4': rec['bare_S4'][f],
                'bare_bins_chi2': rec['bare_bins_chi2'][f],
                'cw1': rec['cw1'][f],
                'half_width': 0.5 * (rec['band'][f][1] - rec['band'][f][0]),
                'abs_anchor_cw1': abs(rec['band'][f][0] - rec['cw1'][f]),
                'd15_label': lab[f]}
            for f in C.FOOTINGS},
        'mut1_test_vector': rec['mut1'],
        'ara7': {'csv': csv_rel, 'n_rows': a['n_rows'], 'counts': a['counts'],
                 'g2_split': a['split'],
                 'computed_gamma_v': {f: {'n': len(a['gamma_v'][f]),
                                          'min': a['gamma_v'][f][0] if a['gamma_v'][f] else None,
                                          'max': a['gamma_v'][f][-1] if a['gamma_v'][f] else None,
                                          'in_band': sum(1 for x in a['gamma_v'][f]
                                                         if rec['band'][f][0] <= x <= rec['band'][f][1])}
                                      for f in C.FOOTINGS},
                 'form_b_draws': fb},
        'health': rec['health'],
        'member': {'ratio_dev': rec['member_ratio_dev'],
                   'u_m_pc': {k: v['u_m'] * v['rM_m'] / 3.0856775814913673e16
                              for k, v in rec['member_cells'].items()},
                   'fdm': rec.get('member_fdm'), 'obs_fdm': rec.get('obs_fdm')},
        'g0b': {'Dbar': rec['g0b_Dbar'], 'short': rec['g0b_short']},
        'derived': {
            f: {'band_width': rec['band'][f][1] - rec['band'][f][0],
                'band_width_over_sigma_b': (rec['band'][f][1] - rec['band'][f][0]) / rec['sigma']['sigma_b'][f],
                'band_width_over_sigma_sys': (rec['band'][f][1] - rec['band'][f][0]) / rec['prx1_sigma_sys_b'][f],
                'half_width_over_sigma_sys': 0.5 * (rec['band'][f][1] - rec['band'][f][0])
                / rec['prx1_sigma_sys_b'][f],
                'sigma_b_needed_any_label': rec['prx1_sigma_b']['any'][f],
                'sigma_b_needed_if_truth_newton_or_anchor': rec['prx1_sigma_b']['truth'][f]}
            for f in C.FOOTINGS},
        'sources': rec['sources'],
        'termination_line': ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
                             'adopts nothing; changes no gate word.'),
    }
    OUT.write_text(json.dumps(res, indent=1) + '\n')
    return 0 if n_pass == len(checks) else 1


if __name__ == '__main__':
    sys.exit(main())
