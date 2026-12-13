#!/usr/bin/env python3
"""QW5_VERIFY_LEAN_A aggregate (reads ./captures/<LANE>/lane_result.json, writes ./verify_results.json)

Aggregate per-lane verification results into verify_results.json + a summary table."""
import os, json, sys, glob

S = os.path.dirname(os.path.abspath(__file__))
ORDER = ['QW4_S18_INTEGRATED', 'QW4_SYMCRIT_P', 'QW4_SLIP_LIFT', 'QW4_CHART_DENSITY',
         'QW4_WLAW_LOCAL', 'QW4_S2B_WEAK', 'QW4_S14B_DOMAIN']
TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')


def main():
    lanes = {}
    for lane in ORDER:
        p = os.path.join(S, 'captures', lane, 'lane_result.json')
        if os.path.exists(p):
            d = json.load(open(p))
            # verify_results.json is a summary; per-theorem names/sets stay in captures/<LANE>/lane_result.json
            if isinstance(d.get('audit'), dict):
                d['audit'].pop('names', None)
                d['audit'].pop('sets', None)
            lanes[lane] = d
        else:
            lanes[lane] = {'lane': lane, 'verdict': 'NOT EVALUATED', 'diff': ['no result file']}
    total_thm = sum(v.get('checks', {}).get('theorems_audited') or 0 for v in lanes.values())
    total_diff = sum(len(v.get('diff', [])) for v in lanes.values())
    diffs = {k: v['diff'] for k, v in lanes.items() if v.get('diff')}
    out = {
        'lane': 'QW5_VERIFY_LEAN_A',
        'wave': '2026-12-12',
        'protocol': 'FROZEN_CRITERIA.md',
        'toolchain': 'Lean 4.34.0-rc2 (6a10ac8c22be), Mathlib 85e3a25e006c',
        'lanes_audited': len([v for v in lanes.values() if v.get('checks')]),
        'theorems_audited_total': total_thm,
        'mismatch_count': total_diff,
        'mismatches': diffs,
        'lanes': lanes,
        'standing': 'kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.',
        'termination_line': 'qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.',
    }
    pj = os.path.join(S, 'verify_results.json')
    open(pj, 'w').write(json.dumps(out, indent=1) + '\n')
    print('lanes %d, theorems %d, mismatches %d' % (len(lanes), total_thm, total_diff))
    for k in ORDER:
        v = lanes[k]
        c = v.get('checks', {})
        print('%-20s %-14s thm %s/%s  rec %s/%s  anchors %s/%s  twins %s/%s  ctrls %s/%s'
              % (k, v.get('verdict'), c.get('theorems_audited'), v.get('claims', {}).get('theorems'),
                 c.get('record_modules_compiled'), v.get('claims', {}).get('record'),
                 c.get('anchors_recomputed'), v.get('claims', {}).get('anchors'),
                 '%s' % c.get('twins_failing'), '%s' % c.get('twins_total'),
                 '%s' % c.get('controls_compiling'), '%s' % c.get('controls_total')))
        for d in v.get('diff', []):
            print('   DIFF:', d)


if __name__ == '__main__':
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
