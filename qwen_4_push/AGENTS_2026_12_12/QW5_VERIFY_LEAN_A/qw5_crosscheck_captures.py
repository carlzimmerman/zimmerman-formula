#!/usr/bin/env python3
"""Cross-check the lane's own captured .out files against the independent audit results."""
import os, re, json, sys

S = os.path.dirname(os.path.abspath(__file__))
ORDER = ['QW4_S18_INTEGRATED', 'QW4_SYMCRIT_P', 'QW4_SLIP_LIFT', 'QW4_CHART_DENSITY',
         'QW4_WLAW_LOCAL', 'QW4_S2B_WEAK', 'QW4_S14B_DOMAIN']
AX = {'QW4_S18_INTEGRATED': 'qw4_s18_axioms.out', 'QW4_SYMCRIT_P': 'qw4_symcrit_axioms.out',
      'QW4_SLIP_LIFT': 'qw4lift_axioms.out', 'QW4_CHART_DENSITY': 'qw4cd_axioms.out',
      'QW4_WLAW_LOCAL': 'qw4wlaw_axioms.out', 'QW4_S2B_WEAK': 'qw4_s2b_axioms.out',
      'QW4_S14B_DOMAIN': 'qw4s14b_axioms.out'}


def main():
    for lane in ORDER:
        cap = os.path.join(S, 'captures', lane)
        p = os.path.join(cap, 'lane_result.json')
        if not os.path.exists(p):
            print(lane, 'no lane_result.json'); continue
        r = json.load(open(p))
        cc = {}
        ap = os.path.join(cap, AX[lane])
        if os.path.exists(ap):
            txt = open(ap).read()
            m = re.search(r'AUDIT (\S+): theorems (\d+), non-standard (\d+)', txt)
            if m:
                cc['lane_capture_audit'] = {'ns': m.group(1), 'theorems': int(m.group(2)),
                                            'nonstandard': int(m.group(3))}
                mine = r.get('checks', {}).get('theorems_audited')
                cc['capture_vs_independent_theorems'] = (cc['lane_capture_audit']['theorems'] == mine)
            cc['lane_capture_has_sorryAx'] = 'sorryAx' in txt
        tp = os.path.join(cap, {'QW4_S18_INTEGRATED': 'qw4_s18_twins.out', 'QW4_SYMCRIT_P': 'qw4_symcrit_twins.out',
                                'QW4_SLIP_LIFT': 'qw4lift_twins.out', 'QW4_CHART_DENSITY': 'qw4cd_twins.out',
                                'QW4_WLAW_LOCAL': 'qw4wlaw_twins.out', 'QW4_S2B_WEAK': 'qw4_s2b_twins.out',
                                'QW4_S14B_DOMAIN': 'qw4s14b_twins.out'}[lane])
        if os.path.exists(tp):
            txt = open(tp).read()
            m = re.search(r'twins failing as required: (\d+)/(\d+)', txt)
            n = re.search(r'controls compiling as required: (\d+)/(\d+)', txt)
            if m:
                cc['lane_capture_twins'] = [int(m.group(1)), int(m.group(2))]
            if n:
                cc['lane_capture_controls'] = [int(n.group(1)), int(n.group(2))]
        r['checks']['capture_crosscheck'] = cc
        json.dump(r, open(p, 'w'), indent=1)
        ok = all(v for k, v in cc.items() if k.startswith('capture_vs')) and not cc.get('lane_capture_has_sorryAx')
        print('%-20s capture audit %s | twins %s | controls %s | crosscheck_ok=%s'
              % (lane, cc.get('lane_capture_audit'), cc.get('lane_capture_twins'),
                 cc.get('lane_capture_controls'), ok))


if __name__ == '__main__':
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
