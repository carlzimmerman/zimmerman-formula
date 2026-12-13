#!/usr/bin/env python3
"""qw5g2_twins — run the twin/control battery frozen in FROZEN_CRITERIA.md section 7.

Twins must exit 1 (they fail on content); controls must exit 0. Writes QW5G2_TWINS.out.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
CAP = LANE / 'QW5G2_TWINS.out'

TWINS = ['T1_band_widened.py', 'T2_retirement_as_pass.py', 'T3_ara7_relabel.py',
         'T4_record_point_healthy.py', 'T5_tally_total_wrong.py']
CONTROLS = ['C1_genuine_claims.py', 'C2_independent_band_parse.py', 'C3_determinism.py',
            'C4_empty_claims.py']


def run(path):
    p = subprocess.run([sys.executable, '-B', str(path)], capture_output=True, text=True)
    return p.returncode, p.stdout.strip()


def main():
    lines = ['QW5_G2_PATH — twins (must fail on content) and controls (must pass)']
    ok = True
    n_tw = 0
    n_ct = 0
    for name in TWINS:
        rc, out = run(LANE / 'twins' / name)
        good = (rc == 1)
        ok &= good
        n_tw += 1 if good else 0
        lines.append('[%s] twin %s (exit %d; must be 1)' % ('OK' if good else 'BAD', name, rc))
        lines.extend('    ' + ln for ln in out.splitlines()[-3:])
    for name in CONTROLS:
        rc, out = run(LANE / 'twins' / 'controls' / name)
        good = (rc == 0)
        ok &= good
        n_ct += 1 if good else 0
        lines.append('[%s] control %s (exit %d; must be 0)' % ('OK' if good else 'BAD', name, rc))
        lines.extend('    ' + ln for ln in out.splitlines()[-2:])
    lines.append('twins %d/%d caught; controls %d/%d pass' % (n_tw, len(TWINS), n_ct, len(CONTROLS)))
    lines.append('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
                 'adopts nothing; changes no gate word.')
    text = '\n'.join(lines) + '\n'
    CAP.write_text(text)
    print(text)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
