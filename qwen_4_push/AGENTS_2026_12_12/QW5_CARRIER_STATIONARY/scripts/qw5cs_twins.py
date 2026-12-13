#!/usr/bin/env python3
"""QW5_CARRIER_STATIONARY S9 - the numeric twins (each must FIRE) and controls (each must PASS).

Runs every twins/*.py and twins/controls/*.py as its own process, records the exit code and the line that
states its verdict, and prints the tally.  A twin exits 0 only if the frozen check it attacks FIRED
(i.e. the twin FAILED on content, as required); a control exits 0 only if it PASSED.

Run: python3 -B scripts/qw5cs_twins.py   -> writes QW5CS_TWINS.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import glob
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
LOG = ['# QW5_CARRIER_STATIONARY S9 twins/controls. Information only; adopts nothing; changes no gate word.',
       '# each twin exits 0 only if the frozen check it attacks FIRED (the twin FAILED on content);',
       '# each control exits 0 only if it PASSED.  One process at a time.']


def run(path, kind):
    r = subprocess.run([sys.executable, '-B', path], capture_output=True, text=True)
    lines = [l for l in (r.stdout + r.stderr).splitlines() if l.strip()]
    verdict = ''
    for l in lines:
        if 'FIRES' in l or 'DOES NOT FIRE' in l or 'PASSES AS REQUIRED' in l or 'FAILS' in l:
            verdict = l.strip()
    good = (r.returncode == 0)
    tag = ('FIRES AS REQUIRED' if good else 'DID NOT FIRE') if kind == 'twin' else \
          ('PASSES AS REQUIRED' if good else 'FAILS')
    LOG.append('%-9s %-34s exit %d -> %s :: %s' % (kind, os.path.basename(path), r.returncode, tag,
                                                   verdict[:150]))
    print(LOG[-1], flush=True)
    return good


twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.py')))
ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.py')))
nt = sum(run(p, 'twin') for p in twins)
nc = sum(run(p, 'control') for p in ctrls)
LOG.append('# twins firing as required: %d/%d' % (nt, len(twins)))
LOG.append('# controls passing as required: %d/%d' % (nc, len(ctrls)))
LOG.append('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
open(os.path.join(LANE, 'QW5CS_TWINS.out'), 'w').write('\n'.join(LOG) + '\n')
ok = (nt == len(twins) and nc == len(ctrls) and len(twins) > 0 and len(ctrls) > 0)
print('TWINS %d/%d fire, CONTROLS %d/%d pass -> %s' % (nt, len(twins), nc, len(ctrls),
                                                       'S9 PASS' if ok else 'S9 FAIL'))
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
