#!/usr/bin/env python3
"""QW6_GATE_SCOPE · build Overlap.lean and Leverage.lean from source into an empty folder
OUTSIDE the repository, with the record's own lake build folder off the search path.

Copies only the two files plus astra_63_push/Supply.lean (Overlap.lean's only record import),
compiles one Lean process at a time, and prints the #print axioms report. Exit 0 only if every
file compiles and no theorem carries an axiom outside [propext, Classical.choice, Quot.sound].

usage: python3 -B scripts/qw6gs_lean.py <empty-or-missing folder outside the repo>
Information only; adopts nothing; changes no gate word.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import qw6gs_common as C

LEANROOT = C.REPO / 'fable_independent_2026' / 'lean_2026'
FILES = [C.ASTRA / 'Supply.lean', C.ASTRA / 'gravity' / 'Overlap.lean',
         C.ASTRA / 'gravity' / 'Leverage.lean']
ALLOWED = {'propext', 'Classical.choice', 'Quot.sound'}


def main(out):
    out = Path(out).resolve()
    t0 = time.time()
    lines = []
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    for f in FILES:
        shutil.copy2(f, out / f.name)
        lines.append(f'copied {f.relative_to(C.REPO)} -> <out>/{f.name}')
    env = dict(os.environ)
    base = subprocess.run(['lake', 'env', 'printenv', 'LEAN_PATH'], cwd=LEANROOT,
                          capture_output=True, text=True).stdout.strip()
    base = ':'.join(p for p in base.split(':') if not p.startswith(str(LEANROOT / '.lake/build')))
    leanb = subprocess.run(['lake', 'env', 'which', 'lean'], cwd=LEANROOT,
                           capture_output=True, text=True).stdout.strip()
    env['LEAN_PATH'] = str(out) + ':' + base
    ver = subprocess.run([leanb, '--version'], capture_output=True, text=True).stdout.strip()
    mrev = [p.get('rev') for p in json.load(open(LEANROOT / 'lake-manifest.json'))['packages']
            if p.get('name') == 'mathlib']
    lines.append(f'# lean: {ver}')
    lines.append(f'# Mathlib revision (lake-manifest.json): {mrev[0] if mrev else "not found"}')
    lines.append('# LEAN_PATH = <out>:<Mathlib and dependencies>; the record lake build folder is NOT on the path')

    ok = True
    axioms = {}
    for f in ['Supply.lean', 'Overlap.lean', 'Leverage.lean']:
        dst = out / (f[:-5] + '.olean')
        r = subprocess.run(['nice', '-n', '10', leanb, '-o', str(dst), str(out / f)],
                           cwd=out, env=env, capture_output=True, text=True)
        lines.append(f'\n== {f} exit {r.returncode}')
        if r.stdout.strip():
            lines.append(r.stdout.strip())
        if r.stderr.strip():
            lines.append(r.stderr.strip())
        if r.returncode != 0:
            ok = False
        for m in re.finditer(r"'([A-Za-z0-9_.]+)' depends on axioms: \[([^\]]*)\]", r.stdout):
            axioms[m.group(1)] = [a.strip() for a in m.group(2).split(',') if a.strip()]
    for name, ax in axioms.items():
        bad = [a for a in ax if a not in ALLOWED]
        if bad:
            ok = False
            lines.append(f'NONSTANDARD {name}: {bad}')
    lines.append(f'\n{len(axioms)} axioms reports; all standard: {ok}')
    lines.append(f'wall {time.time() - t0:.1f} s')
    lines.append('QW6GS LEAN BUILD OK' if ok else 'QW6GS LEAN BUILD FAILED')
    text = '\n'.join(lines)
    print(text)
    (C.LANE / 'QW6GS_LEAN.out').write_text(text + '\n' + C.TERM + '\n')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else '/tmp/qw6gs_lean_build'))
