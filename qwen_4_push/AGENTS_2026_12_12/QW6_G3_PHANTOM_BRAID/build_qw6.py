#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW6_G3_PHANTOM_BRAID Lean build.

usage: python3 build_qw6.py <empty folder outside the repository>

Compiles the lane module QW6PhantomBraid.lean (Mathlib from the record's lake project, its own
build folder used read-only), audits the axioms of every QWB theorem, then compiles the four twins
(each must FAIL) and the two controls (each must PASS). Writes qwb_build.out, qwb_axioms.out,
qwb_twins.out into the lane folder and exits 0 with QW6_G3_PHANTOM_BRAID BUILD OK only if every
condition holds. Same toolchain and Mathlib revision as QW6_PHANTOM_HEALTH
(Lean 4.34.0-rc2 / Mathlib 85e3a25e006c35636f0e53b0e9296caca2685bc0). No network.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import glob
import hashlib
import json
import os
import re
import subprocess
import sys
import time

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
if OUT is None or (os.path.exists(OUT) and os.listdir(OUT)):
    raise SystemExit('need an empty output folder outside the repository')
os.makedirs(OUT, exist_ok=True)


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


env = dict(os.environ, LEAN_NUM_THREADS='2')
base = subprocess.run(['lake', 'env', 'printenv', 'LEAN_PATH'], cwd=LEANROOT,
                      capture_output=True, text=True).stdout.strip()
leanb = subprocess.run(['lake', 'env', 'which', 'lean'], cwd=LEANROOT,
                       capture_output=True, text=True).stdout.strip()
env['LEAN_PATH'] = OUT + ':' + base
ver = subprocess.run([leanb, '--version'], capture_output=True, text=True).stdout.strip()
mrev = [p.get('rev') for p in json.load(open(os.path.join(LEANROOT, 'lake-manifest.json')))['packages']
        if p.get('name') == 'mathlib']

log = ["# QW6_G3_PHANTOM_BRAID Lean build. qwen_4_push wave 2026-12-12. Information only: adopts nothing; changes no gate word.",
       '# toolchain: ' + ver,
       '# Mathlib revision: ' + (mrev[0] if mrev else 'not found'),
       '# LEAN_PATH = <out>:<Mathlib and dependencies>; one lean process at a time; LEAN_NUM_THREADS=2',
       '# format: <file> exit <code> <sec> errors <n> sorry <n>']
ok = True


def compile_file(path, expected_fail=False, tag=''):
    dst = os.path.join(OUT, os.path.basename(path)[:-5] + '.olean')
    t0 = time.time()
    r = subprocess.run(['nice', '-n', '10', leanb, '-o', dst, path], env=env,
                       capture_output=True, text=True)
    txt = r.stdout + r.stderr
    ne = len(re.findall(r': error', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    sec = time.time() - t0
    log.append('%s exit %d %.1fs errors %d sorry %d' % (san(path), r.returncode, sec, ne, ns))
    print(log[-1], flush=True)
    if expected_fail:
        return r.returncode != 0
    return r.returncode == 0 and ns == 0


main = os.path.join(LANE, 'QW6PhantomBraid.lean')
if not compile_file(main):
    ok = False

# axioms
if ok:
    ax = os.path.join(OUT, 'QWB_Axioms.lean')
    body = 'import Lean\nimport QW6PhantomBraid\nopen QWB\n' + \
        '#print axioms cT2_eq_GT_div_FT\n#print axioms cT2_eq_one\n#print axioms cT2_const_G4\n' + \
        '#print axioms cT2_ne_one_of_neq\n#print axioms marginal_zero_growth\n#print axioms canonical_cs2_one\n'
    open(ax, 'w').write(body)
    r = subprocess.run(['nice', '-n', '10', leanb, ax], env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(LANE, 'qwb_axioms.out'), 'w').write(txt)
    lines = [l for l in txt.splitlines() if 'axioms' in l or 'depends on' in l]
    bad = [l for l in lines if 'propext' not in l or 'sorryAx' in l]
    log.append('# axiom audit: %d theorem lines; non-standard: %d' % (len(lines), len(bad)))
    if bad:
        ok = False
    print(log[-1])

tl = ["# twin / control compilation (twins must FAIL, controls must PASS)"]
twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean')))
for p in twins:
    good = compile_file(p, expected_fail=True)
    tl.append('%s expected-FAIL -> %s' % (os.path.basename(p), 'OK' if good else 'TWIN PASSED'))
    if not good:
        ok = False
for p in ctrls:
    good = compile_file(p, expected_fail=False)
    tl.append('%s expected-PASS -> %s' % (os.path.basename(p), 'OK' if good else 'CONTROL FAILED'))
    if not good:
        ok = False
open(os.path.join(LANE, 'qwb_twins.out'), 'w').write("\n".join(tl) + "\n" + TERM + "\n")
log.extend(tl)
log.append(TERM)
open(os.path.join(LANE, 'qwb_build.out'), 'w').write("\n".join(log) + "\n")
print('QW6_G3_PHANTOM_BRAID BUILD OK' if ok else 'QW6_G3_PHANTOM_BRAID BUILD FAIL')
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
