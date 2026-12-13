#!/usr/bin/env python3
"""QW5_CARRIER_STATIONARY S9/S10 - the Lean closed-form layer, built from source outside the repository.

usage: python3 -B scripts/qw5cs_build.py <empty folder outside the repository>

Compiles QW5CarrierStationary.lean from source into the empty folder with the record's own lake build folder
OFF LEAN_PATH (Mathlib's oleans stay on it), then:
  * axiom report over every theorem under the namespace QW5CarrierStationary (standard axioms only);
  * source scan for sorry / admit / axiom / native_decide / unsafe / implemented_by;
  * the four Lean twins (each must FAIL to compile, with the error in the twin file);
  * the four Lean controls (the same statements with the mutation undone; each must COMPILE);
  * SHA-256 anchor of the lane module before = after.
Writes QW5CS_LEAN.out, QW5CS_LEAN_AXIOMS.out and QW5CS_LEAN_TWINS.out into the lane folder.  Exit 0 and
the line QW5_CARRIER_STATIONARY LEAN BUILD OK only if everything holds.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import glob
import hashlib
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
MOD = os.path.join(LANE, 'QW5CarrierStationary.lean')
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else ''


def san(s):
    s = s.replace(REPO + os.sep, '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')
    return s


if not OUT:
    raise SystemExit('usage: python3 -B scripts/qw5cs_build.py <empty folder outside the repository>')
if os.path.commonpath([OUT, REPO]) == REPO:
    raise SystemExit('the build folder must be OUTSIDE the repository')
if os.path.exists(OUT) and os.listdir(OUT):
    raise SystemExit('the build folder must be empty')
os.makedirs(OUT, exist_ok=True)

env = dict(os.environ, LEAN_NUM_THREADS='2')
base = subprocess.run(['lake', 'env', 'printenv', 'LEAN_PATH'], cwd=LEANROOT,
                      capture_output=True, text=True).stdout.strip()
base = ':'.join(p for p in base.split(':') if not p.startswith(LEANROOT + '/.lake/build'))
leanb = subprocess.run(['lake', 'env', 'which', 'lean'], cwd=LEANROOT,
                       capture_output=True, text=True).stdout.strip()
env['LEAN_PATH'] = OUT + ':' + base
ver = subprocess.run([leanb, '--version'], capture_output=True, text=True).stdout.strip()
mrev = [p.get('rev') for p in json.load(open(os.path.join(LEANROOT, 'lake-manifest.json')))['packages']
        if p.get('name') == 'mathlib']

log = ["# QW5_CARRIER_STATIONARY S9/S10 - the Lean closed-form layer. qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.",
       '# toolchain: ' + ver, '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start; built from source']
ok = True


def run(args):
    t0 = time.time()
    r = subprocess.run(['nice', '-n', '10'] + args, env=env, capture_output=True, text=True)
    return r.returncode, time.time() - t0, r.stdout + r.stderr


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


anchor_pre = sha(MOD)
# ---- the lane module, from source
dst = os.path.join(OUT, 'QW5CarrierStationary.olean')
rc, dt, txt = run([leanb, '-R', LANE, '-o', dst, MOD])
ne = len(re.findall(r': error', txt))
ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
log.append('QW5CarrierStationary exit %d %ds errors %d sorry-warnings %d source %s'
           % (rc, dt, ne, ns, san(MOD)))
print(log[-1], flush=True)
if rc != 0 or ns:
    ok = False

# ---- source scan
bad = 0
for ln in open(MOD, encoding='utf-8'):
    code = ln.split('--')[0]
    if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code):
        bad += 1
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d' % bad)
if bad:
    ok = False

# ---- axiom report over the namespace
thms = re.findall(r'^theorem\s+([A-Za-z0-9_]+)', open(MOD, encoding='utf-8').read(), re.M)
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'QW5CS_AxAll.lean')
    with open(ax, 'w') as fh:
        fh.write('import QW5CarrierStationary\n')
        for t in thms:
            fh.write('#print axioms QW5CarrierStationary.%s\n' % t)
    rc, dt, txt = run([leanb, '-R', OUT, '-o', os.path.join(OUT, 'QW5CS_AxAll.olean'), ax])
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in txt.splitlines()
                if 'depends on axioms' in l or 'does not depend on any axioms' in l]
    got = ' '.join(ax_lines)
    missing = [t for t in thms if ('QW5CarrierStationary.' + t) not in got]
    allowed = {'propext', 'Classical.choice', 'Quot.sound'}
    nonstd = 0
    for l in ax_lines:
        m = re.search(r'depends on axioms: \[([^\]]*)\]', l)
        if m:
            axset = {x.strip() for x in m.group(1).split(',') if x.strip()}
            if not axset <= allowed:
                nonstd += 1
        elif 'does not depend on any axioms' not in l:
            nonstd += 1
    log.append('axiom audit: %d theorems, %d reported, missing %d, non-standard or sorry %d'
               % (len(thms), len(ax_lines), len(missing), nonstd))
    if rc != 0 or missing or nonstd or any('sorryAx' in l for l in ax_lines):
        ok = False
        log.append('# axiom audit FAILED: see QW5CS_LEAN_AXIOMS.out')
    with open(os.path.join(LANE, 'QW5CS_LEAN_AXIOMS.out'), 'w') as fh:
        fh.write(log[0] + '\n# every theorem under the namespace QW5CarrierStationary, by #print axioms\n')
        fh.write('\n'.join(ax_lines) + '\n')
        fh.write('# theorems reported: %d/%d; missing %d; non-standard/sorry %d\n'
                 % (len(ax_lines), len(thms), len(missing), nonstd))
        fh.write('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.\n')

# ---- Lean twins (each must FAIL) and controls (each must COMPILE)
tw = ['# QW5_CARRIER_STATIONARY S9 Lean twins/controls. Information only; adopts nothing; changes no gate word.',
      '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file (not an import error).',
      '# Each control (the same statement with the mutation undone) must COMPILE: exit 0 and no error.']
twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean')))
nt = nc = 0
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        rc, dt, txt = run([leanb, '-R', os.path.dirname(p), p])
        errs = [l for l in txt.splitlines() if ': error' in l]
        own = [l for l in errs if name in l and 'unknown module' not in l and 'object file' not in l]
        good = rc != 0 and bool(own) and not any('object file' in l or 'unknown module' in l for l in errs)
        nt += good
        tw.append('twin %s exit %d -> %s :: %s' % (name, rc, 'FAILS AS REQUIRED' if good else 'DOES NOT FAIL AS REQUIRED',
                                                   san(own[0])[:200] if own else 'no error in the twin file'))
        print(tw[-1], flush=True)
    for p in ctrls:
        name = os.path.basename(p)[:-5]
        rc, dt, txt = run([leanb, '-R', os.path.dirname(p), p])
        good = rc == 0 and ': error' not in txt
        nc += good
        tw.append('control %s exit %d -> %s' % (name, rc, 'COMPILES AS REQUIRED' if good else 'DOES NOT COMPILE'))
        if not good:
            tw.append('    ' + san(txt.strip().replace('\n', ' | '))[:300])
        print(tw[-1], flush=True)
    tw.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    tw.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    log.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    log.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    if nt != len(twins) or nc != len(ctrls) or len(twins) != 4 or len(ctrls) != 4:
        ok = False
    tw.append('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
    with open(os.path.join(LANE, 'QW5CS_LEAN_TWINS.out'), 'w') as fh:
        fh.write('\n'.join(tw) + '\n')

anchor_post = sha(MOD)
log.append('# anchor SHA-256 of QW5CarrierStationary.lean: %s before, %s after, unchanged %s'
           % (anchor_pre[:16], anchor_post[:16], anchor_pre == anchor_post))
if anchor_pre != anchor_post:
    ok = False
log.append('QW5_CARRIER_STATIONARY LEAN BUILD OK' if ok else 'QW5_CARRIER_STATIONARY LEAN BUILD FAILED')
log.append('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
with open(os.path.join(LANE, 'QW5CS_LEAN.out'), 'w') as fh:
    fh.write('\n'.join(log) + '\n')
print(log[-2])
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
