#!/usr/bin/env python3
"""QW5_CARRIER_DYN run of record for the Lean layer.

usage: python3 build_qw5.py <empty folder outside the repository> [--dry]

Compiles, from source, the lane's QW5CarrierDyn.lean (its only imports are Mathlib,
which is pre-compiled) with a LEAN_PATH that does NOT contain the repository's own
lake build folder, then audits the axioms of every theorem under the namespace
QW5CarrierDyn with a Lean command that walks the environment, then compiles each
twin (each must FAIL) and each control (each must COMPILE).  Writes
qw5_lean.out, qw5_axioms.out, qw5_twins.out into the lane folder and prints
QW5_CARRIER_DYN BUILD OK only if everything holds.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import glob
import hashlib
import json
import os
import re
import resource
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else ''
DRY = '--dry' in sys.argv
MAIN = 'QW5CarrierDyn'


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


if DRY:
    print('lane file:', MAIN + '.lean', 'imports:', re.findall(r'^import (\S+)', open(os.path.join(LANE, MAIN + '.lean')).read(), re.M))
    sys.exit(0)

if not OUT:
    raise SystemExit('usage: build_qw5.py <empty folder outside the repository>')
if os.path.exists(OUT) and os.listdir(OUT):
    raise SystemExit('output folder must be empty')
os.makedirs(OUT, exist_ok=True)

env = dict(os.environ, LEAN_NUM_THREADS='2')
base = subprocess.run(['lake', 'env', 'printenv', 'LEAN_PATH'], cwd=LEANROOT, capture_output=True, text=True).stdout.strip()
base = ':'.join(p for p in base.split(':') if not p.startswith(LEANROOT + '/.lake/build'))
leanb = subprocess.run(['lake', 'env', 'which', 'lean'], cwd=LEANROOT, capture_output=True, text=True).stdout.strip()
env['LEAN_PATH'] = OUT + ':' + base
ver = subprocess.run([leanb, '--version'], capture_output=True, text=True).stdout.strip()
mrev = [p.get('rev') for p in json.load(open(os.path.join(LEANROOT, 'lake-manifest.json')))['packages'] if p.get('name') == 'mathlib']

log = ['# QW5_CARRIER_DYN Lean layer. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.',
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=2; one lean process at a time; <out> empty at the start',
       '# the lane file imports Mathlib only (no record module)']


def compile_mod(name, path, root):
    dst = os.path.join(OUT, name.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    t0 = time.time()
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', root, '-o', dst, path], env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(OUT, name + '.log'), 'w').write(txt)
    return r.returncode, time.time() - t0, txt


ok = True
rc, dt, txt = compile_mod(MAIN, os.path.join(LANE, MAIN + '.lean'), LANE)
ne = len(re.findall(r': error', txt))
ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
log.append('%s exit %d %.1fs errors %d sorry-warnings %d source %s' % (MAIN, rc, dt, ne, ns, MAIN + '.lean'))
print(log[-1], flush=True)
if rc != 0 or ns:
    ok = False

# ---- axiom report over the namespace ----
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'QW5CarrierDyn_AxAll.lean')
    open(ax, 'w').write('import Lean\nimport %s\n' % MAIN + r'''
open Lean Elab Command
elab "#audit_axioms " pre:ident : command => do
  let env ← getEnv
  let p := pre.getId
  let mut names : Array Name := #[]
  for (n, ci) in env.constants.toList do
    if p.isPrefixOf n && !n.isInternal then
      match ci with
      | .thmInfo _ => names := names.push n
      | _ => pure ()
  let sorted := names.qsort (fun a b => Name.lt a b)
  let mut bad : Nat := 0
  for n in sorted do
    let ax ← liftCoreM (collectAxioms n)
    let axs := (ax.qsort (fun a b => Name.lt a b)).toList
    let good := axs.all (fun a => a == ``propext || a == ``Classical.choice || a == ``Quot.sound)
    if !good then bad := bad + 1
    logInfo m!"{n} : {axs}{if good then "" else "  <-- NON-STANDARD"}"
  logInfo m!"AUDIT {p}: theorems {sorted.size}, non-standard {toString bad}"
#audit_axioms QW5CarrierDyn
''')
    rc, dt, txt = compile_mod('QW5CarrierDyn_AxAll', ax, OUT)
    ax_lines = [l for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in ax_lines]
    summ = [l for l in ax_lines if l.startswith('AUDIT')]
    log.append('QW5CarrierDyn_AxAll exit %d; %s' % (rc, summ[0] if summ else 'no summary'))
    if rc != 0 or not summ or not summ[0].endswith('non-standard 0') or 'sorryAx' in txt:
        ok = False
    open(os.path.join(LANE, 'qw5_axioms.out'), 'w').write(
        log[0] + '\n# every theorem under the namespace QW5CarrierDyn, by a Lean command that walks the environment\n'
        + '\n'.join(ax_lines) + '\nqwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.\n')

# ---- source scan ----
bad = 0
for ln in open(os.path.join(LANE, MAIN + '.lean'), encoding='utf-8'):
    code = ln.split('--')[0]
    if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code):
        bad += 1
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d' % bad)
if bad:
    ok = False

# ---- twins must fail, controls must compile ----
tw = [log[0], '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file.']
nt = 0
twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env, capture_output=True, text=True)
        txt = r.stdout + r.stderr
        errs = [l for l in txt.splitlines() if ': error' in l]
        own = [l for l in errs if name in l and 'unknown module' not in l and 'object file' not in l]
        good = r.returncode != 0 and bool(own) and not any('object file' in l or 'unknown module prefix' in l for l in errs)
        nt += good
        tw.append('twin %s exit %d -> %s :: %s' % (name, r.returncode, 'FAILS AS REQUIRED' if good else 'DOES NOT FAIL AS REQUIRED',
                                                   san(own[0])[:200] if own else 'no error in the twin file'))
    tw.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean')))
    nc = 0
    tw.append('# Each control (the twin with its mutation undone) must COMPILE: exit 0 and no error.')
    for p in ctrls:
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env, capture_output=True, text=True)
        good = r.returncode == 0 and ': error' not in (r.stdout + r.stderr)
        nc += good
        tw.append('control %s exit %d -> %s' % (os.path.basename(p)[:-5], r.returncode,
                                                'COMPILES AS REQUIRED' if good else 'DOES NOT COMPILE'))
    tw.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    log.append('# twins failing as required: %d/%d ; controls compiling: %d/%d' % (nt, len(twins), nc, len(ctrls)))
    if nc != len(ctrls) or len(ctrls) != len(twins) or nt != len(twins) or not twins:
        ok = False
    open(os.path.join(LANE, 'qw5_twins.out'), 'w').write('\n'.join(tw) + '\nqwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.\n')

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss / (1024.0 * 1024.0) if sys.platform == 'darwin' else rss / 1024.0
log.append('# driver peak RSS (maxrss incl. children): %.2f MB' % rss_mb)
log.append('QW5_CARRIER_DYN BUILD OK' if ok else 'QW5_CARRIER_DYN BUILD FAILED')
open(os.path.join(LANE, 'qw5_lean.out'), 'w').write('\n'.join(log) + '\nqwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.\n')
print(log[-1])
sys.exit(0 if ok else 1)
