#!/usr/bin/env python3
"""QW6_LEAN_LAGRANGE run of record for the Lean layer.

usage: python3 build_qw6lag.py <empty folder OUTSIDE the repository>

Compiles, from source, ONE LEAN PROCESS AT A TIME, nice -n 10, -DwarningAsError=true, with a
LEAN_PATH that does NOT contain the record's own lake build folder:

  1. the read-only record modules the lane imports, from their own lane folders:
     QW5Chain5Core, QW5Chain5Fields (QW5_CHAIN5), QW5ShortTimeType, QW5ShortTimeGreen,
     QW5ShortTimePicard (QW5_SHORTTIME);
  2. the lane modules QW6LagOps, QW6LagField, QW6LagInverse, QW6B4Tube;
  3. an axiom audit that walks the environment over QW6Lag, QW6B4, QW5ShortTime and QW5Chain5;
  4. a statements capture (#check of every named theorem the lane claims);
  5. the twins (each must FAIL with an error inside the twin file) and their controls (each COMPILES);
  6. anchors: SHA-256 of every record source in the import closure, before = after.

Writes qw6lag_build.out, qw6lag_axioms.out, qw6lag_statements.out, qw6lag_twins.out,
qw6lag_anchors.out into the lane folder. Prints QW6_LEAN_LAGRANGE BUILD OK only if everything holds.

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
LANE = os.path.dirname(HERE) if os.path.basename(HERE) == 'scripts' else HERE
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
A1212 = os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12')
CHAIN5 = os.path.join(A1212, 'QW5_CHAIN5')
SHORT = os.path.join(A1212, 'QW5_SHORTTIME')
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else ''
RECORD_MODS = [('QW5Chain5Core', CHAIN5), ('QW5Chain5Fields', CHAIN5),
               ('QW5ShortTimeType', SHORT), ('QW5ShortTimeGreen', SHORT),
               ('QW5ShortTimePicard', SHORT)]
LANE_MODS = ['QW6LagOps', 'QW6LagField', 'QW6LagInverse', 'QW6LagResidual', 'QW6B4Tube']
TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


if not OUT:
    raise SystemExit('usage: build_qw6lag.py <empty folder outside the repository>')
if os.path.exists(OUT) and os.listdir(OUT):
    raise SystemExit('output folder must be empty')
if OUT == REPO or OUT.startswith(REPO + os.sep):
    raise SystemExit('output folder must be OUTSIDE the repository')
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
tchain = ''
try:
    tchain = open(os.path.join(LEANROOT, 'lean-toolchain')).read().strip()
except OSError:
    pass

log = ['# QW6_LEAN_LAGRANGE Lean layer. Information only; adopts nothing; changes no gate word. '
       'kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, '
       'alt a0 = 1.1312e-10 m/s^2.',
       '# toolchain: ' + ver,
       '# lean-toolchain: ' + (tchain or 'not found'),
       '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       '# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record own lake build folder is NOT on the path',
       '# LEAN_NUM_THREADS=2; nice -n 10; -DwarningAsError=true; one lean process at a time; <out> empty at the start',
       '# record modules compiled from source, READ-ONLY: ' + ', '.join(m for m, _ in RECORD_MODS)]
ok = True


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


anchor_files = [os.path.join(root, m + '.lean') for m, root in RECORD_MODS] + \
               [os.path.join(REPO, 'astra_63_push', f) for f in ('THEORY.md', 'Bridge.lean', 'Unheld.lean')] + \
               [os.path.join(A1212, 'FINAL_CLOSURE_2026_12_12.md'),
                os.path.join(A1212, 'QW5_SHORTTIME', 'REPORT.md')]
anchors_pre = {san(p): sha(p) for p in anchor_files if os.path.exists(p)}


def compile_mod(name, path, root):
    dst = os.path.join(OUT, name.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    t0 = time.time()
    r = subprocess.run(['nice', '-n', '10', leanb, '-DwarningAsError=true', '-R', root, '-o', dst, path],
                       env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(OUT, name + '.log'), 'w').write(txt)
    return r.returncode, time.time() - t0, txt


for m, root in RECORD_MODS:
    rc, dt, txt = compile_mod(m, os.path.join(root, m + '.lean'), root)
    ne = len(re.findall(r': error', txt))
    nw = len(re.findall(r': warning', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    log.append('%s exit %d %.1fs errors %d warnings %d sorry-warnings %d source %s'
               % (m, rc, dt, ne, nw, ns, san(os.path.join(root, m + '.lean'))))
    print(log[-1], flush=True)
    if rc != 0 or nw or ns:
        ok = False

if ok:
    log.append('## lane modules')
    for m in LANE_MODS:
        rc, dt, txt = compile_mod(m, os.path.join(LANE, m + '.lean'), LANE)
        ne = len(re.findall(r': error', txt))
        nw = len(re.findall(r': warning', txt))
        ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
        log.append('%s exit %d %.1fs errors %d warnings %d sorry-warnings %d source %s'
                   % (m, rc, dt, ne, nw, ns, san(os.path.join(LANE, m + '.lean'))))
        print(log[-1], flush=True)
        if rc != 0 or nw or ns:
            ok = False

# ---- axiom report -----------------------------------------------------------------------
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'QW6Lag_AxAll.lean')
    open(ax, 'w').write('import Lean\n' + ''.join('import %s\n' % m for m in LANE_MODS) +
                        ''.join('import %s\n' % m for m, _ in RECORD_MODS) + r'''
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
#audit_axioms QW6Lag
#audit_axioms QW6B4
#audit_axioms QW5ShortTime
#audit_axioms QW5Chain5
''')
    rc, dt, txt = compile_mod('QW6Lag_AxAll', ax, OUT)
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
    summ = [l for l in ax_lines if l.startswith('AUDIT')]
    log.append('QW6Lag_AxAll exit %d %.1fs; %s' % (rc, dt, '; '.join(summ) if summ else 'no summary'))
    print(log[-1], flush=True)
    need = {'QW6Lag', 'QW6B4', 'QW5ShortTime', 'QW5Chain5'}
    have = {s.split(':')[0].replace('AUDIT ', '').strip() for s in summ}
    if (rc != 0 or not need <= have or any(not s.endswith('non-standard 0') for s in summ)
            or 'sorryAx' in txt):
        ok = False
    open(os.path.join(LANE, 'qw6lag_axioms.out'), 'w').write(
        log[0] + '\n# every theorem under QW6Lag, QW6B4 and the two record namespaces, by a Lean command '
        'that walks the environment\n' + '\n'.join(ax_lines) + '\n' + TERM + '\n')

# ---- statements capture -----------------------------------------------------------------
st_lines = []
if ok:
    st = os.path.join(OUT, 'QW6Lag_Statements.lean')
    checks = [
        '@QW6Lag.lag2_complete', '@QW6Lag.LagData.MV', '@QW6Lag.LagData.KV', '@QW6Lag.LagData.KB',
        '@QW6Lag.LagData.lagField', '@QW6Lag.LagData.lagField_pointwise',
        '@QW6Lag.LagData.abs_rhsV_le', '@QW6Lag.LagData.abs_rhsV_sub_le',
        '@QW6Lag.LagData.lagField_lipschitz', '@QW6Lag.LagData.Tstar',
        '@QW6Lag.LagData.Tstar_pos', '@QW6Lag.LagData.lag_picard_exists',
        '@QW6Lag.LagData.lag_solution_mem_ball', '@QW6Lag.LagData.rhsV_eq_true',
        '@QW6Lag.strictMonoOn_of_pos_deriv', '@QW6Lag.inverse_hasDerivAt',
        '@QW6Lag.inverse_deriv_eq', '@QW6Lag.e1_of_lagrangian', '@QW6Lag.e2_of_lagrangian',
        '@QW6Lag.e2_transport_cancels', '@QW6Lag.e4_dictionary', '@QW6Lag.e4_dictionary_back',
        '@QW6Lag.Residual', '@QW6Lag.Residual.movingFields_init_cap',
        '@QW6Lag.Residual.Q', '@QW6Lag.Residual.cap',
        '@QW6B4.tube_exists', '@QW6B4.continuousOn_Icc_of_Ioo', '@QW6B4.wlaw_continuousOn_Ioo',
        '@QW6B4.wlaw_bundle_on_Ioo', '@QW6B4.wlaw_hasDerivAt_zero',
    ]
    open(st, 'w').write(''.join('import %s\n' % m for m in LANE_MODS) +
                        ''.join('#check %s\n' % c for c in checks))
    rc, dt, txt = compile_mod('QW6Lag_Statements', st, OUT)
    keep = []
    for l in txt.splitlines():
        if not l.strip():
            continue
        if re.match(r'^\S*\.lean:\d+:\d+', l) or ' info:' in l or ' warning:' in l:
            continue
        keep.append(san(l))
    st_lines = keep
    log.append('QW6Lag_Statements exit %d %.1fs' % (rc, dt))
    print(log[-1], flush=True)
    if rc != 0:
        ok = False
    open(os.path.join(LANE, 'qw6lag_statements.out'), 'w').write(
        log[0] + '\n# the exact statements the lane claims, as the kernel prints them\n' +
        '\n'.join(st_lines) + '\n' + TERM + '\n')

# ---- source scan ------------------------------------------------------------------------
bad = 0


def strip_comments(txt):
    out = []
    i = 0
    depth = 0
    while i < len(txt):
        if txt.startswith('/-', i):
            depth += 1
            i += 2
            continue
        if depth and txt.startswith('-/', i):
            depth -= 1
            i += 2
            continue
        if not depth and txt.startswith('--', i):
            while i < len(txt) and txt[i] != '\n':
                i += 1
            continue
        if not depth:
            out.append(txt[i])
        i += 1
    return ''.join(out)


for m in LANE_MODS:
    code = strip_comments(open(os.path.join(LANE, m + '.lean'), encoding='utf-8').read())
    for ln in code.splitlines():
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', ln):
            bad += 1
            log.append('# source-scan hit in %s: %s' % (m, ln.strip()[:160]))
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d' % bad)
if bad:
    ok = False

# ---- twins must fail, controls must compile ---------------------------------------------
tw = [log[0], '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file.']
nt = 0
twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean')))
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env,
                           capture_output=True, text=True)
        txt = r.stdout + r.stderr
        errs = [l for l in txt.splitlines() if ': error' in l]
        own = [l for l in errs if name in l and 'unknown module' not in l and 'object file' not in l]
        good = r.returncode != 0 and bool(own) and not any('object file' in l or 'unknown module prefix' in l
                                                          for l in errs)
        nt += good
        tw.append('twin %s exit %d -> %s :: %s' % (name, r.returncode,
                  'FAILS AS REQUIRED' if good else 'DOES NOT FAIL AS REQUIRED',
                  san(own[0])[:240] if own else 'no error in the twin file'))
    tw.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    nc = 0
    tw.append('# Each control (the twin with its mutation undone) must COMPILE: exit 0 and no error.')
    for p in ctrls:
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env,
                           capture_output=True, text=True)
        good = r.returncode == 0 and ': error' not in (r.stdout + r.stderr)
        nc += good
        tw.append('control %s exit %d -> %s' % (os.path.basename(p)[:-5], r.returncode,
                  'COMPILES AS REQUIRED' if good else 'DOES NOT COMPILE'))
    tw.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    log.append('# twins failing as required: %d/%d ; controls compiling: %d/%d'
               % (nt, len(twins), nc, len(ctrls)))
    if nc != len(ctrls) or len(ctrls) != len(twins) or nt != len(twins) or not twins:
        ok = False
    open(os.path.join(LANE, 'qw6lag_twins.out'), 'w').write('\n'.join(tw) + '\n' + TERM + '\n')

# ---- anchors ----------------------------------------------------------------------------
anch = [log[0], '# SHA-256 of every record source in the import closure, before = after']
anch_ok = True
for p in anchor_files:
    if not os.path.exists(p):
        anch.append('%s  %s  %s' % ('MISSING', 'NOT FOUND', san(p)))
        continue
    post = sha(p)
    same = anchors_pre.get(san(p)) == post
    anch_ok = anch_ok and same
    anch.append('%s  %s  %s' % (post, 'UNCHANGED' if same else 'CHANGED', san(p)))
if not anch_ok:
    ok = False
    log.append('# record anchors CHANGED')
else:
    log.append('# record anchors unchanged (%d files)' % len(anchor_files))
open(os.path.join(LANE, 'qw6lag_anchors.out'), 'w').write('\n'.join(anch) + '\n' + TERM + '\n')

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss / (1024.0 * 1024.0) if sys.platform == 'darwin' else rss / 1024.0
rssc = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
rssc_mb = rssc / (1024.0 * 1024.0) if sys.platform == 'darwin' else rssc / 1024.0
log.append('# driver peak RSS: %.2f MB ; max child (single Lean process) peak RSS: %.2f MB'
           % (rss_mb, rssc_mb))
log.append('QW6_LEAN_LAGRANGE BUILD OK' if ok else 'QW6_LEAN_LAGRANGE BUILD FAILED')
open(os.path.join(LANE, 'qw6lag_build.out'), 'w').write('\n'.join(log) + '\n' + TERM + '\n')
print(log[-1])
sys.exit(0 if ok else 1)
