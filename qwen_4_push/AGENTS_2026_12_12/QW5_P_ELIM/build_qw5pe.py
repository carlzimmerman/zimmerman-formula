#!/usr/bin/env python3
"""QW5_P_ELIM build of record. qwen_4_push wave 2026-12-12.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

usage: python3 build_qw5pe.py <empty folder outside the repository>

Adapted from qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/qw5_build.py (itself from
closure_2026_12_11/SLP1_radial_slip/build_slp1.py) with the REPO depth of this lane
(LANE/../../.. is the repository root). Compiles the lane module from source, one Lean process
at a time, nice -n 10, -DwarningAsError=true, the record's own lake build folder OFF LEAN_PATH:

  1. the lane module QW5_P_ELIM (Mathlib only; no record module is imported),
  2. an axiom audit that walks the environment over QW5PE,
  3. the twins (each must fail to compile with an error inside the twin file) and their
     controls (each must compile),
  4. anchors: SHA-256 of every record source read, before = after.
Writes qw5pe_build.out, qw5pe_axioms.out, qw5pe_twins.out, qw5pe_anchors.out into the lane
folder. Exit 0 and the line QW5_P_ELIM BUILD OK only if everything holds.
"""
import os, re, subprocess, sys, hashlib, time, glob, json, resource

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))   # LANE/../../.. = repo root
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else ''
DRY = '--dry' in sys.argv
# record sources read (read-only; the lane imports none of them, the anchors prove it)
RECORD_SRC = [
    'qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/QW4_SphAction.lean',
    'qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/qw4_covariant_lift.py',
    'qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/QW5_Premises.lean',
    'astra_63_push/THEORY.md',
    'astra_63_push/MOVING_CRITERIA.md',
]


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


lane_mods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, 'QW5*.lean')))
if DRY:
    print('lane modules:', lane_mods)
    print('record sources:', RECORD_SRC)
    sys.exit(0)

if not OUT:
    raise SystemExit('usage: python3 build_qw5pe.py <empty folder outside the repository>')
if not os.path.isdir(OUT):
    raise SystemExit('output folder does not exist: ' + OUT)
if os.listdir(OUT):
    raise SystemExit('output folder must be empty')
if OUT == REPO or OUT.startswith(REPO + os.sep):
    raise SystemExit('output folder must be OUTSIDE the repository')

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


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


anchors_pre = {p: sha(os.path.join(REPO, p)) for p in RECORD_SRC}
TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')
log = ['# QW5_P_ELIM build. qwen_4_push wave 2026-12-12. Information only; adopts nothing; '
       'changes no gate word. kappa = 1/2, 5.41 and L* FITTED.',
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=2; nice -n 10; -DwarningAsError=true; one lean process at a time; '
       '<out> empty at the start and outside the repository',
       '# lane modules: %d; record modules imported: none' % len(lane_mods),
       '# format: <module> exit <code> <wall seconds> errors <n> warnings <n> sorry-warnings <n> source']
ok = True
peak = 0


def compile_mod(m, path, root, tag=None, timeout=1800):
    global peak
    dst = os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    t0 = time.time()
    try:
        r = subprocess.run(['nice', '-n', '10', leanb, '-DwarningAsError=true', '-R', root,
                            '-o', dst, path], env=env, capture_output=True, text=True, timeout=timeout)
        rc, txt = r.returncode, r.stdout + r.stderr
    except subprocess.TimeoutExpired:
        rc, txt = 124, 'TIMEOUT after %ds' % timeout
    dt = time.time() - t0
    peak = max(peak, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    open(os.path.join(OUT, (tag or m) + '.log'), 'w').write(txt)
    return rc, dt, txt


log.append('## lane modules (from source)')
for m in lane_mods:
    path = os.path.join(LANE, m + '.lean')
    rc, dt, txt = compile_mod(m, path, LANE)
    ne = len(re.findall(r': error', txt))
    nw = len(re.findall(r': warning', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    log.append('%s exit %d %ds errors %d warnings %d sorry-warnings %d source %s'
               % (m, rc, dt, ne, nw, ns, san(path)))
    print(log[-1], flush=True)
    if rc != 0 or nw or ns:
        ok = False

# ---- axiom report over the namespace -------------------------------------------------
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'QW5PE_AxAll.lean')
    open(ax, 'w').write('import Lean\n' + ''.join('import %s\n' % m for m in lane_mods) + r'''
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
#audit_axioms QW5PE
''')
    rc, dt, txt = compile_mod('QW5PE_AxAll', ax, OUT)
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
    summ = [l for l in ax_lines if l.startswith('AUDIT')]
    log.append('QW5PE_AxAll exit %d; %s' % (rc, '; '.join(summ) if summ else 'no summary'))
    print(log[-1], flush=True)
    if (rc != 0 or not summ or any(not s.endswith('non-standard 0') for s in summ)
            or 'sorryAx' in txt):
        ok = False
    open(os.path.join(LANE, 'qw5pe_axioms.out'), 'w').write(
        log[0] + '\n# every theorem under QW5PE, by a Lean command that walks the environment\n'
        + '\n'.join(ax_lines) + '\n' + TERM + '\n')

# ---- source scan ---------------------------------------------------------------------
bad = 0
for m in lane_mods:
    for ln in open(os.path.join(LANE, m + '.lean'), encoding='utf-8'):
        code = ln.split('--')[0]
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code):
            bad += 1
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by '
           'code lines: %d' % bad)
if bad:
    ok = False

# ---- twins ---------------------------------------------------------------------------
tw = [log[0], '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file.',
      '# Each control (the twin with its mutation undone) must COMPILE: exit 0 and no error.']
nt = 0
twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        try:
            r = subprocess.run(['nice', '-n', '10', leanb, '-DwarningAsError=true', '-R',
                                os.path.dirname(p), p], env=env, capture_output=True, text=True, timeout=1500)
            rc, txt = r.returncode, r.stdout + r.stderr
        except subprocess.TimeoutExpired:
            rc, txt = 124, 'TIMEOUT'
        peak = max(peak, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
        errs = [l for l in txt.splitlines() if ': error' in l]
        own = [l for l in errs if name in l and 'unknown module' not in l and 'object file' not in l]
        good = rc != 0 and bool(own) and not any('object file' in l or 'unknown module prefix' in l
                                                for l in errs)
        nt += good
        tw.append('twin %s exit %d -> %s :: %s' % (name, rc, 'FAILS AS REQUIRED' if good else
                  'DOES NOT FAIL AS REQUIRED', san(own[0])[:220] if own else 'no error in the twin file'))
        print(tw[-1], flush=True)
    tw.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean')))
    nc = 0
    for p in ctrls:
        name = os.path.basename(p)[:-5]
        try:
            r = subprocess.run(['nice', '-n', '10', leanb, '-DwarningAsError=true', '-R',
                                os.path.dirname(p), '-o', os.path.join(OUT, 'ctl_' + name + '.olean'), p],
                               env=env, capture_output=True, text=True, timeout=1500)
            rc, txt = r.returncode, r.stdout + r.stderr
        except subprocess.TimeoutExpired:
            rc, txt = 124, 'TIMEOUT'
        peak = max(peak, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
        good = rc == 0 and ': error' not in txt
        nc += good
        tw.append('control %s exit %d -> %s' % (name, rc, 'COMPILES AS REQUIRED' if good else 'DOES NOT COMPILE'))
        print(tw[-1], flush=True)
    tw.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    log.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    if nc != len(ctrls) or not ctrls:
        ok = False
    open(os.path.join(LANE, 'qw5pe_twins.out'), 'w').write('\n'.join(tw) + '\n' + TERM + '\n')
    log.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    if nt != len(twins) or not twins:
        ok = False

# ---- anchors -------------------------------------------------------------------------
anchors_post = {p: sha(os.path.join(REPO, p)) for p in RECORD_SRC}
an = [log[0], '# SHA-256 of every record source read, before = after (the lane imports none of them)']
for p in RECORD_SRC:
    an.append('%s  %s  %s' % (anchors_pre[p], 'unchanged' if anchors_pre[p] == anchors_post[p] else 'CHANGED', p))
    if anchors_pre[p] != anchors_post[p]:
        ok = False
open(os.path.join(LANE, 'qw5pe_anchors.out'), 'w').write('\n'.join(an) + '\n' + TERM + '\n')
log.extend([''] + an[1:])

log.append('# peak resident memory (ru_maxrss, maximum over child processes): %d bytes' % peak)
print(log[-1], flush=True)
log.append('QW5_P_ELIM BUILD OK' if ok else 'QW5_P_ELIM BUILD FAILED')
open(os.path.join(LANE, 'qw5pe_build.out'), 'w').write('\n'.join(log) + '\n' + TERM + '\n')
print(log[-1])
sys.exit(0 if ok else 1)
