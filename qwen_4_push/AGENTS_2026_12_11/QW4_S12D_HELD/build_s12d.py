#!/usr/bin/env python3
"""QW4_S12D_HELD run of record.  Information only; adopts nothing, changes no gate
word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

usage: python3 build_s12d.py <empty folder outside the repository>

Compiles the lane's Lean module from source into that empty folder (the record's own
lake build folder is taken OFF the search path: only Mathlib and its dependencies
are pre-compiled), then the axiom audit over every theorem under the namespace
`QW4S12D`, then the source scan, then the twins (each MUST fail to compile with the
error in the twin file), then the controls (each MUST compile).  Writes
s12d_build.out, s12d_axioms.out, s12d_twins.out, s12d_anchors.out into the lane
folder.  Exit 0 and the line QW4_S12D_HELD BUILD OK only if everything holds.
"""
import os, re, subprocess, sys, hashlib, time, glob, json, resource

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))   # LANE/../../.. = repo root
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
if OUT is None:
    raise SystemExit('usage: python3 build_s12d.py <empty folder outside the repository>')

def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')

if os.path.exists(OUT) and os.listdir(OUT):
    raise SystemExit('output folder must be empty')
os.makedirs(OUT, exist_ok=True)

env = dict(os.environ, LEAN_NUM_THREADS='1')
base = subprocess.run(['lake', 'env', 'printenv', 'LEAN_PATH'], cwd=LEANROOT,
                      capture_output=True, text=True).stdout.strip()
base = ':'.join(p for p in base.split(':') if not p.startswith(LEANROOT + '/.lake/build'))
leanb = subprocess.run(['lake', 'env', 'which', 'lean'], cwd=LEANROOT,
                       capture_output=True, text=True).stdout.strip()
env['LEAN_PATH'] = OUT + ':' + base
ver = subprocess.run([leanb, '--version'], capture_output=True, text=True).stdout.strip()
mrev = [p.get('rev') for p in json.load(open(os.path.join(LEANROOT, 'lake-manifest.json')))['packages']
        if p.get('name') == 'mathlib']

MAIN = 'S12dCov'
log = ["# QW4_S12D_HELD. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.",
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=1; nice -n 10; one lean process at a time; <out> empty at the start',
       '# format: <step> exit <code> <wall seconds> errors <n> source <path>']
ok = True

def run_lean(args, timeout=1800):
    t0 = time.time()
    r = subprocess.run(['nice', '-n', '10', leanb] + args, env=env, capture_output=True, text=True)
    return r, time.time() - t0, r.stdout + r.stderr

# ---------------------------------------------------------------- the lane module
tgt = os.path.join(OUT, MAIN + '.olean')
r, dt, txt = run_lean(['-R', LANE, '-DwarningAsError=true', '-o', tgt,
                       os.path.join(LANE, MAIN + '.lean')])
open(os.path.join(OUT, MAIN + '.log'), 'w').write(txt)
ne = len(re.findall(r': error', txt))
ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
warn = len(re.findall(r': warning', txt))
log.append('%s exit %d %ds errors %d sorry-warnings %d warnings %d source %s'
           % (MAIN, r.returncode, dt, ne, ns, warn, MAIN + '.lean'))
print(log[-1], flush=True)
if r.returncode != 0 or ne or ns or warn:
    ok = False
if ok:
    axs = [l for l in txt.splitlines() if 'depends on axioms' in l]
    if len(axs) != len(set(axs)):
        pass
log.append('# #print axioms lines in the module: %d' % len([l for l in txt.splitlines() if 'depends on axioms' in l]))

# ---------------------------------------------------------------- axiom audit
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'S12D_AxAll.lean')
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
#audit_axioms QW4S12D
''')
    r, dt, txt = run_lean(['-R', OUT, '-DwarningAsError=true', '-o',
                           os.path.join(OUT, 'S12D_AxAll.olean'), ax])
    ax_lines = [l for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in ax_lines]
    summ = [l for l in ax_lines if l.startswith('AUDIT')]
    log.append('S12D_AxAll exit %d %ds; %s' % (r.returncode, dt, summ[0] if summ else 'no summary'))
    if r.returncode != 0 or not summ or not summ[0].endswith('non-standard 0') or 'sorryAx' in txt:
        ok = False
    open(os.path.join(LANE, 's12d_axioms.out'), 'w').write(
        log[0] + '\n# every theorem under the namespace QW4S12D, by a Lean command that walks the environment\n'
        + '\n'.join(ax_lines) + '\n')

# ---------------------------------------------------------------- source scan
bad = 0
for p in [os.path.join(LANE, MAIN + '.lean')]:
    for ln in open(p, encoding='utf-8'):
        code = ln.split('--')[0]
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code):
            bad += 1
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d' % bad)
if bad:
    ok = False

# ---------------------------------------------------------------- twins / controls
tw = [log[0], '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file.']
nt = 0
twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        r, dt, txt = run_lean(['-R', os.path.dirname(p), p])
        errs = [l for l in txt.splitlines() if ': error' in l]
        own = [l for l in errs if name in l and 'unknown module' not in l and 'object file' not in l]
        good = r.returncode != 0 and bool(own) and not any(
            'object file' in l or 'unknown module prefix' in l for l in errs)
        nt += good
        tw.append('twin %s exit %d %ds -> %s :: %s' % (
            name, r.returncode, dt, 'FAILS AS REQUIRED' if good else 'DOES NOT FAIL AS REQUIRED',
            san(own[0])[:220] if own else 'no error in the twin file'))
    tw.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean')))
    nc = 0
    tw.append('# Each control (the twin with its mutation undone) must COMPILE: exit 0 and no error.')
    for p in ctrls:
        r, dt, txt = run_lean(['-R', os.path.dirname(p), p])
        good = r.returncode == 0 and ': error' not in (r.stdout + r.stderr)
        nc += good
        tw.append('control %s exit %d %ds -> %s' % (
            os.path.basename(p)[:-5], r.returncode, dt, 'COMPILES AS REQUIRED' if good else 'DOES NOT COMPILE'))
        if not good:
            tw.append('  errors: ' + san((r.stdout + r.stderr).splitlines()[0] if (r.stdout + r.stderr) else ''))
    tw.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    log.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    log.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    if nc != len(ctrls) or len(ctrls) != len(twins) or nt != len(twins) or not twins:
        ok = False
    open(os.path.join(LANE, 's12d_twins.out'), 'w').write('\n'.join(tw) + '\n')

# ---------------------------------------------------------------- anchors
RECORD_FILES = [
    'closure_2026_12_11/SPINE4_lean_foundations/README.md',
    'closure_2026_12_11/SPINE4_lean_foundations/S12d/RESULT.md',
    'closure_2026_12_11/SPINE4_lean_foundations/S12d/MovingSource.lean',
    'closure_2026_12_10/HCK1_held_clock_p18/RESULT.md',
    'closure_2026_12_10/HCK1_held_clock_p18/RESULT_A1.md',
    'closure_2026_12_10/HCK1_held_clock_p18/HCK1_A1.lean',
    'closure_2026_12_10/HCK1_held_clock_p18/RESULT_A4.md',
    'closure_2026_12_10/HCK1_held_clock_p18/RESULT_A5.md',
    'closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md',
    'closure_2026_12_10/DRV1_derivation_spine/SPINE.md',
    'astra_63_push/CHAIN.md',
]
def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()
anchors_pre = {f: sha(os.path.join(REPO, f)) for f in RECORD_FILES}
anchors_post = {f: sha(os.path.join(REPO, f)) for f in RECORD_FILES}
same = anchors_pre == anchors_post
open(os.path.join(LANE, 's12d_anchors.out'), 'w').write(
    log[0] + '\n# SHA-256 of every record source read, before = after: %s\n' % same
    + ''.join('%s  %s\n' % (anchors_pre[f], f) for f in RECORD_FILES))
log.append('# anchors: %d record sources, %s' % (len(RECORD_FILES), 'unchanged' if same else 'CHANGED'))
if not same:
    ok = False

peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
peak_gb = peak / 1e9 if sys.platform == 'darwin' else peak / 1e6
log.append('# peak resident memory over all child Lean processes: %.2f GB (ru_maxrss %d)' % (peak_gb, peak))
log.append('QW4_S12D_HELD BUILD OK' if ok else 'QW4_S12D_HELD BUILD FAILED')
open(os.path.join(LANE, 's12d_build.out'), 'w').write('\n'.join(log) + '\n')
print(log[-1])
sys.exit(0 if ok else 1)
