#!/usr/bin/env python3
"""QW5_S18_PHI run of record. qwen_4_push wave 2026-12-12.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

usage: python3 build_s18_phi.py <empty folder outside the repository> [--dry|--only-deps]

Compiles, from source and one Lean process at a time, the import closure of the lane's Lean module
(every record module it reaches, plus the two read-only wave-4 lane modules it imports, with the record's
own lake build folder OFF the search path), then the lane module, then the axiom report over every theorem
under QW5.S18Phi and (for the rerun of the S18 lane) over QW4S18, then the twins (each must fail to
compile) and their controls (each must compile). Writes qw5_s18_phi_build.out, qw5_s18_phi_axioms.out,
qw5_s18_phi_twins.out, qw5_s18_phi_anchors.out into the lane folder. Exit 0 and the line
QW5_S18_PHI BUILD OK only if everything holds."""
import os, re, subprocess, sys, hashlib, time, glob, json

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
QW4LANE = os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_11', 'QW4_S18_INTEGRATED')
OUT = os.path.abspath(sys.argv[1]); DRY = '--dry' in sys.argv; ONLYDEPS = '--only-deps' in sys.argv

def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')

# ---- module index: record tree (dotted names), then lane folders (names from their own root) ----
index = {}
def add_root(d):
    for dp, dn, fn in os.walk(d):
        dn[:] = [x for x in dn if x not in ('.lake', 'build')]
        for f in fn:
            if f.endswith('.lean'):
                rel = os.path.relpath(os.path.join(dp, f), d)[:-5]
                name = rel.replace(os.sep, '.')
                if name not in index:
                    index[name] = (os.path.join(dp, f), d)
add_root(LEANROOT)
flat = [LANE, QW4LANE] + sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*'))) \
    + sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*', 'gravcert_src'))) \
    + sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_10', '*')))
for d in flat:
    if os.path.isdir(d):
        add_root(d)

imp_re = re.compile(r'^\s*(?:public\s+)?import\s+([A-Za-z0-9_.\']+)', re.M)
def imports(path):
    return imp_re.findall(open(path, encoding='utf-8').read())

lane_mods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, 'QW5S18PHI*.lean')))
seeds = lane_mods if lane_mods else ['QW4S18_MatterPG', 'FEQ1_Defs', 'BHS1.Stationary']
order, seen = [], set()
missing = []
def visit(m, stack=()):
    if m in seen: return
    if m not in index:
        missing.append(m); return
    if m in stack: raise SystemExit('import cycle at ' + m)
    for i in imports(index[m][0]): visit(i, stack + (m,))
    seen.add(m); order.append(m)
for m in seeds: visit(m)
record = [m for m in order if m not in lane_mods]
lane_order = [m for m in order if m in lane_mods]

if DRY:
    print('missing (non-library):', [m for m in missing if not m.startswith(('Mathlib', 'Init', 'Lean', 'Std', 'Batteries', 'ProofWidgets', 'Aesop', 'Qq', 'Plausible', 'ImportGraph', 'LeanSearchClient', 'Batteries'))])
    print('record modules:', len(record), 'lane modules:', len(lane_order))
    print(' '.join(record)); sys.exit(0)

missing = [m for m in missing if not m.startswith(('Mathlib', 'Init', 'Lean', 'Std', 'Batteries', 'ProofWidgets', 'Aesop', 'Qq', 'Plausible', 'ImportGraph', 'LeanSearchClient'))]
if missing: raise SystemExit('unresolved imports: ' + ' '.join(missing))
if os.path.exists(OUT) and os.listdir(OUT): raise SystemExit('output folder must be empty')
os.makedirs(OUT, exist_ok=True)
env = dict(os.environ, LEAN_NUM_THREADS='2')
base = subprocess.run(['lake', 'env', 'printenv', 'LEAN_PATH'], cwd=LEANROOT, capture_output=True, text=True).stdout.strip()
base = ':'.join(p for p in base.split(':') if not p.startswith(LEANROOT + '/.lake/build'))
leanb = subprocess.run(['lake', 'env', 'which', 'lean'], cwd=LEANROOT, capture_output=True, text=True).stdout.strip()
env['LEAN_PATH'] = OUT + ':' + base
ver = subprocess.run([leanb, '--version'], capture_output=True, text=True).stdout.strip()
mrev = [p.get('rev') for p in json.load(open(os.path.join(LEANROOT, 'lake-manifest.json')))['packages'] if p.get('name') == 'mathlib']

def sha(p): return hashlib.sha256(open(p, 'rb').read()).hexdigest()
anchors_pre = {m: sha(index[m][0]) for m in record}
qw4 = [m for m in record if m in ('QW4S18_Integrated', 'QW4S18_MatterPG')]

log = ["# QW5_S18_PHI. qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.",
       '# toolchain: ' + ver, '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start',
       '# record modules in the import closure: %d; read-only wave-4 lane modules among them: %d; lane modules: %d'
       % (len(record), len(qw4), len(lane_order)),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> peakRSS <GB> source <path>']
ok = True
peak = 0

def compile_mod_timed(m, path, root):
    dst = os.path.join(OUT, m.replace('.', os.sep) + '.olean'); os.makedirs(os.path.dirname(dst), exist_ok=True)
    t0 = time.time()
    r = subprocess.run(['/usr/bin/time', '-l', 'nice', '-n', '10', leanb, '-R', root, '-o', dst, path],
                       env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(OUT, m + '.log'), 'w').write(txt)
    mm = re.findall(r'(\d+)\s+maximum resident set size', txt)
    mem = int(mm[0]) if mm else 0
    return r.returncode, time.time() - t0, txt, mem

wall = 0.0
for sec, mods in (('## record modules (from source)', record), ('## lane modules', lane_order)):
    if ONLYDEPS and sec.startswith('## lane'): break
    log.append(sec)
    for m in mods:
        path, root = index[m]
        rc, dt, txt, mem = compile_mod_timed(m, path, root)
        wall += dt
        ne = len(re.findall(r': error', txt)); ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
        peak = max(peak, mem)
        log.append('%s exit %d %ds errors %d sorry-warnings %d peakRSS %.1fGB source %s'
                   % (m, rc, dt, ne, ns, mem / 1e9, san(path)))
        print(log[-1], flush=True)
        if rc != 0 or (m in lane_order and ns): ok = False
        if rc != 0: break
    if not ok: break

if ONLYDEPS:
    open(os.path.join(OUT, 'deps.done'), 'w').write('ok\n')
    open(os.path.join(LANE, '_scratch', 'deps_build.out'), 'w').write('\n'.join(log) + '\n')
    print('dependency build done, ok=%s peak=%.1fGB wall=%.0fs' % (ok, peak / 1e9, wall)); sys.exit(0 if ok else 1)

# ---- axiom report over both namespaces ----
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'QW5S18PHI_AxAll.lean')
    open(ax, 'w').write('import Lean\n' + ''.join('import %s\n' % m for m in lane_order) + r'''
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
#audit_axioms QW5.S18Phi
#audit_axioms QW4S18
''')
    rc, dt, txt, _ = compile_mod_timed('QW5S18PHI_AxAll', ax, OUT)
    ax_lines = [l for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in ax_lines]
    summ = [l for l in ax_lines if l.startswith('AUDIT')]
    log.append('QW5S18PHI_AxAll exit %d; %s' % (rc, '; '.join(summ) if summ else 'no summary'))
    if rc != 0 or len(summ) != 2 or any('non-standard 0' not in s for s in summ) or 'sorryAx' in txt: ok = False
    open(os.path.join(LANE, 'qw5_s18_phi_axioms.out'), 'w').write(
        log[0] + '\n# every theorem under the namespaces QW5.S18Phi and QW4S18, by a Lean command that walks the environment\n'
        + '\n'.join(ax_lines) + '\n')

# ---- source scan ----
bad = 0
for m in lane_order:
    for ln in open(index[m][0], encoding='utf-8'):
        code = ln.split('--')[0]
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code): bad += 1
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d' % bad)
if bad: ok = False

# ---- twins and their controls ----
tw = [log[0], '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file (not an import error).']
nt = 0; twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env, capture_output=True, text=True)
        txt = r.stdout + r.stderr
        errs = [l for l in txt.splitlines() if ': error' in l]
        own = [l for l in errs if name in l and 'unknown module' not in l and 'object file' not in l]
        good = r.returncode != 0 and bool(own) and not any('object file' in l or 'unknown module prefix' in l for l in errs)
        nt += good
        tw.append('twin %s exit %d -> %s :: %s' % (name, r.returncode, 'FAILS AS REQUIRED' if good else 'DOES NOT FAIL AS REQUIRED', san(own[0])[:200] if own else 'no error in the twin file'))
    tw.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean'))); nc = 0
    tw.append('# Each control (the twin with its mutation undone) must COMPILE: exit 0 and no error.')
    for p in ctrls:
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env, capture_output=True, text=True)
        good = r.returncode == 0 and ': error' not in (r.stdout + r.stderr)
        nc += good
        tw.append('control %s exit %d -> %s' % (os.path.basename(p)[:-5], r.returncode, 'COMPILES AS REQUIRED' if good else 'DOES NOT COMPILE'))
    tw.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    log.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    log.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    if nc != len(ctrls) or len(ctrls) != len(twins) or nt != len(twins) or not twins: ok = False
    open(os.path.join(LANE, 'qw5_s18_phi_twins.out'), 'w').write('\n'.join(tw) + '\n')

# ---- anchors ----
anchors_post = {m: sha(index[m][0]) for m in record}
same = anchors_pre == anchors_post
open(os.path.join(LANE, 'qw5_s18_phi_anchors.out'), 'w').write(
    log[0] + '\n# SHA-256 of every source in the import closure (record modules and the two read-only wave-4 lane modules), before = after: %s\n' % same
    + ''.join('%s  %s\n' % (anchors_pre[m], san(index[m][0])) for m in record))
log.append('# anchors: %d sources (%d record + %d wave-4 lane modules), %s'
           % (len(record), len(record) - len(qw4), len(qw4), 'unchanged' if same else 'CHANGED'))
if not same: ok = False
log.append('# peak resident memory across all Lean processes: %.2f GB' % (peak / 1e9))
log.append('# total Lean wall time: %.0f s over %d modules' % (wall, len(record) + len(lane_order)))
log.append('QW5_S18_PHI BUILD OK' if ok else 'QW5_S18_PHI BUILD FAILED')
open(os.path.join(LANE, 'qw5_s18_phi_build.out'), 'w').write('\n'.join(log) + '\n')
print(log[-1]); sys.exit(0 if ok else 1)
