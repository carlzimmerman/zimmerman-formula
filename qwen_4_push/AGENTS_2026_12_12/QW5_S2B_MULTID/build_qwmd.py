#!/usr/bin/env python3
"""QW5_S2B_MULTID run of record. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

usage: python3 build_qwmd.py <empty folder outside the repository>

Compiles, from source and one Lean process at a time, the import closure of the lane's
QWMD*.lean modules (every record module they reach: QW5S2B_Phi of QW5_S2B_BUILD and
S2b/FormB.lean of the record), then the lane modules, then the axiom report over every theorem
under the namespace QW5.S2bMulti, then the twins (each must fail) and the controls (each must
compile). The record's own lake build folder is taken OFF the search path. Writes
qwmd_build.out, qwmd_axioms.out, qwmd_statements.out, qwmd_twins.out, qwmd_anchors.out into the
lane folder. Exit 0 and the line QW5_S2B_MULTID BUILD OK only if everything holds. Peak child
resident memory in the build out.
"""
import os, re, subprocess, sys, hashlib, time, glob, json, resource

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
SPINE4 = os.path.join(REPO, 'closure_2026_12_11', 'SPINE4_lean_foundations')
BUILD = os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_S2B_BUILD')
if len(sys.argv) < 2:
    raise SystemExit('usage: python3 build_qwmd.py <empty folder outside the repository>')
OUT = os.path.abspath(sys.argv[1])


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


# ---- module index: record tree (dotted names), then flat record folders ----
index = {}
for dp, dn, fn in os.walk(LEANROOT):
    dn[:] = [d for d in dn if d not in ('.lake', 'build')]
    for f in fn:
        if f.endswith('.lean'):
            rel = os.path.relpath(os.path.join(dp, f), LEANROOT)[:-5]
            index.setdefault(rel.replace(os.sep, '.'), (os.path.join(dp, f), LEANROOT))
flat_dirs = [LANE, BUILD] + sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*'))) + \
    sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_10', '*')))
ambiguous = {}
for d in flat_dirs:
    for p in sorted(glob.glob(os.path.join(d, '*.lean'))):
        name = os.path.basename(p)[:-5]
        if name in index:
            if index[name][0] != p and hashlib.sha256(open(p, 'rb').read()).digest() != \
                    hashlib.sha256(open(index[name][0], 'rb').read()).digest():
                ambiguous.setdefault(name, [index[name][0]]).append(p)
            continue
        index[name] = (p, d)
index['S2b.FormB'] = (os.path.join(SPINE4, 'S2b', 'FormB.lean'), SPINE4)

imp_re = re.compile(r'^\s*(?:public\s+)?import\s+([A-Za-z0-9_.\']+)', re.M)


def imports(path):
    return imp_re.findall(open(path, encoding='utf-8').read())


lane_mods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, 'QWMD*.lean')))
order, seen, used_amb = [], set(), set()


def visit(m, stack=()):
    if m in seen or m not in index:
        return
    if m in stack:
        raise SystemExit('import cycle at ' + m)
    for i in imports(index[m][0]):
        visit(i, stack + (m,))
    seen.add(m)
    order.append(m)
    if m in ambiguous:
        used_amb.add(m)


for m in lane_mods:
    visit(m)
record = [m for m in order if m not in lane_mods]
lane_mods = [m for m in order if m in lane_mods]   # import order

if os.path.exists(OUT) and os.listdir(OUT):
    raise SystemExit('output folder must be empty')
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


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


anchors_pre = {m: sha(index[m][0]) for m in record}

TERMLINE = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n'
            'pooled; adopts nothing; changes no gate word.\n')
log = ["# QW5_S2B_MULTID. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.",
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start',
       '# record modules in the import closure: %d; lane modules: %d' % (len(record), len(lane_mods)),
       '# names with two different sources among those used: ' + (', '.join(sorted(used_amb)) or 'none'),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path>']
ok = True


def compile_mod(m, path, root, dst=None):
    dst = dst or os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    t0 = time.time()
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', root, '-o', dst, path],
                       env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(OUT, m + '.log'), 'w').write(txt)
    return r.returncode, time.time() - t0, txt


for sec, mods in (('## record modules (from source)', record), ('## lane modules', lane_mods)):
    log.append(sec)
    for m in mods:
        path, root = index[m]
        rc, dt, txt = compile_mod(m, path, root)
        ne = len(re.findall(r': error', txt))
        ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
        nw = len(re.findall(r': warning', txt))
        log.append('%s exit %d %ds errors %d sorry-warnings %d warnings %d source %s'
                   % (m, rc, dt, ne, ns, nw, san(path)))
        print(log[-1], flush=True)
        if rc != 0 or (m in lane_mods and ns):
            ok = False
        if rc != 0:
            break
    if not ok:
        break

# ---- axiom report over the namespace, plus the printed signatures ----
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'QWMD_AxAll.lean')
    open(ax, 'w').write('import Lean\n' + ''.join('import %s\n' % m for m in lane_mods) + r'''
#check QW5.S2bMulti.MidpointGap
#check QW5.S2bMulti.StrictConvexQ
#check QW5.S2bMulti.WLSC
#check QW5.S2bMulti.PoincareTest
#check QW5.S2bMulti.ExistsUniqueMin
#check QW5.S2bMulti.WeakSeqCompact
#check QW5.S2bMulti.HasWeakDeriv
#check QW5.S2bMulti.GradInj
#check QW5.S2bMulti.midpointGap
#check QW5.S2bMulti.strictConvexQ_of_gradInj
#check QW5.S2bMulti.wlsc
#check QW5.S2bMulti.weakSeqCompact
#check QW5.S2bMulti.existsUniqueMin_of_weakSeqCompact
#check QW5.S2bMulti.existsUniqueMin_of_poincare
#check QW5.S2bMulti.poincareTest_interval
#check QW5.S2bMulti.poincareTest_of_three_le
#check QW5.S2bMulti.poincareTest_of_finrank_two
#check QW5.S2bMulti.exists_poincareTest_of_bounded
#check QW5.S2bMulti.existsUniqueMin_of_bounded
#check QW5.S2bMulti.existsUniqueMin_ball
#check QW5.S2bMulti.existsUniqueMin_closedBall
#check QW5.S2bMulti.existsUniqueMin_cube
#check QW5.S2bMulti.gradInj_interval
#check QW5.S2bMulti.strictConvexQ_interval
#check QW5.S2bMulti.existsUniqueMin_interval
#check QW5.S2bMulti.existsUniqueMin_witness_interval
#check QW5.S2bMulti.separableSpace_H
#check QW5.S2bMulti.norm_sq_decomp
#check QW5.S2bMulti.emb_norm
#print axioms QW5.S2bMulti.existsUniqueMin_interval
#print axioms QW5.S2bMulti.weakSeqCompact
#print axioms QW5.S2bMulti.poincareTest_interval
#print axioms QW5.S2bMulti.existsUniqueMin_of_bounded
#print axioms QW5.S2bMulti.existsUniqueMin_ball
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
#audit_axioms QW5.S2bMulti
''' )
    rc, dt, txt = compile_mod('QWMD_AxAll', ax, OUT)
    ax_lines = [l for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in ax_lines]
    summ = [l for l in ax_lines if l.startswith('AUDIT')]
    log.append('QWMD_AxAll exit %d; %s' % (rc, '; '.join(summ) if summ else 'no summary'))
    if rc != 0 or not summ or any(not s.endswith('non-standard 0') for s in summ) or 'sorryAx' in txt:
        ok = False
    open(os.path.join(LANE, 'qwmd_axioms.out'), 'w').write(
        log[0] + '\n# every theorem under the lane namespace QW5.S2bMulti, by a Lean command that\n'
        '# walks the environment and collects the axioms of each theorem\n' +
        '\n'.join(ax_lines) + '\n' + TERMLINE)
    raw = txt.splitlines()
    stm = []
    keep = False
    for l in raw:
        if l.startswith('QW5.S2bMulti.') and '[propext' not in l:
            stm.append(l)
            keep = True
        elif keep and l.startswith('  ') and '[propext' not in l:
            stm.append(l)
        else:
            keep = False
    open(os.path.join(LANE, 'qwmd_statements.out'), 'w').write(
        log[0] + '\n# the printed types of the frozen statements as this lane states them\n' +
        '\n'.join(stm) + '\n' + TERMLINE)

# ---- source scan ----
bad = 0
for m in lane_mods:
    for ln in open(index[m][0], encoding='utf-8'):
        code = ln.split('--')[0]
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code):
            bad += 1
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d' % bad)
if bad:
    ok = False

# ---- twins ----
tw = [log[0], '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file (not an import error).']
nt = 0
twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p],
                           env=env, capture_output=True, text=True)
        txt = r.stdout + r.stderr
        errs = [l for l in txt.splitlines() if ': error' in l]
        own = [l for l in errs if name in l and 'unknown module' not in l and 'object file' not in l]
        good = r.returncode != 0 and bool(own) and not any(
            'object file' in l or 'unknown module prefix' in l for l in errs)
        nt += good
        tw.append('twin %s exit %d -> %s :: %s' % (name, r.returncode,
                  'FAILS AS REQUIRED' if good else 'DOES NOT FAIL AS REQUIRED',
                  san(own[0])[:200] if own else 'no error in the twin file'))
    tw.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean')))
    nc = 0
    tw.append('# Each control (the twin with its mutation undone) must COMPILE: exit 0 and no error.')
    for p in ctrls:
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p],
                           env=env, capture_output=True, text=True)
        good = r.returncode == 0 and ': error' not in (r.stdout + r.stderr)
        nc += good
        tw.append('control %s exit %d -> %s' % (os.path.basename(p)[:-5], r.returncode,
                  'COMPILES AS REQUIRED' if good else 'DOES NOT COMPILE'))
    tw.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    log.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    if nc != len(ctrls) or len(ctrls) != len(twins):
        ok = False
    open(os.path.join(LANE, 'qwmd_twins.out'), 'w').write('\n'.join(tw) + '\n' + TERMLINE)
    log.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    if nt != len(twins) or not twins:
        ok = False

# ---- anchors ----
anchors_post = {m: sha(index[m][0]) for m in record}
same = anchors_pre == anchors_post
open(os.path.join(LANE, 'qwmd_anchors.out'), 'w').write(
    log[0] + '\n# SHA-256 of every imported source in the closure, before = after: %s\n' % same +
    ''.join('%s  %s\n' % (anchors_pre[m], san(index[m][0])) for m in record) + TERMLINE)
log.append('# anchors: %d imported sources, %s' % (len(record), 'unchanged' if same else 'CHANGED'))
if not same:
    ok = False

peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
peak_mib = peak / (1024.0 * 1024.0) if sys.platform == 'darwin' else peak / 1024.0
log.append('# peak child resident memory: %.1f MiB' % peak_mib)
log.append('QW5_S2B_MULTID BUILD OK' if ok else 'QW5_S2B_MULTID BUILD FAILED')
open(os.path.join(LANE, 'qwmd_build.out'), 'w').write('\n'.join(log) + '\n' + TERMLINE)
print(log[-1])
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
