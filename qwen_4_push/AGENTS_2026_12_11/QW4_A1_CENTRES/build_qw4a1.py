#!/usr/bin/env python3
"""QW4_A1_CENTRES run of record for the lane's Lean file (addendum A1, commit 68ce4d20cb).

usage: python3 build_qw4a1.py <empty folder outside the repository>

Compiles, from source and one Lean process at a time, the import closure of QW4A1.lean (the record modules
BHS1.Covariant and BHS1.Variations) and then the lane's module, with the record's own lake build folder taken
OFF the search path (only Mathlib and its dependencies are pre-compiled). Then: the statement comparison against
QW4A1_STATEMENTS_FROZEN.txt, the axiom report over every theorem under the namespace QW4A1, a source scan, the
twins (each must FAIL) and their controls (each must COMPILE), and the SHA-256 anchors of the record sources.

Writes qw4a1_build.out, qw4a1_axioms.out, qw4a1_twins.out, qw4a1_anchors.out into the lane folder.
Exit 0 and the line QW4A1 BUILD OK only if everything holds. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os, re, subprocess, sys, hashlib, time, glob, json

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
OUT = os.path.abspath(sys.argv[1])

HEAD = ("# QW4A1 (lane QW4_A1_CENTRES). Information only; adopts nothing; changes no gate word. "
        "kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


index = {}
for dp, dn, fn in os.walk(LEANROOT):
    dn[:] = [d for d in dn if d not in ('.lake', 'build')]
    for f in fn:
        if f.endswith('.lean'):
            rel = os.path.relpath(os.path.join(dp, f), LEANROOT)[:-5]
            index.setdefault(rel.replace(os.sep, '.'), (os.path.join(dp, f), LEANROOT))

imp_re = re.compile(r'^\s*(?:public\s+)?import\s+([A-Za-z0-9_.\']+)', re.M)


def imports(path):
    return imp_re.findall(open(path, encoding='utf-8').read())


# lane folders and the recent closure folders are added to the index by flat file name (as in SLP1's pattern),
# with an ambiguity guard: two different sources for the same flat name are an error unless the bytes agree
flat_dirs = [LANE] + sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*'))) + \
    sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*', 'gravcert_src'))) + \
    sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_10', '*'))) + \
    sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_10', '*', '*')))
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

lane_mods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, 'QW4A1*.lean')))
order, seen = [], set()


def visit(m, stack=()):
    if m in seen or m not in index:
        return
    if m in stack:
        raise SystemExit('import cycle at ' + m)
    for i in imports(index[m][0]):
        visit(i, stack + (m,))
    seen.add(m)
    order.append(m)


for m in lane_mods:
    visit(m)
record = [m for m in order if m not in lane_mods]
lane_mods = [m for m in order if m in lane_mods]
used_amb = sorted(m for m in order if m in ambiguous)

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

log = [HEAD, '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start',
       '# record modules in the import closure: %d; lane modules: %d' % (len(record), len(lane_mods)),
       '# names with two different sources among those used: ' + (', '.join(used_amb) or 'none'),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path>']
ok = True
peak = {}


def compile_mod(m, path, root, timeit=False):
    dst = os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    t0 = time.time()
    if timeit:
        cmd = ['nice', '-n', '10', '/usr/bin/time', '-l', leanb, '-R', root, '-o', dst, path]
    else:
        cmd = ['nice', '-n', '10', leanb, '-R', root, '-o', dst, path]
    r = subprocess.run(cmd, env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    if timeit:
        mm = re.search(r'(\d+)\s+maximum resident set size', txt)
        if mm:
            peak[m] = int(mm.group(1)) / (1024 * 1024)
        txt = '\n'.join(l for l in txt.splitlines() if 'maximum resident' not in l)
    open(os.path.join(OUT, m + '.log'), 'w').write(txt)
    return r.returncode, time.time() - t0, txt


for sec, mods in (('## record modules (from source)', record), ('## lane modules', lane_mods)):
    log.append(sec)
    for m in mods:
        path, root = index[m]
        rc, dt, txt = compile_mod(m, path, root, timeit=(m == lane_mods[-1]))
        ne = len(re.findall(r': error', txt))
        ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
        log.append('%s exit %d %ds errors %d sorry-warnings %d source %s' % (m, rc, dt, ne, ns, san(path)))
        print(log[-1], flush=True)
        if rc != 0 or (m in lane_mods and ns):
            ok = False
        if rc != 0:
            break
    if not ok:
        break

# ---- statement comparison against the frozen file ----
frozen_txt = open(os.path.join(LANE, 'QW4A1_STATEMENTS_FROZEN.txt'), encoding='utf-8').read()
src = open(os.path.join(LANE, 'QW4A1.lean'), encoding='utf-8').read()
norm = lambda s: re.sub(r'\s+', ' ', s).strip()


def frozen_sig(tag):
    m = re.search(tag + r'\s+theorem\s+(\w+)(.*?)(?=\n\nL\d|\n\nNon-vacuity)', frozen_txt, re.S)
    return norm(m.group(1) + m.group(2)) if m else None


def lean_sig(name):
    m = re.search(r'theorem\s+' + name + r'(.*?):= by', src, re.S)
    return norm(name + m.group(1)) if m else None


cmp_rows, ncmp = [], 0
if ok:
    for tag in ['L%d' % i for i in range(1, 9)]:
        fs = frozen_sig(tag)
        name = fs.split(' ')[0] if fs else None
        ls = lean_sig(name) if name else None
        same = (fs is not None and ls is not None and norm(fs) == norm(ls))
        ncmp += bool(same)
        cmp_rows.append('statement %s %s %s' % (tag, name or '?', 'IDENTICAL' if same else 'DIFFERS'))
    log += ['## statement comparison against QW4A1_STATEMENTS_FROZEN.txt'] + cmp_rows
    if ncmp != 8:
        ok = False

# ---- axiom report over the namespace ----
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'QW4A1_AxAll.lean')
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
#audit_axioms QW4A1
''')
    rc, dt, txt = compile_mod('QW4A1_AxAll', ax, OUT)
    ax_lines = [l for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in ax_lines]
    summ = [l for l in ax_lines if l.startswith('AUDIT')]
    log.append('QW4A1_AxAll exit %d; %s' % (rc, summ[0] if summ else 'no summary'))
    if rc != 0 or not summ or not summ[0].endswith('non-standard 0') or 'sorryAx' in txt:
        ok = False
    open(os.path.join(LANE, 'qw4a1_axioms.out'), 'w').write(
        HEAD + '\n# every theorem under the namespace QW4A1, by a Lean command that walks the environment\n'
        + '\n'.join(ax_lines) + '\n')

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

# ---- twins and controls ----
tw = [HEAD, '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file (not an import error).']
nt = 0
twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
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
                  san(own[0])[:200] if own else 'no error in the twin file'))
    tw.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean')))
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
    log.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    if nc != len(ctrls) or len(ctrls) != len(twins):
        ok = False
    open(os.path.join(LANE, 'qw4a1_twins.out'), 'w').write('\n'.join(tw) + '\n')
    log.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    if nt != len(twins) or not twins:
        ok = False

# ---- anchors ----
anchors_post = {m: sha(index[m][0]) for m in record}
same = anchors_pre == anchors_post
open(os.path.join(LANE, 'qw4a1_anchors.out'), 'w').write(
    HEAD + '\n# SHA-256 of every record source in the import closure, before = after: %s\n' % same +
    ''.join('%s  %s\n' % (anchors_pre[m], san(index[m][0])) for m in record))
log.append('# anchors: %d record sources, %s' % (len(record), 'unchanged' if same else 'CHANGED'))
if not same:
    ok = False
if peak:
    for m, mb in peak.items():
        log.append('# peak child RSS (%s): %.1f MiB' % (m, mb))
log.append('QW4A1 BUILD OK' if ok else 'QW4A1 BUILD FAILED')
open(os.path.join(LANE, 'qw4a1_build.out'), 'w').write('\n'.join(log) + '\n')
print(log[-1])
sys.exit(0 if ok else 1)
