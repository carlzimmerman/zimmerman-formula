#!/usr/bin/env python3
"""NVA1 run of record. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

usage: python3 build_nva1.py <empty folder outside the repository> [--dry]

Compiles, from source and one Lean process at a time, the import closure of the lane's NVA1_*.lean files (every
record module they reach), then the lane's files, then the axiom report over every theorem under the namespace NVA1,
then the twins (each must fail). The record's own lake build folder is taken OFF the search path, so nothing compiled
earlier is used except Mathlib and its dependencies. Writes nva1_build.out, nva1_axioms.out, nva1_twins.out,
nva1_anchors.out into the lane folder. Exit 0 and the line NVA1 BUILD OK only if everything holds."""
import os, re, subprocess, sys, hashlib, time, glob

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
OUT = os.path.abspath(sys.argv[1]); DRY = '--dry' in sys.argv

def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')

# ---- module index: record tree (dotted names), then lane folders (flat names) ----
index = {}
for dp, dn, fn in os.walk(LEANROOT):
    dn[:] = [d for d in dn if d not in ('.lake', 'build')]
    for f in fn:
        if f.endswith('.lean'):
            rel = os.path.relpath(os.path.join(dp, f), LEANROOT)[:-5]
            index.setdefault(rel.replace(os.sep, '.'), (os.path.join(dp, f), LEANROOT))
flat_dirs = [LANE] + sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*'))) + \
    sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*', 'gravcert_src'))) + \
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

imp_re = re.compile(r'^\s*(?:public\s+)?import\s+([A-Za-z0-9_.\']+)', re.M)
def imports(path):
    return imp_re.findall(open(path, encoding='utf-8').read())

lane_mods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, 'NVA1_*.lean')))
order, seen, used_amb = [], set(), set()
def visit(m, stack=()):
    if m in seen or m not in index: return
    if m in stack: raise SystemExit('import cycle at ' + m)
    for i in imports(index[m][0]): visit(i, stack + (m,))
    seen.add(m); order.append(m)
    if m in ambiguous: used_amb.add(m)
for m in lane_mods: visit(m)
record = [m for m in order if m not in lane_mods]
lane_mods = [m for m in order if m in lane_mods]   # import order

if DRY:
    print('record modules:', len(record), 'lane modules:', len(lane_mods))
    print(' '.join(record)); print('ambiguous names used:', sorted(used_amb)); sys.exit(0)

if os.path.exists(OUT) and os.listdir(OUT): raise SystemExit('output folder must be empty')
os.makedirs(OUT, exist_ok=True)
env = dict(os.environ, LEAN_NUM_THREADS='2')
base = subprocess.run(['lake', 'env', 'printenv', 'LEAN_PATH'], cwd=LEANROOT, capture_output=True, text=True).stdout.strip()
base = ':'.join(p for p in base.split(':') if not p.startswith(LEANROOT + '/.lake/build'))
leanb = subprocess.run(['lake', 'env', 'which', 'lean'], cwd=LEANROOT, capture_output=True, text=True).stdout.strip()
env['LEAN_PATH'] = OUT + ':' + base
ver = subprocess.run([leanb, '--version'], capture_output=True, text=True).stdout.strip()
import json
mrev = [p.get('rev') for p in json.load(open(os.path.join(LEANROOT, 'lake-manifest.json')))['packages'] if p.get('name') == 'mathlib']

def sha(p): return hashlib.sha256(open(p, 'rb').read()).hexdigest()
anchors_pre = {m: sha(index[m][0]) for m in record}

log = ["# NVA1. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.",
       '# toolchain: ' + ver, '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       '# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record\'s own lake build folder is NOT on the path',
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start',
       '# record modules in the import closure: %d; lane modules: %d' % (len(record), len(lane_mods)),
       '# names with two different sources among those used: ' + (', '.join(sorted(used_amb)) or 'none'),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path>']
ok = True
def compile_mod(m, path, root):
    dst = os.path.join(OUT, m.replace('.', os.sep) + '.olean'); os.makedirs(os.path.dirname(dst), exist_ok=True)
    t0 = time.time()
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', root, '-o', dst, path], env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(OUT, m + '.log'), 'w').write(txt)
    return r.returncode, time.time() - t0, txt
for sec, mods in (('## record modules (from source)', record), ('## lane modules', lane_mods)):
    log.append(sec)
    for m in mods:
        path, root = index[m]
        rc, dt, txt = compile_mod(m, path, root)
        ne = len(re.findall(r': error', txt)); ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
        log.append('%s exit %d %ds errors %d sorry-warnings %d source %s' % (m, rc, dt, ne, ns, san(path)))
        print(log[-1], flush=True)
        if rc != 0 or (m in lane_mods and ns): ok = False
        if rc != 0: break
    if not ok: break

# ---- axiom report over the namespace ----
# One report per lane module: two record modules (BHR1 and DRV1.BHR1) declare the same name, so the lane's modules
# cannot all be imported into one file. Each report walks the environment after importing one lane module; the lines
# are merged by theorem name.
AX_CMD = r"""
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
#audit_axioms NVA1
"""
ax_by_name = {}
if ok:
    for m in lane_mods:
        ax = os.path.join(OUT, 'AxAll_' + m + '.lean')
        open(ax, 'w').write('import Lean\nimport %s\n' % m + AX_CMD)
        rc, dt, txt = compile_mod('AxAll_' + m, ax, OUT)
        lines = [re.sub(r'^.*?: info: ', '', l) for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
        summ = [l for l in lines if l.startswith('AUDIT')]
        log.append('axiom report after importing %s: exit %d; %s' % (m, rc, summ[0] if summ else 'no summary'))
        if rc != 0 or not summ or not summ[0].endswith('non-standard 0') or 'sorryAx' in txt: ok = False
        for l in lines:
            if not l.startswith('AUDIT'): ax_by_name[l.split(' : ')[0]] = l
    nbad = sum('NON-STANDARD' in l or 'sorryAx' in l for l in ax_by_name.values())
    tot = 'AUDIT NVA1 (all lane modules, merged by name): theorems %d, non-standard %d' % (len(ax_by_name), nbad)
    log.append(tot)
    if nbad or not ax_by_name: ok = False
    open(os.path.join(LANE, 'nva1_axioms.out'), 'w').write(log[0] + '\n# every theorem under the namespace NVA1, by a Lean command that walks the environment (one report per lane module, merged by name)\n' +
        '\n'.join(ax_by_name[k] for k in sorted(ax_by_name)) + '\n' + tot + '\n')

# ---- source scan ----
bad = 0
for m in lane_mods:
    for ln in open(index[m][0], encoding='utf-8'):
        code = ln.split('--')[0]
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code): bad += 1
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d' % bad)
if bad: ok = False

# ---- twins ----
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
    open(os.path.join(LANE, 'nva1_twins.out'), 'w').write('\n'.join(tw) + '\n')
    log.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    if nt != len(twins) or not twins: ok = False

# ---- anchors ----
anchors_post = {m: sha(index[m][0]) for m in record}
same = anchors_pre == anchors_post
open(os.path.join(LANE, 'nva1_anchors.out'), 'w').write(log[0] + '\n# SHA-256 of every record source in the import closure, before = after: %s\n' % same +
    ''.join('%s  %s\n' % (anchors_pre[m], san(index[m][0])) for m in record))
log.append('# anchors: %d record sources, %s' % (len(record), 'unchanged' if same else 'CHANGED'))
if not same: ok = False
log.append('NVA1 BUILD OK' if ok else 'NVA1 BUILD FAILED')
open(os.path.join(LANE, 'nva1_build.out'), 'w').write('\n'.join(log) + '\n')
print(log[-1]); sys.exit(0 if ok else 1)
