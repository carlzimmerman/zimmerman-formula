#!/usr/bin/env python3
"""PNC1 run of record. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

usage: python3 build_pnc1.py <target> <empty folder outside the repository> --pin <origin commit> [--dev]

  target  lane : PNC1_NonVacuity.lean, the axiom report over namespace PNC1, the twins in twins/
          spn1 : closure_2026_12_10/SPN1_derivation_spine_note_v2/SPN1v2_Cited.lean (every declaration SPN1 v2 cites)
          fcn1 : closure_2026_12_10/FCN1_full_chain_note_v2/FCN1v2_Cited.lean (every declaration FCN1 v2 cites)

Compiles, from source and one Lean process at a time, the import closure of the target (every record module it
reaches), then the target. The record's own lake build folder is taken OFF the search path, so nothing compiled
earlier is used except Mathlib and its dependencies. Before compiling, every source in the closure is compared
byte for byte with its copy in git at --pin (the Lean pin): a difference stops the run. --dev reuses the folder
(development only; a run of record starts from an empty folder). Peak resident memory of each Lean process is
measured (/usr/bin/time -l). Writes pnc1_<target>_build.out (and for lane: pnc1_axioms.out, pnc1_twins.out; for
spn1 / fcn1: <NOTE>v2_lean_axioms.out in the kit). Exit 0 and '<TARGET> BUILD OK' only if everything holds."""
import os, re, subprocess, sys, hashlib, time, glob, json

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
TARGET = sys.argv[1]; OUT = os.path.abspath(sys.argv[2]); DEV = '--dev' in sys.argv
PIN = sys.argv[sys.argv.index('--pin') + 1]
KITS = {'spn1': ('closure_2026_12_10/SPN1_derivation_spine_note_v2', 'SPN1v2'),
        'fcn1': ('closure_2026_12_10/FCN1_full_chain_note_v2', 'FCN1v2')}
HEAD = "# PNC1 build, target %s. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED." % TARGET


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

if TARGET == 'lane':
    tops = ['PNC1_NonVacuity']
elif TARGET in KITS:
    tops = [KITS[TARGET][1] + '_Cited']
else:
    raise SystemExit('unknown target')
order, seen, used_amb = [], set(), set()
def visit(m, stack=()):
    if m in seen or m not in index: return
    if m in stack: raise SystemExit('import cycle at ' + m)
    for i in imports(index[m][0]): visit(i, stack + (m,))
    seen.add(m); order.append(m)
    if m in ambiguous: used_amb.add(m)
for m in tops: visit(m)
record = [m for m in order if m not in tops]

# ---- every source in the closure equals its copy at the Lean pin ----
def at_pin(path):
    r = subprocess.run(['git', '-C', REPO, 'show', '%s:%s' % (PIN, os.path.relpath(path, REPO))], capture_output=True)
    return r.stdout if r.returncode == 0 else None
pin_diff = []
for m in record:
    b = at_pin(index[m][0])
    if b is None or b != open(index[m][0], 'rb').read(): pin_diff.append(san(index[m][0]))

if not DEV and os.path.exists(OUT) and os.listdir(OUT): raise SystemExit('output folder must be empty')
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

log = [HEAD, '# Lean pin (every record source below equals its copy at this commit): ' + PIN,
       '# toolchain: ' + ver, '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       '# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record\'s own lake build folder is NOT on the path',
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> %s at the start' % ('reused (DEVELOPMENT RUN, not of record)' if DEV else 'empty'),
       '# record modules in the import closure: %d; target modules: %d' % (len(record), len(tops)),
       '# names with two different sources among those used: ' + (', '.join(sorted(used_amb)) or 'none'),
       '# record sources that differ from the Lean pin: ' + (', '.join(pin_diff) or 'none'),
       '# format: <module> exit <code> <wall seconds> peak-RSS <GB> errors <n> sorry-warnings <n> source <path>']
ok = not pin_diff and not used_amb
peak = [0.0]

def run_lean(args):
    r = subprocess.run(['/usr/bin/time', '-l', 'nice', '-n', '10', leanb] + args, env=env, capture_output=True, text=True)
    m = re.search(r'(\d+)\s+maximum resident set size', r.stderr)
    gb = int(m.group(1)) / 1e9 if m else float('nan')
    if m: peak[0] = max(peak[0], gb)
    return r.returncode, r.stdout + r.stderr, gb

def compile_mod(m, path, root):
    dst = os.path.join(OUT, m.replace('.', os.sep) + '.olean'); os.makedirs(os.path.dirname(dst), exist_ok=True)
    stamp = dst + '.src'
    if DEV and os.path.exists(dst) and os.path.exists(stamp) and open(stamp).read() == sha(path):
        return 0, 0.0, open(os.path.join(OUT, m + '.log')).read(), 0.0
    t0 = time.time()
    rc, txt, gb = run_lean(['-R', root, '-o', dst, path])
    open(os.path.join(OUT, m + '.log'), 'w').write(txt)
    if rc == 0: open(stamp, 'w').write(sha(path))
    return rc, time.time() - t0, txt, gb

outs = {}
if ok:
    for sec, mods in (('## record modules (from source)', record), ('## target modules', tops)):
        log.append(sec)
        for m in mods:
            path, root = index[m]
            rc, dt, txt, gb = compile_mod(m, path, root)
            outs[m] = txt
            ne = len(re.findall(r': error', txt)); ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
            log.append('%s exit %d %ds peak-RSS %.2f errors %d sorry-warnings %d source %s' % (m, rc, dt, gb, ne, ns, san(path)))
            print(log[-1], flush=True)
            if rc != 0 or ns: ok = False
            if rc != 0:
                print(san(txt)[-4000:]); break
        if not ok: break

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
#audit_axioms PNC1
"""
STD = {'propext', 'Classical.choice', 'Quot.sound'}

if ok and TARGET == 'lane':
    ax = os.path.join(OUT, 'AxAll_PNC1.lean')
    open(ax, 'w').write('import Lean\nimport PNC1_NonVacuity\n' + AX_CMD)
    rc, dt, txt, gb = compile_mod('AxAll_PNC1', ax, OUT)
    lines = [re.sub(r'^.*?: info: ', '', l) for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
    summ = [l for l in lines if l.startswith('AUDIT')]
    log.append('axiom report: exit %d; %s' % (rc, summ[0] if summ else 'no summary'))
    if rc != 0 or not summ or not summ[0].endswith('non-standard 0') or 'sorryAx' in txt: ok = False
    open(os.path.join(LANE, 'pnc1_axioms.out'), 'w').write(HEAD + '\n# every theorem under the namespace PNC1\n' + '\n'.join(lines) + '\n')
    # source scan
    bad = 0
    for ln in open(index['PNC1_NonVacuity'][0], encoding='utf-8'):
        code = ln.split('--')[0]
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code): bad += 1
    log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d' % bad)
    if bad: ok = False
    # twins and controls: each twin must FAIL on its own content; each control must compile
    tw = [HEAD, '# Each twin must FAIL to compile (non-zero exit, an error inside the twin file); each control must compile.']
    nt = nc = 0
    twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*_MUTATE*.lean')))
    ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', '*_CONTROL*.lean')))
    for p in twins + ctrls:
        name = os.path.basename(p)[:-5]
        rc, txt, gb = run_lean(['-R', os.path.dirname(p), p])
        errs = [l for l in txt.splitlines() if ': error' in l]
        own = [l for l in errs if name in l and 'unknown module' not in l and 'object file' not in l]
        if p in twins:
            good = rc != 0 and bool(own) and not any('object file' in l or 'unknown module prefix' in l for l in errs)
            nt += good
            tw.append('twin %s exit %d -> %s :: %s' % (name, rc, 'FAILS AS REQUIRED' if good else 'DOES NOT FAIL AS REQUIRED', san(own[0])[:220] if own else 'no error in the twin file'))
        else:
            good = rc == 0 and not errs; nc += good
            tw.append('control %s exit %d -> %s' % (name, rc, 'COMPILES' if good else 'DOES NOT COMPILE'))
    tw.append('# twins failing as required: %d/%d; controls compiling: %d/%d' % (nt, len(twins), nc, len(ctrls)))
    open(os.path.join(LANE, 'pnc1_twins.out'), 'w').write('\n'.join(tw) + '\n')
    log.append(tw[-1])
    if nt != len(twins) or nc != len(ctrls) or not twins: ok = False

if ok and TARGET in KITS:
    kit, note = KITS[TARGET]
    txt = outs[tops[0]]
    # '#print axioms X' prints "'X' depends on axioms: [..]" or "'X' does not depend on any axioms"
    rows = []
    for mm in re.finditer(r"'([^']+)' (depends on axioms: \[([^\]]*)\]|does not depend on any axioms)", txt):
        axs = [a.strip() for a in (mm.group(3) or '').split(',') if a.strip()]
        rows.append((mm.group(1), axs))
    names = re.findall(r'^#print axioms\s+(\S+)', open(index[tops[0]][0]).read(), re.M)
    nonstd = [n for n, a in rows if not set(a) <= STD]
    log.append('# cited declarations: %d listed, %d reported, non-standard %d' % (len(names), len(rows), len(nonstd)))
    if len(rows) != len(names) or nonstd: ok = False
    open(os.path.join(REPO, kit, note + '_lean_axioms.out'), 'w').write(
        HEAD + '\n# Lean pin %s; every declaration the note cites, compiled from source into an empty folder; #print axioms\n' % PIN +
        ''.join('%s : [%s]\n' % (n, ', '.join(a)) for n, a in rows) +
        '# declarations %d, non-standard %d\n' % (len(rows), len(nonstd)))

anchors_post = {m: sha(index[m][0]) for m in record}
same = anchors_pre == anchors_post
log.append('# anchors: %d record sources, %s' % (len(record), 'unchanged' if same else 'CHANGED'))
if not same: ok = False
log.append('# peak resident memory of any Lean process: %.2f GB' % peak[0])
log.append('%s BUILD OK' % TARGET.upper() if ok else '%s BUILD FAILED' % TARGET.upper())
open(os.path.join(LANE, 'pnc1_%s_build.out' % TARGET), 'w').write('\n'.join(log) + '\n')
print(log[-1]); sys.exit(0 if ok else 1)
