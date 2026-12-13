#!/usr/bin/env python3
"""QW9_S14B_FLUX run of record. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

usage: python3 build_qw9.py <empty folder outside the repository> [--reuse]

Compiles, from source and one Lean process at a time, the import closure of the lane's
QW9Flux_*.lean modules (every record module they reach, including the QW5.S14bT spine and the
QW8.S14bTr trace modules), then the lane modules, then the axiom report over every theorem
under the namespace QW9.S14bFlux, then the twins (each must fail), then the controls (each
must compile).  The record's own lake build folder is taken OFF the search path.  Writes
qw9_flux_build.out, qw9_flux_axioms.out, qw9_flux_twins.out and qw9_flux_anchors.out into the
lane folder, runs the exact known-answer checks (qw9_known_answers.py ->
qw9_known_answers.out) and QW9_S14B_FLUX_results.json from the captures.
Exit 0 and the line QW9_S14B_FLUX BUILD OK only if everything holds.  Peak child resident
memory (per module and overall) is reported.  --reuse is a development aid: it keeps existing
.olean files in <out>; the run of record is without it, into an empty folder.
"""
import os, re, subprocess, sys, hashlib, time, glob, json, resource, threading

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
SPINE4 = os.path.join(REPO, 'closure_2026_12_11', 'SPINE4_lean_foundations')
if len(sys.argv) < 2:
    raise SystemExit('usage: python3 build_qw9.py <empty folder outside the repository> [--reuse]')
OUT = os.path.abspath(sys.argv[1])
REUSE = '--reuse' in sys.argv[2:]


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


# ---- module index: the lake project tree (dotted names), then flat record folders ----
index = {}
for dp, dn, fn in os.walk(LEANROOT):
    dn[:] = [d for d in dn if d not in ('.lake', 'build')]
    for f in fn:
        if f.endswith('.lean'):
            rel = os.path.relpath(os.path.join(dp, f), LEANROOT)[:-5]
            index.setdefault(rel.replace(os.sep, '.'), (os.path.join(dp, f), LEANROOT))
flat_dirs = [LANE] + \
    [os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_S14B_TRACE'),
     os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW8_LEAN_S14B')] + \
    sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*'))) + \
    sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_10', '*'))) + \
    [os.path.join(REPO, 'deepseek_push', 'AGENTS_2026_12_10', 'SPINE3'),
     os.path.join(SPINE4, 'S14b')]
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


def external(m):
    return m.split('.')[0] in ('Mathlib', 'Lean', 'Std', 'Batteries', 'Aesop', 'Qq', 'Plausible',
                               'ProofWidgets', 'ImportGraph', 'LeanSearchClient', 'Cli')


lane_mods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, 'QW9Flux_*.lean')))
order, seen, missing = [], set(), []


def visit(m, stack=()):
    if m in seen:
        return
    if m not in index:
        if not external(m):
            missing.append(m)
        return
    if m in stack:
        raise SystemExit('import cycle at ' + m)
    for i in imports(index[m][0]):
        visit(i, stack + (m,))
    seen.add(m)
    order.append(m)


for m in lane_mods:
    visit(m)
lane_mods = [m for m in order if os.path.dirname(index[m][0]) == LANE]
record = [m for m in order if m not in lane_mods]
if missing:
    raise SystemExit('unresolved imports (not in the index): ' + ', '.join(sorted(set(missing))))

if os.path.exists(OUT) and os.listdir(OUT) and not REUSE:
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
log = ["# QW9_S14B_FLUX. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.",
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       '# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record\'s own lake build folder is NOT on the path',
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start: %s' % (not REUSE),
       '# record modules in the import closure: %d; lane modules: %d' % (len(record), len(lane_mods)),
       '# names with two different sources among those used: ' +
       (', '.join(sorted(n for n in ambiguous if n in seen)) or 'none'),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> peak-child-RSS <MiB> source <path>']
ok = True
module_rows = []


def peak_rss_mib(pid):
    """Peak resident set of a child process, polled from ps (bytes -> MiB)."""
    try:
        out = subprocess.run(['ps', '-o', 'rss=', '-p', str(pid)], capture_output=True, text=True).stdout.strip()
        return int(out) / 1024.0 if out else 0.0
    except Exception:
        return 0.0


def compile_mod(m, path, root, tag=''):
    dst = os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if REUSE and os.path.exists(dst) and os.path.getmtime(dst) > os.path.getmtime(path):
        return 0, 0.0, '', 0.0, 'reused'
    t0 = time.time()
    p = subprocess.Popen(['nice', '-n', '10', leanb, '-R', root, '-o', dst, path], env=env,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    peak = [0.0]

    def poll():
        while p.poll() is None:
            peak[0] = max(peak[0], peak_rss_mib(p.pid))
            time.sleep(0.25)
    th = threading.Thread(target=poll, daemon=True)
    th.start()
    so, se = p.communicate()
    th.join(timeout=1)
    txt = so + se
    open(os.path.join(OUT, (tag or m) + '.log'), 'w').write(txt)
    return p.returncode, time.time() - t0, txt, peak[0], ''


for sec, mods in (('## record modules (from source)', record), ('## lane modules', lane_mods)):
    log.append(sec)
    for m in mods:
        path, root = index[m]
        rc, dt, txt, rss, note = compile_mod(m, path, root)
        ne = len(re.findall(r': error', txt))
        ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
        row = '%s exit %d %ds errors %d sorry-warnings %d peak-child-RSS %.0f MiB source %s%s' % (
            m, rc, dt, ne, ns, rss, san(path), (' ' + note) if note else '')
        log.append(row)
        module_rows.append(dict(module=m, exit=rc, seconds=round(dt, 1), errors=ne,
                                sorry_warnings=ns, peak_rss_mib=round(rss, 1), source=san(path),
                                lane=(m in lane_mods), reused=note == 'reused'))
        print(row, flush=True)
        if rc != 0 or (m in lane_mods and ns):
            ok = False
        if rc != 0:
            break
    if not ok:
        break

# ---- axiom report over the namespace ----
ax_lines = []
axiom_summary = None
if ok:
    ax = os.path.join(OUT, 'QW9Flux_AxAll.lean')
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
#audit_axioms QW9.S14bFlux
''')
    rc, dt, txt, rss, note = compile_mod('QW9Flux_AxAll', ax, OUT, tag='QW9Flux_AxAll')
    ax_lines = [l for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in ax_lines]
    summ = [l for l in ax_lines if l.startswith('AUDIT')]
    axiom_summary = summ[0] if summ else 'no summary'
    log.append('QW9Flux_AxAll exit %d; %s' % (rc, axiom_summary))
    if rc != 0 or not summ or not summ[0].endswith('non-standard 0') or 'sorryAx' in txt:
        ok = False
    open(os.path.join(LANE, 'qw9_flux_axioms.out'), 'w').write(
        log[0] + '\n# every theorem under the namespace QW9.S14bFlux, by a Lean command that walks the environment\n' +
        '\n'.join(ax_lines) + '\n' + TERMLINE)

# ---- source scan ----
bad = 0
scan_rows = []
for m in lane_mods:
    for ln in open(index[m][0], encoding='utf-8'):
        code = ln.split('--')[0]
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code):
            bad += 1
            scan_rows.append(san(index[m][0]) + ': ' + ln.strip()[:120])
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d' % bad)
if bad:
    ok = False
    log.extend(['#   ' + r for r in scan_rows])

# ---- twins ----
tw = [log[0], '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file (not an import error).']
nt = 0
twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        dst = os.path.join(OUT, 'twins', name + '.olean')
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), '-o', dst, p],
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
        name = os.path.basename(p)[:-5]
        dst = os.path.join(OUT, 'twins', name + '.olean')
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), '-o', dst, p],
                           env=env, capture_output=True, text=True)
        good = r.returncode == 0 and ': error' not in (r.stdout + r.stderr)
        nc += good
        tw.append('control %s exit %d -> %s' % (name, r.returncode,
                  'COMPILES AS REQUIRED' if good else 'DOES NOT COMPILE'))
    tw.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    log.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    if nc != len(ctrls) or len(ctrls) != len(twins):
        ok = False
    open(os.path.join(LANE, 'qw9_flux_twins.out'), 'w').write('\n'.join(tw) + '\n' + TERMLINE)
    log.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    if nt != len(twins) or not twins:
        ok = False

# ---- anchors ----
anchors_post = {m: sha(index[m][0]) for m in record}
same = anchors_pre == anchors_post
open(os.path.join(LANE, 'qw9_flux_anchors.out'), 'w').write(
    log[0] + '\n# SHA-256 of every record source in the import closure, before = after: %s\n' % same +
    ''.join('%s  %s\n' % (anchors_pre[m], san(index[m][0])) for m in record) + TERMLINE)
log.append('# anchors: %d record sources, %s' % (len(record), 'unchanged' if same else 'CHANGED'))
if not same:
    ok = False

# ---- exact known answers (python, no Lean) ----
ka = subprocess.run([sys.executable, os.path.join(LANE, 'qw9_known_answers.py')],
                    capture_output=True, text=True)
print(ka.stdout.strip())
if ka.stderr.strip():
    print(ka.stderr.strip())
log.append('# known answers: exit %d; %s' % (ka.returncode,
           (ka.stdout.strip().splitlines() or ['no output'])[-1][:200]))
if ka.returncode != 0:
    ok = False

peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
# on macOS ru_maxrss is bytes; report MiB
peak_mib = peak / (1024.0 * 1024.0) if sys.platform == 'darwin' else peak / 1024.0
log.append('# peak child resident memory: %.1f MiB' % peak_mib)
log.append('QW9_S14B_FLUX BUILD OK' if ok else 'QW9_S14B_FLUX BUILD FAILED')
open(os.path.join(LANE, 'qw9_flux_build.out'), 'w').write('\n'.join(log) + '\n' + TERMLINE)
# ---- results JSON, parsed from the captures ----
r = subprocess.run([sys.executable, os.path.join(LANE, 'qw9_flux_results.py')],
                   capture_output=True, text=True)
print(r.stdout.strip())
if r.stderr.strip():
    print(r.stderr.strip())
if r.returncode != 0:
    ok = False
print(log[-1])
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
