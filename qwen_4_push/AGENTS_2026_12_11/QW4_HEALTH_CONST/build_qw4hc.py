#!/usr/bin/env python3
"""QW4HC build of record. Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

usage: python3 build_qw4hc.py <empty folder outside the repository> [--dry]

Pattern: closure_2026_12_11/SLP1_radial_slip/build_slp1.py, with REPO depth three
(LANE/../../..) because this lane folder sits at qwen_4_push/AGENTS_2026_12_11/<LANE>/.

Compiles, from source and one Lean process at a time, the import closure of the lane's
QW4HC*.lean files (every record module they reach), then the lane's files, then the axiom
report over every theorem under the namespace QW4HC, then the twins (each must fail on
content), then the controls (each must compile). The record's own lake build folder is taken
OFF the search path, so nothing compiled earlier is used except Mathlib and its dependencies.
Verifies the frozen path checks (qw4hc_paths.py's JSON) and the SHA-256 anchors of every
record source in the import closure. Writes qw4hc_build.out, qw4hc_axioms.out,
qw4hc_twins.out, qw4hc_anchors.out into the lane folder; updates QW4_HEALTH_CONST_results.json
with the build facts. Exit 0 and the line QW4_HEALTH_CONST BUILD OK only if everything holds.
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

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
OUT = os.path.abspath(sys.argv[1])
DRY = '--dry' in sys.argv
T_START = time.time()

HEADER = ("# QW4HC build. Carl's decision (2026-12-11). Information only; adopts nothing; "
          "changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
TERM = ("# appended after the run (lane note, no number changed):\n"
        "qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;\n"
        "adopts nothing; changes no gate word.")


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


lane_mods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, 'QW4HC*.lean')))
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

if DRY:
    print('record modules:', len(record), 'lane modules:', len(lane_mods))
    print(' '.join(record))
    print('ambiguous names used:', sorted(used_amb))
    sys.exit(0)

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

log = [HEADER,
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is "
       'NOT on the path',
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start',
       '# record modules in the import closure: %d; lane modules: %d' % (len(record), len(lane_mods)),
       '# names with two different sources among those used: ' + (', '.join(sorted(used_amb)) or 'none'),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path>']
ok = True


def compile_mod(m, path, root):
    dst = os.path.join(OUT, m.replace('.', os.sep) + '.olean')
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
        log.append('%s exit %d %.0fs errors %d sorry-warnings %d source %s'
                   % (m, rc, dt, ne, ns, san(path)))
        print(log[-1], flush=True)
        if rc != 0 or (m in lane_mods and ns):
            ok = False
        if rc != 0:
            break
    if not ok:
        break

# ---- twin bookkeeping (defined even if the build stops before the twin stage) ----
twins, ctrls = [], []
nt = nc = 0
summ = []

# ---- axiom report over the namespace ----
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'QW4HC_AxAll.lean')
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
#audit_axioms QW4HC
''')
    rc, dt, txt = compile_mod('QW4HC_AxAll', ax, OUT)
    ax_lines = [l for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in ax_lines]
    summ = [l for l in ax_lines if l.startswith('AUDIT')]
    log.append('QW4HC_AxAll exit %d; %s' % (rc, summ[0] if summ else 'no summary'))
    if rc != 0 or not summ or not summ[0].endswith('non-standard 0') or 'sorryAx' in txt:
        ok = False
    open(os.path.join(LANE, 'qw4hc_axioms.out'), 'w').write(
        HEADER + '\n# every theorem under the namespace QW4HC, by a Lean command that walks the '
        'environment\n' + '\n'.join(ax_lines) + '\n' + TERM + '\n')

# ---- source scan ----
bad = 0
for m in lane_mods:
    for ln in open(index[m][0], encoding='utf-8'):
        code = ln.split('--')[0]
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code):
            bad += 1
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by '
           'code lines: %d' % bad)
if bad:
    ok = False

# ---- frozen path checks (T8) ----
path_ok = False
path_n = path_tot = 0
res_path = os.path.join(LANE, 'QW4_HEALTH_CONST_results.json')
if os.path.exists(res_path):
    pay = json.load(open(res_path))
    ps = pay.get('path_summary', {})
    path_n, path_tot = ps.get('n_pass', 0), ps.get('n_total', 0)
    path_ok = path_tot > 0 and path_n == path_tot
log.append('# frozen path checks (qw4hc_paths.py): %d/%d PASS -> %s'
           % (path_n, path_tot, 'OK' if path_ok else 'FAILED'))
if not path_ok:
    ok = False

# ---- twins ----
tw = [HEADER,
      '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file '
      '(not an import error).']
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
        good = (r.returncode != 0 and bool(own)
                and not any('object file' in l or 'unknown module prefix' in l for l in errs))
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
    if nc != len(ctrls) or len(ctrls) != len(twins) or nt != len(twins) or not twins:
        ok = False
    open(os.path.join(LANE, 'qw4hc_twins.out'), 'w').write('\n'.join(tw) + '\n' + TERM + '\n')
    log.append('# twins failing as required: %d/%d' % (nt, len(twins)))

# ---- anchors ----
anchors_post = {m: sha(index[m][0]) for m in record}
same = anchors_pre == anchors_post
open(os.path.join(LANE, 'qw4hc_anchors.out'), 'w').write(
    HEADER + '\n# SHA-256 of every record source in the import closure, before = after: %s\n' % same +
    ''.join('%s  %s\n' % (anchors_pre[m], san(index[m][0])) for m in record) + TERM + '\n')
log.append('# anchors: %d record sources, %s' % (len(record), 'unchanged' if same else 'CHANGED'))
if not same:
    ok = False

# ---- peak memory (T7) ----
peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
peak_mb = peak / (1024.0 * 1024.0) if sys.platform == 'darwin' else peak / 1024.0
log.append('# peak child resident memory (getrusage RUSAGE_CHILDREN ru_maxrss): %d %s = %.1f MB'
           % (peak, 'bytes (macOS)' if sys.platform == 'darwin' else 'KB (Linux)', peak_mb))
log.append('# total wall seconds (this build script, all stages): %.1f' % (time.time() - T_START))

# ---- absolute-path scan (T9), over the lane's own outputs ----
abs_hits = []
for p in sorted(glob.glob(os.path.join(LANE, '**', '*'), recursive=True)):
    if os.path.isdir(p) or os.sep + '_scratch' + os.sep in p:
        continue
    if os.path.splitext(p)[1].lower() not in ('.md', '.py', '.lean', '.out', '.json', '.txt'):
        continue
    for ln in open(p, encoding='utf-8', errors='replace'):
        if REPO in ln:
            abs_hits.append('%s: %s' % (san(p), ln.strip()[:140]))
log.append('# absolute repo path occurrences in lane outputs: %d' % len(abs_hits))
for h in abs_hits[:10]:
    log.append('  ' + h)
if abs_hits:
    ok = False

# ---- update the results json with the build facts ----
if os.path.exists(res_path):
    pay = json.load(open(res_path))
    pay['build_checks'] = {
        'T1_record_modules_exit0': {'n': len(record), 'pass': ok},
        'T2_lane_modules_exit0_zero_sorry': {'modules': lane_mods, 'pass': ok},
        'T3_axioms_nonstandard': (summ[0] if summ else 'no summary'),
        'T4_source_scan_code_lines': bad,
        'T5_twins_fail': '%d/%d' % (nt, len(twins)),
        'T5_controls_compile': '%d/%d' % (nc, len(ctrls)) if twins else '0/0',
        'T6_anchors_unchanged': same,
        'T7_peak_child_rss_mb': round(peak_mb, 1),
        'wall_seconds': round(time.time() - T_START, 1),
        'T8_path_checks': '%d/%d' % (path_n, path_tot),
        'T9_absolute_repo_path_hits': len(abs_hits),
        'T9_no_absolute_repo_paths': not abs_hits,
        'T10_build_ok': bool(ok),
        'toolchain': ver,
        'mathlib_revision': mrev[0] if mrev else 'not found',
        'lean_path': '<out>:Mathlib and dependencies; record lake build folder off the path',
    }
    with open(res_path, 'w') as fh:
        json.dump(pay, fh, indent=2, sort_keys=False)
        fh.write('\n')

log.append('QW4_HEALTH_CONST BUILD OK' if ok else 'QW4_HEALTH_CONST BUILD FAILED')
open(os.path.join(LANE, 'qw4hc_build.out'), 'w').write('\n'.join(log) + '\n' + TERM + '\n')
print(log[-1])
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
