#!/usr/bin/env python3
"""QW5_MOVING_BRIDGE task A: independent audit of astra_63_push/Bridge.lean.
qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

usage: python3 qw5_audit_bridge.py <empty folder outside the repository>

Protocol (FROZEN_CRITERIA.md section 2): fresh object directory OUTSIDE the repository, one
Lean process at a time, nice -n 10, -DwarningAsError=true, the record lake build folder OFF
LEAN_PATH. Compiles astra_63_push/Unheld.lean and astra_63_push/Bridge.lean from source,
audits every theorem under Astra63.Bridge by a Lean command that walks the environment,
regenerates both twins FRESH by this lane's own edits (Sign: (1-|p s|) -> (1+|p s|); Planar:
the term " + 2*deriv C s/(1-s)" removed), requires both to FAIL on content with the unchanged
control compiling, runs astra_63_push/bridge_examples.py, and recomputes every published
example number in exact rational arithmetic of its own. Writes qw5_audit_bridge.out,
qw5_bridge_axioms.out, qw5_bridge_twins.out, qw5_bridge_examples.out and
qw5_bridge_exact.out into the lane folder; twins/ and twins/controls/ hold the generated
twin and control sources. Exit 0 and the line QW5 BRIDGE AUDIT OK only if everything holds.
"""
import os, re, subprocess, sys, hashlib, time, resource, json
from fractions import Fraction as F

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))     # LANE/../../.. = repo root
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
REC = os.path.join(REPO, 'astra_63_push')
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else ''
if not OUT:
    raise SystemExit('usage: python3 qw5_audit_bridge.py <empty folder outside the repository>')
if not os.path.isdir(OUT):
    raise SystemExit('output folder does not exist')
if os.listdir(OUT):
    raise SystemExit('output folder must be empty')
if OUT == REPO or OUT.startswith(REPO + os.sep):
    raise SystemExit('output folder must be OUTSIDE the repository')

TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


# ---- toolchain and search path: record lake build folder OFF the path -------------------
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

RECORD = ['Unheld.lean', 'Bridge.lean', 'Moving.lean', 'check_bridge.sh', 'bridge_examples.py']
pre = {f: sha(os.path.join(REC, f)) for f in RECORD}
ok = True
peak = 0
log = ['# QW5_MOVING_BRIDGE audit of astra_63_push/Bridge.lean. qwen_4_push wave 2026-12-12.',
       '# Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.',
       '# toolchain: ' + ver, '# Mathlib revision: ' + (mrev[0] if mrev else 'not found'),
       '# LEAN_PATH = <out>:<Mathlib and dependencies>; the record lake build folder is NOT on the path',
       '# LEAN_NUM_THREADS=2; nice -n 10; -DwarningAsError=true; <out> empty at start, outside the repository',
       '# record sources SHA-256 before:']


def run(cmd, tag, timeout=1800, cwd=None):
    global peak
    t0 = time.time()
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env, cwd=cwd)
        rc, txt = r.returncode, r.stdout + r.stderr
    except subprocess.TimeoutExpired:
        rc, txt = 124, 'TIMEOUT'
    peak = max(peak, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    open(os.path.join(OUT, tag + '.log'), 'w').write(txt)
    return rc, time.time() - t0, txt


for f in RECORD:
    log.append('%s  %s' % (pre[f], f))

# ---- 1. compile Unheld and Bridge from source, warnings as errors ----------------------
rc, dt, txt = run(['nice', '-n', '10', leanb, '-DwarningAsError=true', '-R', REC,
                   '-o', os.path.join(OUT, 'Unheld.olean'), os.path.join(REC, 'Unheld.lean')],
                  'unheld')
log.append('Unheld exit %d %ds errors %d' % (rc, dt, len(re.findall(r': error', txt))))
if rc != 0:
    ok = False
rc, dt, txt = run(['nice', '-n', '10', leanb, '-DwarningAsError=true', '-R', REC,
                   '-o', os.path.join(OUT, 'Bridge.olean'), os.path.join(REC, 'Bridge.lean')],
                  'bridge')
nwarn = len(re.findall(r': warning', txt))
log.append('Bridge exit %d %ds errors %d warnings %d' % (rc, dt, len(re.findall(r': error', txt)), nwarn))
bridge_print = [re.sub(r'^.*?: info: ', '', l) for l in txt.splitlines() if 'depends on axioms' in l]
if rc != 0 or nwarn:
    ok = False

# ---- 2. environment-walk axiom audit over Astra63.Bridge -------------------------------
ax = os.path.join(OUT, 'QW5_AxA Bridge.lean'.replace(' ', ''))
open(ax, 'w').write('import Bridge\nopen Lean Elab Command\n' + r'''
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
#audit_axioms Astra63.Bridge
''')
rc, dt, txt = run(['nice', '-n', '10', leanb, '-R', OUT, ax], 'axbridge')
ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in txt.splitlines() if re.search(r' : \[|AUDIT ', l)]
summ = [l for l in ax_lines if l.startswith('AUDIT')]
open(os.path.join(LANE, 'qw5_bridge_axioms.out'), 'w').write(
    '# QW5_MOVING_BRIDGE axiom audit of astra_63_push/Bridge.lean (fresh build). '
    'qwen_4_push wave 2026-12-12.\n'
    + '# every theorem under Astra63.Bridge, by a Lean command that walks the environment\n'
    + '\n'.join(ax_lines) + '\n' + TERM + '\n')
log.append('axiom walk exit %d; %s' % (rc, '; '.join(summ) if summ else 'no summary'))
if rc != 0 or not summ or 'non-standard 0' not in summ[0] or 'sorryAx' in txt:
    ok = False

# ---- 3. twins generated FRESH by this lane; control compiles ----------------------------
src = open(os.path.join(REC, 'Bridge.lean'), encoding='utf-8').read()
sign_src, nsign = re.subn(r'\(1-\|p s\|\)', '(1+|p s|)', src)
plan_src, nplan = re.subn(r' \+ 2\*deriv C s/\(1-s\)', '', src)
os.makedirs(os.path.join(LANE, 'twins', 'controls'), exist_ok=True)
open(os.path.join(LANE, 'twins', 'QW5_BRIDGE_TWIN_Sign.lean'), 'w').write(sign_src)
open(os.path.join(LANE, 'twins', 'QW5_BRIDGE_TWIN_Planar.lean'), 'w').write(plan_src)
open(os.path.join(LANE, 'twins', 'controls', 'QW5_Control_Bridge.lean'), 'w').write(src)
tw = ['# QW5_MOVING_BRIDGE twins, generated FRESH by qw5_audit_bridge.py from '
      'astra_63_push/Bridge.lean.',
      '# Each twin must FAIL to compile (non-zero exit, error inside the twin file); the '
      'unchanged control must COMPILE.',
      '# substitution counts: Sign %d, Planar %d' % (nsign, nplan)]
if nsign != 3 or nplan != 3:
    tw.append('# UNEXPECTED substitution count: the record source changed shape; report it')
    ok = False
nt = 0
for name in ('Sign', 'Planar'):
    p = os.path.join(LANE, 'twins', 'QW5_BRIDGE_TWIN_%s.lean' % name)
    rc, dt, txt = run(['nice', '-n', '10', leanb, '-DwarningAsError=true', '-R',
                       os.path.dirname(p), p], 'twin_' + name, timeout=900)
    errs = [l for l in txt.splitlines() if ': error' in l]
    own = [l for l in errs if 'QW5_BRIDGE_TWIN_%s' % name in l and 'unknown module' not in l]
    good = rc != 0 and bool(own)
    nt += good
    tw.append('twin %s exit %d -> %s :: %s' % (name, rc, 'FAILS AS REQUIRED' if good else
              'DOES NOT FAIL AS REQUIRED', san(own[0])[:220] if own else 'no error in the twin file'))
    if not good:
        ok = False
p = os.path.join(LANE, 'twins', 'controls', 'QW5_Control_Bridge.lean')
rc, dt, txt = run(['nice', '-n', '10', leanb, '-DwarningAsError=true', '-R',
                   os.path.dirname(p), '-o', os.path.join(OUT, 'QW5_Control_Bridge.olean'), p],
                  'control_bridge', timeout=900)
good = rc == 0 and ': error' not in txt
tw.append('control QW5_Control_Bridge (byte copy of Bridge.lean, sha256 %s) exit %d -> %s'
          % (sha(os.path.join(REC, 'Bridge.lean')), rc, 'COMPILES AS REQUIRED' if good else 'DOES NOT COMPILE'))
if not good:
    ok = False
tw.append('# twins failing as required: %d/2; control compiling: %d/1' % (nt, 1 if good else 0))
open(os.path.join(LANE, 'qw5_bridge_twins.out'), 'w').write('\n'.join(tw) + '\n' + TERM + '\n')
log.append('twins failing as required: %d/2; control compiling as required: %s' % (nt, good))

# ---- 4. bridge_examples.py rerun as-is -------------------------------------------------
rc, dt, txt = run([sys.executable, '-B', os.path.join(REC, 'bridge_examples.py')], 'examples')
ex_lines = [l for l in txt.splitlines() if l.strip()]
open(os.path.join(LANE, 'qw5_bridge_examples.out'), 'w').write(
    '# QW5_MOVING_BRIDGE rerun of astra_63_push/bridge_examples.py (unmodified record file). '
    'qwen_4_push wave 2026-12-12.\n'
    + '\n'.join(ex_lines) + '\nexit %d\n' % rc + TERM + '\n')
log.append('bridge_examples.py exit %d; lines: %s' % (rc, ' | '.join(ex_lines)))
if rc != 0 or not all('all exact checks passed' in l for l in ex_lines):
    ok = False

# ---- 5. this lane's own exact rationals for the example numbers ------------------------
# p = 1/(1+b^2 x^2), b = 200, x = 112, q = 118; frozen C = q + u^2/2, spherical
# C = q + u^3 - u^4/4; Q = C + p x^2 factor (factor 1 frozen, u^2 spherical); T = Q(1)+1.
bb, xx, qq = F(200), F(112), F(118)
pp = F(1, 1) / (1 + bb ** 2 * xx ** 2)
uu = F(24, 25)
exact = {'p': pp}
rows = {}
for name, Cfun, factor in (('frozen', lambda u: qq + u ** 2 / 2, lambda u: F(1)),
                           ('spherical', lambda u: qq + u ** 3 - u ** 4 / 4, lambda u: u ** 2)):
    Cu = Cfun(uu)
    Qu = Cu + pp * xx ** 2 * factor(uu)
    # T is defined at the OUTER edge u = 1 (bridge_examples: T = Q.subs(u,1)+1)
    Q1 = Cfun(F(1)) + pp * xx ** 2 * factor(F(1))
    T = Q1 + 1
    f = 1 - F(1, 1) / (bb ** 2 * T)
    # crossed interior identity residual at u = 24/25: Q - C - p x^2 * (other factor)
    other = (lambda u: u ** 2) if name == 'frozen' else (lambda u: F(1))
    cross = (Qu - Cu) - pp * xx ** 2 * other(uu)
    rows[name] = {'C(24/25)': Cu, 'T': T, 'f': f, 'cross_residual': cross,
                  'T-1-q': T - 1 - qq, 'margin_99': f - F(99, 100)}
    exact[name] = rows[name]
b_ok = F(200) <= bb and F(112) <= xx and F(119) <= rows['frozen']['T'] and qq <= F(120)
line = ['# QW5_MOVING_BRIDGE exact rational recomputation of the bridge_examples numbers',
        '# (own arithmetic, Python fractions; p = 1/(1+b^2 x^2), b = 200, x = 112, q = 118)',
        'p = %d/%d = %.17g' % (pp.numerator, pp.denominator, float(pp))]
for name, r in rows.items():
    line.append('%s: T = %d/%d = %.15f ; f = %d/%d = %.17g ; T-1-q = %d/%d = %.15f ; '
                'cross residual at u=24/25 = %d/%d ; f - 99/100 = %d/%d = %.3e'
                % (name, r['T'].numerator, r['T'].denominator, float(r['T']),
                   r['f'].numerator, r['f'].denominator, float(r['f']),
                   (r['T'] - 1 - qq).numerator, (r['T'] - 1 - qq).denominator,
                   float(r['T'] - 1 - qq), r['cross_residual'].numerator,
                   r['cross_residual'].denominator, r['margin_99'].numerator,
                   r['margin_99'].denominator, float(r['margin_99'])))
    if r['cross_residual'] == 0:
        line.append('# FAIL: %s crossed identity residual is zero; the examples would not '
                    'separate the normalizations' % name)
        ok = False
    if not (r['margin_99'] > 0):
        line.append('# FAIL: %s does not clear 99/100' % name)
        ok = False
if not b_ok:
    line.append('# FAIL: a frozen numeric bound fails')
    ok = False
line.append('# both crossed residuals nonzero (the two interior identities are separated at u=24/25): %s'
            % (rows['frozen']['cross_residual'] != 0 and rows['spherical']['cross_residual'] != 0))
open(os.path.join(LANE, 'qw5_bridge_exact.out'), 'w').write('\n'.join(line) + '\n' + TERM + '\n')

# ---- 6. anchors ------------------------------------------------------------------------
post = {f: sha(os.path.join(REC, f)) for f in RECORD}
same = pre == post
log.append('# record source anchors unchanged before = after: %s' % same)
if not same:
    ok = False
    for f in RECORD:
        if pre[f] != post[f]:
            log.append('# CHANGED: %s' % f)
log.append('# peak resident memory (max over child processes, ru_maxrss bytes): %d' % peak)
log.append('QW5 BRIDGE AUDIT OK' if ok else 'QW5 BRIDGE AUDIT FAILED')
open(os.path.join(LANE, 'qw5_audit_bridge.out'), 'w').write('\n'.join(log) + '\n' + TERM + '\n')
print('\n'.join(log))
sys.exit(0 if ok else 1)

'''
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
'''
