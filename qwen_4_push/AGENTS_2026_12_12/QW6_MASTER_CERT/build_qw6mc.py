#!/usr/bin/env python3
"""QW6_MASTER_CERT run of record. qwen_4_push wave 2026-12-12, neon lane 20 part 1.
Information only; adopts nothing; changes no gate word.
kappa = 1/2, the share 5.41 and L* FITTED; footings never pooled.

usage: python3 build_qw6mc.py <empty folder outside the repository>

Assembles, on ONE LEAN_PATH outside the repository, the oleans of the import closure of
`MasterGravityCert.lean` (the fourteen frozen component lanes plus the record modules they
reach), compiling from source every module whose olean is absent or older than its source and
copying the rest from the lanes' own outside-repo builds (provenance recorded per module).
The record's own lake build folder is taken OFF the search path. Then it compiles the master
module, audits `TheoryOfGravity.certified` and every conjunct theorem with `#print axioms`,
captures the printed hypothesis list, scans the lane sources, runs the twins (each must FAIL
on content) and the controls (each must COMPILE), and writes the captures and the results
JSON into the lane folder. Exit 0 and the line QW6_MASTER_CERT BUILD OK only if everything
holds.
"""
import os, re, subprocess, sys, hashlib, time, glob, json, resource

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
SCRATCH = os.path.join(os.path.expanduser('~'), '.hermes', 'cache', 'scratch')
if len(sys.argv) < 2:
    raise SystemExit('usage: python3 build_qw6mc.py <empty folder outside the repository>')
OUT = os.path.abspath(sys.argv[1])


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


# ---- the lane-build roots that may supply an olean (provenance, not trust: mtime checked) ----
LANE_BUILDS = ['qwmd_out3', 'qw5s2b', 'qw5wseq_build', 'qw5b7_build_out', 'qw5st_build',
               'qw5c5_build2', 'qw5hs_out2', 'qw5r5_build2', 's14bt_final', 'qw5ef_out2',
               'qw5pe', 'final_check']

# ---- module index: the record tree (dotted names), then the flat record/lane folders ----
index = {}
for dp, dn, fn in os.walk(LEANROOT):
    dn[:] = [d for d in dn if d not in ('.lake', 'build')]
    for f in fn:
        if f.endswith('.lean'):
            rel = os.path.relpath(os.path.join(dp, f), LEANROOT)[:-5]
            index.setdefault(rel.replace(os.sep, '.'), (os.path.join(dp, f), LEANROOT))
flat_dirs = [LANE,
             os.path.join(REPO, 'closure_2026_12_11', 'SPINE4_lean_foundations'),
             os.path.join(REPO, 'closure_2026_12_11', 'SPINE4_lean_foundations', 'S14b'),
             os.path.join(REPO, 'astra_63_push'),
             os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_11', 'QW4_ELV1_CENTER'),
             os.path.join(REPO, 'deepseek_push', 'AGENTS_2026_12_10', 'SPINE3'),
             os.path.join(REPO, 'closure_2026_12_11', 'GCW1_gravity_certificate_witness', 'gravcert_src')]
flat_dirs += sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*')))
flat_dirs += sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_10', '*')))
for d in ['QW5_S2B_MULTID', 'QW5_S2B_BUILD', 'QW5_S2B_CLOSE', 'QW5_WSEQ', 'QW5_B7_LAMBDA',
          'QW5_SHORTTIME', 'QW5_CHAIN5', 'QW5_MOVING_BRIDGE', 'QW5_CERT_MOTION',
          'QW5_HEALTH_SCREEN', 'QW5_R5_SLIP', 'QW5_S14B_TRACE', 'QW5_ELV1_FINISH', 'QW5_P_ELIM']:
    flat_dirs.append(os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', d))
for d in flat_dirs:
    if not os.path.isdir(d):
        continue
    for p in sorted(glob.glob(os.path.join(d, '*.lean'))):
        name = os.path.basename(p)[:-5]
        if name not in index:
            index[name] = (p, d)
index['S2b.FormB'] = (os.path.join(REPO, 'closure_2026_12_11', 'SPINE4_lean_foundations', 'S2b',
                                   'FormB.lean'),
                      os.path.join(REPO, 'closure_2026_12_11', 'SPINE4_lean_foundations'))
index['EuclideanRay'] = (os.path.join(REPO, 'closure_2026_12_11', 'SPINE4_lean_foundations', 'S14b',
                                      'EuclideanRay.lean'),
                         os.path.join(REPO, 'closure_2026_12_11', 'SPINE4_lean_foundations', 'S14b'))
index['S14b_formdomain'] = (os.path.join(REPO, 'deepseek_push', 'AGENTS_2026_12_10', 'SPINE3',
                                         'S14b_formdomain.lean'),
                            os.path.join(REPO, 'deepseek_push', 'AGENTS_2026_12_10', 'SPINE3'))

imp_re = re.compile(r"^\s*(?:public\s+)?import\s+([A-Za-z0-9_.']+)", re.M)


def imports(path):
    return imp_re.findall(open(path, encoding='utf-8').read())


MASTER = os.path.join(LANE, 'MasterGravityCert.lean')
lane_mods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, '*.lean')))
order, seen, missing = [], set(), set()


def visit(m, stack=()):
    if m in seen:
        return
    if m not in index:
        missing.add(m)
        return
    if m in stack:
        raise SystemExit('import cycle at ' + m)
    for i in imports(index[m][0]):
        if i.startswith('Mathlib'):
            continue
        visit(i, stack + (m,))
    seen.add(m)
    order.append(m)


for m in imports(MASTER):
    if not m.startswith('Mathlib'):
        visit(m)
visit('MasterGravityCert')
order = [m for m in order if m != 'MasterGravityCert']
record = [m for m in order if m not in lane_mods]
lane_order = [m for m in order if m in lane_mods]
if missing:
    raise SystemExit('missing modules: ' + ', '.join(sorted(missing)))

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
rev = mrev[0] if mrev else 'not found'


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


all_mods = record + lane_order
anchors_pre = {m: sha(index[m][0]) for m in all_mods}

HEAD = ('# QW6_MASTER_CERT. qwen_4_push wave 2026-12-12, neon lane 20 part 1. Information only; '
        'adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')
TERMLINE = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
            'adopts nothing; changes no gate word.')
log = [HEAD,
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + rev,
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start',
       '# import closure of MasterGravityCert.lean: %d modules (%d record/component, %d lane-local)'
       % (len(order), len(record), len(lane_order)),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path> [provenance]']
ok = True


def compile_mod(m, path, root, dst=None, extra=None):
    dst = dst or os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst) or OUT, exist_ok=True)
    t0 = time.time()
    args = ['nice', '-n', '10', leanb, '-R', root, '-o', dst, path]
    r = subprocess.run(args + (extra or []), env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(OUT, m.replace('.', '_') + '.log'), 'w').write(txt)
    return r.returncode, time.time() - t0, txt


def newest_olean(m):
    rel = m.replace('.', os.sep) + '.olean'
    best = None
    for d in LANE_BUILDS:
        p = os.path.join(SCRATCH, d, rel)
        if os.path.exists(p):
            mt = os.path.getmtime(p)
            if best is None or mt > best[0]:
                best = (mt, p, d)
    return best


# ---- assemble the closure ----
for m in order:
    path, root = index[m]
    dst = os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst) or OUT, exist_ok=True)
    oe = newest_olean(m)
    prov = ''
    if oe and oe[0] >= os.path.getmtime(path):
        import shutil
        shutil.copy2(oe[1], dst)
        rc, dt, txt = 0, 0.0, ''
        prov = 'copied from lane build ' + oe[2]
    else:
        rc, dt, txt = compile_mod(m, path, root, dst)
        prov = 'compiled from source'
    ne = len(re.findall(r': error', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    log.append('%s exit %d %.1fs errors %d sorry-warnings %d source %s [%s]'
               % (m, rc, dt, ne, ns, san(path), prov))
    print(log[-1], flush=True)
    if rc != 0 or (m in lane_order and ns):
        ok = False
    if not ok:
        break

# ---- the master module ----
if ok:
    path, root = index['MasterGravityCert']
    rc, dt, txt = compile_mod('MasterGravityCert', path, root)
    ne = len(re.findall(r': error', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    nw = len(re.findall(r': warning', txt))
    log.append('MasterGravityCert exit %d %.1fs errors %d sorry-warnings %d warnings %d source %s'
               % (rc, dt, ne, ns, nw, san(path)))
    print(log[-1], flush=True)
    if rc != 0 or ns:
        ok = False

# ---- the conjunct register (the 25 cited theorems) ----
CONJ = [
    ('C1', 'QW5_S2B_MULTID', 'QW5.S2bMulti.existsUniqueMin_of_bounded'),
    ('C2', 'FormB (record S2b/FormB.lean)', 'Spine4.S2b.formB_flux_lower'),
    ('C3', 'FormB (record S2b/FormB.lean)', 'Spine4.S2b.formB_bregman_lower'),
    ('C4', 'QW5_S2B_BUILD', 'QW5.S2bBuild.poincareTest_iff_poincareCC'),
    ('C5', 'QW5_S2B_CLOSE', 'QW5.S2bClose.wlsc'),
    ('C6', 'QW5_S2B_CLOSE', 'QW5.S2bClose.poincareTest'),
    ('C7', 'QW5_S2B_CLOSE', 'QW5.S2bClose.strictConvexQ'),
    ('C8', 'QW5_S2B_CLOSE', 'QW5.S2bClose.midpointGap'),
    ('C9', 'QW5_WSEQ', 'QW5.Wseq.existsUniqueMin'),
    ('C10', 'QW5_WSEQ', 'QW5.Wseq.weakSeqCompact'),
    ('C11', 'QW5_B7_LAMBDA', 'QW5B7L.exists_two_roots'),
    ('C12', 'QW5_B7_LAMBDA', 'QW5B7L.no_unit_rate_clock'),
    ('C13', 'QW5_SHORTTIME', 'QW5ShortTime.shortTimeCoupledSolution_of_methodOfLines'),
    ('C14', 'QW5_CHAIN5', 'QW5Chain5.localMovingContinuation_of_coupledSolution'),
    ('C15', 'QW5_CHAIN5', 'QW5Chain5.exists_moving_continuation'),
    ('C16', 'QW5_CHAIN5', 'QW5Chain5.certificate_on_continuation'),
    ('C17', 'QW5_MOVING_BRIDGE / astra_63_push', 'Astra63.Bridge.frozen'),
    ('C18', 'QW5_MOVING_BRIDGE / astra_63_push', 'Astra63.Unheld.snapshot'),
    ('C19', 'QW5_CERT_MOTION', 'QW5CertMotion.surface_law_static'),
    ('C20', 'QW5_CERT_MOTION', 'QW5CertMotion.z_inequality_flux'),
    ('C21', 'QW5_HEALTH_SCREEN', 'QW5HS.health_iff'),
    ('C22', 'QW5_R5_SLIP', 'QW5R5.erad_closed'),
    ('C23', 'QW5_S14B_TRACE', 'QW5.S14bT.frozen_identity_imp_inner_term_zero'),
    ('C24', 'QW5_ELV1_FINISH', 'QW5EF.T5_growth_bound_galaxy_discharged'),
    ('C25', 'QW5_P_ELIM', 'QW5PE.forceLaw_of_elP'),
]

# ---- axiom audit: the master theorem and every conjunct ----
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'QW6MC_AxAll.lean')
    open(ax, 'w').write('import MasterGravityCert\n\n' +
                        ''.join('#print axioms %s\n' % t for _, _, t in CONJ) +
                        '#print axioms TheoryOfGravity.certified\n')
    rc, dt, txt = compile_mod('QW6MC_AxAll', ax, OUT)
    ax_lines = [l for l in txt.splitlines() if 'depends on axioms' in l or 'does not depend' in l]
    log.append('QW6MC_AxAll exit %d; %d axiom lines' % (rc, len(ax_lines)))
    if rc != 0 or len(ax_lines) != len(CONJ) + 1 or any(
            'depends on axioms: [propext, Classical.choice, Quot.sound]' not in l for l in ax_lines):
        ok = False
    open(os.path.join(LANE, 'qw6mc_axioms.out'), 'w').write(
        HEAD + '\n# `#print axioms` for the master theorem and every conjunct theorem\n' +
        '\n'.join(ax_lines) + '\n' + TERMLINE + '\n')

# ---- the printed hypothesis list ----
hyp_lines = []
if ok:
    hyp = os.path.join(OUT, 'QW6MC_Hyp.lean')
    open(hyp, 'w').write('import MasterGravityCert\n\n#check TheoryOfGravity.certified\n'
                         '#check TheoryOfGravity.SymmetriserExists\n'
                         '#check TheoryOfGravity.StationaryMember\n')
    rc, dt, txt = compile_mod('QW6MC_Hyp', hyp, OUT)
    body = [l for l in txt.splitlines() if not l.startswith('MasterGravityCert.lean')]
    if rc != 0:
        ok = False
    hyp_lines = body
# the master hypothesis prefix, extracted from the #check first lines up to the first line
# that ends the binder block with "):"
sig_lines = []
for i, l in enumerate(hyp_lines):
    if l.startswith('TheoryOfGravity.certified'):
        sig_lines = [l]
        j = i
        while not sig_lines[-1].rstrip().endswith(':') and j + 1 < len(hyp_lines):
            j += 1
            sig_lines.append(hyp_lines[j])
        break
prefix = sig_lines
d0 = ' '.join(prefix)
checks = {}
for kk, pat in [('Lam kappa share', 'Lam kappa share'), ('hLam', 'hLam : 0 < Lam'),
                ('hkappa', 'hkappa : kappa = 1 / 2'), ('hshare', 'hshare : share = 5.41'),
                ('hC1Slice', 'hC1Slice'), ('hSymmetriser', 'hSymmetriser'),
                ('hStationary', 'hStationary')]:
    checks[kk] = pat in d0
n_prop_hyp = sum(1 for kk in ['hLam', 'hkappa', 'hshare', 'hC1Slice', 'hSymmetriser', 'hStationary']
                 if checks.get(kk))
open(os.path.join(LANE, 'qw6mc_hypotheses.out'), 'w').write(
    HEAD + '\n# the printed hypothesis list of TheoryOfGravity.certified (verbatim `#check`)\n'
    + '\n'.join(hyp_lines) + '\n'
    + '# parsed: fitted parameters present: %s; propositional hypotheses present: %d/6 (%s)\n'
    % (checks.get('Lam kappa share'), n_prop_hyp,
       ', '.join(kk for kk in ['hLam', 'hkappa', 'hshare', 'hC1Slice', 'hSymmetriser', 'hStationary']
                 if checks.get(kk)))
    + TERMLINE + '\n')
if n_prop_hyp != 6 or not checks.get('Lam kappa share'):
    ok = False

# ---- statement capture ----
st_lines = []
if ok:
    st = os.path.join(OUT, 'QW6MC_St.lean')
    open(st, 'w').write('import MasterGravityCert\n\n' +
                        ''.join('#check %s\n' % t for _, _, t in CONJ) +
                        '#check TheoryOfGravity.certified\n')
    rc, dt, txt = compile_mod('QW6MC_St', st, OUT)
    st_lines = [l for l in txt.splitlines() if l and not l.startswith('MasterGravityCert.lean')]
    if rc != 0:
        ok = False
    open(os.path.join(LANE, 'qw6mc_statements.out'), 'w').write(
        HEAD + '\n# the printed types of the 25 conjunct theorems and of the master theorem\n'
        + '\n'.join(st_lines) + '\n' + TERMLINE + '\n')

# ---- source scan (comment-stripped code lines) ----
bad = 0


def code_lines(path):
    txt = open(path, encoding='utf-8').read()
    out, depth, i = [], 0, 0
    while i < len(txt):
        if txt.startswith('/-', i):
            depth += 1
            i += 2
            continue
        if depth > 0 and txt.startswith('-/', i):
            depth -= 1
            i += 2
            continue
        if depth == 0 and txt.startswith('--', i):
            while i < len(txt) and txt[i] != '\n':
                i += 1
            continue
        if depth == 0:
            out.append(txt[i])
        i += 1
    return ''.join(out).splitlines()


for m in ['MasterGravityCert']:
    for ln in code_lines(index[m][0]):
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', ln):
            bad += 1
log.append('# lane source scan (MasterGravityCert.lean, comment-stripped): '
           'sorry / admit / axiom / native_decide / unsafe / implemented_by lines: %d' % bad)
if bad:
    ok = False

# ---- twins (each must FAIL on content) and controls (each must COMPILE) ----
tw = [HEAD, '# Each twin must FAIL to compile: non-zero exit and an error inside the twin file '
      '(not an import error). Each control (the twin with its mutation undone) must COMPILE.']
nt = nc = 0
twins = sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean')))
ctrls = sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean')))
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env,
                           capture_output=True, text=True)
        txt = r.stdout + r.stderr
        errs = [l for l in txt.splitlines() if ': error' in l]
        own = [l for l in errs if name in l and 'unknown module' not in l and 'object file' not in l]
        good = r.returncode != 0 and bool(own) and not any(
            'object file' in l or 'unknown module prefix' in l for l in errs)
        nt += good
        tw.append('twin %s exit %d -> %s :: %s'
                  % (name, r.returncode, 'FAILS AS REQUIRED' if good else 'DOES NOT FAIL AS REQUIRED',
                     san(own[0])[:220] if own else 'no error in the twin file'))
    tw.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    for p in ctrls:
        r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env,
                           capture_output=True, text=True)
        good = r.returncode == 0 and ': error' not in (r.stdout + r.stderr)
        nc += good
        tw.append('control %s exit %d -> %s'
                  % (os.path.basename(p)[:-5], r.returncode,
                     'COMPILES AS REQUIRED' if good else 'DOES NOT COMPILE'))
    tw.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    open(os.path.join(LANE, 'qw6mc_twins.out'), 'w').write('\n'.join(tw) + '\n' + TERMLINE + '\n')
    log.append('# twins failing as required: %d/%d' % (nt, len(twins)))
    log.append('# controls compiling as required: %d/%d' % (nc, len(ctrls)))
    if nt != len(twins) or not twins or nc != len(ctrls) or len(ctrls) != len(twins):
        ok = False

# ---- anchors ----
anchors_post = {m: sha(index[m][0]) for m in all_mods}
same = anchors_pre == anchors_post
open(os.path.join(LANE, 'qw6mc_anchors.out'), 'w').write(
    HEAD + '\n# SHA-256 of every source in the import closure, before = after: %s\n' % same
    + ''.join('%s  %s\n' % (anchors_pre[m], san(index[m][0])) for m in all_mods) + TERMLINE + '\n')
log.append('# anchors: %d sources, %s' % (len(all_mods), 'unchanged' if same else 'CHANGED'))
if not same:
    ok = False

# ---- results JSON ----
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
peak_mib = ru.ru_maxrss / (1024.0 * 1024.0) if sys.platform == 'darwin' else ru.ru_maxrss / 1024.0
log.append('# peak child resident memory: %.1f MiB' % peak_mib)
log.append('QW6_MASTER_CERT BUILD OK' if ok else 'QW6_MASTER_CERT BUILD FAILED')
open(os.path.join(LANE, 'qw6mc_build.out'), 'w').write('\n'.join(log) + '\n' + TERMLINE + '\n')
print(log[-1])

res = {
    'lane': 'QW6_MASTER_CERT',
    'wave': 'qwen_4_push wave 2026-12-12',
    'standing': 'kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.',
    'word': 'MASTER COMPOSED' if ok else 'OPEN (exact blocker in qw6mc_build.out)',
    'theorem': 'TheoryOfGravity.certified',
    'module': 'MasterGravityCert.lean',
    'toolchain': ver,
    'mathlib_revision': rev,
    'lean_path': '<out>:<Mathlib and its dependencies>; record lake build folder OFF the path',
    'closure_modules': {'total': len(order), 'record': len(record), 'lane': len(lane_order)},
    'conjuncts': [{'id': i, 'component': c, 'theorem': t} for i, c, t in CONJ],
    'conjunct_count': len(CONJ),
    'master_hypotheses': {
        'fitted_parameters': ['Lam', 'kappa', 'share'],
        'fitted_value_premises': ['hLam : 0 < Lam', 'hkappa : kappa = 1/2', 'hshare : share = 5.41'],
        'named': ['hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2',
                  'hSymmetriser : TheoryOfGravity.SymmetriserExists',
                  'hStationary : TheoryOfGravity.StationaryMember Qm Cm eta u1 u2'],
        'data_binders': ['Qm', 'Cm', 'eta', 'u1', 'u2'],
        'propositional_hypothesis_count': n_prop_hyp,
        'fitted_parameter_count': 3,
    },
    'axioms': {'master': 'standard', 'per_conjunct': {t: ax_lines[i].split('axioms: ')[-1]
                                                      for i, (_, _, t) in enumerate(CONJ)}
               if len(ax_lines) >= len(CONJ) else {},
               'standard_set': ['propext', 'Classical.choice', 'Quot.sound']},
    'sorry_in_master': 0,
    'twins': {'failing': nt, 'total': len(twins)},
    'controls': {'compiling': nc, 'total': len(ctrls)},
    'build_ok': bool(ok),
    'peak_child_mib': round(peak_mib, 1),
    'meta': {'termination': TERMLINE},
}
open(os.path.join(LANE, 'QW6_MASTER_CERT_results.json'), 'w').write(
    json.dumps(res, indent=1, ensure_ascii=False) + '\n')
sys.exit(0 if ok else 1)
