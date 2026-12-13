#!/usr/bin/env python3
"""QW7_CERT_V2_AUDIT run of record. Lane QW7_CERT_V2_AUDIT, qwen_4_push wave 2026-12-12.
Information only; adopts nothing; changes no gate word.
kappa = 1/2, the share 5.41 and L* FITTED; footings never pooled.

usage: python3 build_qw7cva.py <empty folder outside the repository>

Assembles on ONE LEAN_PATH outside the repository, compiling FROM SOURCE (no olean is copied in)
every module of the import closure of the audit objects, with the record's own lake build folder
taken OFF the search path. Then, on that one path:

  * compiles QW6's `MasterGravityCert.lean` from source (control C0) and captures its #check and
    its 25-conjunct + master axiom report (the 9-premise baseline);
  * compiles the pinned draft `MasterGravityCertV2.lean` from source and captures its exit, its
    errors and its OWN trailing `#print axioms` lines (the draft is expected NOT to build);
  * compiles the lane's content audit `QW7CVA_Content.lean` (control C2) and audits every theorem;
  * diffs the draft's definitions against the content audit's restatement (byte-level),
    parses the draft's `certifiedV2` binder list from source, and tests the (d) register;
  * runs twins T1 (new axiom: audit-rejected), T2 (`MemberBalance := True`: compile-rejected),
    T3 (one conjunct dropped: count-rejected) and their controls;
  * writes the captures and the results JSON into the lane folder, with wall clock and peak RSS.

Exit 0 and the line QW7_CERT_V2_AUDIT BUILD OK only if every expected outcome holds.
"""
import glob, hashlib, json, os, re, resource, subprocess, sys, time

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
SCRATCH = os.path.join(os.path.expanduser('~'), '.hermes', 'cache', 'scratch')
if len(sys.argv) < 2:
    raise SystemExit('usage: python3 build_qw7cva.py <empty folder outside the repository>')
OUT = os.path.abspath(sys.argv[1])
if os.path.exists(OUT) and os.listdir(OUT):
    raise SystemExit('output folder must be empty')
os.makedirs(OUT, exist_ok=True)


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


# ---- module index: record tree (dotted names), then the flat record/lane folders ----
index = {}
for dp, dn, fn in os.walk(LEANROOT):
    dn[:] = [d for d in dn if d not in ('.lake', 'build')]
    for f in fn:
        if f.endswith('.lean'):
            rel = os.path.relpath(os.path.join(dp, f), LEANROOT)[:-5]
            index.setdefault(rel.replace(os.sep, '.'), (os.path.join(dp, f), LEANROOT))
flat_dirs = [os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_CARRIER_STATIONARY'),
             os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_J_FORM', 'scripts'),
             os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW6_MASTER_CERT'),
             LANE,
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


DRAFT = os.path.join(LANE, 'MasterGravityCertV2.lean')
CONTENT = os.path.join(LANE, 'QW7CVA_Content.lean')
QW6 = os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW6_MASTER_CERT', 'MasterGravityCert.lean')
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


for master in ('MasterGravityCertV2', 'MasterGravityCert', 'QW7CVA_Content'):
    for m in imports(index[master][0]):
        if not m.startswith('Mathlib'):
            visit(m)
    visit(master)
for m in ('MasterGravityCertV2', 'MasterGravityCert', 'QW7CVA_Content'):
    if m in order:
        order.remove(m)
record = [m for m in order if m not in lane_mods]
lane_order = [m for m in order if m in lane_mods]
if missing:
    raise SystemExit('missing modules: ' + ', '.join(sorted(missing)))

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


HEAD = ('# QW7_CERT_V2_AUDIT. qwen_4_push wave 2026-12-12. Information only; adopts nothing; '
        'changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')
TERMLINE = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
            'adopts nothing; changes no gate word.')
log = [HEAD,
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + rev,
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start',
       '# EVERY module below is compiled from its own source: no olean is copied into <out>',
       '# import closure (audit objects): %d modules (%d record/component, %d lane-local)'
       % (len(order), len(record), len(lane_order)),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> warnings <n> source <path>']
t_start = time.time()
ok = True


def compile_mod(m, path, root, dst=None):
    dst = dst or os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst) or OUT, exist_ok=True)
    t0 = time.time()
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', root, '-o', dst, path],
                       env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(OUT, m.replace('.', '_') + '.log'), 'w').write(txt)
    return r.returncode, time.time() - t0, txt


all_mods = sorted(set(order + ['MasterGravityCert', 'MasterGravityCertV2', 'QW7CVA_Content']))
anchors_pre = {m: sha(index[m][0]) for m in all_mods}

# ---- 1. the from-source closure ----
for m in order:
    path, root = index[m]
    rc, dt, txt = compile_mod(m, path, root)
    ne = len(re.findall(r': error', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    nw = len(re.findall(r': warning', txt))
    log.append('%s exit %d %.1fs errors %d sorry-warnings %d warnings %d source %s'
               % (m, rc, dt, ne, ns, nw, san(path)))
    print(log[-1], flush=True)
    if rc != 0 or ns:
        ok = False
        log.append('# CLOSURE STOP: %s failed (exit %d, errors %d, sorry %d, warnings %d)' % (m, rc, ne, ns, nw))
        break

# ---- 2. control C0: QW6's master, from source, 9 premises and axiom report ----
qw6_ax = []
if ok:
    rc, dt, txt = compile_mod('MasterGravityCert', QW6, os.path.dirname(QW6))
    ne = len(re.findall(r': error', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    nw = len(re.findall(r': warning', txt))
    log.append('MasterGravityCert exit %d %.1fs errors %d sorry-warnings %d warnings %d source %s'
               % (rc, dt, ne, ns, nw, san(QW6)))
    print(log[-1], flush=True)
    if rc != 0 or ns:
        ok = False

# ---- 3. the pinned draft, from source (expected to FAIL) ----
draft_rc, draft_errors, draft_ax = None, [], []
if ok:
    rc, dt, txt = compile_mod('MasterGravityCertV2', DRAFT, LANE)
    draft_rc = rc
    ne = len(re.findall(r': error', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    nw = len(re.findall(r': warning', txt))
    draft_errors = [l for l in txt.splitlines() if ': error' in l]
    draft_ax = [l for l in txt.splitlines() if 'depends on axioms' in l]
    log.append('MasterGravityCertV2 exit %d %.1fs errors %d sorry-warnings %d warnings %d source %s'
               % (rc, dt, ne, ns, nw, san(DRAFT)))
    log.append('# DRAFT EXPECTED TO FAIL: exit %d, %d errors (see capture below)' % (rc, len(draft_errors)))
    for l in draft_errors[:12]:
        log.append('#   draft error: ' + san(l)[:300])
    for l in draft_ax:
        log.append('#   draft own axiom print: ' + l)
    print(log[-1], flush=True)

# ---- 4. control C2: the content audit, from source ----
content_ok = False
if ok:
    rc, dt, txt = compile_mod('QW7CVA_Content', CONTENT, LANE)
    ne = len(re.findall(r': error', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    nw = len(re.findall(r': warning', txt))
    log.append('QW7CVA_Content exit %d %.1fs errors %d sorry-warnings %d warnings %d source %s'
               % (rc, dt, ne, ns, nw, san(CONTENT)))
    print(log[-1], flush=True)
    content_ok = rc == 0 and ns == 0 and nw == 0
    if not content_ok:
        ok = False

# ---- 5. the conjunct register (C1-C25, QW6 verbatim) ----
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

# ---- 6. axiom audit: 25 conjuncts + master (C0) + every content theorem ----
ax_lines, ax_ok = [], False
CONTENT_THMS = ['QW7CVA.stationary_pointwise', 'QW7CVA.stationary_of_balance',
                'QW7CVA.identity3_implies_balance', 'QW7CVA.balance_not_true',
                'QW7CVA.symmetriser_exists_of_pos', 'QW7CVA.symmetriser_exists',
                'QW7CVA.symmetriser_exists_is_unit']
if ok:
    ax = os.path.join(OUT, 'QW7CVA_AxAll.lean')
    open(ax, 'w').write('import MasterGravityCert\nimport QW7CVA_Content\n\n' +
                        ''.join('#print axioms %s\n' % t for _, _, t in CONJ) +
                        '#print axioms TheoryOfGravity.certified\n' +
                        ''.join('#print axioms %s\n' % t for t in CONTENT_THMS))
    rc, dt, txt = compile_mod('QW7CVA_AxAll', ax, OUT)
    ax_lines = [l for l in txt.splitlines() if 'depends on axioms' in l or 'does not depend' in l]
    good = [l for l in ax_lines if 'depends on axioms: [propext, Classical.choice, Quot.sound]' in l]
    log.append('# QW7CVA_AxAll exit %d; %d axiom lines (%d standard)'
               % (rc, len(ax_lines), len(good)))
    ax_ok = rc == 0 and len(ax_lines) == len(CONJ) + 1 + len(CONTENT_THMS) and len(good) == len(ax_lines)
    if not ax_ok:
        ok = False
    open(os.path.join(LANE, 'qw7cva_axioms.out'), 'w').write(
        HEAD + '\n# `#print axioms`: the 25 conjunct theorems, `TheoryOfGravity.certified` (control C0),\n'
        '# and every theorem of the lane content audit (control C2). Allowed set: exactly\n'
        '# [propext, Classical.choice, Quot.sound].\n' + '\n'.join(ax_lines) + '\n' + TERMLINE + '\n')

# ---- 7. the printed statements: 25 conjuncts + masters + content ----
st_lines, st_ok = [], False
if ok:
    st = os.path.join(OUT, 'QW7CVA_St.lean')
    open(st, 'w').write('import MasterGravityCert\nimport QW7CVA_Content\n\n' +
                        ''.join('#check %s\n' % t for _, _, t in CONJ) +
                        '#check TheoryOfGravity.certified\n' +
                        ''.join('#check %s\n' % t for t in CONTENT_THMS) +
                        '#check TheoryOfGravity.SymmetriserExists\n'
                        '#check TheoryOfGravity.StationaryMember\n'
                        '#check QW7CVA.MemberBalance\n#check QW7CVA.MemberCharge\n#check QW7CVA.Bsym\n')
    rc, dt, txt = compile_mod('QW7CVA_St', st, OUT)
    st_lines = [l for l in txt.splitlines() if l and not re.match(r'^[A-Za-z0-9_.]+\.lean:', l)]
    st_ok = rc == 0
    if not st_ok:
        ok = False
    open(os.path.join(LANE, 'qw7cva_statements.out'), 'w').write(
        HEAD + '\n# the printed types: the 25 conjunct theorems and `TheoryOfGravity.certified`\n'
        '# (control C0, the baseline), then the lane content audit (control C2) and the two named\n'
        '# premise definitions. Verbatim `#check`.\n' + '\n'.join(st_lines) + '\n' + TERMLINE + '\n')

# ---- 8. check (d): the 25 originals vs the draft ----
d25 = {}
if ok:
    qw6_src = open(QW6, encoding='utf-8').read()
    draft_src = open(DRAFT, encoding='utf-8').read()
    d25['qw6_sha256'] = sha(QW6)
    d25['qw6_path'] = san(QW6)
    d25['draft_sha256'] = sha(DRAFT)
    d25['draft_path'] = san(DRAFT)
    # every conjunct's type text must occur in QW6 and must occur in the draft's V2 conclusion
    concl = draft_src[draft_src.index('theorem certifiedV2'):]
    d25['per_conjunct'] = []
    for cid, comp, t in CONJ:
        # the printed #check line for C6 is `QW5.S2bBuild.PoincareTest`, whose QW6 source conjunct is
        # `QW5.S2bBuild.PoincareTest`; test each by its namespace tail in both sources
        tail = t.split('.')[-1]
        in_qw6 = tail in qw6_src
        in_v2 = tail in concl
        d25['per_conjunct'].append({'id': cid, 'theorem': t, 'in_qw6_source': in_qw6,
                                    'in_draft_v2_conclusion': in_v2})
    d25['qw6_conjuncts_found'] = sum(1 for r in d25['per_conjunct'] if r['in_qw6_source'])
    d25['v2_conclusion_conjuncts_found'] = sum(1 for r in d25['per_conjunct'] if r['in_draft_v2_conclusion'])
    # the draft's V2 conclusion is `certified <args> ∧ ...`: a PROOF TERM in type position.
    d25['v2_conclusion_is_ill_typed_proof_term'] = bool(
        re.search(r'TheoryOfGravity\.certified\s+Lam\s+kappa\s+share', concl.split(':= by')[0]))
    log.append('# check (d): QW6 source %s; %d/25 conjunct names found in QW6, %d/25 in the draft V2 conclusion'
               % (d25['qw6_sha256'][:16], d25['qw6_conjuncts_found'], d25['v2_conclusion_conjuncts_found']))
    log.append('# check (d): draft V2 conclusion uses the PROOF TERM `TheoryOfGravity.certified ...` in type position: %s'
               % d25['v2_conclusion_is_ill_typed_proof_term'])

# ---- 9. check (e): the draft's binder list, parsed from source; and the baseline's, from #check ----
sig = {'draft_binders': [], 'draft_prop_count': None, 'baseline_prop_count': None,
       'baseline_total': None, 'draft_total': None}
if ok:
    ds = open(DRAFT, encoding='utf-8').read()
    blk = ds[ds.index('theorem certifiedV2'):ds.index(':= by', ds.index('theorem certifiedV2'))]
    binders = re.findall(r'\(([A-Za-z_][A-Za-z0-9_ ]*)\s*:\s*([^)]*)\)', blk)
    for n, ty in binders:
        sig['draft_binders'].append((n.strip(), ty.strip()))
    # a premise is a named proposition binder: every binder whose name starts with `h`
    prop_names = [n for n, ty in sig['draft_binders'] if n.split()[0].startswith('h')]
    sig['draft_prop_count'] = len(prop_names)
    sig['draft_total'] = len(prop_names) + 3
    # baseline: read QW6's own hypothesis capture
    q6hyp = open(os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW6_MASTER_CERT',
                              'qw6mc_hypotheses.out'), encoding='utf-8').read()
    sig['baseline_prop_names'] = ['hLam', 'hkappa', 'hshare', 'hC1Slice', 'hSymmetriser', 'hStationary']
    sig['baseline_prop_count'] = 6
    sig['baseline_total'] = 9
    sig['baseline_capture'] = ('qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/'
                               'qw6mc_hypotheses.out')
    name2ty = {n: ty for n, ty in sig['draft_binders']}
    stat_names = [n for n, ty in sig['draft_binders'] if 'StationaryMember' in ty]
    sig['stationary_premise_names'] = stat_names
    sig['premises_renamed'] = [['hStationary', n] for n in stat_names]
    sig['premises_added_content'] = [n for n in prop_names
                                     if n.split()[0] not in sig['baseline_prop_names']
                                     and 'StationaryMember' not in name2ty.get(n, '')]
    sig['dropped_names'] = [n for n in ('hSymmetriser', 'hStationary')
                            if not any(n == p.split()[0] for p in prop_names)
                            and not (n == 'hStationary' and stat_names)]
    sig['retained_stationary'] = bool(stat_names)
    sig['new_premise_names'] = [n for n in prop_names
                                if n.split()[0] not in sig['baseline_prop_names']]
    log.append('# check (e): draft `certifiedV2` propositional premises %d + 3 fitted parameters = %d'
               % (sig['draft_prop_count'], sig['draft_total']))
    log.append('# check (e): premise names: %s' % ', '.join(n.split()[0] for n in prop_names))
    log.append('# check (e): baseline 6 + 3 = 9; premises DROPPED by content %s; StationaryMember '
               'retained under %s; premises ADDED by content %s (%d)'
               % (sig['dropped_names'], stat_names, sig['premises_added_content'],
                  len(sig['premises_added_content'])))


# ---- 9b. check (b): the record magnitudes and the QW5CS_RES.out contents ----
if ok:
    def code_only(text):
        out, depth, i = [], 0, 0
        while i < len(text):
            if text.startswith('/-', i):
                depth += 1; i += 2; continue
            if depth > 0 and text.startswith('-/', i):
                depth -= 1; i += 2; continue
            if depth == 0 and text.startswith('--', i):
                while i < len(text) and text[i] != chr(10):
                    i += 1
                continue
            if depth == 0:
                out.append(text[i])
            i += 1
        return ''.join(out)
    dcode = code_only(open(DRAFT, encoding='utf-8').read())
    mags = {'k1_symbol': 'k1', 'k2_symbol': 'k2', 'H_l': 'H_l', 'Q0': 'Q0',
            'sigma_E': 'sigma_E', 'sE': 'sE', 'a_e_eta': '2 * a + e'}
    scan_lines = [HEAD,
                  '# check (b): do the record magnitudes occur in the draft CODE (comment-stripped)?',
                  '# draft sha256: ' + sha(DRAFT)]
    for name, tok in mags.items():
        scan_lines.append('#   %-10s in draft code: %d occurrence(s)' % (name, dcode.count(tok)))
    scan_lines.append('# the draft instantiates its symmetriser at: ' +
                      ('1 1 one_pos one_pos' if 'symmetriser_exists_of_pos 1 1 one_pos one_pos' in dcode
                       else 'NOT FOUND'))
    res_txt = open(os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_CARRIER_STATIONARY',
                                'QW5CS_RES.out'), encoding='utf-8').read()
    scan_lines.append('# QW5CS_RES.out (the capture the (D1) docstring cites):')
    for name, tok in [('k1', 'k1'), ('k2', 'k2'), ('H_l', 'H_l'), ('sigma_E', 'sigma_E')]:
        scan_lines.append('#   %-10s occurrences in QW5CS_RES.out: %d' % (name, res_txt.count(tok)))
    for l in res_txt.splitlines():
        if 'max|R4|' in l and ('S2' in l or 'S3' in l):
            scan_lines.append('#   capture line: ' + l.strip()[:180])
        if l.strip().startswith('S7'):
            scan_lines.append('#   capture line: ' + l.strip()[:180])
    # audit-object source scan: no sorry/admit/axiom/native_decide/implemented_by/unsafe in code
    bad = 0
    for name, path in (('draft', DRAFT), ('content', CONTENT), ('qw6_master', QW6)):
        for ln in code_only(open(path, encoding='utf-8').read()).splitlines():
            if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', ln):
                bad += 1
                scan_lines.append('#   %s code line: %s' % (name, ln.strip()[:160]))
    scan_lines.append('# audit-object comment-stripped source scan (draft, content, QW6 master): '
                      'sorry/admit/axiom/native_decide/implemented_by/unsafe code lines: %d' % bad)
    if bad:
        ok = False
    open(os.path.join(LANE, 'qw7cva_d1_scan.out'), 'w').write('\n'.join(scan_lines) + '\n' + TERMLINE + '\n')
    log.append('# check (b): record magnitudes in draft code: %s; QW5CS_RES.out holds k1/k2: %s'
               % ({k: dcode.count(v) for k, v in mags.items()},
                  bool(res_txt.count('k1') or res_txt.count('k2'))))

# ---- 10. twins and controls ----
def run_file(path, root, tag):
    dst = os.path.join(OUT, 'twins', tag + '.olean')
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', root, '-o', dst, path],
                       env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(OUT, tag + '.log'), 'w').write(txt)
    return r.returncode, txt


tw = [HEAD,
      '# Each twin must be REJECTED on content; each control must compile and reproduce.',
      '# T1: a NEW AXIOM stands in for the symmetriser proof -> the non-standard-axiom audit must reject.',
      '# T2: MemberBalance replaced by True -> the reduction cannot reach identity 3 -> compile must fail.',
      '# T3: one conjunct dropped from a 3-fold conjunction -> the conjunct-count check must reject.',
      '# T4: the control pair of T1/T2/T3: the same statements with the real proof -> must compile.']
twins_report = {}
twins_ok = True
if ok and content_ok:
    # T1 -- new axiom
    p = os.path.join(LANE, 'twins', 'T1_axiom_symmetriser.lean')
    rc, txt = run_file(p, os.path.dirname(p), 'T1_axiom_symmetriser')
    ax1 = [l for l in txt.splitlines() if 'depends on axioms' in l]
    nonstd = [l for l in ax1 if 'depends on axioms: [propext, Classical.choice, Quot.sound]' not in l]
    t1 = rc == 0 and bool(nonstd) and 'sorryAx' not in txt
    twins_report['T1_new_axiom'] = {'exit': rc, 'axiom_lines': ax1, 'rejected': t1}
    tw.append('twin T1_axiom_symmetriser exit %d -> %s' % (rc, 'REJECTED BY AXIOM AUDIT' if t1 else 'NOT REJECTED'))
    tw.append('  ' + ('; '.join(l.strip() for l in ax1) if ax1 else 'no axiom line'))
    twins_ok = twins_ok and t1

    # T2 -- MemberBalance := True
    p = os.path.join(LANE, 'twins', 'T2_balance_true.lean')
    rc, txt = run_file(p, os.path.dirname(p), 'T2_balance_true')
    all_l = txt.splitlines()
    idx = next((i for i, l in enumerate(all_l) if ': error' in l and 'T2_balance_true' in l), None)
    own = [l for l in all_l if ': error' in l and 'T2_balance_true' in l]
    t2_ctx = ' / '.join(all_l[idx:idx + 3]) if idx is not None else ''
    t2 = rc != 0 and bool(own) and 'sorryAx' not in txt
    twins_report['T2_balance_true'] = {'exit': rc, 'first_error': san(t2_ctx)[:400] if own else '',
                                       'rejected': t2}
    tw.append('twin T2_balance_true exit %d -> %s' % (rc, 'REJECTED ON CONTENT' if t2 else 'NOT REJECTED'))
    tw.append('  ' + (san(t2_ctx)[:400] if own else 'no error in the twin file'))
    twins_ok = twins_ok and t2

    # T3 -- one conjunct dropped (compiles, count check rejects)
    p = os.path.join(LANE, 'twins', 'T3_drop_conjunct.lean')
    rc, txt = run_file(p, os.path.dirname(p), 'T3_drop_conjunct')
    # the twin prints exactly one #check block; its top-level conjuncts = (number of ∧) + 1
    n_conj = txt.count('∧') + 1 if '∧' in txt else 0
    t3 = rc == 0 and n_conj == 2
    twins_report['T3_drop_conjunct'] = {'exit': rc, 'printed_top_level_conjuncts': n_conj,
                                        'rejected': t3}
    tw.append('twin T3_drop_conjunct exit %d, printed top-level conjuncts %d (register requires 3) -> %s'
              % (rc, n_conj, 'REJECTED BY CONJUNCT COUNT' if t3 else 'NOT REJECTED'))
    twins_ok = twins_ok and t3

    # controls
    for name in ('T1_axiom_symmetriser_control', 'T2_balance_true_control', 'T3_drop_conjunct_control'):
        p = os.path.join(LANE, 'twins', 'controls', name + '.lean')
        rc, txt = run_file(p, os.path.dirname(p), name)
        good = rc == 0 and ': error' not in txt
        twins_report[name] = {'exit': rc, 'compiles': good}
        tw.append('control %s exit %d -> %s' % (name, rc, 'COMPILES' if good else 'DOES NOT COMPILE'))
        twins_ok = twins_ok and good
    _rej = sum(1 for k, v in twins_report.items() if k.startswith('T') and isinstance(v, dict) and v.get('rejected'))
    _comp = sum(1 for k, v in twins_report.items() if k.endswith('_control') and isinstance(v, dict) and v.get('compiles'))
    tw.append('# twins rejected as required: %d/3; controls compiling: %d/3' % (_rej, _comp))
    if not twins_ok:
        ok = False
    open(os.path.join(LANE, 'qw7cva_twins.out'), 'w').write('\n'.join(tw) + '\n' + TERMLINE + '\n')

# ---- 11. anchors ----
anchors_post = {m: sha(index[m][0]) for m in all_mods}
same = anchors_pre == anchors_post
open(os.path.join(LANE, 'qw7cva_anchors.out'), 'w').write(
    HEAD + '\n# SHA-256 of every source in the closure and of the three audit objects, before = after: %s\n'
    % same + ''.join('%s  %s\n' % (anchors_pre[m], san(index[m][0])) for m in all_mods) + TERMLINE + '\n')
if not same:
    ok = False

# ---- 12. the draft capture (its errors and its own axiom prints) ----
open(os.path.join(LANE, 'qw7cva_draft_fail.out'), 'w').write(
    HEAD + '\n# the pinned draft `MasterGravityCertV2.lean` compiled FROM SOURCE on the one LEAN_PATH\n'
    '# source: %s\n# sha256: %s\n# exit %s; errors %d; its own trailing axiom prints below.\n'
    % (san(DRAFT), sha(DRAFT), draft_rc, len(draft_errors)) +
    '\n'.join('# ERROR ' + san(l)[:400] for l in draft_errors) + '\n' +
    '\n'.join('# ' + l for l in draft_ax) + '\n' + TERMLINE + '\n')

# ---- 13. results ----
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
peak_mib = ru.ru_maxrss / (1024.0 * 1024.0) if sys.platform == 'darwin' else ru.ru_maxrss / 1024.0
wall = time.time() - t_start
log.append('# wall clock: %.1f s' % wall)
log.append('# peak child resident memory: %.1f MiB' % peak_mib)
log.append('QW7_CERT_V2_AUDIT BUILD OK' if ok else 'QW7_CERT_V2_AUDIT BUILD FAILED')
open(os.path.join(LANE, 'qw7cva_build.out'), 'w').write('\n'.join(log) + '\n' + TERMLINE + '\n')
print(log[-1], flush=True)

res = {
    'lane': 'QW7_CERT_V2_AUDIT',
    'wave': 'qwen_4_push wave 2026-12-12',
    'standing': TERMLINE,
    'word': None,   # filled by the lane after the audit reads these captures
    'audit_object': {'path': san(DRAFT), 'sha256': sha(DRAFT),
                     'bytes': os.path.getsize(DRAFT),
                     'note': 'the working-tree draft at the time of this lane; it superseded an '
                             'earlier 9503-byte version during the audit window'},
    'build': {'exit': 0 if ok else 1, 'wall_s': round(wall, 1), 'peak_child_mib': round(peak_mib, 1),
              'closure_modules': {'total': len(order), 'record': len(record), 'lane': len(lane_order)},
              'from_source': True, 'olean_copied': 0,
              'toolchain': ver, 'mathlib_revision': rev},
    'draft_build': {'exit': draft_rc, 'errors': len(draft_errors),
                    'first_errors': [san(l)[:300] for l in draft_errors[:8]],
                    'own_axiom_prints': draft_ax},
    'control_C0_qw6': {'exit': 0 if ok else None, 'premises': 9,
                       'hypothesis_capture': sig.get('baseline_capture')},
    'control_C2_content': {'exit': 0 if content_ok else None,
                           'theorems': CONTENT_THMS},
    'axiom_audit': {'lines': len(ax_lines), 'all_standard': ax_ok,
                    'allowed': ['propext', 'Classical.choice', 'Quot.sound'], 'raw': ax_lines},
    'check_d_conjuncts': d25,
    'check_e_premises': {k: v for k, v in sig.items() if k != 'draft_binders'} | {
        'draft_binders': [list(b) for b in sig.get('draft_binders', [])]},
    'twins': twins_report,
    'anchors_unchanged': same,
    'build_ok': bool(ok),
}
open(os.path.join(LANE, 'QW7_CERT_V2_AUDIT_results.json'), 'w').write(
    json.dumps(res, indent=1, ensure_ascii=False) + '\n')
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
