#!/usr/bin/env python3
"""QW8_WIRE_K12 — the Lean build of record. qwen_4_push wave 2026-12-12.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

usage: python3 build_qw8.py <empty folder outside the repository>

Compiles, FROM SOURCE and one Lean process at a time, the whole import closure of the lane's two
modules (`QW8_Counts.lean`, `QW8_K12_Wire.lean`) — the QW6 master, the QW7D K12 module, the
record modules they reach (QW5_J_Form and the 25 component lanes) — with the record's own lake
build folder OFF `LEAN_PATH` and **no olean copied in** from any lane or earlier build. Then:

  * the axiom audit: `#print axioms` on `certifiedV3`, `k12_witnesses_pinned`,
    `symmetriser_record_master`, `certified` and all 25 conjuncts, plus an environment walk
    (`#audit_axioms`) over `TheoryOfGravity` and over `QW7D`, so no theorem can hide;
  * the counts: `#premises` (explicit binders) and `#conjuncts` (top-level `And` nodes) for the
    master (must be 9 / 25) and for `certifiedV3` (must be 8 / 26), printed in one capture;
  * the verbatim check: the 25-conjunct block of `certifiedV3` against QW6's own text (normalised
    comparison must be a 100.00 % prefix of the master conclusion);
  * the twins (each must fail ON CONTENT: T1 to compile, T2 by the premise counter at 9, T3 by
    the conjunct counter at 25) and the controls (C1 reproduces the old master: 9 premises,
    26 axiom lines; C2 the K12 instantiation; C3 the real `certifiedV3`: 8 / 26);
  * the anchors (sha256 before = after of every source in the closure), the lane source scan
    (0 sorry/admit/axiom/native_decide/unsafe) and peak resident memory.

Writes qw8_build.out, qw8_axioms.out, qw8_counts.out, qw8_statements.out, qw8_twins.out,
qw8_anchors.out into the lane folder. Exit 0 and the line QW8 BUILD OK only if everything holds.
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
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else ''

LINE = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

HEAD = ('# QW8_WIRE_K12 Lean build. qwen_4_push wave 2026-12-12. Information only; adopts nothing; '
        'changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')

if not OUT or OUT.startswith('--') or (os.path.exists(OUT) and os.listdir(OUT)):
    raise SystemExit('usage: python3 build_qw8.py <empty folder outside the repository>')


def san(s):
    return (s.replace(REPO + '/', '').replace(OUT, '<out>')
             .replace(os.path.expanduser('~'), '<home>'))


# ---------------------------------------------------------------- module index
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
             os.path.join(REPO, 'closure_2026_12_11', 'GCW1_gravity_certificate_witness',
                          'gravcert_src')]
flat_dirs += sorted(glob.glob(os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', '*')))
flat_dirs += sorted(glob.glob(os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', '*', 'scripts')))
flat_dirs += sorted(glob.glob(os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_11', '*')))
flat_dirs += sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*')))
flat_dirs += sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_10', '*')))
ambiguous = {}
for d in flat_dirs:
    if not os.path.isdir(d):
        continue
    for p in sorted(glob.glob(os.path.join(d, '*.lean'))):
        name = os.path.basename(p)[:-5]
        if name in index:
            if index[name][0] != p and hashlib.sha256(open(p, 'rb').read()).digest() != \
                    hashlib.sha256(open(index[name][0], 'rb').read()).digest():
                ambiguous.setdefault(name, [index[name][0]]).append(p)
            continue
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


lane_mods = ['QW8_Counts', 'QW8_K12_Wire']
order, seen, used_amb, missing = [], set(), set(), set()


def visit(m, stack=()):
    if m in seen:
        return
    if m not in index:
        missing.add(m)
        return
    if m in stack:
        raise SystemExit('import cycle at ' + m)
    for i in imports(index[m][0]):
        if i == 'Lean' or i.startswith('Mathlib') or i.startswith('Lean.'):
            continue
        visit(i, stack + (m,))
    seen.add(m)
    order.append(m)
    if m in ambiguous:
        used_amb.add(m)


for m in lane_mods:
    visit(m)
if missing:
    raise SystemExit('missing modules: ' + ', '.join(sorted(missing)))
record = [m for m in order if m not in lane_mods]
lane_order = [m for m in order if m in lane_mods]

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


anchors_pre = {m: sha(index[m][0]) for m in record}

log = [HEAD,
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + rev,
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is "
       'NOT on the path',
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start',
       '# import closure: %d record modules + %d lane modules; OLEANS COPIED: 0 (every module '
       'compiled from its own source in this run)' % (len(record), len(lane_order)),
       '# names with two different sources among those used: ' + (', '.join(sorted(used_amb)) or 'none'),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path>']
ok = True
T0 = time.time()
AX = []
copied = 0


def compile_mod(m, path, root, dst=None):
    dst = dst or os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst) or OUT, exist_ok=True)
    t0 = time.time()
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', root, '-o', dst, path], env=env,
                       capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(OUT, m.replace('.', '_') + '.log'), 'w').write(txt)
    return r.returncode, time.time() - t0, txt


for sec, mods in (('## record modules (from source, no copy)', record), ('## lane modules', lane_order)):
    log.append(sec)
    for m in mods:
        path, root = index[m]
        rc, dt, txt = compile_mod(m, path, root)
        ne = len(re.findall(r': error', txt))
        ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
        log.append('%s exit %d %.1fs errors %d sorry-warnings %d source %s'
                   % (m, rc, dt, ne, ns, san(path)))
        print(log[-1], flush=True)
        if rc != 0 or (m in lane_mods and ns) or 'sorryAx' in txt:
            ok = False
        if m in lane_mods:
            AX += [l for l in txt.splitlines() if 'depends on axioms' in l]
        if rc != 0:
            break
    if not ok:
        break


def info_lines(txt):
    out = []
    for l in txt.splitlines():
        m = re.search(r'(PREMISES .*|CONJUNCTS .*|AUDIT .*|depends on axioms: \[[^]]*\]|does not depend on any axioms)', l)
        if m:
            out.append(m.group(1))
    return out


def parse_counts(lines):
    prem, conj = {}, {}
    for l in lines:
        m = re.match(r'PREMISES (\S+) explicit (\d+) implicit (\d+)', l)
        if m:
            prem[m.group(1)] = (int(m.group(2)), int(m.group(3)))
        m = re.match(r'CONJUNCTS (\S+) top-level (\d+)', l)
        if m:
            conj[m.group(1)] = int(m.group(2))
    return prem, conj


# ---------------------------------------------------------------- axiom audit
ax_all = []
if ok:
    ax = os.path.join(OUT, 'QW8_AxAll.lean')
    open(ax, 'w').write('import QW8_K12_Wire\nimport QW8_Counts\n\nopen Lean Elab Command\n' + r'''
#audit_axioms TheoryOfGravity
#audit_axioms QW7D
#print axioms TheoryOfGravity.certifiedV3
#print axioms TheoryOfGravity.k12_witnesses_pinned
#print axioms TheoryOfGravity.symmetriser_record_master
#print axioms TheoryOfGravity.certified
''' + ''.join('#print axioms %s\n' % t for t in [
        'QW5.S2bMulti.existsUniqueMin_of_bounded', 'Spine4.S2b.formB_flux_lower',
        'Spine4.S2b.formB_bregman_lower', 'QW5.S2bBuild.poincareTest_iff_poincareCC',
        'QW5.S2bClose.wlsc', 'QW5.S2bClose.poincareTest', 'QW5.S2bClose.strictConvexQ',
        'QW5.S2bClose.midpointGap', 'QW5.Wseq.existsUniqueMin', 'QW5.Wseq.weakSeqCompact',
        'QW5B7L.exists_two_roots', 'QW5B7L.no_unit_rate_clock',
        'QW5ShortTime.shortTimeCoupledSolution_of_methodOfLines',
        'QW5Chain5.localMovingContinuation_of_coupledSolution',
        'QW5Chain5.exists_moving_continuation', 'QW5Chain5.certificate_on_continuation',
        'Astra63.Bridge.frozen', 'Astra63.Unheld.snapshot', 'QW5CertMotion.surface_law_static',
        'QW5CertMotion.z_inequality_flux', 'QW5HS.health_iff', 'QW5R5.erad_closed',
        'QW5.S14bT.frozen_identity_imp_inner_term_zero',
        'QW5EF.T5_growth_bound_galaxy_discharged', 'QW5PE.forceLaw_of_elP']))
    rc, dt, txt = compile_mod('QW8_AxAll', ax, OUT)
    ax_all = info_lines(txt)
    summary = [l for l in ax_all if l.startswith('AUDIT')]
    log.append('QW8_AxAll exit %d %.1fs; %s' % (rc, dt, '; '.join(summary) if summary else 'no summary'))
    bad_ax = [l for l in ax_all if 'depends on axioms' in l and
              'depends on axioms: [propext, Classical.choice, Quot.sound]' not in l]
    n_ax = len([l for l in ax_all if 'depends on axioms' in l or 'does not depend' in l])
    log.append('# axiom lines: %d; non-standard: %d' % (n_ax, len(bad_ax)))
    if rc != 0 or 'sorryAx' in txt or bad_ax or \
            not any(l.endswith('non-standard 0') for l in summary):
        ok = False
    open(os.path.join(LANE, 'qw8_axioms.out'), 'w').write(
        HEAD + '\n# `#print axioms` for the wired variant, the K12 theorems, the master and all 25 '
        'conjuncts;\n# plus an environment walk (#audit_axioms) over TheoryOfGravity and QW7D\n'
        + '\n'.join(ax_all) + '\n' + LINE + '\n')

# ---------------------------------------------------------------- the counts (before/after)
counts_lines = []
if ok:
    cp = os.path.join(OUT, 'QW8_CountsProbe.lean')
    open(cp, 'w').write('import QW8_K12_Wire\nimport QW8_Counts\n\n'
                        '#mark master_before\n'
                        '#check TheoryOfGravity.certified\n'
                        '#premises TheoryOfGravity.certified\n'
                        '#conjuncts TheoryOfGravity.certified\n'
                        '#mark v3_after\n'
                        '#check TheoryOfGravity.certifiedV3\n'
                        '#premises TheoryOfGravity.certifiedV3\n'
                        '#conjuncts TheoryOfGravity.certifiedV3\n'
                        '#mark witnesses\n'
                        '#check TheoryOfGravity.k12_witnesses_pinned\n'
                        '#check QW7D.k1Rec_value\n#check QW7D.k2Rec_value\n'
                        '#check QW7D.Hrec_value\n#check QW7D.Hrec_ne_one\n')
    rc, dt, txt = compile_mod('QW8_CountsProbe', cp, OUT)
    counts_lines = [l for l in txt.splitlines()
                    if l and not l.startswith('QW8_CountsProbe.lean')]
    prem, conj = parse_counts(info_lines(txt))
    c_before = prem.get('TheoryOfGravity.certified')
    c_after = prem.get('TheoryOfGravity.certifiedV3')
    j_before = conj.get('TheoryOfGravity.certified')
    j_after = conj.get('TheoryOfGravity.certifiedV3')
    log.append('# premises: master explicit %s, certifiedV3 explicit %s; conjuncts: master %s, '
               'certifiedV3 %s' % (c_before, c_after, j_before, j_after))
    if rc != 0 or c_before is None or c_after is None:
        ok = False
    else:
        if c_before[0] != 9 or j_before != 25:
            log.append('# CONTROL FAILED: the master does not reproduce 9 premises / 25 conjuncts')
            ok = False
        if c_after[0] != 8 or j_after != 26:
            log.append('# GATE FAILED: certifiedV3 does not print 8 premises / 26 conjuncts')
            ok = False
    # the printed signature of certifiedV3 must NOT carry hSymmetriser and must carry the five
    # kept premises; the master's signature must still carry it (the before-signature)
    seg, cur = {}, None
    for l in counts_lines:
        mm = re.match(r'MARK (\S+)', l)
        if mm:
            cur = mm.group(1)
            seg[cur] = []
            continue
        if cur:
            seg[cur].append(l)
    sig_v3 = ' '.join(' '.join(seg.get('v3_after', [])).split())
    sig_master = ' '.join(' '.join(seg.get('master_before', [])).split())
    kept = ['hLam', 'hkappa', 'hshare', 'hC1Slice', 'hStationary']
    gate_sig = ('hSymmetriser' not in sig_v3 and all(k in sig_v3 for k in kept)
                and 'hSymmetriser : TheoryOfGravity.SymmetriserExists' in sig_master)
    log.append('# signature gate: hSymmetriser absent from certifiedV3 and present in the master: %s'
               % gate_sig)
    if not gate_sig:
        ok = False
    open(os.path.join(LANE, 'qw8_counts.out'), 'w').write(
        HEAD + '\n# the printed signatures and the two counters: master (before) and certifiedV3 (after)\n'
        '# #premises counts EXPLICIT binders of the constant type (the premises; the implicit data\n'
        '# binders Qm Cm eta u1 u2 are counted separately); #conjuncts counts top-level And nodes.\n'
        + '\n'.join(counts_lines) + '\n' + LINE + '\n')
    open(os.path.join(LANE, 'qw8_statements.out'), 'w').write(
        HEAD + '\n# the printed statements of the wired variant and its witnesses\n'
        + '\n'.join(counts_lines) + '\n' + LINE + '\n')

# ---------------------------------------------------------------- the verbatim block check
vb = []
if ok:
    qw6 = os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW6_MASTER_CERT',
                       'MasterGravityCert.lean')
    mine = os.path.join(LANE, 'QW8_K12_Wire.lean')

    def norm(s):
        s = re.sub(r'--[^\n]*', '', s)
        s = re.sub(r'\s+', ' ', s)
        return s.strip()

    def block_of(path, wrapped):
        ls = open(path, encoding='utf-8').read().splitlines()
        try:
            i = next(k for k, l in enumerate(ls)
                     if l.strip() == '(hStationary : StationaryMember Qm Cm eta u1 u2) :')
        except StopIteration:
            return None
        if wrapped:
            # the wired statement wraps the block as  '(' <block> ')' ∧ SymmetriserExists
            if i + 1 >= len(ls) or ls[i + 1].strip() != '(':
                return None
            j = next(k for k in range(i + 2, len(ls)) if ls[k].strip() == ') \u2227')
            return norm('\n'.join(ls[i + 2:j]))
        j = next(k for k in range(i + 1, len(ls)) if ls[k].rstrip().endswith(':= by'))
        blk = ls[i + 1:j + 1]
        t = blk[-1]
        blk[-1] = t[:t.rindex(':= by')].rstrip()
        return norm('\n'.join(blk))

    a, b = block_of(qw6, False), block_of(mine, True)
    same = a is not None and b is not None and a == b
    vb.append('# the 25-conjunct block of certifiedV3 vs the conclusion of TheoryOfGravity.certified:')
    vb.append('# QW6 normalised length %s chars; QW8 normalised length %s chars; identical: %s'
              % (len(a) if a else 'NA', len(b) if b else 'NA', same))
    vb.append('# (the QW8 block is generated from the QW6 file by make_qw8_wire.py; a 100.00 %% '
              'prefix means no conjunct was dropped, weakened or restated)')
    log.append('# verbatim 25-conjunct block: %s' % ('identical' if same else 'DIFFERS'))
    if not same:
        ok = False

# ---------------------------------------------------------------- source scan
bad = 0
scanned = []
for p in [os.path.join(LANE, 'QW8_Counts.lean'), os.path.join(LANE, 'QW8_K12_Wire.lean')] + \
         sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean'))) + \
         sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean'))):
    scanned.append(os.path.relpath(p, LANE))
    txt = open(p, encoding='utf-8').read()
    txt = re.sub(r'/-.*?-/', '', txt, flags=re.S)
    for ln in txt.splitlines():
        code = ln.split('--')[0]
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code):
            bad += 1
log.append('# lane source scan (%d files: %s): sorry / admit / axiom / native_decide / unsafe / '
           'implemented_by code lines: %d' % (len(scanned), ', '.join(scanned), bad))
if bad:
    ok = False

# ---------------------------------------------------------------- twins and controls
tw = [HEAD,
      '# TWINS must fail ON CONTENT: T1 to compile (error inside the twin); T2 by the premise',
      '# counter (printed 9, the frozen gate is 8); T3 by the conjunct counter (printed 25, the',
      '# frozen gate is 26). CONTROLS must compile and print their frozen counts.']
nt = nc = 0


def run_one(p):
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env,
                       capture_output=True, text=True)
    txt = r.stdout + r.stderr
    errs = [l for l in txt.splitlines() if ': error' in l]
    return r.returncode, txt, errs


if ok:
    # T1: must fail to compile, error inside the file
    p = os.path.join(LANE, 'twins', 'T1_k12_k1_zero.lean')
    name = os.path.basename(p)[:-5]
    rc, txt, errs = run_one(p)
    own = [l for l in errs if name in l and 'unknown module' not in l and 'object file' not in l]
    good = rc != 0 and bool(own)
    nt += good
    tw.append('T %-34s exit %d errors %d own-file errors %d  %s'
              % (name, rc, len(errs), len(own), 'REJECTED (error inside the twin)' if good
                 else 'TWIN DID NOT FAIL - CRITERIA WRONG'))
    tw.append('    first: ' + san(own[0].strip() if own else (errs[0].strip() if errs else '(none)')))
    if not good:
        ok = False
    # T2: compiles, but the premise counter must read 9 (not 8)
    p = os.path.join(LANE, 'twins', 'T2_premise_retained.lean')
    name = os.path.basename(p)[:-5]
    rc, txt, errs = run_one(p)
    prem, conj = parse_counts(info_lines(txt))
    pr = prem.get('TW8.certifiedV3_premise_kept')
    cj = conj.get('TW8.certifiedV3_premise_kept')
    good = rc == 0 and not errs and pr is not None and pr[0] == 9 and cj == 26
    nt += good
    tw.append('T %-34s exit %d errors %d premises %s conjuncts %s  %s'
              % (name, rc, len(errs), pr[0] if pr else 'NA', cj if cj else 'NA',
                 'REJECTED by G3 (premise count 9 != 8)' if good
                 else 'TWIN DID NOT FAIL - CRITERIA WRONG'))
    if not good:
        ok = False
    # T3: compiles, but the conjunct counter must read 25 (not 26)
    p = os.path.join(LANE, 'twins', 'T3_drop_conjunct.lean')
    name = os.path.basename(p)[:-5]
    rc, txt, errs = run_one(p)
    prem, conj = parse_counts(info_lines(txt))
    pr = prem.get('TW8.certifiedV3_drop_conjunct')
    cj = conj.get('TW8.certifiedV3_drop_conjunct')
    good = rc == 0 and not errs and cj == 25 and pr is not None and pr[0] == 8
    nt += good
    tw.append('T %-34s exit %d errors %d premises %s conjuncts %s  %s'
              % (name, rc, len(errs), pr[0] if pr else 'NA', cj if cj else 'NA',
                 'REJECTED by G3 (conjunct count 25 != 26)' if good
                 else 'TWIN DID NOT FAIL - CRITERIA WRONG'))
    if not good:
        ok = False
    tw.append('# twins rejected on content: %d/3' % nt)

    # C1: the OLD master reproduced: 9 premises, 26 axiom lines, all standard
    p = os.path.join(LANE, 'twins', 'controls', 'C1_old_master_reproduced.lean')
    name = os.path.basename(p)[:-5]
    rc, txt, errs = run_one(p)
    prem, conj = parse_counts(info_lines(txt))
    pr = prem.get('TheoryOfGravity.certified')
    cj = conj.get('TheoryOfGravity.certified')
    axl = [l for l in info_lines(txt) if 'depends on axioms' in l or 'does not depend' in l]
    axstd = [l for l in axl if 'depends on axioms: [propext, Classical.choice, Quot.sound]' in l]
    good = rc == 0 and not errs and pr is not None and pr[0] == 9 and cj == 25 \
        and len(axl) == 26 and len(axstd) == 26
    nc += good
    tw.append('C %-34s exit %d errors %d premises %s conjuncts %s axiom-lines %d (standard %d)  %s'
              % (name, rc, len(errs), pr[0] if pr else 'NA', cj if cj else 'NA', len(axl),
                 len(axstd), 'COMPILES; OLD MASTER REPRODUCED (9, 26)' if good
                 else 'CONTROL FAILED'))
    if not good:
        ok = False
    # C2: the K12 instantiation at the record's numbers
    p = os.path.join(LANE, 'twins', 'controls', 'C2_k12_instantiation.lean')
    name = os.path.basename(p)[:-5]
    rc, txt, errs = run_one(p)
    axl = [l for l in info_lines(txt) if 'depends on axioms' in l or 'does not depend' in l]
    axstd = [l for l in axl if 'depends on axioms: [propext, Classical.choice, Quot.sound]' in l]
    good = rc == 0 and not errs and len(axl) == 3 and len(axstd) == 3
    nc += good
    tw.append('C %-34s exit %d errors %d axiom-lines %d (standard %d)  %s'
              % (name, rc, len(errs), len(axl), len(axstd),
                 'COMPILES (k1 = 1, k2 = 1/8, H = diag(1,8) != I)' if good else 'CONTROL FAILED'))
    if not good:
        ok = False
    # C3: the real certifiedV3: 8 premises, 26 conjuncts
    p = os.path.join(LANE, 'twins', 'controls', 'C3_real_v3.lean')
    name = os.path.basename(p)[:-5]
    rc, txt, errs = run_one(p)
    prem, conj = parse_counts(info_lines(txt))
    pr = prem.get('TheoryOfGravity.certifiedV3')
    cj = conj.get('TheoryOfGravity.certifiedV3')
    axl = [l for l in info_lines(txt) if 'depends on axioms' in l or 'does not depend' in l]
    axstd = [l for l in axl if 'depends on axioms: [propext, Classical.choice, Quot.sound]' in l]
    good = rc == 0 and not errs and pr is not None and pr[0] == 8 and cj == 26 \
        and len(axl) == 3 and len(axstd) == 3
    nc += good
    tw.append('C %-34s exit %d errors %d premises %s conjuncts %s axiom-lines %d (standard %d)  %s'
              % (name, rc, len(errs), pr[0] if pr else 'NA', cj if cj else 'NA', len(axl),
                 len(axstd), 'COMPILES (8 premises, 26 conjuncts)' if good else 'CONTROL FAILED'))
    if not good:
        ok = False
    tw.append('# controls: %d/3 compile with their frozen counts' % nc)
    open(os.path.join(LANE, 'qw8_twins.out'), 'w').write('\n'.join(tw) + '\n' + LINE + '\n')
    log.append('# twins rejected on content: %d/3; controls: %d/3' % (nt, nc))

# ---------------------------------------------------------------- anchors
anchors_post = {m: sha(index[m][0]) for m in record}
same_src = anchors_pre == anchors_post
CITED = {
    'QW6_MASTER_CERT/MasterGravityCert.lean (the master; its 25-conjunct conclusion is copied verbatim)':
        'qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean',
    'QW6_MASTER_CERT/REPORT.md (9 premises, 25 conjuncts, 26 axiom lines)':
        'qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/REPORT.md',
    'QW7D_K12_QSLOT/QW7D_K12.lean (k1Rec = 1, k2Rec = 1/8, Hrec = diag(1,8), Hrec != I)':
        'qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_K12.lean',
    'QW7D_K12_QSLOT/REPORT.md (D1 DISCHARGED at the record numbers; 9 -> 8 when wired)':
        'qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/REPORT.md',
    'QW7D_K12_QSLOT/QW7D_K12_QSLOT_results.json':
        'qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_K12_QSLOT_results.json',
    'QW7_CERT_V2_AUDIT/REPORT.md (why the V2 draft failed: the vacuous k1 = k2 = 1 discharge)':
        'qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/REPORT.md',
    'QW5_J_FORM/scripts/QW5_J_Form.lean (QW5JF.Hred_posDef, Hred_mul_Gred, kinG)':
        'qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/scripts/QW5_J_Form.lean',
    'AGENTS_2026_12_11/BRIEF.md (house rules)': 'qwen_4_push/AGENTS_2026_12_11/BRIEF.md',
    'AGENTS_2026_12_12/WAVE5.md (wave rules, the termination line)':
        'qwen_4_push/AGENTS_2026_12_12/WAVE5.md',
}
an = [HEAD, '# sha256 anchors. Read-only: every file below is cited, none is edited by this lane.']
for k, rel in CITED.items():
    an.append('%-92s %s  %s' % (k, sha(os.path.join(REPO, rel)), rel))
an.append('# SHA-256 of every source in the import closure, before = after: %s' % same_src)
for m in sorted(anchors_pre):
    an.append('%-40s %s' % (m, anchors_pre[m]))
an += vb
open(os.path.join(LANE, 'qw8_anchors.out'), 'w').write('\n'.join(an) + '\n' + LINE + '\n')
log.append('# anchors: %d closure sources + %d cited record files, %s'
           % (len(anchors_pre), len(CITED), 'unchanged' if same_src else 'CHANGED'))
if not same_src:
    ok = False

# ---------------------------------------------------------------- the log and the JSON
peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
peak_mb = peak / (1024 * 1024) if peak > 1e7 else peak / 1024.0     # macOS: bytes
log.append('# wall clock %.1f s; peak child RSS %.1f MiB' % (time.time() - T0, peak_mb))
log.append('# oleans copied in: %d (rule: build from source, record lake off the path)' % copied)
log.append('# result: ' + ('QW8 BUILD OK' if ok else 'QW8 BUILD FAILED'))
if ok:
    print('QW8 BUILD OK')
open(os.path.join(LANE, 'qw8_build.out'), 'w').write('\n'.join(log) + '\n' + LINE + '\n')

res = {
    'lane': 'QW8_WIRE_K12',
    'wave': 'qwen_4_push wave 2026-12-12',
    'standing': 'kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.',
    'word': 'WIRED (8 premises)' if ok else 'NOT-WIRED (exact failing gate in qw8_build.out)',
    'module': 'QW8_K12_Wire.lean',
    'theorem': 'TheoryOfGravity.certifiedV3',
    'premises_before': 9,
    'premises_after': 8,
    'conjuncts_before': 25,
    'conjuncts_after': 26,
    'premise_count_measured': {'master': c_before, 'certifiedV3': c_after} if ok and 'c_before' in dir() else None,
    'witnesses': {'k1': '1', 'k2': '1/8', 'H_red': 'diag(1, 8)', 'H_red_ne_one': True},
    'k12_theorem_used': 'QW7D.symmetriser_record (QW7D_K12_QSLOT Part A)',
    'toolchain': ver,
    'mathlib_revision': rev,
    'lean_path': '<out>:<Mathlib and its dependencies>; record lake build folder OFF the path',
    'closure': {'record_modules': len(record), 'lane_modules': len(lane_order),
                'oleans_copied': copied},
    'build_from_source': True,
    'axiom_lines': len([l for l in ax_all if 'depends on axioms' in l or 'does not depend' in l]) if ok else None,
    'twins_rejected_on_content': nt,
    'controls_passing': nc,
    'wall_s': round(time.time() - T0, 1),
    'peak_rss_MB': round(peak_mb, 1),
    'termination': LINE,
}
json.dump(res, open(os.path.join(LANE, 'QW8_WIRE_K12_results.json'), 'w'), indent=1)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
