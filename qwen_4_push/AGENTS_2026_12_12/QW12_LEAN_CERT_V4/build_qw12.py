#!/usr/bin/env python3
"""QW12_LEAN_CERT_V4 — the Lean build of record. qwen_4_push wave 2026-12-12.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

usage: python3 -B build_qw12.py <empty folder outside the repository>

QW8's `build_qw8.py` pattern: compiles FROM SOURCE, one Lean process at a time (nice -n 10,
LEAN_NUM_THREADS=2), the whole import closure of the lane's two modules (`QW12_CertV4.lean`, Part A;
`EmpiricalClosureCert.lean`, Part B) plus the audit commands (`QW8_Counts`) and the control FRZ1.lean,
with the record's own lake build folder OFF `LEAN_PATH` and no olean copied in. Then:

  * axioms: `#print axioms` on every new theorem and `#audit_axioms` over `TheoryOfGravity` and
    `EmpiricalClosureCert` (every theorem in both namespaces);
  * counts: `#premises` / `#conjuncts` for certifiedV4 (frozen 2 explicit binders, 26 conjuncts),
    certifiedV3 (8 / 26), certifiedV3_of_V4 (8 / 26), the master (9 / 25);
  * the verbatim check of the 25-conjunct block (both copies in QW12_CertV4.lean) against QW6;
  * Part B: the printed derived tallies; the checker (B4) `check_qw12_card.py`;
  * twins T1-T3 and controls C1-C2 (criteria section 4); anchors; the lane source scan.

Writes qw12_build.out, qw12_axioms.out, qw12_counts.out, qw12_card.out, qw12_check.out,
qw12_twins.out, qw12_anchors.out and QW12_LEAN_CERT_V4_results.json into the lane folder.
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
HEAD = ('# QW12_LEAN_CERT_V4 Lean build. qwen_4_push wave 2026-12-12. Information only; adopts nothing; '
        'changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')
STD = 'depends on axioms: [propext, Classical.choice, Quot.sound]'

if not OUT or OUT.startswith('--') or OUT.startswith(REPO) or (os.path.exists(OUT) and os.listdir(OUT)):
    raise SystemExit('usage: python3 -B build_qw12.py <empty folder outside the repository>')


def san(s):
    return (s.replace(REPO + '/', '').replace(OUT, '<out>')
             .replace(os.path.expanduser('~'), '<home>'))


# ---------------------------------------------------------------- module index (QW8's)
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
for name, rel, root in [
        ('S2b.FormB', 'closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean',
         'closure_2026_12_11/SPINE4_lean_foundations'),
        ('EuclideanRay', 'closure_2026_12_11/SPINE4_lean_foundations/S14b/EuclideanRay.lean',
         'closure_2026_12_11/SPINE4_lean_foundations/S14b'),
        ('S14b_formdomain', 'deepseek_push/AGENTS_2026_12_10/SPINE3/S14b_formdomain.lean',
         'deepseek_push/AGENTS_2026_12_10/SPINE3'),
        ('FRZ1', 'closure_2026_12_08/FRZ1_record_freeze/FRZ1.lean',
         'closure_2026_12_08/FRZ1_record_freeze')]:
    index[name] = (os.path.join(REPO, rel), os.path.join(REPO, root))

imp_re = re.compile(r"^\s*(?:public\s+)?import\s+([A-Za-z0-9_.']+)", re.M)


def imports(path):
    return imp_re.findall(open(path, encoding='utf-8').read())


lane_mods = ['EmpiricalClosureCert', 'QW12_CertV4']
roots = ['QW8_Counts', 'FRZ1'] + lane_mods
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


for m in roots:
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
       '# import closure: %d record modules (incl. QW8_Counts, FRZ1) + %d lane modules; OLEANS COPIED: 0 '
       '(every module compiled from its own source in this run)' % (len(record), len(lane_order)),
       '# names with two different sources among those used: ' + (', '.join(sorted(used_amb)) or 'none'),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path>']
ok = True
T0 = time.time()
copied = 0
mod_txt = {}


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
        mod_txt[m] = txt
        ne = len(re.findall(r': error', txt))
        ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
        log.append('%s exit %d %.1fs errors %d sorry-warnings %d source %s'
                   % (m, rc, dt, ne, ns, san(path)))
        print(log[-1], flush=True)
        if rc != 0 or (m in lane_mods and ns) or 'sorryAx' in txt:
            ok = False
        if rc != 0:
            print(san(txt[:4000]))
            break
    if not ok:
        break


def info_lines(txt):
    out = []
    for l in txt.splitlines():
        m = re.search(r'(PREMISES .*|CONJUNCTS .*|AUDIT .*|depends on axioms: \[[^]]*\]|'
                      r'does not depend on any axioms)', l)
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


NEW_A = ['TheoryOfGravity.certifiedV4', 'TheoryOfGravity.certifiedV3_of_V4',
         'TheoryOfGravity.LamRecord_pos', 'TheoryOfGravity.certifiedV4_nonvacuous',
         'TheoryOfGravity.certifiedV4_instance', 'TheoryOfGravity.bsym_of_identity1',
         'TheoryOfGravity.stationaryMember_memberBalance', 'TheoryOfGravity.no_member_balance_record',
         'TheoryOfGravity.stationaryMember_record_void', 'TheoryOfGravity.stationaryMember_void_control',
         'TheoryOfGravity.certifiedV4_premise_free']
NEW_B = ['g0b_letter_fails_beside', 'g10b_can_letter_fails_beside', 'g10d_letter_fails_beside',
         'g13a_headline_beside', 'g15_between_lines_beside', 'seventeen_rows', 'g1_passes', 'g2_fails',
         'g3_passes', 'g4_passes', 'g5_passes', 'g6_passes', 'g7_passes', 'g9_passes', 'g10a_passes',
         'g10b_alt_passes', 'g10c_fails', 'g10_fails_through_g10c', 'g11a_fails', 'g11c_passes',
         'g11_fails_through_g11a', 'g12_passes', 'g13a_fails', 'g13_fails_through_g13a', 'g14_passes',
         'gateCard_canonical', 'gateCard_alt', 'fails_are', 'not_decided_are', 'no_go_is',
         'passes_are', 'passes_from_statistics', 'footings_agree_on_row_words',
         'gateCard_letter_canonical']
NEW_B = ['EmpiricalClosureCert.' + t for t in NEW_B]

# ---------------------------------------------------------------- axiom audit
ax_all = []
if ok:
    ax = os.path.join(OUT, 'QW12_AxAll.lean')
    open(ax, 'w').write('import QW12_CertV4\nimport EmpiricalClosureCert\nimport QW8_Counts\n\n'
                        '#audit_axioms TheoryOfGravity\n#audit_axioms EmpiricalClosureCert\n'
                        + ''.join('#print axioms %s\n' % t for t in NEW_A + NEW_B))
    rc, dt, txt = compile_mod('QW12_AxAll', ax, OUT)
    ax_all = info_lines(txt)
    summary = [l for l in ax_all if l.startswith('AUDIT')]
    bad_ax = [l for l in ax_all if 'depends on axioms' in l and STD not in l
              and not re.search(r'depends on axioms: \[(propext|Classical\.choice|Quot\.sound)'
                                r'(, (propext|Classical\.choice|Quot\.sound))*\]', l)]
    n_ax = len([l for l in ax_all if 'depends on axioms' in l or 'does not depend' in l])
    log.append('QW12_AxAll exit %d %.1fs; %s' % (rc, dt, '; '.join(summary) if summary else 'no summary'))
    log.append('# axiom lines (#print axioms on %d new theorems): %d; outside {propext, Classical.choice, '
               'Quot.sound}: %d' % (len(NEW_A + NEW_B), n_ax, len(bad_ax)))
    if rc != 0 or 'sorryAx' in txt or bad_ax or len(summary) != 2 or \
            not all(l.endswith('non-standard 0') for l in summary) or n_ax != len(NEW_A + NEW_B):
        ok = False
        log.append('# AXIOM GATE FAILED')
    open(os.path.join(LANE, 'qw12_axioms.out'), 'w').write(
        HEAD + '\n# `#print axioms` for every new theorem of Part A and Part B; the environment walks\n'
        '# (#audit_axioms) over TheoryOfGravity (the master, V3, V4, A2-A4) and EmpiricalClosureCert\n'
        + '\n'.join(ax_all) + '\n' + LINE + '\n')

# ---------------------------------------------------------------- counts and statements
counts_lines = []
cnt = {}
if ok:
    cp = os.path.join(OUT, 'QW12_CountsProbe.lean')
    probe = 'import QW12_CertV4\nimport QW8_Counts\n\n'
    for mk, t in [('v4', 'certifiedV4'), ('v3_control', 'certifiedV3'), ('v3_of_v4', 'certifiedV3_of_V4'),
                  ('master', 'certified'), ('v4_premise_free', 'certifiedV4_premise_free'),
                  ('v4_instance', 'certifiedV4_instance')]:
        probe += '#mark %s\n#check TheoryOfGravity.%s\n#premises TheoryOfGravity.%s\n' \
                 '#conjuncts TheoryOfGravity.%s\n' % (mk, t, t, t)
    probe += ('#mark a3_a4\n#check TheoryOfGravity.LamRecord\n#print TheoryOfGravity.LamRecord\n'
              '#check TheoryOfGravity.certifiedV4_nonvacuous\n'
              '#check TheoryOfGravity.stationaryMember_record_void\n'
              '#check TheoryOfGravity.no_member_balance_record\n'
              '#check TheoryOfGravity.stationaryMember_memberBalance\n'
              '#check TheoryOfGravity.stationaryMember_void_control\n')
    open(cp, 'w').write(probe)
    rc, dt, txt = compile_mod('QW12_CountsProbe', cp, OUT)
    counts_lines = [l for l in txt.splitlines() if l and not l.startswith('QW12_CountsProbe.lean')]
    prem, conj = parse_counts(info_lines(txt))
    for t in ['certifiedV4', 'certifiedV3', 'certifiedV3_of_V4', 'certified', 'certifiedV4_premise_free',
              'certifiedV4_instance']:
        cnt[t] = (prem.get('TheoryOfGravity.' + t), conj.get('TheoryOfGravity.' + t))
    log.append('# counts (explicit, implicit) / conjuncts: ' + '; '.join(
        '%s %s / %s' % (k, v[0], v[1]) for k, v in cnt.items()))
    want = {'certifiedV4': (2, 26), 'certifiedV3': (8, 26), 'certifiedV3_of_V4': (8, 26),
            'certified': (9, 25), 'certifiedV4_premise_free': (1, 26)}
    for k, (p, c) in want.items():
        got = cnt.get(k)
        if rc != 0 or not got or not got[0] or got[0][0] != p or got[1] != c:
            ok = False
            log.append('# COUNT GATE FAILED for %s: want %d explicit / %d conjuncts, got %s' % (k, p, c, got))
    # signature gate: certifiedV4's printed signature names hLam and none of the idle premises
    seg, cur = {}, None
    for l in counts_lines:
        mm = re.match(r'MARK (\S+)', l)
        if mm:
            cur = mm.group(1)
            seg[cur] = []
            continue
        if cur:
            seg[cur].append(l)
    sig4 = ' '.join(' '.join(seg.get('v4', [])).split())
    gate_sig = ('hLam : 0 < Lam' in sig4 and
                all(k not in sig4 for k in ['hkappa', 'hshare', 'hC1Slice', 'hStationary', 'hSymmetriser']))
    log.append('# signature gate: certifiedV4 carries hLam and none of hkappa/hshare/hC1Slice/'
               'hStationary/hSymmetriser: %s' % gate_sig)
    if not gate_sig:
        ok = False
    open(os.path.join(LANE, 'qw12_counts.out'), 'w').write(
        HEAD + '\n# printed signatures and the two counters (QW8_Counts: #premises counts EXPLICIT binders,\n'
        '# implicit printed separately; #conjuncts counts the leaves of the top-level And tree)\n'
        + san('\n'.join(counts_lines)) + '\n' + LINE + '\n')

# ---------------------------------------------------------------- verbatim block check
vb = []
if ok:
    qw6 = os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW6_MASTER_CERT', 'MasterGravityCert.lean')
    mine = os.path.join(LANE, 'QW12_CertV4.lean')

    def norm(s):
        s = re.sub(r'--[^\n]*', '', s)
        return re.sub(r'\s+', ' ', s).strip()

    ls = open(qw6, encoding='utf-8').read().splitlines()
    i = next(k for k, l in enumerate(ls) if l.strip() == '(hStationary : StationaryMember Qm Cm eta u1 u2) :')
    j = next(k for k in range(i + 1, len(ls)) if ls[k].rstrip().endswith(':= by'))
    blk = ls[i + 1:j + 1]
    blk[-1] = blk[-1][:blk[-1].rindex(':= by')].rstrip()
    a6 = norm('\n'.join(blk))
    m4 = open(mine, encoding='utf-8').read().splitlines()
    copies = []
    for k, l in enumerate(m4):
        if l.strip() == '(' and k > 0 and m4[k - 1].rstrip().endswith(':'):
            e = next(q for q in range(k + 1, len(m4)) if m4[q].strip() == ') ∧')
            copies.append(norm('\n'.join(m4[k + 1:e])))
    same = len(copies) == 2 and all(c == a6 for c in copies)
    vb.append('# the 25-conjunct block (2 copies in QW12_CertV4.lean: certifiedV4, certifiedV4_premise_free)')
    vb.append('# vs the conclusion of TheoryOfGravity.certified: QW6 normalised length %d chars; copies %s; '
              'identical: %s' % (len(a6), [len(c) for c in copies], same))
    log.append('# verbatim 25-conjunct block: %s' % ('identical (2 copies)' if same else 'DIFFERS'))
    if not same:
        ok = False

# ---------------------------------------------------------------- Part B: derived tallies, checker
card = [HEAD, '# Part B: the derived words and tallies, as printed by EmpiricalClosureCert.lean (#eval)']
tal = {}
if 'EmpiricalClosureCert' in mod_txt:
    for l in mod_txt['EmpiricalClosureCert'].splitlines():
        if l.startswith('("'):
            card.append(l)
            mm = re.match(r'\("TALLY (\w+)", (\d+), (\d+), (\d+), (\d+)\)', l)
            if mm:
                tal[mm.group(1)] = tuple(int(x) for x in mm.group(2, 3, 4, 5))
record_tally = (10, 4, 2, 1)
mismatch = [f for f in ('canonical', 'alt') if tal.get(f) != record_tally]
card.append('# record tally (form B, each footing, by Carl\'s decision 2026-12-10): 10 PASSES / 4 FAILS / '
            '2 NOT DECIDED / 1 NO-GO')
card.append('# derived: %s; %s' % (tal, 'AGREES on both footings' if not mismatch else
                                   'MISMATCH on ' + ', '.join(mismatch)))
card.append('# FRZ1.lean (12-08, word-only card) proves 10 / 5 / 2: it predates the 12-10 decision, '
            'which reads G0b NO-GO in place of FAILS; on the letter of G0b this card also reads 10 / 5 / 2 '
            '(theorem gateCard_letter_canonical).')
open(os.path.join(LANE, 'qw12_card.out'), 'w').write('\n'.join(card) + '\n' + LINE + '\n')
log.append('# Part B derived tally %s: %s' % (tal, 'agrees with the record' if not mismatch else 'MISMATCH'))
r = subprocess.run([sys.executable, '-B', os.path.join(LANE, 'check_qw12_card.py'),
                    '--out', os.path.join(LANE, 'qw12_check.out')], capture_output=True, text=True)
check_ok = r.returncode == 0
log.append('# B4 checker: exit %d (%s)' % (r.returncode, r.stdout.strip().splitlines()[-2] if r.stdout else ''))
if not check_ok:
    ok = False

# ---------------------------------------------------------------- source scan
bad = 0
scanned = []
for p in [os.path.join(LANE, 'QW12_CertV4.lean'), os.path.join(LANE, 'EmpiricalClosureCert.lean')] + \
        sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean'))) + \
        sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean'))):
    scanned.append(os.path.relpath(p, LANE))
    txt = re.sub(r'/-.*?-/', '', open(p, encoding='utf-8').read(), flags=re.S)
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
      '# TWINS must fail ON CONTENT (criteria section 4): T1 certifiedV4 without hLam must fail to compile',
      '# (frozen expectation: C11 needs it); T2 a FAIL statistic set inside its line must change the',
      '# derived tally so gateCard_* fails; T3 the checker on a changed source JSON must exit non-zero.',
      '# CONTROLS must pass: C1 certifiedV3 8 premises / 26 conjuncts; C2 FRZ1.lean tally theorems build.']
nt = nc = 0
t1_content = None


def run_one(p):
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env,
                       capture_output=True, text=True)
    txt = r.stdout + r.stderr
    return r.returncode, txt, [l for l in txt.splitlines() if ': error' in l]


if ok:
    # T1
    p = os.path.join(LANE, 'twins', 'T1_no_hLam.lean')
    rc, txt, errs = run_one(p)
    own = [l for l in errs if 'T1_no_hLam' in l]
    name_only = bool(own) and all("Unknown identifier `hLam`" in l or "unknown identifier 'hLam'" in l
                                  for l in own)
    t1_content = rc != 0 and bool(own) and not name_only
    tw.append('T T1_no_hLam            exit %d errors %d own-file errors %d  %s'
              % (rc, len(errs), len(own),
                 'REJECTED ON CONTENT' if t1_content else
                 ('FAILS TO COMPILE, BUT ONLY ON THE MISSING NAME hLam (not on content)' if name_only and rc
                  else 'TWIN DID NOT FAIL')))
    for l in own[:3]:
        tw.append('    ' + san(l.strip()))
    tw.append('    evidence: TheoryOfGravity.certifiedV4_premise_free (0 premises, same 26 conjuncts, C11 from '
              'its own antecedent 0 < Lam) COMPILES in QW12_CertV4.lean with standard axioms: hLam is idle')
    nt += t1_content
    # T2
    p = os.path.join(LANE, 'twins', 'T2_g2_inside_band.lean')
    rc, txt, errs = run_one(p)
    gc = [l for l in errs if 'T2_g2_inside_band' in l]
    lines_t = [l for l in txt.splitlines() if l.startswith('("TALLY')]
    gate_err = any('tally rowsCan = (10, 4, 2, 1)' in seg for seg in txt.split(': error')[1:])
    good = rc != 0 and gate_err and any('("TALLY canonical", 11, 3, 2, 1)' == l for l in lines_t)
    nt += good
    tw.append('T T2_g2_inside_band     exit %d errors %d  %s' % (
        rc, len(gc), 'REJECTED ON CONTENT (gateCard_canonical fails; derived tally moves)' if good
        else 'TWIN DID NOT FAIL AS FROZEN'))
    tw.append('    mutation: g2_gm1_can := 0.17 (gamma_v = 1.17, inside 1.1614-1.1814); printed: '
              + '; '.join(lines_t))
    for l in gc[:8]:
        ln = int(re.search(r':(\d+):\d+: error', l).group(1))
        src_l = open(p, encoding='utf-8').read().splitlines()[ln - 1]
        tw.append('    error at line %d: %s' % (ln, src_l.strip()[:110]))
    # T3
    srcp = os.path.join(REPO, 'closure_2026_12_03', 'RTG13_red_team_cluster_shear', 'rtg13_carry.json')
    d = json.load(open(srcp))
    orig = d['cells']['canonical|0.0615|h0686']['shift_gen']
    d['cells']['canonical|0.0615|h0686']['shift_gen'] = 1.9
    t3p = os.path.join(LANE, 'twins', 'T3_rtg13_carry_Zeasy_inside.json')
    json.dump(d, open(t3p, 'w'), indent=1)
    r3 = subprocess.run([sys.executable, '-B', os.path.join(LANE, 'check_qw12_card.py'), '--override',
                         'closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json=' + t3p],
                        capture_output=True, text=True)
    mm = [l for l in r3.stdout.splitlines() if 'MISMATCH' in l]
    good = r3.returncode != 0 and any(l.startswith('g13a_Zeasy_can') for l in mm)
    nt += good
    tw.append('T T3_checker_on_changed_json exit %d  %s' % (
        r3.returncode, 'REJECTED ON CONTENT (checker exits non-zero)' if good else 'TWIN DID NOT FAIL'))
    tw.append('    mutation: rtg13_carry.json cells[canonical|0.0615|h0686].shift_gen %r -> 1.9 '
              '(twins/T3_rtg13_carry_Zeasy_inside.json)' % orig)
    for l in mm[:6]:
        tw.append('    ' + san(l))
    tw.append('    ' + san(r3.stdout.strip().splitlines()[-2]))
    tw.append('# twins rejected on content: %d/3' % nt)
    # C1
    p = os.path.join(LANE, 'twins', 'controls', 'C1_v3_reproduced.lean')
    rc, txt, errs = run_one(p)
    prem, conj = parse_counts(info_lines(txt))
    pr, cj = prem.get('TheoryOfGravity.certifiedV3'), conj.get('TheoryOfGravity.certifiedV3')
    axl = [l for l in info_lines(txt) if 'depends on axioms' in l]
    good = rc == 0 and not errs and pr and pr[0] == 8 and cj == 26 and axl and all(STD in l for l in axl)
    nc += bool(good)
    tw.append('C C1_v3_reproduced      exit %d errors %d premises %s conjuncts %s axiom-lines %d (standard %d)  %s'
              % (rc, len(errs), pr, cj, len(axl), len([l for l in axl if STD in l]),
                 'PASSES (QW8 reproduced: 8 / 26)' if good else 'CONTROL FAILED'))
    # C2
    p = os.path.join(LANE, 'twins', 'controls', 'C2_frz1_tally.lean')
    rc, txt, errs = run_one(p)
    axl = [l for l in txt.splitlines() if 'depends on axioms' in l or 'does not depend' in l]
    chk = [l.strip() for l in txt.splitlines() if l.startswith('tally_') or l.startswith('fails_are')]
    good = rc == 0 and not errs and len(axl) == 3
    nc += bool(good)
    tw.append('C C2_frz1_tally         exit %d errors %d  %s' % (
        rc, len(errs), 'PASSES (FRZ1.lean built from source; its tally theorems check)' if good
        else 'CONTROL FAILED'))
    for l in chk + [l.strip() for l in axl]:
        tw.append('    ' + san(l))
    tw.append('# controls passing: %d/2' % nc)
    open(os.path.join(LANE, 'qw12_twins.out'), 'w').write('\n'.join(tw) + '\n' + LINE + '\n')
    log.append('# twins rejected on content: %d/3 (T1 %s); controls passing: %d/2'
               % (nt, 'on content' if t1_content else 'NOT on content', nc))

# ---------------------------------------------------------------- anchors
anchors_post = {m: sha(index[m][0]) for m in record}
same_src = anchors_pre == anchors_post
CITED = ['qwen_4_push/AGENTS_2026_12_12/QW12_LEAN_CERT_V4/FROZEN_CRITERIA.md',
         'qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean',
         'qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12/QW8_K12_Wire.lean',
         'qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12/REPORT.md',
         'qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_QSLOT.lean',
         'qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_K12.lean',
         'closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md',
         'closure_2026_12_08/FRZ1_record_freeze/FRZ1.lean',
         'closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md',
         'closure_2026_12_10/CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md',
         'deepseek_push/DS_FINAL_2026_10_21/BRIEF.md']
an = [HEAD, '# sha256 anchors. Read-only: every file below is cited, none is edited by this lane.']
for rel in CITED:
    an.append('%s  %s' % (sha(os.path.join(REPO, rel)), rel))
an.append('# SHA-256 of every source in the import closure, before = after: %s' % same_src)
for m in sorted(anchors_pre):
    an.append('%-40s %s' % (m, anchors_pre[m]))
an += vb
open(os.path.join(LANE, 'qw12_anchors.out'), 'w').write('\n'.join(an) + '\n' + LINE + '\n')
log.append('# anchors: %d closure sources + %d cited record files, %s'
           % (len(anchors_pre), len(CITED), 'unchanged' if same_src else 'CHANGED'))
if not same_src:
    ok = False

# ---------------------------------------------------------------- the word, the log, the JSON
partA = ok and t1_content is not None
word = ('V4-CERTIFIED' if ok and t1_content and nt == 3 and nc == 2 and not mismatch else
        'MISMATCH' if mismatch else
        'V4-PARTIAL (Part B certified; Part A builds but its T1 twin does not fail on content)'
        if ok and t1_content is False and nt == 2 and nc == 2 else 'NOT CERTIFIED (see qw12_build.out)')
peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
peak_mb = peak / (1024 * 1024) if peak > 1e7 else peak / 1024.0
log.append('# wall clock %.1f s; peak child RSS %.1f MiB' % (time.time() - T0, peak_mb))
log.append('# oleans copied in: %d (rule: build from source, record lake off the path)' % copied)
log.append('# build gates: %s' % ('all pass' if ok else 'FAILED'))
log.append('# word: ' + word)
print('WORD:', word)
open(os.path.join(LANE, 'qw12_build.out'), 'w').write(san('\n'.join(log)) + '\n' + LINE + '\n')

res = {
    'lane': 'QW12_LEAN_CERT_V4',
    'wave': 'qwen_4_push wave 2026-12-12',
    'criteria_commit': '3283342c95',
    'word': word,
    'partA': {'module': 'QW12_CertV4.lean', 'theorem': 'TheoryOfGravity.certifiedV4',
              'counts': {k: {'explicit_implicit': v[0], 'conjuncts': v[1]} for k, v in cnt.items()},
              'record_Lambda_witness': '1.0890e-52 m^-2',
              'T1_fails_on_content': t1_content},
    'partB': {'module': 'EmpiricalClosureCert.lean', 'derived_tally': tal,
              'record_tally': record_tally, 'mismatch': mismatch,
              'frz1_tally_12_08': [10, 5, 2], 'checker_ok': check_ok},
    'toolchain': ver, 'mathlib_revision': rev,
    'closure': {'record_modules': len(record), 'lane_modules': len(lane_order), 'oleans_copied': copied},
    'axiom_lines': len([l for l in ax_all if 'depends on axioms' in l or 'does not depend' in l]),
    'twins_rejected_on_content': nt, 'controls_passing': nc,
    'build_gates_pass': ok,
    'wall_s': round(time.time() - T0, 1), 'peak_rss_MB': round(peak_mb, 1),
    'termination': LINE,
}
json.dump(res, open(os.path.join(LANE, 'QW12_LEAN_CERT_V4_results.json'), 'w'), indent=1)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
