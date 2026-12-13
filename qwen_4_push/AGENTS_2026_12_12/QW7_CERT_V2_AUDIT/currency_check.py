#!/usr/bin/env python3
"""QW7_CERT_V2_AUDIT — currency check of the LATEST draft (DEPARTURES D13).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

The draft moved twice during the audit window. The lane's audit object of record is the 23:15
version (sha256 9191407a..., 10040 bytes), which fails to build. This script audits the LATER
working-tree version (23:24, 20735 bytes) on the same one LEAN_PATH: it copies it into the lane,
compiles it from source, prints its type, audits axioms for `certifiedV2`, `certified` and all 25
conjunct theorems, counts the top-level conjuncts, counts the premises, and diffs the reproduced
25-conjunct block against QW6's `certified` conclusion. Writes qw7cva_currency.out.

usage: python3 currency_check.py <the run4 closure output folder>
"""
import hashlib, json, os, re, subprocess, sys

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
if len(sys.argv) < 2:
    raise SystemExit('usage: python3 currency_check.py <closure out folder>')
CLOSURE = os.path.abspath(sys.argv[1])
SRC = os.path.join(REPO, 'qwen_4_push', 'glm_suggestions', 'QW7B_GLM_CERT_V2', 'MasterGravityCertV2.lean')
COPY = os.path.join(LANE, 'MasterGravityCertV2_at2324.lean')
SCRATCH = os.path.join(os.path.expanduser('~'), '.hermes', 'cache', 'scratch', 'qw7cva_cur')
os.makedirs(SCRATCH, exist_ok=True)

HEAD = ('# QW7_CERT_V2_AUDIT — currency check of the latest draft (DEPARTURES D13)\n'
        '# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
TERMLINE = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
            'adopts nothing; changes no gate word.')


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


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


src = open(SRC, encoding='utf-8').read()
h = sha(SRC)
if os.path.exists(COPY) and sha(COPY) == h:
    pass
else:
    open(COPY, 'w', encoding='utf-8').write(src)

CONJ = ['QW5.S2bMulti.existsUniqueMin_of_bounded', 'Spine4.S2b.formB_flux_lower',
        'Spine4.S2b.formB_bregman_lower', 'QW5.S2bBuild.poincareTest_iff_poincareCC',
        'QW5.S2bClose.wlsc', 'QW5.S2bClose.poincareTest', 'QW5.S2bClose.strictConvexQ',
        'QW5.S2bClose.midpointGap', 'QW5.Wseq.existsUniqueMin', 'QW5.Wseq.weakSeqCompact',
        'QW5B7L.exists_two_roots', 'QW5B7L.no_unit_rate_clock',
        'QW5ShortTime.shortTimeCoupledSolution_of_methodOfLines',
        'QW5Chain5.localMovingContinuation_of_coupledSolution',
        'QW5Chain5.exists_moving_continuation', 'QW5Chain5.certificate_on_continuation',
        'Astra63.Bridge.frozen', 'Astra63.Unheld.snapshot', 'QW5CertMotion.surface_law_static',
        'QW5CertMotion.z_inequality_flux', 'QW5HS.health_iff', 'QW5R5.erad_closed',
        'QW5.S14bT.frozen_identity_imp_inner_term_zero', 'QW5EF.T5_growth_bound_galaxy_discharged',
        'QW5PE.forceLaw_of_elP']

base = subprocess.run(['lake', 'env', 'printenv', 'LEAN_PATH'], cwd=LEANROOT,
                      capture_output=True, text=True).stdout.strip()
base = ':'.join(p for p in base.split(':') if not p.startswith(LEANROOT + '/.lake/build'))
leanb = subprocess.run(['lake', 'env', 'which', 'lean'], cwd=LEANROOT,
                       capture_output=True, text=True).stdout.strip()
env = dict(os.environ, LEAN_NUM_THREADS='2', LEAN_PATH=SCRATCH + ':' + CLOSURE + ':' + base)
ver = subprocess.run([leanb, '--version'], capture_output=True, text=True).stdout.strip()


def run(tag, path, root):
    dst = os.path.join(SCRATCH, tag + '.olean')
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', root, '-o', dst, path],
                       env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(SCRATCH, tag + '.log'), 'w').write(txt)
    return r.returncode, txt


rc, txt = run('MasterGravityCertV2_at2324', COPY, LANE)
errors = [l for l in txt.splitlines() if ': error' in l]
own_ax = [l for l in txt.splitlines() if 'depends on axioms' in l]

AUDIT = os.path.join(SCRATCH, 'cur_audit.lean')
open(AUDIT, 'w').write('import MasterGravityCertV2_at2324\nimport MasterGravityCert\n\n'
                       '#check TheoryOfGravity.certifiedV2\n'
                       '#print axioms TheoryOfGravity.certifiedV2\n'
                       '#print axioms TheoryOfGravity.certified\n'
                       + ''.join('#print axioms %s\n' % t for t in CONJ) +
                       '#print axioms TheoryOfGravity.symmetriser_exists_of_pos\n'
                       '#print axioms TheoryOfGravity.symmetriser_exists\n'
                       '#print axioms TheoryOfGravity.stationaryMember_of_balance\n')
arc, atxt = run('cur_audit', AUDIT, SCRATCH)
ax_lines = [l for l in atxt.splitlines() if 'depends on axioms' in l or 'does not depend' in l]
good = [l for l in ax_lines if 'depends on axioms: [propext, Classical.choice, Quot.sound]' in l]
nonstd = [l for l in ax_lines if 'depends on axioms: [propext, Classical.choice, Quot.sound]' not in l]

# the printed type
i = atxt.find('TheoryOfGravity.certifiedV2')
j = atxt.find("'TheoryOfGravity.certifiedV2' depends")
sig = atxt[i:j]
bind = re.findall(r'\(([A-Za-z_][A-Za-z0-9_ ]*)\s*:\s*([^)]*)\)', sig.split(' :\n')[0] if ' :\n' in sig else sig)
props = [n.split()[0] for n, ty in bind if n.split()[0].startswith('h')]
# top-level conjuncts: depth-0 ∧ + 1 over the printed type
stack, cnt = [], 1
for ch in sig:
    if ch in '([{⟨':
        stack.append(ch)
    elif ch in ')]}⟩' and stack:
        stack.pop()
    elif ch == '∧' and not stack:
        cnt += 1

# verbatim diff of the reproduced 25-conjunct block against QW6's certified conclusion
def norm(s):
    return re.sub(r'\s+', ' ', s).strip()
q = open(os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW6_MASTER_CERT',
                      'MasterGravityCert.lean'), encoding='utf-8').read()
qk = '(hStationary : StationaryMember Qm Cm eta u1 u2) :'
qi = q.index(qk) + len(qk)
qj = q.index(':= by', qi)
Q = norm(q[qi:qj])
nk = '(hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2) :'
ni = src.index(nk) + len(nk)
nj = src.index(':= by', ni)
N = norm(src[ni:nj])
k = 0
while k < min(len(Q), len(N)) and Q[k] == N[k]:
    k += 1

# the balance check of the record's member is in qw7cva_balance_check.out (unchanged)

lines = [HEAD,
         '# the latest working-tree draft, copied into the lane and compiled from source on the run-of-record path',
         '# source: %s' % SRC.replace(REPO + '/', ''),
         '# lane copy: MasterGravityCertV2_at2324.lean',
         '# sha256: %s' % h,
         '# bytes: %d' % len(src.encode()),
         '# toolchain: ' + ver,
         '# compile exit %d; errors %d' % (rc, len(errors)),
         '# axiom audit: %d lines, %d standard, %d non-standard' % (len(ax_lines), len(good), len(nonstd)),
         '']
lines += ['# ' + l for l in ax_lines]
lines += ['',
          '# the printed signature (verbatim `#check`):',
          sig.rstrip(),
          '',
          '# premises: %d propositional binders (%s) + 3 fitted parameters (Lam kappa share) = %d'
          % (len(props), ', '.join(props), len(props) + 3),
          '# top-level conjuncts: %d (register: 25 original + C26 + C27 = 27)' % cnt,
          '# the reproduced 25-conjunct block vs QW6 `certified` conclusion:',
          '#   QW6 block %d chars, latest block %d chars, longest common prefix %d chars (%.2f%% of QW6)'
          % (len(Q), len(N), k, 100.0 * k / len(Q)),
          '#   25-block is a verbatim prefix of the latest conclusion: %s' % N.startswith(Q),
          '#   divergence at: %s' % repr(N[k:k + 160]),
          '#',
          '# verdict on this later draft: build %s; axioms %s; premises %d (not 7); the (D1) docstring'
          % ('PASS' if rc == 0 else 'FAIL', 'all standard' if not nonstd else 'NON-STANDARD', len(props) + 3),
          '# still claims the record magnitudes and H != I while the proof is `symmetriser_exists_of_pos 1 1`',
          '# (H = I); and N3 is REDUCED to MemberBalance + regularity, not discharged.']
open(os.path.join(LANE, 'qw7cva_currency.out'), 'w').write('\n'.join(lines) + '\n' + TERMLINE + '\n')
print('\n'.join(lines[-12:]))
print('wrote qw7cva_currency.out')
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
