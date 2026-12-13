#!/usr/bin/env python3
"""QW7D_K12_QSLOT — the Lean build of record. qwen_4_push wave 2026-12-12.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

usage: python3 build_qw7d.py <empty folder outside the repository> [--dry]

Compiles, FROM SOURCE and one Lean process at a time, the import closure of the lane's two modules
(`QW7D_K12.lean`, `QW7D_QSLOT.lean`) — every record module they reach (here `QW5_J_Form`, and through
it only Mathlib, which comes precompiled on LEAN_PATH) — then an axiom audit over the whole namespace
`QW7D` (a Lean command that walks the environment, so no theorem can hide), then the four twins (each
MUST fail to compile with the error inside the twin file) and the three controls (each MUST compile).
The record's own lake build folder is taken OFF the search path. Also checks the restated definitions
against the record's text (normalised), prints the sha256 anchors of every record file cited, and
prints peak resident memory.

Writes qw7d_build.out, qw7d_axioms.out, qw7d_twins.out, qw7d_anchors.out into the lane folder.
Exit 0 and the line QW7D BUILD OK only if everything holds.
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

LINE = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE_REL = 'qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT'


def san(s):
    return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')


# ---------------------------------------------------------------- module index
index = {}
for dp, dn, fn in os.walk(LEANROOT):
    dn[:] = [d for d in dn if d not in ('.lake', 'build')]
    for f in fn:
        if f.endswith('.lean'):
            rel = os.path.relpath(os.path.join(dp, f), LEANROOT)[:-5]
            index.setdefault(rel.replace(os.sep, '.'), (os.path.join(dp, f), LEANROOT))
flat_dirs = ([LANE] + sorted(glob.glob(os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', '*'))) +
             sorted(glob.glob(os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', '*', 'scripts'))) +
             sorted(glob.glob(os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_11', '*'))) +
             sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_11', '*'))))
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


lane_mods = ['QW7D_K12', 'QW7D_QSLOT']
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
lane_mods = [m for m in order if m in lane_mods]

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

log = ["# QW7D_K12_QSLOT Lean build. qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate word.",
       '# kappa = 1/2, 5.41 and L* FITTED; footings never pooled.',
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + (mrev[0] if mrev else 'not found'),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start',
       '# record modules in the import closure: %d; lane modules: %d' % (len(record), len(lane_mods)),
       '# names with two different sources among those used: ' + (', '.join(sorted(used_amb)) or 'none'),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path>']
ok = True
T0 = time.time()
AX = []


def compile_mod(m, path, root):
    dst = os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    t0 = time.time()
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', root, '-o', dst, path], env=env,
                       capture_output=True, text=True)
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

# ---------------------------------------------------------------- axiom audit over the namespace
ax_lines = []
if ok:
    ax = os.path.join(OUT, 'QW7D_AxAll.lean')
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
#audit_axioms QW7D
''')
    rc, dt, txt = compile_mod('QW7D_AxAll', ax, OUT)
    ax_lines = [re.sub(r'^.*?: info: ', '', l) for l in txt.splitlines()
                if re.search(r' : \[|AUDIT ', l)]
    summ = [l for l in ax_lines if l.startswith('AUDIT')]
    log.append('QW7D_AxAll exit %d %.1fs; %s' % (rc, dt, summ[0] if summ else 'no summary'))
    if rc != 0 or not summ or not summ[0].endswith('non-standard 0') or 'sorryAx' in txt:
        ok = False
    open(os.path.join(LANE, 'qw7d_axioms.out'), 'w').write(
        log[0] + '\n# every theorem under the namespace QW7D, by a Lean command that walks the environment\n'
        + '\n'.join(ax_lines) + '\n' + LINE + '\n')

# ---------------------------------------------------------------- source scan
bad = 0
for m in lane_mods:
    for ln in open(index[m][0], encoding='utf-8'):
        code = ln.split('--')[0]
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code):
            bad += 1
log.append('# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d' % bad)
if bad:
    ok = False

# ---------------------------------------------------------------- twins and controls
tw = [log[0], '# Each twin MUST fail to compile: non-zero exit and an error inside the twin file (not an import error).',
      '# Each control MUST compile: exit 0 with no error.']


def run_one(p):
    r = subprocess.run(['nice', '-n', '10', leanb, '-R', os.path.dirname(p), p], env=env,
                       capture_output=True, text=True)
    txt = r.stdout + r.stderr
    errs = [l for l in txt.splitlines() if ': error' in l]
    return r.returncode, txt, errs


nt = nc = 0
if ok:
    for p in sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean'))):
        name = os.path.basename(p)[:-5]
        rc, txt, errs = run_one(p)
        own = [l for l in errs if name in l and 'unknown module' not in l]
        verdict = 'REJECTED (error inside the twin)' if (rc != 0 and own) else 'TWIN DID NOT FAIL — CRITERIA WRONG'
        tw.append('T %-32s exit %d errors %d own-file errors %d  %s' % (name, rc, len(errs), len(own), verdict))
        tw.append('    first: ' + san(own[0].strip() if own else (errs[0].strip() if errs else '(none)')))
        if not (rc != 0 and own):
            ok = False
        nt += 1
    for p in sorted(glob.glob(os.path.join(LANE, 'twins', 'controls', '*.lean'))):
        name = os.path.basename(p)[:-5]
        rc, txt, errs = run_one(p)
        verdict = 'COMPILES' if (rc == 0 and not errs) else 'CONTROL FAILED'
        tw.append('C %-32s exit %d errors %d  %s' % (name, rc, len(errs), verdict))
        axl = ' '.join(l.split(':', 1)[0].strip() for l in txt.splitlines() if 'depends on axioms' in l)
        if axl:
            tw.append('    axioms: ' + axl[:200])
        if rc != 0 or errs:
            ok = False
        nc += 1
tw.append('# twins: %d (must all be rejected); controls: %d (must all compile)' % (nt, nc))
open(os.path.join(LANE, 'qw7d_twins.out'), 'w').write('\n'.join(tw) + '\n' + LINE + '\n')

# ---------------------------------------------------------------- anchors and the text diff
REC = {
    'MasterGravityCert.lean (QW6 master: SymmetriserExists, StationaryMember)':
        'qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean',
    'MasterGravityCertV2_at2324.lean (V2 draft: Bsym, MemberCharge, MemberBalance)':
        'qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/MasterGravityCertV2_at2324.lean',
    'QW7CVA_Content.lean (the audit content module: stationary_of_balance, balance_not_true)':
        'qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/QW7CVA_Content.lean',
    'QW5_J_Form.lean (QW5JF.Hred_posDef, Hred_mul_Gred, kinG)':
        'qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/scripts/QW5_J_Form.lean',
    'qw5jf_form.py (the constants SSTAR/A4W/GRID/ETAS/par)':
        'qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/qw5jf_form.py',
    'qw5jf_form.json (the record S3 k1/k2 strings)':
        'qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/qw5jf_form.json',
    'QW5CS_RES.out (S2/S3a/S7 of the six members)':
        'qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/QW5CS_RES.out',
    'QW5_CARRIER_STATIONARY_results.json (member coefficients, eta, S6/S7 values)':
        'qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/QW5_CARRIER_STATIONARY_results.json',
    'qw5cs_common.py (the record member construction, read-only import)':
        'qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/scripts/qw5cs_common.py',
    'QW5_CARRIER_STATIONARY/FROZEN_CRITERIA.md (F[C,Q], W, slots V1-V8, S7)':
        'qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/FROZEN_CRITERIA.md',
    'QW5_J_DERIVE/FROZEN_CRITERIA.md (the repair grid e in {0, 1.96e-8, 0.05, 0.2})':
        'qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/FROZEN_CRITERIA.md',
    'AG1 FROZEN_CRITERIA.md (the omitted -delta_rho*dPhi0/dr)':
        'argon_push/AG1_g081_mode_adjudication/FROZEN_CRITERIA.md',
    '06_POST_AUDIT_PATH.md (the two-part fix spec)':
        'qwen_4_push/glm_suggestions/06_POST_AUDIT_PATH.md',
}
an = [log[0], '# sha256 anchors of every record file this lane reads or cites (read-only; none is edited)']
for k, rel in REC.items():
    an.append('%-70s %s  %s' % (k, sha(os.path.join(REPO, rel)), rel))


def norm(s):
    s = re.sub(r'/-.*?-/', '', s, flags=re.S)
    s = '\n'.join(l.split('--')[0] for l in s.splitlines())
    s = re.sub(r'\s+', ' ', s)
    return s.strip()


def extract(text, head):
    i = text.index(head)
    j = text.index('\n\n', i)
    return norm(text[i:j])


checks = [
    ('SymmetriserExists', 'def SymmetriserExists', 'QW6_MASTER_CERT/MasterGravityCert.lean'),
    ('StationaryMember', 'def StationaryMember', 'QW6_MASTER_CERT/MasterGravityCert.lean'),
    ('Bsym', 'def Bsym', 'QW7_CERT_V2_AUDIT/MasterGravityCertV2_at2324.lean'),
    ('MemberBalance', 'def MemberBalance', 'QW7_CERT_V2_AUDIT/MasterGravityCertV2_at2324.lean'),
]
mine = open(os.path.join(LANE, 'QW7D_K12.lean'), encoding='utf-8').read() + \
       open(os.path.join(LANE, 'QW7D_QSLOT.lean'), encoding='utf-8').read()
an.append('# restated definitions: normalised text of the lane copy vs the record (must be identical)')
for name, head, rel in checks:
    a = extract(open(os.path.join(REPO, 'qwen_4_push/AGENTS_2026_12_12', rel), encoding='utf-8').read(), head)
    b = extract(mine, head)
    same = a == b
    an.append('%-18s identical to %-58s %s' % (name, rel, same))
    if not same:
        an.append('    record: ' + a)
        an.append('    lane  : ' + b)
        ok = False
an.append('# anchors of the record modules compiled from source (sha256 before the build):')
for m in sorted(anchors_pre):
    an.append('%-40s %s' % (m, anchors_pre[m]))
open(os.path.join(LANE, 'qw7d_anchors.out'), 'w').write('\n'.join(an) + '\n' + LINE + '\n')

# ---------------------------------------------------------------- peak memory and the log
peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
peak_mb = peak / (1024 * 1024) if peak > 1e7 else peak / 1024.0     # macOS: bytes
log.append('# wall clock %.1f s; peak child RSS %.1f MiB' % (time.time() - T0, peak_mb))
log.append('# restated definitions identical to the record: ' +
           ('yes' if ok else 'NO (see qw7d_anchors.out)'))
log.append('# result: ' + ('QW7D BUILD OK' if ok else 'QW7D BUILD FAILED'))
if ok:
    print('QW7D BUILD OK')
open(os.path.join(LANE, 'qw7d_build.out'), 'w').write('\n'.join(log) + '\n' + LINE + '\n')
json.dump(dict(ok=bool(ok), record_modules=record, lane_modules=lane_mods,
               wall_s=round(time.time() - T0, 1), peak_rss_MB=round(peak_mb, 1),
               twins=nt, controls=nc, axioms=ax_lines[-1] if ax_lines else None, toolchain=ver,
               mathlib=mrev, termination=LINE), open(os.path.join(LANE, 'qw7d_build.json'), 'w'), indent=1)
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
