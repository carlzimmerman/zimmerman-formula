#!/usr/bin/env python3
"""OPR2 build. usage: python3 build_opr2.py <output folder outside the repository> [--base] [--resume]

Compiles from source, --jobs Lean processes at a time (default 1), every record module that the graded lanes and this lane import, then
the graded lanes, then this lane, then the axiom report, the altered twins (each must be refused) and their controls.
The project's own build folder is taken off the search path; only Mathlib and its dependencies are used as built.
--base: stop after the graded lanes (writes opr2_base.txt). --need: only the record modules this lane's
files import (the other graded lanes are left out). --resume: keep modules of a base run in the same folder whose source
SHA-256 is unchanged.
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED."""
import os, re, subprocess, sys, hashlib, time, glob
LANE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(LANE, '..', '..'))
ROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
OUT = os.path.abspath(sys.argv[1]); BASE = '--base' in sys.argv; NEED = '--need' in sys.argv; RESUME = '--resume' in sys.argv
QA = os.path.join(REPO, 'qwen_4_push'); C11 = os.path.join(REPO, 'closure_2026_12_11')
def san(s): return s.replace(REPO + '/', '').replace(OUT, '<out>').replace(os.path.expanduser('~'), '<home>')
index = {}
def add(d):
    for dp, dn, fn in os.walk(d):
        dn[:] = sorted(x for x in dn if x not in ('.lake', 'build', '_scratch', 'twins', 'lean_twins'))
        for f in sorted(fn):
            if f.endswith('.lean'):
                index.setdefault(os.path.relpath(os.path.join(dp, f), d)[:-5].replace(os.sep, '.'), (os.path.join(dp, f), d))
add(ROOT)
for d in [LANE, os.path.join(C11, 'SPINE4_lean_foundations')] + sorted(glob.glob(os.path.join(C11, '*'))) + \
        sorted(glob.glob(os.path.join(C11, '*', 'gravcert_src'))) + sorted(glob.glob(os.path.join(REPO, 'closure_2026_12_10', '*'))) + \
        [os.path.join(QA, 'AGENTS_2026_12_11', 'QW4_S18_INTEGRATED'), os.path.join(QA, 'AGENTS_2026_12_11', 'QW4_B7_NOVIKRUSAL'),
         os.path.join(QA, 'AGENTS_2026_12_12', 'QW5_S18_PHI'), os.path.join(QA, 'AGENTS_2026_12_12', 'QW5_B7_LAMBDA')]:
    if os.path.isdir(d): add(d)
GRADED = ['HIL1_Vacuity', 'HIL1_Flat', 'BHW1', 'S18.PGHorizon', 'QW4S18_Integrated', 'QW4S18_MatterPG', 'QW5S18PHI_Bridge',
          'QW4B7_NovikovKruskal', 'QW5B7_Lambda', 'NVA1_D_Ctrl', 'BHS1.Stiff']
BROKEN = ['QW5S18PHI']   # an unfinished file of an earlier lane: it is tried last, its exit code is recorded, nothing imports it
NS = {'graded': ['HIL1', 'FEQ1', 'BHW1', 'SPINE4.S18', 'QW4S18', 'QW5.S18Phi', 'QW4B7', 'QW5B7L', 'NVA1', 'BHS1', 'BHS1H'], 'lane': ['OPR2']}
def imports(p): return re.findall(r'^\s*(?:public\s+)?import\s+([A-Za-z0-9_.\']+)', open(p, encoding='utf-8').read(), re.M)
order, seen = [], set()
def visit(m):
    if m in seen or m not in index: return
    seen.add(m)
    for i in imports(index[m][0]): visit(i)
    order.append(m)
lane = [] if BASE else sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, 'OPR2*.lean')))
if NEED: GRADED = ['BHW1', 'BHS1.Stiff']; NS['graded'] = ['HIL1', 'FEQ1', 'BHW1']
for m in ['BHW1', 'BHS1.Stiff'] + lane + GRADED: visit(m)   # this lane's own files before the rest of the graded lanes
missing = [m for m in GRADED if m not in index]
if missing: sys.exit('missing ' + ' '.join(missing))
if not RESUME and os.path.exists(OUT) and os.listdir(OUT): sys.exit('output folder must be empty')
os.makedirs(OUT, exist_ok=True)
lp = subprocess.run(['lake', 'env', 'printenv', 'LEAN_PATH'], cwd=ROOT, capture_output=True, text=True).stdout.strip()
lp = ':'.join(p for p in lp.split(':') if not p.startswith(ROOT + '/.lake/build'))
lean = subprocess.run(['lake', 'env', 'which', 'lean'], cwd=ROOT, capture_output=True, text=True).stdout.strip()
env = dict(os.environ, LEAN_NUM_THREADS='2', LEAN_PATH=OUT + ':' + lp)
log = ['# OPR2. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.',
       '# ' + subprocess.run([lean, '--version'], capture_output=True, text=True).stdout.strip(),
       '# the project build folder is not on the search path; two threads each; %d Lean process(es) at a time' % (int(sys.argv[sys.argv.index('--jobs') + 1]) if '--jobs' in sys.argv else 1) + '',
       '# module, exit code, seconds, errors, sorry warnings, first 16 digits of the source SHA-256, source']
ok = True
def run(path, root, out=None):
    cmd = ['nice', '-n', '10', lean, '-R', root] + (['-o', out] if out else []) + [path]
    r = subprocess.run(cmd, env=env, capture_output=True, text=True); return r.returncode, r.stdout + r.stderr
def sha(p): return hashlib.sha256(open(p, 'rb').read()).hexdigest()
pre = {m: sha(index[m][0]) for m in order}
import json
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
JOBS = int(sys.argv[sys.argv.index('--jobs') + 1]) if '--jobs' in sys.argv else 1; mark = os.path.join(OUT, 'opr2_sha.json'); done = json.load(open(mark)) if os.path.exists(mark) else {}
def compile_one(m):
    p, root = index[m]; o = os.path.join(OUT, m.replace('.', os.sep) + '.olean'); os.makedirs(os.path.dirname(o), exist_ok=True)
    t = time.time(); rc, txt = run(p, root, o); return m, rc, txt, time.time() - t
def fresh(m): return RESUME and done.get(m) == pre[m] and os.path.exists(os.path.join(OUT, m.replace('.', os.sep) + '.olean'))
finished = {m for m in order if fresh(m)}
ln = os.path.join(OUT, 'opr2_lines.json'); lines = json.load(open(ln)) if os.path.exists(ln) else {}
tk = os.path.join(OUT, 'opr2_taken.json'); taken = json.load(open(tk)) if os.path.exists(tk) else {}
for m in order:
    if m in finished: log.append(lines[m] + ' (earlier step in this folder)' if m in lines else '%s KEPT %s, %s' % (m, pre[m][:16], taken.get(m, 'origin not recorded')))
todo = [m for m in order if m not in finished]; running = {}
with ThreadPoolExecutor(JOBS) as ex:
    while (todo and ok) or running:
        for m in list(todo):
            if ok and len(running) < JOBS and all(i in finished or i not in index for i in imports(index[m][0])):
                todo.remove(m); running[ex.submit(compile_one, m)] = m
        for f in wait(running, return_when=FIRST_COMPLETED)[0]:
            del running[f]; m, rc, txt, dt = f.result()
            ne = len(re.findall(r': error', txt)); ns = len(re.findall(r"declaration uses .sorry", txt))
            log.append('%s exit %d %ds errors %d sorry %d %s %s' % (m, rc, dt, ne, ns, pre[m][:16], san(index[m][0]))); print(log[-1], flush=True)
            if rc or ns: ok = False; print(san(txt)[:6000], flush=True)
            else: finished.add(m); done[m] = pre[m]; json.dump(done, open(mark, 'w')); lines[m] = log[-1]; json.dump(lines, open(ln, 'w'))
if ok:
    ax = os.path.join(OUT, 'AxAll.lean')
    open(ax, 'w').write('import Lean\n' + ''.join('import %s\n' % m for m in order if m in GRADED + lane) + r'''
open Lean Elab Command
elab "#audit " p:ident : command => do
  let env ← getEnv
  let mut names : Array Name := #[]
  for (n, ci) in env.constants.toList do
    if p.getId.isPrefixOf n && !n.isInternal then
      match ci with
      | .thmInfo _ => names := names.push n
      | _ => pure ()
  let mut bad : Nat := 0
  for n in names.qsort (fun a b => Name.lt a b) do
    let ax ← liftCoreM (collectAxioms n)
    let good := ax.all (fun a => a == ``propext || a == ``Classical.choice || a == ``Quot.sound)
    if !good then bad := bad + 1
    logInfo m!"THM {n} : {ax.toList}{if good then "" else "  NON-STANDARD"}"
  logInfo m!"AUDIT {p.getId}: theorems {names.size}, non-standard {bad}"
''' + ''.join('#audit %s\n' % n for n in NS['graded'] + ([] if BASE else NS['lane'])))
    rc, txt = run(ax, OUT)
    a = [re.sub(r'^.*?info: ', '', l) for l in txt.splitlines() if 'THM ' in l or 'AUDIT ' in l]
    keep = [l for l in a if l.startswith('AUDIT') or 'OPR2.' in l or 'NON-STANDARD' in l]
    if rc or 'NON-STANDARD' in txt or 'sorryAx' in txt or not keep: ok = False; print(txt[-3000:])
    log += [l for l in keep if l.startswith('AUDIT')]
    if not BASE: open(os.path.join(LANE, 'opr2_axioms.txt'), 'w').write('\n'.join(keep) + '\n')
if ok and not BASE:
    bad = [m for m in lane for ln in open(index[m][0], encoding='utf-8') if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', ln.split('--')[0])]
    log.append('# source scan of this lane, forbidden words in code: %d' % len(bad)); ok = not bad
    for kind, want in (('twins', False), (os.path.join('twins', 'controls'), True)):
        fs = sorted(glob.glob(os.path.join(LANE, kind, '*.lean'))); n = 0
        for p in fs:
            rc, txt = run(p, os.path.dirname(p)); err = [l for l in txt.splitlines() if ': error' in l]
            imp = any('object file' in l or 'unknown module' in l for l in err)
            good = (rc == 0 and not err) if want else (rc != 0 and bool(err) and not imp); n += good
            log.append('%s %s exit %d %s :: %s' % (kind, os.path.basename(p), rc, 'AS REQUIRED' if good else 'NOT AS REQUIRED', san(err[0]).split(': ', 1)[-1][:160] if err else 'no error'))
        log.append('# %s as required: %d of %d' % (kind, n, len(fs)))
        if n != len(fs) or not fs: ok = False
if not NEED:
    for m in BROKEN:
        rc, txt = run(index[m][0], index[m][1]); er = [l for l in txt.splitlines() if ': error' in l]
        log.append('TRIED, NOT USED: %s exit %d errors %d %s first: %s' % (m, rc, len(er), san(index[m][0]), san(er[0]).split(': ', 1)[-1][:120] if er else 'none'))
same = pre == {m: sha(index[m][0]) for m in order}
log.append('# %d sources unchanged during the build: %s' % (len(order), same)); ok = ok and same
log.append('OPR2 BUILD OK' if ok else 'OPR2 BUILD FAILED')
if True: open(os.path.join(LANE, 'opr2_need.txt' if NEED and BASE else 'opr2_base.txt' if BASE else 'opr2_build.txt'), 'w').write('\n'.join(log) + '\n')
print('\n'.join(log[-14:])); sys.exit(0 if ok else 1)
