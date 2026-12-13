#!/usr/bin/env python3
"""QW7B_GLM_CERT_V2 run of record. GLM watcher lane, qwen_4_push wave 2026-12-12.
Information only; adopts nothing; changes no gate word.

Adapted from QW6_MASTER_CERT/build_qw6mc.py: assembles, on ONE LEAN_PATH outside the
repository, the olean import closure of `MasterGravityCertV2.lean` (the frozen component
lanes plus QW5CarrierStationary and QW5_J_Form), reusing fresh lane-build oleans with
mtime provenance and compiling the rest from source. Then it compiles the master module,
extracts the `#print axioms` audit for `certifiedV2` and the two discharge theorems,
compiles the two twins (each MUST FAIL on content, exit != 0), and writes RESULTS_JSON.
Exit 0 and the line QW7B_GLM_CERT_V2 BUILD OK only if everything holds.
"""
import glob, hashlib, json, os, re, subprocess, sys, time

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
LEANROOT = os.path.join(REPO, 'fable_independent_2026', 'lean_2026')
SCRATCH = os.path.join(os.path.expanduser('~'), '.hermes', 'cache', 'scratch')
OUT = os.path.join(SCRATCH, 'qw7b_v2_build_%d' % int(time.time()))

LANE_BUILDS = ['qwmd_out3', 'qw5s2b', 'qw5wseq_build', 'qw5b7_build_out', 'qw5st_build',
               'qw5c5_build2', 'qw5hs_out2', 'qw5r5_build2', 's14bt_final', 'qw5ef_out2',
               'qw5pe', 'final_check', 'qw7b_v2_build_1797135133']

index = {}
for dp, dn, fn in os.walk(LEANROOT):
    dn[:] = [d for d in dn if d not in ('.lake', 'build')]
    for f in fn:
        if f.endswith('.lean'):
            rel = os.path.relpath(os.path.join(dp, f), LEANROOT)[:-5]
            index.setdefault(rel.replace(os.sep, '.'), (os.path.join(dp, f), LEANROOT))
flat_dirs = [os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_CARRIER_STATIONARY'),
             os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW6_MASTER_CERT'),
             os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_J_FORM', 'scripts'),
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

MASTER = 'MasterGravityCertV2'
MASTER_PATH = os.path.join(LANE, 'MasterGravityCertV2.lean')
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

for m in imports(MASTER_PATH):
    if not m.startswith('Mathlib'):
        visit(m)
visit(MASTER)
order = [m for m in order if m != MASTER]
record = [m for m in order if m not in lane_mods]
lane_order = [m for m in order if m in lane_mods]
if missing:
    raise SystemExit('missing modules: ' + ', '.join(sorted(missing)))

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
HEAD = ('# QW7B_GLM_CERT_V2. qwen_4_push wave 2026-12-12, GLM watcher lane. Information only; '
        'adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')
log = [HEAD,
       '# toolchain: ' + ver,
       '# Mathlib revision (lake-manifest.json): ' + rev,
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       '# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> fresh',
       '# import closure of MasterGravityCertV2.lean: %d modules (%d record/component, %d lane-local)'
       % (len(order), len(record), len(lane_order)),
       '# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path> [provenance]']
ok = True

def compile_mod(m, path, root, dst=None):
    dst = dst or os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst) or OUT, exist_ok=True)
    t0 = time.time()
    args = ['nice', '-n', '10', leanb, '-R', root, '-o', dst, path]
    r = subprocess.run(args, env=env, capture_output=True, text=True)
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

import shutil
for m in order:
    path, root = index[m]
    dst = os.path.join(OUT, m.replace('.', os.sep) + '.olean')
    os.makedirs(os.path.dirname(dst) or OUT, exist_ok=True)
    oe = newest_olean(m)
    prov = ''
    if oe and oe[0] >= os.path.getmtime(path):
        shutil.copy2(oe[1], dst)
        rc, dt, txt = 0, 0.0, ''
        prov = 'copied from lane build ' + oe[2]
    else:
        rc, dt, txt = compile_mod(m, path, root, dst)
        prov = 'compiled from source'
    ne = len(re.findall(r': error', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    log.append('%s exit %d %.1fs errors %d sorry-warnings %d source %s [%s]'
               % (m, rc, dt, ne, ns, path.replace(REPO + '/', ''), prov))
    print(log[-1], flush=True)
    if rc != 0 or (m in lane_order and ns):
        ok = False
    if not ok:
        break

axioms = []
if ok:
    rc, dt, txt = compile_mod(MASTER, MASTER_PATH, index[MASTER][1])
    ne = len(re.findall(r': error', txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    log.append('%s exit %d %.1fs errors %d sorry-warnings %d source %s'
               % (MASTER, rc, dt, ne, ns, MASTER_PATH.replace(REPO + '/', '')))
    print(log[-1], flush=True)
    if rc != 0 or ns:
        ok = False
    else:
        for line in txt.splitlines():
            if 'depends on axioms' in line:
                axioms.append(line.strip())

twins = {}
if ok:
    for tp in sorted(glob.glob(os.path.join(LANE, 'twins', '*.lean'))):
        name = os.path.basename(tp)[:-5]
        r = subprocess.run([leanb, '-R', LANE, tp], env=env, capture_output=True, text=True)
        txt = r.stdout + r.stderr
        rc = r.returncode
        twins[name] = rc
        log.append('TWIN %s exit %d (must be nonzero: fails on content)' % (name, rc))
        print(log[-1], flush=True)
        ok = ok and rc != 0
    ok = ok and len(twins) == 2

res = dict(lane='QW7B_GLM_CERT_V2', wave='2026-12-12', ok=ok, modules=len(order) + 1,
           master=MASTER, axioms=axioms, twins=twins, out=OUT.replace(os.path.expanduser('~'), '<home>'),
           closure_record=len(record), closure_lane=len(lane_order))
json.dump(res, open(os.path.join(LANE, 'QW7B_GLM_CERT_V2_results.json'), 'w'), indent=1)
open(os.path.join(LANE, 'qw7bv2_build.out'), 'w').write('\n'.join(log) + '\n')
print('\n'.join(log[-4:]))
if ok and len(twins) == 2:
    print('QW7B_GLM_CERT_V2 BUILD OK')
    sys.exit(0)
print('QW7B_GLM_CERT_V2 BUILD FAILED')
sys.exit(1)
