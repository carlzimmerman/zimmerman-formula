#!/usr/bin/env python3
"""QW5_VERIFY_LEAN_A harness: fresh from-source rebuild + independent audit of one Lean lane.

usage:
  QW5_REPO=<repo root> QW5_SCRATCH=<scratch root> python3 qw5_verify_lane.py <LANE> <tag>

  <scratch root> must hold mirror/ (a copy-on-write clone of the repo with
  mirror/fable_independent_2026/lean_2026/.lake/build removed) and out/ (created by this script).
  The lane's own committed build script is run UNMODIFIED from the scratch copy of its lane folder
  at mirror/qwen_4_push/AGENTS_2026_12_11/<LANE>/, so nothing under the real repository is written.

Runs the lane's own committed build script UNMODIFIED from a scratch copy of the lane folder
inside a scratch mirror of the repo (REPO depth preserved), then independently re-audits:
axioms per theorem (literal #print axioms + env walk), theorem count, source scan,
twins/controls, anchors. Never writes inside the real repository.
"""
import os, re, sys, json, time, glob, shutil, hashlib, subprocess

S = os.environ.get('QW5_SCRATCH', '')
if not S:
    raise SystemExit('set QW5_SCRATCH to the scratch root holding mirror/ and out/')
S = os.path.abspath(S)
MIRROR = os.path.join(S, 'mirror')
LEANROOT = os.path.join(MIRROR, 'fable_independent_2026', 'lean_2026')
REPO_REAL = os.environ.get('QW5_REPO', '')
if not REPO_REAL:
    raise SystemExit('set QW5_REPO to the repository root (read-only)')
REPO_REAL = os.path.abspath(REPO_REAL)
LANES_REL = 'qwen_4_push/AGENTS_2026_12_11'

CLAIMS = {
    'QW4_S18_INTEGRATED': dict(script='build_s18.py', ns='QW4S18', glob='QW4S18*.lean',
        theorems=61, record=66, lane=2, anchors=66, twins=2, controls=2,
        last='QW4_S18_INTEGRATED BUILD OK', build_out='qw4_s18_build.out',
        axioms_out='qw4_s18_axioms.out', twins_out='qw4_s18_twins.out', anchors_out='qw4_s18_anchors.out',
        peak='6.52 GB'),
    'QW4_SYMCRIT_P': dict(script='build_qw4_symcrit.py', ns='QW4SP', glob='QW4_Symcrit_*.lean',
        theorems=57, record=59, lane=2, anchors=59, twins=3, controls=3,
        last='QW4SYMCRIT BUILD OK', build_out='qw4_symcrit_build.out',
        axioms_out='qw4_symcrit_axioms.out', twins_out='qw4_symcrit_twins.out', anchors_out='qw4_symcrit_anchors.out',
        peak='6.08 GiB'),
    'QW4_SLIP_LIFT': dict(script='build_qw4lift.py', ns='QW4LIFT', glob='QW4LIFT*.lean',
        theorems=33, record=70, lane=3, anchors=70, twins=4, controls=4,
        last='QW4_SLIP_LIFT BUILD OK', build_out='qw4lift_build.out',
        axioms_out='qw4lift_axioms.out', twins_out='qw4lift_twins.out', anchors_out='qw4lift_anchors.out',
        peak='6.53 GB'),
    'QW4_CHART_DENSITY': dict(script='build_chart_density.py', ns='QW4CD', glob='QW4CD_*.lean',
        theorems=84, record=69, lane=4, anchors=69, twins=2, controls=2,
        last='QW4_CHART_DENSITY BUILD OK', build_out='qw4cd_build.out',
        axioms_out='qw4cd_axioms.out', twins_out='qw4cd_twins.out', anchors_out='qw4cd_anchors.out',
        peak='5.86 GB'),
    'QW4_WLAW_LOCAL': dict(script='build_qw4_wlaw_local.py', ns='QW4W', glob='QW4W*.lean',
        theorems=39, record=68, lane=3, anchors=68, twins=3, controls=3,
        last='QW4_WLAW_LOCAL BUILD OK', build_out='qw4wlaw_build.out',
        axioms_out='qw4wlaw_axioms.out', twins_out='qw4wlaw_twins.out', anchors_out='qw4wlaw_anchors.out',
        peak='6544375808 bytes (6.54 GB)'),
    'QW4_S2B_WEAK': dict(script='build_qw4s2b.py', ns='QW4.S2bWeak', glob='QW4S2B*.lean',
        theorems=35, record=6, lane=5, anchors=6, twins=5, controls=5,
        last='QW4_S2B_WEAK BUILD OK', build_out='qw4_s2b_build.out',
        axioms_out='qw4_s2b_axioms.out', twins_out='qw4_s2b_twins.out', anchors_out='qw4_s2b_anchors.out',
        peak='3127.5 MiB'),
    'QW4_S14B_DOMAIN': dict(script='build_qw4s14b.py', ns='QW4.S14B', glob='QW4S14B*.lean',
        theorems=34, record=22, lane=2, anchors=22, twins=3, controls=3,
        last='QW4_S14B_DOMAIN BUILD OK', build_out='qw4s14b_build.out',
        axioms_out='qw4s14b_axioms.out', twins_out='qw4s14b_twins.out', anchors_out='qw4s14b_anchors.out',
        peak='3153.5 MiB'),
}
STANDARD = {'propext', 'Classical.choice', 'Quot.sound'}
TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')


def san(s):
    for p, tok in ((S, '<scratch>'), (MIRROR, '<mirror>'), (REPO_REAL, '<repo>'),
                   (os.path.expanduser('~'), '<home>')):
        s = s.replace(p, tok)
    return s


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, 'w').write(text)


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def free_mem_gb():
    out = subprocess.run(['vm_stat'], capture_output=True, text=True).stdout
    pages = 0
    for line in out.splitlines():
        m = re.match(r'(Pages free|Pages inactive|Pages speculative):\s+(\d+)\.', line)
        if m:
            pages += int(m.group(2))
    return pages * 16384 / 1e9


def free_disk_gb(path):
    u = shutil.disk_usage(path)
    return u.free / 1e9


def lean_env_base():
    base = subprocess.run(['lake', 'env', 'printenv', 'LEAN_PATH'], cwd=LEANROOT,
                          capture_output=True, text=True).stdout.strip()
    base = ':'.join(p for p in base.split(':') if not p.startswith(LEANROOT + '/.lake/build'))
    leanb = subprocess.run(['lake', 'env', 'which', 'lean'], cwd=LEANROOT,
                           capture_output=True, text=True).stdout.strip()
    return base, leanb


def comment_stripped_lines(path):
    """Yield code text per line: nested /- -/ and -- comments removed, strings kept."""
    src = open(path, encoding='utf-8').read()
    out = []
    i, n = 0, len(src)
    depth = 0
    while i < n:
        c = src[i]
        if depth:
            if src.startswith('/-', i):
                depth += 1; i += 2; continue
            if src.startswith('-/', i):
                depth -= 1; i += 2; continue
            out.append('\n' if c == '\n' else ' ')
            i += 1; continue
        if src.startswith('/-', i):
            depth = 1; i += 2; continue
        if src.startswith('--', i):
            while i < n and src[i] != '\n':
                i += 1
            continue
        if c == '"':
            out.append(c); i += 1
            while i < n:
                if src[i] == '\\':
                    out.append(src[i:i+2]); i += 2; continue
                out.append(src[i])
                if src[i] == '"':
                    i += 1; break
                i += 1
            continue
        out.append(c); i += 1
    return ''.join(out).splitlines()


def source_scan(paths):
    bad = []
    decls = []
    for p in paths:
        for ln in comment_stripped_lines(p):
            if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b', ln) or \
               re.match(r'\s*(axiom|unsafe)\b', ln):
                bad.append((os.path.basename(p), ln.strip()[:160]))
            m = re.match(r"\s*(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+|noncomputable\s+)*"
                         r"(theorem|lemma)\s+([A-Za-z0-9_.'\u00ab\u00bb]+)", ln)
            if m:
                decls.append((os.path.basename(p), m.group(2)))
    return bad, decls


def run_lean(args, env, timeout=1800):
    t0 = time.time()
    p = subprocess.Popen(['nice', '-n', '10'] + args, env=env, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True)
    try:
        out, _ = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        p.kill(); out, _ = p.communicate()
        return -9, out or '', time.time() - t0, True
    return p.returncode, out or '', time.time() - t0, False


def main():
    lane = sys.argv[1]
    tag = sys.argv[2] if len(sys.argv) > 2 else 'r1'
    C = CLAIMS[lane]
    LDIR = os.path.join(MIRROR, LANES_REL, lane)
    CAP = os.path.join(S, 'captures', lane)
    OUT = os.path.join(S, 'out', lane + '_' + tag)
    REUSE = os.environ.get('REUSE', '0') == '1'
    if REUSE:
        if not os.path.isdir(OUT) or not os.listdir(OUT):
            raise SystemExit('REUSE=1 but OUT is missing/empty: ' + OUT)
    else:
        if os.path.exists(OUT):
            raise SystemExit('OUT already exists: ' + OUT)
        os.makedirs(OUT)
    os.makedirs(CAP, exist_ok=True)
    res = {'lane': lane, 'tag': tag, 'claims': C, 'checks': {}, 'diff': [], 'notes': []}

    # ---- 0. provenance: mirror lane sources identical to the committed repo sources
    prov = []
    for p in sorted(glob.glob(os.path.join(LDIR, '*.lean')) + glob.glob(os.path.join(LDIR, 'twins', '*.lean'))
                    + glob.glob(os.path.join(LDIR, 'twins', 'controls', '*.lean'))):
        rel = os.path.relpath(p, LDIR)
        rp = os.path.join(REPO_REAL, LANES_REL, lane, rel)
        same = os.path.exists(rp) and sha(p) == sha(rp)
        prov.append({'file': rel, 'sha_mirror_eq_repo': same})
    res['provenance_sources'] = prov
    if not all(x['sha_mirror_eq_repo'] for x in prov):
        res['diff'].append('mirror lane source != committed repo source for some file')

    # ---- 1. environment checks
    base, leanb = lean_env_base()
    bad_paths = [p for p in base.split(':') if p.startswith(LEANROOT + '/.lake/build')]
    lp = subprocess.run([leanb, '--version'], capture_output=True, text=True).stdout.strip()
    mrev = [p.get('rev') for p in json.load(open(os.path.join(LEANROOT, 'lake-manifest.json')))['packages']
            if p.get('name') == 'mathlib']
    env = dict(os.environ, LEAN_PATH=OUT + ':' + base, LEAN_NUM_THREADS='2')
    res['checks']['toolchain'] = lp
    res['checks']['mathlib'] = mrev[0] if mrev else 'not found'
    res['checks']['leanpath_record_build_entries'] = bad_paths
    write(os.path.join(CAP, 'leanpath_check.txt'),
          '# independent LEAN_PATH check, lane %s\n# toolchain: %s\n# mathlib: %s\n'
          '# entries under the record lake build folder (<repo>/fable_independent_2026/lean_2026/.lake/build): %d\n'
          '# LEAN_PATH = <out> + (%d Mathlib/dependency entries; record build folder removed)\n'
          % (lane, lp, mrev[0] if mrev else 'not found', len(bad_paths), len(base.split(':'))) +
          TERM + '\n')
    if bad_paths:
        res['diff'].append('record lake build folder ON LEAN_PATH: %d entries' % len(bad_paths))
    if '4.34.0-rc2' not in lp or not (mrev and mrev[0].startswith('85e3a25e006c')):
        res['diff'].append('toolchain/mathlib revision mismatch: %s / %s' % (lp, mrev))

    mem0, disk0 = free_mem_gb(), free_disk_gb(S)
    res['checks']['free_mem_gb_before'] = round(mem0, 1)
    res['checks']['free_disk_gb_before'] = round(disk0, 1)
    if mem0 < 12:
        res['diff'].append('free memory below 12 GB before build: %.1f' % mem0)

    # ---- 2. run the lane's own build script UNMODIFIED from the scratch copy
    t0 = time.time()
    if REUSE:
        console, build_rc, wall, timed_out = '', 0, 0.0, False
        if not os.path.exists(os.path.join(LDIR, C['build_out'])):
            raise SystemExit('REUSE=1 but lane build capture missing')
    else:
        p = subprocess.Popen([sys.executable, os.path.join(LDIR, C['script']), OUT], cwd=LDIR,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                             env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1'))
        timed_out = False
        try:
            console, _ = p.communicate(timeout=900)
        except subprocess.TimeoutExpired:
            p.kill(); console, _ = p.communicate(); timed_out = True
        wall = time.time() - t0
        build_rc = p.returncode
    write(os.path.join(CAP, 'build_console.out') if not (REUSE and os.path.exists(os.path.join(CAP, 'build_console.out'))) else os.devnull,
          '# console of the lane build script, run unmodified from a scratch copy: python3 %s <empty OUT>\n' % C['script'] +
          san(console or '') + '\n' + TERM + '\n')
    res['checks']['build_exit'] = build_rc
    res['checks']['build_wall_s'] = round(wall, 1)
    res['checks']['reused_build_dir'] = REUSE
    res['checks']['build_timeout_900s'] = timed_out

    # collect lane .out captures
    outs = {}
    for name in (C['build_out'], C['axioms_out'], C['twins_out'], C['anchors_out']):
        src = os.path.join(LDIR, name)
        if os.path.exists(src):
            txt = open(src).read()
            write(os.path.join(CAP, name), txt if txt.endswith('\n') else txt + '\n')
            outs[name] = txt
    build_out = outs.get(C['build_out'], '')
    write(os.path.join(CAP, 'build.out.raw'), san(build_out))

    def verdict_line(txt):
        """Last non-empty line that is not part of the mandated termination note appended after the run."""
        keep = []
        for ln in txt.splitlines():
            s = ln.strip()
            if not s:
                continue
            if s.startswith('# appended after the run') or s.startswith('qwen_4_push wave 2026-12-11') \
                    or 'pooled; adopts nothing; changes no gate word.' in s:
                continue
            keep.append(s)
        return keep[-1] if keep else ''

    last = verdict_line(build_out) if build_out.strip() else ''
    res['checks']['build_last_line'] = last
    res['checks']['last_line_claim'] = C['last']
    ok_build = (not timed_out) and build_rc == 0 and last == C['last']
    if timed_out:
        res['diff'].append('TIMEOUT: build exceeded 900 s (%.0f s)' % wall)
    elif build_rc != 0:
        res['diff'].append('build script exit %s' % build_rc)
    elif last != C['last']:
        res['diff'].append('last line %r != claim %r' % (last, C['last']))

    # record module / lane module counts + errors from build.out
    rec_mods, lane_mods, errs, sorryw = [], [], 0, 0
    section = None
    for ln in build_out.splitlines():
        if ln.startswith('## record modules'):
            section = 'record'; continue
        if ln.startswith('## lane modules'):
            section = 'lane'; continue
        m = re.match(r'^(\S+) exit (\d+) ([\d.]+)s errors (\d+) sorry-warnings (\d+)', ln)
        if m:
            mod, rc, dt, ne, ns = m.group(1), int(m.group(2)), float(m.group(3)), int(m.group(4)), int(m.group(5))
            if mod.endswith('_AxAll'):
                continue
            (rec_mods if section == 'record' else lane_mods).append((mod, rc, ne, ns))
            errs += ne; sorryw += ns
    res['checks']['record_modules_compiled'] = len(rec_mods)
    res['checks']['lane_modules_compiled'] = len(lane_mods)
    res['checks']['record_module_claim'] = C['record']
    res['checks']['lane_module_claim'] = C['lane']
    res['checks']['compile_errors_total'] = errs
    res['checks']['sorry_warnings_total'] = sorryw
    if rec_mods and len(rec_mods) != C['record']:
        res['diff'].append('record module count %d != claim %d' % (len(rec_mods), C['record']))
    if lane_mods and len(lane_mods) != C['lane']:
        res['diff'].append('lane module count %d != claim %d' % (len(lane_mods), C['lane']))
    if any(x[1] != 0 for x in rec_mods + lane_mods) or errs or sorryw:
        res['diff'].append('compile failures/errors/sorry-warnings: %r' % ([x for x in rec_mods + lane_mods if x[1] != 0], errs, sorryw))

    # lane module names in import order (for the audit)
    lmods = [m[0] for m in lane_mods]
    if not lmods:
        lmods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LDIR, C['glob'])))
    res['checks']['lane_modules'] = lmods

    # lane source files
    lane_src = sorted(glob.glob(os.path.join(LDIR, C['glob'])))

    # ---- 3. independent source scan (comments stripped)
    bad, decls = source_scan(lane_src)
    res['checks']['source_scan_code_lines'] = len(bad)
    res['checks']['source_scan_examples'] = bad[:5]
    res['checks']['source_theorem_lemma_decls'] = len(decls)
    if bad:
        res['diff'].append('source scan non-zero: %d code lines' % len(bad))

    # ---- 4. independent axiom audit (env walk + literal #print axioms)
    audit = {'count': None, 'names': [], 'sets': {}, 'nonstandard': [], 'sorryAx': [], 'strict_subsets': 0,
             'print_capture': '', 'env_capture': ''}
    if ok_build:
        hdr = 'import Lean\n' + ''.join('import %s\n' % m for m in lmods)
        gen = hdr + r'''
open Lean Elab Command
elab "#aw_list " pre:ident : command => do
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
    logInfo m!"AW_THM {n}"
    logInfo m!"AW_AX {n} | {axs}"
  logInfo m!"AW_COUNT {sorted.size}"
  logInfo m!"AW_BAD {bad}"
#aw_list ''' + C['ns'] + '\n'
        ap = os.path.join(OUT, 'AW_Audit.lean')
        write(ap, gen)
        rc, out, dt, to = run_lean([leanb, '-R', OUT, '-o', os.path.join(OUT, 'AW_Audit.olean'), ap], env)
        audit['env_capture'] = out
        audit['env_rc'] = rc
        names, sets, badn, count = [], {}, 0, None
        for ln in out.splitlines():
            m = re.search(r'AW_THM (\S+)$', ln.strip())
            if m:
                names.append(m.group(1)); continue
            m = re.search(r'AW_AX (\S+) \| \[(.*?)\]$', ln.strip())
            if m:
                sets[m.group(1)] = set(x.strip() for x in m.group(2).split(',') if x.strip())
                continue
            m = re.search(r'AW_COUNT (\d+)$', ln.strip())
            if m:
                count = int(m.group(1)); continue
            m = re.search(r'AW_BAD (\d+)$', ln.strip())
            if m:
                badn = int(m.group(1))
        audit['count'] = count
        audit['names'] = names
        audit['sets'] = {k: sorted(v) for k, v in sets.items()}
        audit['env_bad'] = badn
        # literal #print axioms for every name
        gen2 = hdr + ''.join('#print axioms %s\n' % n for n in names)
        pp = os.path.join(OUT, 'AW_PrintAxioms.lean')
        write(pp, gen2)
        rc2, out2, dt2, to2 = run_lean([leanb, '-R', OUT, '-o', os.path.join(OUT, 'AW_PrintAxioms.olean'), pp], env)
        audit['print_rc'] = rc2
        audit['print_capture'] = out2
        psets = {}
        for ln in out2.splitlines():
            s = re.sub(r'^.*?\binfo:\s*', '', ln.strip())
            m = re.match(r"^'?(.+?)'? depends on axioms: \[(.*)\]$", s)
            if m:
                psets[m.group(1)] = set(x.strip() for x in m.group(2).split(',') if x.strip())
                continue
            m = re.match(r"^'?(.+?)'? does not depend on any axioms$", s)
            if m:
                psets[m.group(1)] = set()
        audit['print_sets_count'] = len(psets)
        allsets = {}
        for n in names:
            a = sets.get(n)
            b = psets.get(n)
            if a is None and b is None:
                continue
            allsets[n] = {'env': sorted(a) if a is not None else None,
                          'print': sorted(b) if b is not None else None}
        audit['sets'] = allsets
        nonstd = [n for n, v in allsets.items()
                  if not (set(v['print'] if v['print'] is not None else v['env']) <= STANDARD)]
        # a theorem with neither audit line is a finding
        missing = [n for n in names if n not in allsets]
        audit['nonstandard'] = nonstd
        audit['missing'] = missing
        sorry_names = [n for n, v in allsets.items()
                       if 'sorryAx' in (v['print'] or []) or 'sorryAx' in (v['env'] or [])]
        audit['sorryAx'] = sorry_names
        audit['strict_subsets'] = sum(1 for v in allsets.values()
                                      if set(v['print'] if v['print'] is not None else v['env']) < STANDARD)
        write(os.path.join(CAP, 'independent_axioms.out'),
              '# independent axiom audit, lane %s, namespace %s\n' % (lane, C['ns']) +
              '# (i) env walk with collectAxioms over every thmInfo constant; (ii) literal #print axioms per theorem\n' +
              '# toolchain: %s; mathlib: %s\n' % (lp, mrev[0] if mrev else '?') +
              '# AW_COUNT %s; theorems printed: %d; non-standard: %d; sorryAx: %d; strict subsets: %d\n'
              % (audit['count'], len(allsets), len(nonstd), len(sorry_names), audit['strict_subsets']) +
              san(out2) + '\n' + TERM + '\n')
        if rc != 0 or rc2 != 0:
            res['diff'].append('independent audit compile failed: env rc %s, print rc %s' % (rc, rc2))
        if count != C['theorems']:
            res['diff'].append('theorem count %s != claim %d' % (count, C['theorems']))
        if badn:
            res['diff'].append('non-standard axioms (env walk): %d' % badn)
        if nonstd or missing or sorry_names:
            res['diff'].append('axiom audit findings: nonstandard=%r missing=%r sorryAx=%r'
                               % (nonstd[:5], missing[:5], sorry_names[:5]))
        # cross-check declared names vs audit names (audit names include the namespace prefix)
        aud_parts = set()
        for n in names:
            parts = n.split('.')
            for k in (1, 2, 3):
                if len(parts) >= k:
                    aud_parts.add('.'.join(parts[-k:]))
        src_names = set(d[1].strip('\u00ab\u00bb') for d in decls)
        unmatched = sorted(src_names - aud_parts)
        res['checks']['source_decls_not_in_audit'] = unmatched[:20]
        res['checks']['source_decl_count'] = len(src_names)
        res['checks']['equation_lemmas_in_audit'] = sum(1 for n in names if re.search(r'\.eq_\d+$', n))
        full = [n for n, v in allsets.items()
                if set(v['print'] if v['print'] is not None else v['env']) == STANDARD]
        subs = {n: sorted(set(v['print'] if v['print'] is not None else v['env']))
                for n, v in allsets.items() if n not in full}
        res['checks']['axioms_exactly_three'] = len(full)
        res['checks']['axioms_strict_subset_theorems'] = subs
    else:
        res['notes'].append('build failed/timed out: axiom audit not run (NOT EVALUATED)')

    res['audit'] = {k: v for k, v in audit.items() if k not in ('print_capture', 'env_capture')}
    res['checks']['theorems_audited'] = audit['count']

    # ---- 5. twins and controls, rebuilt independently
    tw_res = {'twins': [], 'controls': []}
    if os.path.isdir(OUT):
        for p in sorted(glob.glob(os.path.join(LDIR, 'twins', '*.lean'))):
            name = os.path.basename(p)[:-5]
            rc, out, dt, to = run_lean([leanb, '-R', os.path.dirname(p), p], env, timeout=600)
            errs_l = [l for l in out.splitlines() if ': error' in l]
            own = [l for l in errs_l if name in l and 'unknown module' not in l and 'object file' not in l]
            good = rc != 0 and bool(own) and not any('unknown module' in l or 'object file' in l for l in errs_l)
            tw_res['twins'].append({'name': name, 'exit': rc, 'fails_as_required': good,
                                    'error': san(own[0])[:200] if own else (san(errs_l[0])[:200] if errs_l else '')})
        for p in sorted(glob.glob(os.path.join(LDIR, 'twins', 'controls', '*.lean'))):
            name = os.path.basename(p)[:-5]
            rc, out, dt, to = run_lean([leanb, '-R', os.path.dirname(p), p], env, timeout=600)
            good = rc == 0 and ': error' not in out
            tw_res['controls'].append({'name': name, 'exit': rc, 'compiles': good})
        tw_txt = ['# independent twin/control rebuild, lane ' + lane,
                  '# each twin must fail with an error inside the twin file; each control must compile']
        tw_txt += ['twin %s exit %d -> %s :: %s' % (t['name'], t['exit'],
                   'FAILS AS REQUIRED' if t['fails_as_required'] else 'DOES NOT FAIL AS REQUIRED', t['error'])
                   for t in tw_res['twins']]
        tw_txt += ['control %s exit %d -> %s' % (c['name'], c['exit'],
                   'COMPILES AS REQUIRED' if c['compiles'] else 'DOES NOT COMPILE')
                   for c in tw_res['controls']]
        tw_txt.append('# twins failing: %d/%d; controls compiling: %d/%d'
                      % (sum(t['fails_as_required'] for t in tw_res['twins']), len(tw_res['twins']),
                         sum(c['compiles'] for c in tw_res['controls']), len(tw_res['controls'])))
        write(os.path.join(CAP, 'independent_twins.out'), '\n'.join(tw_txt) + '\n' + TERM + '\n')
    res['checks']['twins_failing'] = sum(t['fails_as_required'] for t in tw_res['twins'])
    res['checks']['twins_total'] = len(tw_res['twins'])
    res['checks']['controls_compiling'] = sum(c['compiles'] for c in tw_res['controls'])
    res['checks']['controls_total'] = len(tw_res['controls'])
    res['twins'] = tw_res
    if len(tw_res['twins']) != C['twins'] or res['checks']['twins_failing'] != C['twins']:
        res['diff'].append('twins %d/%d != claim %d/%d' % (res['checks']['twins_failing'], len(tw_res['twins']),
                                                           C['twins'], C['twins']))
    if len(tw_res['controls']) != C['controls'] or res['checks']['controls_compiling'] != C['controls']:
        res['diff'].append('controls %d/%d != claim %d/%d' % (res['checks']['controls_compiling'],
                                                              len(tw_res['controls']), C['controls'], C['controls']))

    # ---- 6. anchors: recompute SHA-256 against the real repo files, compare to lane capture
    anc = {}
    aout = outs.get(C['anchors_out'], '')
    for ln in aout.splitlines():
        m = re.match(r'^([0-9a-f]{64})  (\S.*)$', ln.strip())
        if m:
            anc[m.group(2)] = m.group(1)
    recomputed, mismatch, missing = {}, [], []
    for rel, h in anc.items():
        rp = os.path.join(REPO_REAL, rel)
        if not os.path.exists(rp):
            missing.append(rel); continue
        h2 = sha(rp)
        recomputed[rel] = h2
        if h2 != h:
            mismatch.append(rel)
    res['checks']['anchors_published'] = len(anc)
    res['checks']['anchors_recomputed'] = len(recomputed)
    res['checks']['anchors_mismatch'] = mismatch
    res['checks']['anchors_missing'] = missing
    before_after = 'True' in aout and 'before = after: True' in aout
    res['checks']['anchors_before_equals_after_in_capture'] = before_after
    write(os.path.join(CAP, 'independent_anchors.out'),
          '# independent anchor audit, lane %s\n# published anchors: %d; recomputed against the real repo sources: %d\n'
          '# SHA-256 mismatches: %d; missing sources: %d; lane capture says before = after: %s\n'
          % (lane, len(anc), len(recomputed), len(mismatch), len(missing), before_after) +
          ''.join('%s  %s\n' % (recomputed[k], k) for k in sorted(recomputed)) + TERM + '\n')
    if len(anc) != C['anchors'] or len(recomputed) != C['anchors'] or mismatch or missing:
        res['diff'].append('anchors: published %d, recomputed %d, mismatch %r, missing %r'
                           % (len(anc), len(recomputed), mismatch[:3], missing[:3]))

    # ---- 7. peak memory advisory
    pk = None
    for ln in build_out.splitlines():
        if 'peak' in ln and ('resident' in ln) and ':' in ln:
            tail = ln.rsplit(':', 1)[1].strip()
            m = re.match(r'([0-9.]+)\s*(GB|GiB|MiB|bytes|MB|KB)?', tail)
            if m:
                val = m.group(1)
                unit = m.group(2)
                if not unit:
                    prefix = ln.rsplit(':', 1)[0]
                    for u in ('GiB', 'GB', 'MiB', 'bytes', 'MB', 'KB'):
                        if u in prefix:
                            unit = u
                            break
                if not unit and float(val) > 1e6:
                    unit = 'bytes'
                pk = '%s %s' % (val, unit) if unit else val
    res['checks']['peak_memory_audited'] = pk
    res['checks']['peak_memory_claim'] = C['peak']

    # ---- 8. verdict
    res['verdict'] = 'MATCH' if not res['diff'] else 'DIFF'
    write(os.path.join(CAP, 'lane_result.json'), json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ('lane', 'verdict', 'diff', 'checks')}, indent=1)[:6000])
    return 0


if __name__ == '__main__':
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
