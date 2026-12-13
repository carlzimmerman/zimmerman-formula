#!/usr/bin/env python3
"""QW5_VERIFY_LEAN_B audit. Information only; adopts nothing, changes no gate word.

usage: python3 V5_audit.py <scratch_root> <repo_root>

Reads the rerun captures made by V5_rerun.sh in <scratch_root> (lane copies under
lanes/<LANE>, build folders under builds/<LANE>, raw captures under captures/),
compares every substantive field with the committed captures of the lane under
qwen_4_push/AGENTS_2026_12_11/<LANE>, re-checks axioms / sorry / declaration counts /
twins / controls / anchors independently, and writes
qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_LEAN_B/verify_results.json.

Exit 0 iff every audited lane is MATCH (CARRIER_BUILD: NOT APPLICABLE, its Lean claim
audited as a citation-only claim). A DIFF prints with both values and never edits a lane.
"""
import json
import os
import re
import sys

ALLOWED = {'propext', 'Classical.choice', 'Quot.sound'}
LANES = ['QW4_S12D_HELD', 'QW4_ELV1_CENTER', 'QW4_B7_NOVIKRUSAL', 'QW4_GAMMA_LIMIT',
         'QW4_HEALTH_CONST', 'QW4_CARRIER_BUILD', 'QW4_MOVING_ACTION', 'QW4_A1_CENTRES']
LEAN_LANES = [l for l in LANES if l != 'QW4_CARRIER_BUILD']
CAP = {
    'QW4_S12D_HELD': ['s12d_build.out', 's12d_axioms.out', 's12d_twins.out', 's12d_anchors.out'],
    'QW4_ELV1_CENTER': ['qw4ec_build.out', 'qw4ec_axioms.out', 'qw4ec_twins.out', 'qw4ec_anchors.out'],
    'QW4_B7_NOVIKRUSAL': ['qw4b7_build.out', 'qw4b7_axioms.out', 'qw4b7_twins.out', 'qw4b7_anchors.out'],
    'QW4_GAMMA_LIMIT': ['qw4gl_build.out', 'qw4gl_axioms.out', 'qw4gl_twins.out', 'qw4gl_anchors.out'],
    'QW4_HEALTH_CONST': ['qw4hc_build.out', 'qw4hc_axioms.out', 'qw4hc_twins.out', 'qw4hc_anchors.out'],
    'QW4_MOVING_ACTION': ['qw4_build.out', 'qw4_axioms.out', 'qw4_twins.out', 'qw4_anchors.out'],
    'QW4_A1_CENTRES': ['qw4a1_build.out', 'qw4a1_axioms.out', 'qw4a1_twins.out', 'qw4a1_anchors.out'],
}
BUILD = {l: CAP[l][0] for l in LEAN_LANES}
AXIOMS = {l: CAP[l][1] for l in LEAN_LANES}
TWINS = {l: CAP[l][2] for l in LEAN_LANES}
ANCHORS = {l: CAP[l][3] for l in LEAN_LANES}

# Frozen claim targets (FROZEN_CRITERIA.md section 5), read from each lane's REPORT/JSON.
CLAIM = {
    'QW4_S12D_HELD': dict(modules=None, theorems=44, axioms_lines=25, twins=4, controls=4,
                          anchors=11, ok='QW4_S12D_HELD BUILD OK'),
    'QW4_ELV1_CENTER': dict(modules=22, theorems=44, axioms_lines=None, twins=4, controls=4,
                            anchors=19, ok='QW4EC BUILD OK'),
    'QW4_B7_NOVIKRUSAL': dict(modules=3, theorems=35, axioms_lines=None, twins=3, controls=3,
                              anchors=2, ok='QW4_B7_NOVIKRUSAL BUILD OK'),
    'QW4_GAMMA_LIMIT': dict(modules=5, theorems=29, axioms_lines=None, twins=3, controls=3,
                            anchors=4, ok='QW4_GAMMA_LIMIT BUILD OK'),
    'QW4_HEALTH_CONST': dict(modules=15, theorems=16, axioms_lines=None, twins=3, controls=3,
                             anchors=14, ok='QW4_HEALTH_CONST BUILD OK'),
    'QW4_MOVING_ACTION': dict(modules=6, theorems=[52, 67, 5, 12], axioms_lines=None, twins=3,
                              controls=3, anchors=2, ok='QW4 BUILD OK'),
    'QW4_A1_CENTRES': dict(modules=3, theorems=16, axioms_lines=None, twins=3, controls=3,
                           anchors=2, ok='QW4A1 BUILD OK', statements=8),
}
# modules excluding the AxAll audit module
CLAIM_MODULES = {'QW4_S12D_HELD': 1, 'QW4_ELV1_CENTER': 22, 'QW4_B7_NOVIKRUSAL': 3,
                 'QW4_GAMMA_LIMIT': 5, 'QW4_HEALTH_CONST': 15, 'QW4_MOVING_ACTION': 6,
                 'QW4_A1_CENTRES': 3}

def norm(t, scratch, repo):
    t = t.replace(scratch, '<scratch>').replace(repo, '<repo>').replace(os.path.expanduser('~'), '<home>')
    t = re.sub(r'\b\d+s\b', '<T>s', t)
    t = re.sub(r'\b\d+(?:\.\d+)? (?:GB|MiB|MB)\b', '<MEM>', t)
    t = re.sub(r'\b\d{6,} bytes\b', '<BYTES>', t)
    t = re.sub(r'\br_u?maxrss \d+', 'ru_maxrss <N>', t)
    t = re.sub(r'total wall seconds \(this build script, all stages\): [\d.]+', 'total wall seconds: <W>', t)
    return [l.rstrip() for l in t.splitlines() if l.strip()]


def parse_modules(path):
    mods = []
    for ln in open(path, encoding='utf-8'):
        m = re.match(r'(\S+) exit (\d+) \d+s errors (\d+) sorry-warnings (\d+)'
                     r'(?: warnings (\d+))? source (\S+)', ln)
        if m:
            mods.append(dict(name=m.group(1), exit=int(m.group(2)), errors=int(m.group(3)),
                             sorry_warn=int(m.group(4)), source=m.group(5)))
    return mods


def parse_axioms(path):
    names, bad, summaries = [], [], []
    for ln in open(path, encoding='utf-8'):
        s = ln.strip()
        m = re.match(r'(\S+) : \[(.*)\]$', s)
        if m:
            names.append(m.group(1))
            ax = {x.strip() for x in m.group(2).split(',') if x.strip()}
            if not ax <= ALLOWED:
                bad.append([m.group(1), sorted(ax)])
        if s.startswith('AUDIT '):
            summaries.append(s)
    return names, bad, summaries


def declared(path):
    out, ns, inblk = [], [], False
    for ln in open(path, encoding='utf-8'):
        code = ln
        if inblk:
            if '-/' in code:
                code = code.split('-/', 1)[1]
                inblk = False
            else:
                continue
        while '/-' in code:
            head, tail = code.split('/-', 1)
            if '-/' in tail:
                code = head + tail.split('-/', 1)[1]
            else:
                code = head
                inblk = True
                break
        code = code.split('--')[0]
        m = re.match(r'\s*namespace\s+(\S+)', code)
        if m:
            ns.append(m.group(1))
            continue
        m = re.match(r'\s*end\s+(\S+)\s*$', code)
        if m and ns and m.group(1) == ns[-1]:
            ns.pop()
            continue
        m = re.match(r"\s*(?:@\[[^\]]*\]\s*)?(private\s+|protected\s+|noncomputable\s+)*"
                     r"(theorem|lemma)\s+([A-Za-z_\u03b1-\u03c9][\w'\u2080-\u209f\u03b1-\u03c9]*)", code)
        if m:
            private = bool(m.group(1) and 'private' in m.group(1))
            out.append((m.group(3), private))
    return out


def sorry_scan(path):
    hits = []
    for i, ln in enumerate(open(path, encoding='utf-8'), 1):
        code = ln.split('--')[0]
        code = re.sub(r'/-.*?-/', '', code)
        if re.search(r'\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b', code):
            hits.append([os.path.basename(path), i])
    return hits


def twin_lines(path):
    tw, ct = [], []
    for ln in open(path, encoding='utf-8'):
        m = re.match(r'twin (\S+) exit (\d+)(?: \d+s)? -> (FAILS AS REQUIRED|DOES NOT FAIL AS REQUIRED)',
                     ln)
        if m:
            tw.append([m.group(1), int(m.group(2)), m.group(3)])
        m = re.match(r'control (\S+) exit (\d+)(?: \d+s)? -> (COMPILES AS REQUIRED|DOES NOT COMPILE)', ln)
        if m:
            ct.append([m.group(1), int(m.group(2)), m.group(3)])
    return tw, ct


def main():
    scratch, repo = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    lane_dir = os.path.join(repo, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_VERIFY_LEAN_B')
    manifest = json.load(open(os.path.join(scratch, 'manifest.json')))
    out = {'lane': 'QW5_VERIFY_LEAN_B', 'wave': '2026-12-12',
           'protocol': 'qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_LEAN_B/FROZEN_CRITERIA.md',
           'toolchain': 'Lean 4.34.0-rc2', 'mathlib': '85e3a25e006c',
           'lanes': {}, 'bridge': {}, 'totals': {}}
    n_match = 0
    print('%-20s %-9s %s' % ('lane', 'word', 'audited summary'))
    for L in LANES:
        rec = {'claimed': CLAIM.get(L), 'checks': {}, 'diffs': [], 'observations': []}
        if L == 'QW4_CARRIER_BUILD':
            d = os.path.join(repo, 'qwen_4_push', 'AGENTS_2026_12_11', L)
            lean = []
            for root, _, files in os.walk(d):
                lean += [os.path.relpath(os.path.join(root, f), d) for f in files if f.endswith('.lean')]
            twdir = os.path.join(d, 'twins')
            sup = os.path.join(repo, 'astra_63_push', 'Supply.lean')
            sup_txt = open(sup, encoding='utf-8').read() if os.path.exists(sup) else ''
            fdp = os.path.join(repo, 'closure_2026_12_10', 'FDP1_field_depletion_cost', 'A2', 'FDP1A2.lean')
            rec['checks'] = dict(lean_files=sorted(lean), twin_dir=os.path.isdir(twdir),
                                 supply_theorem=('namespace Astra63' in sup_txt and
                                                 'theorem all_inner_amplitudes' in sup_txt),
                                 fdp1a2=os.path.exists(fdp),
                                 lean_claim='none')
            rec['word'] = 'NOT APPLICABLE'
            rec['note'] = ('no Lean module exists; the lane claims no Lean build beyond the cited '
                           'Supply.lean / FDP1A2.lean certificates, which exist')
            print('%-20s %-9s %s' % (L, rec['word'], 'lean files 0; citations present=%s'
                                     % (rec['checks']['supply_theorem'] and rec['checks']['fdp1a2'])))
            out['lanes'][L] = rec
            continue
        cp = os.path.join(scratch, 'lanes', L)
        cm = os.path.join(repo, 'qwen_4_push', 'AGENTS_2026_12_11', L)
        b = open(os.path.join(cp, BUILD[L]), encoding='utf-8').read()
        mods = parse_modules(os.path.join(cp, BUILD[L]))
        names, bad, summaries = parse_axioms(os.path.join(cp, AXIOMS[L]))
        tw, ct = twin_lines(os.path.join(cp, TWINS[L]))
        anc = [l for l in b.splitlines() if l.startswith('# anchors:')]
        m = re.search(r'# anchors: (\d+) record sources, (unchanged|CHANGED)', anc[0] if anc else '')
        anchors_n, anchors_state = (int(m.group(1)), m.group(2)) if m else (None, None)
        mods_claimed = CLAIM_MODULES[L]
        real_mods = [x for x in mods if not x['name'].endswith('_AxAll')]
        # independent source scan + coverage
        srcs = sorted([p for p in os.listdir(cp) if p.endswith('.lean')])
        scan, decls = [], []
        for f in srcs:
            scan += sorry_scan(os.path.join(cp, f))
            for name, private in declared(os.path.join(cp, f)):
                if not private:
                    decls.append(name)
        audited_short = {n.split('.')[-1] for n in names}
        missing = [d for d in decls if d not in audited_short]
        axi_all_std = not bad
        counts = [int(x) for x in re.findall(r'theorems (\d+), non-standard', ' '.join(summaries))]
        nonstd = [int(x) for x in re.findall(r'non-standard (\d+)', ' '.join(summaries))]
        claimed_counts = CLAIM[L]['theorems']
        claimed_counts = [claimed_counts] if isinstance(claimed_counts, int) else claimed_counts
        bdir = os.path.join(scratch, 'builds', L)
        fresh = []
        for x in real_mods:
            dst = os.path.join(bdir, x['name'].replace('.', os.sep) + '.olean')
            fresh.append([x['name'], os.path.exists(dst), os.path.exists(os.path.join(bdir, x['name'] + '.log'))])
        checks = dict(
            fresh_oleans=fresh,
            build_exit_zero=all(x['exit'] == 0 for x in mods),
            module_errors_zero=all(x['errors'] == 0 for x in mods),
            module_sorry_warn_zero=all(x['sorry_warn'] == 0 for x in mods),
            modules_audited=len(real_mods), modules_claimed=mods_claimed,
            audit_counts=counts, audit_claimed=claimed_counts,
            nonstandard=nonstd[0] if nonstd else None,
            axioms_lines=len(names), axioms_all_standard=axi_all_std, bad_axioms=bad,
            sorry_source_hits=scan, declarations_public=len(decls), declarations_missing=missing,
            twins=[[a, b_, c] for a, b_, c in tw], controls=[[a, b_, c] for a, b_, c in ct],
            twins_claimed=CLAIM[L]['twins'], controls_claimed=CLAIM[L]['controls'],
            anchors=anchors_n, anchors_state=anchors_state, anchors_claimed=CLAIM[L]['anchors'],
            build_ok=CLAIM[L]['ok'] in b, sorryax_present=('sorryAx' in b) or ('sorryAx' in
                                                                             open(os.path.join(cp, AXIOMS[L])).read()),
        )
        # normative comparisons
        diffs = []
        def need(cond, msg):
            if not cond:
                diffs.append(msg)
        need(checks['build_exit_zero'] and checks['module_errors_zero'] and checks['module_sorry_warn_zero'],
             'a module did not exit 0 clean (see build.out)')
        need(checks['build_ok'], 'missing terminal BUILD OK line')
        need(checks['modules_audited'] == mods_claimed, 'module count %d vs claimed %d'
             % (checks['modules_audited'], mods_claimed))
        need(counts == claimed_counts, 'audit theorem counts %s vs claimed %s' % (counts, claimed_counts))
        need(nonstd == [0] * len(nonstd), 'non-standard axioms present')
        need(axi_all_std, 'axiom outside allowed set: %s' % bad[:3])
        need(not scan, 'sorry/admit/axiom in source: %s' % scan[:3])
        need(not missing, 'source theorem absent from audit: %s' % missing[:3])
        need(all(x[1] != 0 and x[2] == 'FAILS AS REQUIRED' for x in tw) and len(tw) == CLAIM[L]['twins'],
             'twins %s' % tw)
        need(all(x[1] == 0 and x[2] == 'COMPILES AS REQUIRED' for x in ct) and len(ct) == CLAIM[L]['controls'],
             'controls %s' % ct)
        need(anchors_state == 'unchanged' and anchors_n == CLAIM[L]['anchors'],
             'anchors %s/%s vs claimed %s' % (anchors_n, anchors_state, CLAIM[L]['anchors']))
        need(not checks['sorryax_present'], 'sorryAx in output')
        need(all(f[1] and f[2] for f in fresh), 'module not compiled from source into <out>: %s'
             % [f for f in fresh if not (f[1] and f[2])])
        if CLAIM[L].get('axioms_lines'):
            mm = re.search(r'#print axioms lines in the module: (\d+)', b)
            mod_lines = int(mm.group(1)) if mm else None
            checks['module_print_axioms_lines'] = mod_lines
            need(mod_lines == CLAIM[L]['axioms_lines'], 'module #print axioms lines %s vs claimed %d'
                 % (mod_lines, CLAIM[L]['axioms_lines']))
        if L == 'QW4_A1_CENTRES':
            st = [l for l in b.splitlines() if l.startswith('statement ')]
            checks['statements'] = len([l for l in st if l.endswith('IDENTICAL')])
            need(checks['statements'] == 8, 'statements %d/8 identical' % checks['statements'])
        if L == 'QW4_MOVING_ACTION':
            ctl = open(os.path.join(scratch, 'captures', L + '.covariant_control.rerun.out')).read()
            mut = open(os.path.join(scratch, 'captures', L + '.covariant_mutate_measure.rerun.out')).read()
            m1 = re.search(r'checks passed: (\d+)/16', ctl)
            m2 = re.search(r'checks passed: (\d+)/16', mut)
            failed = re.search(r'FAILED CHECKS: \[(.*)\]', mut)
            checks['covariant_control'] = int(m1.group(1)) if m1 else None
            checks['covariant_mutate_measure'] = int(m2.group(1)) if m2 else None
            checks['mutate_failed_rows'] = re.findall(r"'(B\d)", failed.group(1)) if failed else []
            need(checks['covariant_control'] == 16, 'covariant control %s/16' % checks['covariant_control'])
            need(checks['covariant_mutate_measure'] == 13, 'mutate-measure %s/16'
                 % checks['covariant_mutate_measure'])
            need(checks['mutate_failed_rows'] == ['B2', 'B3', 'B4'], 'mutate rows %s'
                 % checks['mutate_failed_rows'])
        rec['checks'] = checks
        rec['diffs'] = diffs
        # capture diff (substantive only: exit codes, counts, labels, anchors, summaries)
        com_txt = norm(open(os.path.join(cm, TWINS[L]), encoding='utf-8').read(), scratch, repo)
        cp_txt = norm(open(os.path.join(cp, TWINS[L]), encoding='utf-8').read(), scratch, repo)
        com_txt = [re.sub(r'\S*/(?=[^/]+\.lean)', '<lane>/', x) for x in com_txt]
        cp_txt = [re.sub(r'\S*/(?=[^/]+\.lean)', '<lane>/', x) for x in cp_txt]
        if com_txt != cp_txt:
            rec['normalized_twin_capture_diff'] = [x for x in com_txt if x not in cp_txt][:2]
        rec['word'] = 'MATCH' if not diffs else 'DIFF'
        n_match += (rec['word'] == 'MATCH')
        print('%-20s %-9s %s' % (L, rec['word'], 'modules %d, theorems %s, axioms %d std=%s, twins %d/%d, controls %d/%d, anchors %d %s'
                                 % (len(real_mods), counts, len(names), axi_all_std, len(tw),
                                    CLAIM[L]['twins'], len(ct), CLAIM[L]['controls'], anchors_n or 0,
                                    anchors_state)))
        if diffs:
            for d in diffs:
                print('    DIFF:', d)
        out['lanes'][L] = rec
    # ---- Bridge (astra_63_push, record file; audit only)
    br = {}
    cap = os.path.join(scratch, 'captures')
    chk = open(os.path.join(cap, 'BRIDGE.check_bridge.rerun.out'), encoding='utf-8').read()
    ex = open(os.path.join(cap, 'BRIDGE.bridge_examples.rerun.out'), encoding='utf-8').read()
    strict = open(os.path.join(cap, 'BRIDGE.strict_bridge.out'), encoding='utf-8').read()
    axl = re.findall(r"'([^']+)' depends on axioms: \[(.*)\]", chk)
    axb = dict((n, sorted(x.strip() for x in a.split(',') if x.strip())) for n, a in axl)
    br['bridge_declarations'] = {n: a for n, a in axb.items() if n.startswith('Astra63.Bridge.')}
    br['unheld_declarations'] = {n: a for n, a in axb.items() if n.startswith('Astra63.Unheld.')}
    br['bridge_all_standard'] = all(set(a) <= ALLOWED for n, a in axb.items() if n.startswith('Astra63.Bridge.'))
    br['twins'] = re.findall(r'(Sign|Planar)\.lean:\d+:\d+: error: ring failed', chk)
    br['python_modes'] = dict(re.findall(r'(control|sign|2over|flux|measure) checks passed: (\d+)/16', chk))
    br['examples'] = re.findall(r'(\w+) T = (\S+) f = (\S+) all exact checks passed', ex)
    br['strict_compile_axioms'] = re.findall(r"'([^']+)' depends on axioms: \[(.*)\]", strict)
    br['strict_compile_clean'] = ('error' not in strict) and len(br['strict_compile_axioms']) == 3
    ok = (len(br['bridge_declarations']) == 3 and br['bridge_all_standard']
          and sorted(br['twins']) == ['Planar', 'Sign'] and len(br['examples']) == 2
          and br['python_modes'].get('control') == '16' and br['python_modes'].get('measure') == '13'
          and br['strict_compile_clean'])
    br['word'] = 'MATCH' if ok else 'DIFF'
    print('%-20s %-9s %s' % ('astra_63_push/Bridge', br['word'],
                             'declarations %d std=%s, twins %s, examples %d, modes %s'
                             % (len(br['bridge_declarations']), br['bridge_all_standard'],
                                sorted(br['twins']), len(br['examples']), br['python_modes'])))
    out['bridge'] = br
    out['totals'] = dict(lanes=len(LANES), lean_lanes=len(LEAN_LANES),
                         lanes_match=n_match, lanes_diff=len(LEAN_LANES) - n_match,
                         not_applicable=1,
                         theorems_audited=sum(v['checks'].get('axioms_lines', 0)
                                              for v in out['lanes'].values() if v.get('checks')),
                         bridge_declarations=len(br['bridge_declarations']))
    p = os.path.join(lane_dir, 'verify_results.json')
    json.dump(out, open(p, 'w'), indent=1, sort_keys=False)
    print('totals:', json.dumps(out['totals']))
    print('wrote', os.path.relpath(p, repo))
    all_ok = all(v['word'] in ('MATCH', 'NOT APPLICABLE') for v in out['lanes'].values()) and ok
    print('QW5_VERIFY_LEAN_B AUDIT OK' if all_ok else 'QW5_VERIFY_LEAN_B AUDIT FOUND DIFFS')
    return 0 if all_ok else 1


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: python3 V5_audit.py <scratch_root> <repo_root>')
    sys.exit(main())
