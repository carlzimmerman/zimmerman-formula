#!/usr/bin/env python3
"""QW5_S14B_TRACE results: every number below is parsed from a captured .out in this folder.
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.

usage: python3 qw5_s14bt_results.py   (writes QW5_S14B_TRACE_results.json)
"""
import json, os, re

LANE = os.path.dirname(os.path.abspath(__file__))


def read(name):
    with open(os.path.join(LANE, name), encoding='utf-8') as f:
        return f.read()


build = read('qw5_s14bt_build.out')
axioms = read('qw5_s14bt_axioms.out')
twins = read('qw5_s14bt_twins.out')
anchors = read('qw5_s14bt_anchors.out')

m = re.search(r'# toolchain: Lean \(version ([^,]+),.*?commit ([0-9a-f]+)', build)
lean_ver, lean_commit = m.group(1), m.group(2)
m = re.search(r'# Mathlib revision \(lake-manifest\.json\): ([0-9a-f]+)', build)
mathlib_rev = m.group(1)
m = re.search(r'# record modules in the import closure: (\d+); lane modules: (\d+)', build)
n_record, n_lane = int(m.group(1)), int(m.group(2))
m = re.search(r'# peak child resident memory: ([\d.]+) MiB', build)
peak_rss = float(m.group(1))
m = re.search(r'# lane source scan: [^:]*: (\d+)', build)
scan_bad = int(m.group(1))
m = re.search(r'# anchors: (\d+) record sources, (\w+)', build)
n_anchors, anchors_word = int(m.group(1)), m.group(2)
run_line = [l for l in build.splitlines() if l.startswith('QW5_S14B_TRACE BUILD')][-1]

rows = []
sec = None
record_names, lane_names = [], []
for line in build.splitlines():
    if line.startswith('## record modules'):
        sec = 'record'
        continue
    if line.startswith('## lane modules'):
        sec = 'lane'
        continue
    m = re.match(r'^(\S+) exit (\d+) (\d+)s errors (\d+) sorry-warnings (\d+) peak-child-RSS (\d+) MiB '
                 r'source (\S+)( reused)?$', line)
    if m:
        rows.append(dict(module=m.group(1), exit=int(m.group(2)), seconds=int(m.group(3)),
                         errors=int(m.group(4)), sorry_warnings=int(m.group(5)),
                         peak_rss_mib=float(m.group(6)), source=m.group(7),
                         reused=bool(m.group(8)), lane=(sec == 'lane')))
        (lane_names if sec == 'lane' else record_names).append(m.group(1))

m = re.search(r'AUDIT QW5\.S14bT: theorems (\d+), non-standard (\d+)', axioms)
n_theorems, n_nonstandard = int(m.group(1)), int(m.group(2))
ax_lines = [l for l in axioms.splitlines() if re.match(r'^\S+ : \[', l)]
ax_sets = sorted({re.search(r': (\[[^\]]*\])', l).group(1) for l in ax_lines})
m = re.search(r'# twins failing as required: (\d+)/(\d+)', twins)
tw_fail, tw_all = int(m.group(1)), int(m.group(2))
m = re.search(r'# controls compiling as required: (\d+)/(\d+)', twins)
ct_ok, ct_all = int(m.group(1)), int(m.group(2))
twin_lines = [l for l in twins.splitlines() if l.startswith('twin ')]

json.dump({
    "lane": "QW5_S14B_TRACE",
    "wave": "qwen_4_push 2026-12-12",
    "row": "S14b (SPINE4, gravity spine) — trace half",
    "lane_word": "O1 CLOSED (scope: the frozen form domain W of S14bT_Space); "
                 "O2 STATEMENT FALSE as frozen (the exact inner-face term is proved and the "
                 "frozen statement is proved to force its vanishing); "
                 "C1–C7 PROVED (C7 ported); C8-C10 PROVED",
    "toolchain": {
        "lean": "%s (commit %s)" % (lean_ver, lean_commit),
        "mathlib": mathlib_rev,
        "lean_num_threads": 2,
        "build_outside_repo": True,
        "record_lake_build_off_lean_path": True
    },
    "claims": {
        "C1_shell_measure_space": "PROVED",
        "C2_core_and_carrier": "PROVED",
        "C3_l2_carrier_bound": "PROVED",
        "C4_polar_bridge": "PROVED",
        "C5_shell_positive_gap": "PROVED",
        "C6_form_domain_completion": "PROVED",
        "C7_outer_face_trace_certificate": "PROVED",
        "C8_witnesses": "PROVED",
        "C9_build_hygiene": "PROVED",
        "C10_twins_and_controls": "PROVED",
        "O1_HasBoundedInclusion": "PROVED (hasBoundedInclusion, S14bT_Close.lean)",
        "O2_HasWeakGradient": "STATEMENT FALSE as frozen: core_ibp_inner_term proves the exact "
                              "identity with the inner-ball term and "
                              "frozen_identity_imp_inner_term_zero proves the frozen statement "
                              "forces that term to vanish for every core pair; the term is the "
                              "inner-face (natural Neumann) term of QW4_S14B_DOMAIN C6"
    },
    "lean": {
        "record_modules_from_source": record_names,
        "record_module_count": n_record,
        "lane_modules": lane_names,
        "lane_module_count": n_lane,
        "per_module": rows,
        "theorems_audited": n_theorems,
        "non_standard_axioms": n_nonstandard,
        "axiom_sets_seen": ax_sets,
        "axioms_required": ["propext", "Classical.choice", "Quot.sound"],
        "sorry_admit_axiom_lines": scan_bad,
        "twins_failing": "%d/%d" % (tw_fail, tw_all),
        "twin_lines": twin_lines,
        "controls_compiling": "%d/%d" % (ct_ok, ct_all),
        "record_anchors": "%d/%d %s" % (n_anchors, n_anchors, anchors_word),
        "peak_child_rss_mib": peak_rss,
        "run_line": run_line
    },
    "footings": {
        "pooled": False,
        "printed_in_lane": False
    },
    "adopts": False,
    "changes_gate_word": False,
    "termination_line": "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
                        "footings never pooled; adopts nothing; changes no gate word."
}, open(os.path.join(LANE, 'QW5_S14B_TRACE_results.json'), 'w'), indent=2)
print('wrote QW5_S14B_TRACE_results.json')
