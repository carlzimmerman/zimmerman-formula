#!/usr/bin/env python3
"""QW5_S2B_MULTID numbers of record. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Reads the build captures in this folder and writes QW5_S2B_MULTID_results.json. Every
number written here is parsed from a named capture; nothing is typed by hand.
usage: python3 qwmd_results.py
"""
import json, re, os

LANE = os.path.dirname(os.path.abspath(__file__))


def read(name):
    with open(os.path.join(LANE, name), encoding='utf-8') as f:
        return f.read()


build = read('qwmd_build.out')
ax = read('qwmd_axioms.out')
tw = read('qwmd_twins.out')
an = read('qwmd_anchors.out')
st = read('qwmd_statements.out')

# ---- build table ----
mods = []
for line in build.splitlines():
    m = re.match(r'^(\S+) exit (\d+) (\d+)s errors (\d+) sorry-warnings (\d+) warnings (\d+) source (\S+)$', line)
    if m:
        mods.append({
            'module': m.group(1), 'exit': int(m.group(2)), 'wall_s': int(m.group(3)),
            'errors': int(m.group(4)), 'sorry_warnings': int(m.group(5)),
            'warnings': int(m.group(6)), 'source': m.group(7), 'capture': 'qwmd_build.out',
        })
peak = re.search(r'^# peak child resident memory: ([\d.]+) MiB$', build, re.M)
ntw = re.search(r'^# twins failing as required: (\d+)/(\d+)$', build, re.M)
nct = re.search(r'^# controls compiling as required: (\d+)/(\d+)$', build, re.M)
scan = re.search(r'^# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: (\d+)$', build, re.M)
toolchain = re.search(r'^# toolchain: (.+)$', build, re.M)
mrev = re.search(r'^# Mathlib revision \(lake-manifest.json\): (\S+)$', build, re.M)
recmods = re.search(r'^# record modules in the import closure: (\d+); lane modules: (\d+)$', build, re.M)

# ---- axioms ----
audit = re.search(r'^AUDIT QW5\.S2bMulti: theorems (\d+), non-standard (\d+)$', ax, re.M)
axlines = [l for l in ax.splitlines() if re.search(r'^QW5\.S2bMulti\.[^\s]+ : \[', l)]

# ---- twins ----
twins = []
controls = []
for line in tw.splitlines():
    m = re.match(r'^twin (\S+) exit (\d+) -> ([A-Z ]+) :: (.*)$', line)
    if m:
        twins.append({'twin': m.group(1), 'exit': int(m.group(2)),
                      'verdict': m.group(3).strip(), 'detail': m.group(4)[:200],
                      'capture': 'qwmd_twins.out'})
    m = re.match(r'^control (\S+) exit (\d+) -> ([A-Z ]+)$', line)
    if m:
        controls.append({'control': m.group(1), 'exit': int(m.group(2)),
                         'verdict': m.group(3).strip(), 'capture': 'qwmd_twins.out'})

# ---- anchors ----
same = re.search(r'before = after: (True|False)', an)
hashes = [l.split()[0] for l in an.splitlines() if re.match(r'^[0-9a-f]{64}  ', l)]

# ---- statements printed ----
checks = {}
cur = None
buf = []
for line in st.splitlines():
    m = re.match(r'^(QW5\.S2bMulti\.\w+)', line)
    if m:
        if cur:
            checks[cur] = ' '.join(buf)
        cur = m.group(1)
        buf = [line.strip()]
    elif cur and line.startswith('  '):
        buf.append(line.strip())
    elif cur:
        checks[cur] = ' '.join(buf)
        cur = None
        buf = []
if cur:
    checks[cur] = ' '.join(buf)

WORD = ('S2B MULTI-D CLOSED (scope: d = 1, 2, 3; Omega = ball and cube, and beyond the '
        'frozen minimum every bounded measurable Omega of finite volume in d >= 2, the '
        'd = 1 interval class; the frozen V1 wording "every measurable set of finite volume" '
        'is NOT claimed for unbounded sets, where PoincareTest is false in d >= 2)')

scope = [
    {'d': '1', 'omega': 'ball and cube (= intervals Ioo a b)',
     'existsUniqueMin': 'CLOSED', 'theorem': 'QW5.S2bMulti.existsUniqueMin_interval',
     'source': 'QWMD_D1.lean / QWMD_Poincare1.lean'},
    {'d': '2', 'omega': 'ball, cube, and every bounded measurable set',
     'existsUniqueMin': 'CLOSED', 'theorem': 'QW5.S2bMulti.existsUniqueMin_ball, QW5.S2bMulti.existsUniqueMin_cube, QW5.S2bMulti.existsUniqueMin_of_bounded',
     'source': 'QWMD_PoincareD.lean'},
    {'d': '3', 'omega': 'ball, cube, and every bounded measurable set',
     'existsUniqueMin': 'CLOSED', 'theorem': 'QW5.S2bMulti.existsUniqueMin_ball, QW5.S2bMulti.existsUniqueMin_cube, QW5.S2bMulti.existsUniqueMin_of_bounded',
     'source': 'QWMD_PoincareD.lean'},
    {'d': '>= 2', 'omega': 'every bounded measurable set of finite volume',
     'existsUniqueMin': 'CLOSED', 'theorem': 'QW5.S2bMulti.existsUniqueMin_of_bounded',
     'source': 'QWMD_PoincareD.lean'},
    {'d': '>= 2', 'omega': 'unbounded measurable set of finite volume',
     'existsUniqueMin': 'NOT CLAIMED', 'theorem': '-',
     'source': 'REPORT.md section on the frozen V1 scope'},
]

statements = [
    {'statement': 'MidpointGap K Omega', 'word': 'PROVED', 'theorem': 'QW5.S2bMulti.midpointGap', 'scope': 'every Omega in every finite dimension'},
    {'statement': 'StrictConvexQ K Omega', 'word': 'PROVED (on the closed scope)', 'theorem': 'QW5.S2bMulti.strictConvexQ_of_gradInj + gradInj_of_poincare', 'scope': 'bounded Omega / interval'},
    {'statement': 'WLSC K Omega', 'word': 'PROVED', 'theorem': 'QW5.S2bMulti.wlsc', 'scope': 'every Omega in every finite dimension'},
    {'statement': 'PoincareTest C Omega', 'word': 'PROVED (on the closed scope)', 'theorem': 'QW5.S2bMulti.poincareTest_of_three_le, QW5.S2bMulti.poincareTest_of_finrank_two, QW5.S2bMulti.poincareTest_interval', 'scope': 'bounded Omega in d = 2, 3; interval in d = 1'},
    {'statement': 'ExistsUniqueMin K Omega ell', 'word': 'PROVED (on the closed scope)', 'theorem': 'QW5.S2bMulti.existsUniqueMin_of_bounded, QW5.S2bMulti.existsUniqueMin_ball, QW5.S2bMulti.existsUniqueMin_cube, QW5.S2bMulti.existsUniqueMin_interval', 'scope': 'the scope table'},
    {'statement': 'WeakSeqCompact Omega', 'word': 'PROVED', 'theorem': 'QW5.S2bMulti.weakSeqCompact', 'scope': 'every Omega in every finite dimension'},
    {'statement': 'HasWeakDeriv Omega (F3, descriptive; not consumed by ExistsUniqueMin)', 'word': 'NAMED def, NOT PROVED', 'theorem': '-', 'scope': 'all Omega'},
]

residual = [
    {'item': 'F3 HasWeakDeriv', 'status': 'named def : Prop, not proved',
     'why': 'multi-dimensional integration by parts at the test level not formalised; descriptive property of H, consumed by none of MidpointGap, StrictConvexQ, WLSC, PoincareTest, WeakSeqCompact, ExistsUniqueMin',
     'lean': 'def QW5.S2bMulti.HasWeakDeriv (Omega : Set E) : Prop'},
    {'item': 'PoincareTest for unbounded measurable Omega of finite volume (d >= 2)',
     'status': 'not claimed and false in general',
     'why': 'a disjoint union of corridors of lengths L_n -> infinity with summable volumes has Poincare ratio ~ L_n^2 -> infinity, so no single C exists; the frozen V1 Omega clause is therefore not attainable in d >= 2; the corridor argument is in REPORT.md',
     'lean': '-'},
]

out = {
    'lane': 'QW5_S2B_MULTID',
    'wave': '2026-12-12',
    'word': WORD,
    'termination_line': 'qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.',
    'rescue': {'commit': 'e0608507d7', 'note': 'on-disk state as found; no word claimed by that commit'},
    'scope': scope,
    'statements': statements,
    'residual': residual,
    'build': {
        'capture': 'qwmd_build.out',
        'toolchain': toolchain.group(1) if toolchain else None,
        'mathlib_revision': mrev.group(1) if mrev else None,
        'record_modules': int(recmods.group(1)) if recmods else None,
        'lane_modules': int(recmods.group(2)) if recmods else None,
        'peak_child_rss_mib': float(peak.group(1)) if peak else None,
        'source_scan_bad_lines': int(scan.group(1)) if scan else None,
        'modules': mods,
        'verdict': 'QW5_S2B_MULTID BUILD OK' if 'QW5_S2B_MULTID BUILD OK' in build else 'QW5_S2B_MULTID BUILD FAILED',
    },
    'axioms': {
        'capture': 'qwmd_axioms.out',
        'theorems': int(audit.group(1)) if audit else None,
        'non_standard': int(audit.group(2)) if audit else None,
        'axiom_lines': len(axlines),
        'standard_set': ['propext', 'Classical.choice', 'Quot.sound'],
    },
    'twins': {
        'capture': 'qwmd_twins.out',
        'twins_failing': int(ntw.group(1)) if ntw else None,
        'twins_total': int(ntw.group(2)) if ntw else None,
        'controls_compiling': int(nct.group(1)) if nct else None,
        'controls_total': int(nct.group(2)) if nct else None,
        'twins': twins, 'controls': controls,
    },
    'anchors': {
        'capture': 'qwmd_anchors.out',
        'count': len(hashes),
        'unchanged_before_after': (same.group(1) == 'True') if same else None,
    },
    'checks': checks,
    'sources': {
        'K': 'closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean (SOB1.Coef; untracked, SHA-256 in qwmd_anchors.out)',
        'phi': 'qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Phi.lean',
        'gns': 'Mathlib/Analysis/FunctionalSpaces/SobolevInequality.lean, eLpNorm_le_eLpNorm_fderiv_of_le',
        'holder': 'Mathlib/MeasureTheory/Function/LpSeminorm/CompareExp.lean, eLpNorm_le_eLpNorm_mul_rpow_measure_univ',
        'lpnorm': 'Mathlib/MeasureTheory/Function/LpSeminorm/LpNorm.lean, toReal_eLpNorm, ofReal_lpNorm',
        'euclid': 'Mathlib/Analysis/InnerProductSpace/PiL2.lean, EuclideanSpace.equiv, finrank_euclideanSpace_fin',
    },
}

with open(os.path.join(LANE, 'QW5_S2B_MULTID_results.json'), 'w', encoding='utf-8') as f:
    json.dump(out, f, indent=2, ensure_ascii=False)
    f.write('\n')

print('wrote QW5_S2B_MULTID_results.json')
print('peak MiB:', out['build']['peak_child_rss_mib'], 'axioms:', out['axioms']['theorems'],
      'non-standard:', out['axioms']['non_standard'], 'twins:', out['twins']['twins_failing'],
      '/', out['twins']['twins_total'], 'controls:', out['twins']['controls_compiling'],
      '/', out['twins']['controls_total'], 'verdict:', out['build']['verdict'])

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
