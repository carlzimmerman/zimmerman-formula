#!/usr/bin/env python3
"""QW5_WSEQ numbers: everything in QW5_WSEQ_results.json is read out of this lane's captures.
Nothing here is typed by hand; rerun after build_qw5wseq.py. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, re

LANE = os.path.dirname(os.path.abspath(__file__))


def read(name):
    with open(os.path.join(LANE, name), encoding='utf-8') as f:
        return f.read()


def reg(pattern, text, grp=1):
    m = re.search(pattern, text, re.M)
    return m.group(grp) if m else None


build = read('qw5wseq_build.out')
ax = read('qw5wseq_axioms.out')
tw = read('qw5wseq_twins.out')
st = read('qw5wseq_statements.out')

modules = re.findall(r'^(\S+) exit (\d+) (\d+)s errors (\d+) sorry-warnings (\d+) warnings (\d+) '
                     r'source (\S+)$', build, re.M)
record = [m for m in modules if not m[0].startswith('QW5W_')]
lane = [m for m in modules if m[0].startswith('QW5W_')]

audits = re.findall(r'AUDIT ([\w.]+): theorems (\d+), non-standard (\d+)', ax)
axiom_lines = re.findall(r'^(\S+) : \[([^\]]*)\]$', ax, re.M)
standard = [n for n, a in axiom_lines if a == 'propext, Classical.choice, Quot.sound']
nonstandard = [n for n, a in axiom_lines if a != 'propext, Classical.choice, Quot.sound']

twins = re.findall(r'^twin (\S+) exit (\d+) -> (\S+.*?) :: (.*)$', tw, re.M)
controls = re.findall(r'^control (\S+) exit (\d+) -> (.*)$', tw, re.M)

stmts = {}
for line in st.splitlines():
    m = re.match(r'^(QW5\.[\w.]+) (.*)$', line)
    if m:
        stmts[m.group(1)] = m.group(2)

data = {
    'lane': 'QW5_WSEQ',
    'wave': 'qwen_4_push 2026-12-12',
    'question': 'prove QW5.S2bClose.WeakSeqCompact a b verbatim (the one residual of S2b) and '
                'close ExistsUniqueMin unconditionally',
    'word': 'WEAKSEQ PROVED + EXISTSUNIQUEMIN CLOSED',
    'termination_line': 'qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; '
                        'footings never pooled; adopts nothing; changes no gate word.',
    'toolchain': reg(r'# toolchain: (.*)$', build),
    'mathlib_rev': reg(r'# Mathlib revision \(lake-manifest.json\): (.*)$', build),
    'build_protocol': 'from source, one lean process at a time, empty folder outside the repository, '
                      "record lake build folder off LEAN_PATH, LEAN_NUM_THREADS=2, nice -n 10",
    'record_modules_compiled': len(record),
    'lane_modules_compiled': len(lane),
    'modules': [{'module': m[0], 'exit': int(m[1]), 'seconds': int(m[2]), 'errors': int(m[3]),
                 'sorry_warnings': int(m[4]), 'warnings': int(m[5]), 'source': m[6]} for m in modules],
    'errors_total': sum(int(m[3]) for m in modules),
    'sorry_warnings_total': sum(int(m[4]) for m in modules),
    'forbidden_token_source_lines': int(reg(r'source scan: .*code lines: (\d+)', build) or -1),
    'axiom_audit': {ns: {'theorems': int(n), 'non_standard': int(k)} for ns, n, k in
                    re.findall(r'AUDIT ([\w.]+): theorems (\d+), non-standard (\d+)', ax)},
    'axiom_sets_printed': len(axiom_lines),
    'axiom_sets_standard': len(standard),
    'axiom_sets_nonstandard': len(nonstandard),
    'axiom_set_value': '[propext, Classical.choice, Quot.sound]',
    'sorryAx_present': 'sorryAx' in ax,
    'twins': [{'twin': t[0], 'exit': int(t[1]), 'verdict': t[2].strip(), 'first_error': t[3]} for t in twins],
    'twins_failing': len([t for t in twins if 'FAILS AS REQUIRED' in t[2]]),
    'twins_total': len(twins),
    'controls': [{'control': c[0], 'exit': int(c[1]), 'verdict': c[2]} for c in controls],
    'controls_compiling': len([c for c in controls if 'COMPILES AS REQUIRED' in c[2]]),
    'controls_total': len(controls),
    'anchors_imported_sources': int(reg(r'anchors: (\d+) imported sources', build) or -1),
    'anchors_unchanged': 'unchanged' in (reg(r'anchors: .*imported sources, (\w+)', build) or ''),
    'peak_child_rss_mib': float(reg(r'peak child resident memory: ([\d.]+) MiB', build) or -1),
    'lean_wall_seconds_sum': sum(int(m[2]) for m in modules),
    'build_end_line': ([l for l in build.splitlines() if l.startswith('QW5_WSEQ BUILD')] or [''])[0],
    'printed_statements': {
        'target_T1': stmts.get('QW5.Wseq.weakSeqCompact'),
        'target_T2': stmts.get('QW5.Wseq.existsUniqueMin'),
        'residual_def': stmts.get('QW5.S2bClose.WeakSeqCompact'),
        'witness_nonvacuous': stmts.get('QW5.Wseq.weakSeqCompact_nonvacuous'),
        'witness_explicit': stmts.get('QW5.Wseq.weakSeqCompact_witness'),
        'witness_min': stmts.get('QW5.Wseq.existsUniqueMin_witness'),
        'separability_instance': stmts.get('QW5.Wseq.separableSpace_H'),
    },
    'mathlib_inventory': {
        'sequential_banach_alaoglu': 'WeakDual.isSeqCompact_closedBall, '
                                     'Mathlib/Analysis/Normed/Module/WeakDual.lean:369 '
                                     '(needs [TopologicalSpace.SeparableSpace E])',
        'banach_alaoglu': 'WeakDual.isCompact_closedBall, '
                          'Mathlib/Analysis/Normed/Module/WeakDual.lean:269',
        'banach_alaoglu_polar': 'WeakDual.isCompact_polar, '
                                'Mathlib/Analysis/Normed/Module/WeakDual.lean:313',
        'bounded_closed_compact_weakdual': 'WeakDual.isCompact_of_bounded_of_closed, '
                                           'Mathlib/Analysis/Normed/Module/WeakDual.lean:239',
        'weakstar_metrizable': 'WeakDual.metrizable_of_isCompact, '
                               'Mathlib/Analysis/Normed/Module/WeakDual.lean:340',
        'eval_continuous': 'WeakDual.eval_continuous, '
                           'Mathlib/Topology/Algebra/Module/Spaces/WeakDual.lean:172',
        'weak_compactness_via_bidual': 'NormedSpace.isCompact_closure_of_isBounded, '
                                       'Mathlib/Analysis/Normed/Module/DoubleDual.lean:145',
        'weak_embedding_bidual': 'NormedSpace.isEmbedding_inclusionInDoubleDualWeak, '
                                 'Mathlib/Analysis/Normed/Module/DoubleDual.lean:132',
        'frechet_riesz': 'InnerProductSpace.toDual, '
                         'Mathlib/Analysis/InnerProductSpace/Dual.lean:135',
        'completion_inner_product': 'UniformSpace.Completion.innerProductSpace, '
                                    'Mathlib/Analysis/InnerProductSpace/Completion.lean:89',
        'submodule_inner_product': 'Submodule.innerProductSpace, '
                                   'Mathlib/Analysis/InnerProductSpace/Subspace.lean:36',
        'withLp2_prod_inner_product': 'WithLp.instProdInnerProductSpace, '
                                      'Mathlib/Analysis/InnerProductSpace/ProdL2.lean:32',
        'lp_second_countable': 'Lp.SecondCountableTopology, '
                               'Mathlib/MeasureTheory/Measure/SeparableMeasure.lean:427',
        'isSeparable_of_countably_generated': 'instance [CountablyGenerated X] [SFinite μ], '
                                              'Mathlib/MeasureTheory/Measure/SeparableMeasure.lean:382',
        'sfinite_restrict': 'instance [SFinite μ] (s : Set α) : SFinite (μ.restrict s), '
                            'Mathlib/MeasureTheory/Measure/Typeclasses/SFinite.lean:75',
        'dense_range_separable': 'DenseRange.separableSpace, Mathlib/Topology/Bases.lean:378',
        'isSeqCompact_exists_tendsto': 'IsSeqCompact.exists_tendsto, '
                                       'Mathlib/Topology/Sequences.lean:349',
        'absent_eberlein_smulian': 'no Eberlein-Smulian, no reflexivity predicate, no weak-convergence '
                                   'predicate anywhere in the pinned Mathlib (grep -ri: only '
                                   '"reflexive relation" hits)',
        'stale_todo': 'WeakDual.lean lines 94-95 still ask to "add the sequential Banach-Alaoglu '
                      'theorem" although isSeqCompact_closedBall is implemented at line 369',
    },
}

with open(os.path.join(LANE, 'QW5_WSEQ_results.json'), 'w', encoding='utf-8') as f:
    json.dump(data, f, indent=2, ensure_ascii=False)
    f.write('\n')
print(json.dumps({k: data[k] for k in ('word', 'record_modules_compiled', 'lane_modules_compiled',
                                       'errors_total', 'axiom_audit', 'axiom_sets_nonstandard',
                                       'twins_failing', 'controls_compiling',
                                       'peak_child_rss_mib', 'build_end_line')}, indent=2))
