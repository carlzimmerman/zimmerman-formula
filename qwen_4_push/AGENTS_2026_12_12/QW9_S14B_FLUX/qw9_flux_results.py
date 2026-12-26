#!/usr/bin/env python3
"""QW9_S14B_FLUX — parse the four captures (+ known answers) into QW9_S14B_FLUX_results.json."""
import json, re, os

LANE = os.path.dirname(os.path.abspath(__file__))
R = {}


def rd(n):
    p = os.path.join(LANE, n)
    return open(p).read() if os.path.exists(p) else ''


build = rd('qw9_flux_build.out')
ax = rd('qw9_flux_axioms.out')
tw = rd('qw9_flux_twins.out')
an = rd('qw9_flux_anchors.out')
ka = rd('qw9_known_answers.out')

mods = re.findall(r'^(\S+) exit (\d+) (\d+)s errors (\d+) sorry-warnings (\d+) peak-child-RSS (\d+) MiB source (\S+)',
                  build, re.M)
R['modules'] = [dict(module=m, exit=int(e), seconds=int(s), errors=int(er), sorry_warnings=int(sw),
                     peak_rss_mib=int(r), source=src) for m, e, s, er, sw, r, src in mods]
R['record_modules'] = sum(1 for m in R['modules'] if not m['source'].startswith('qwen_4_push/AGENTS_2026_12_12/QW9_S14B_FLUX/'))
R['lane_modules'] = sum(1 for m in R['modules'] if m['source'].startswith('qwen_4_push/AGENTS_2026_12_12/QW9_S14B_FLUX/'))
m = re.search(r'peak child resident memory: ([0-9.]+) MiB', build)
R['peak_child_rss_mib'] = float(m.group(1)) if m else None
R['build_ok'] = 'QW9_S14B_FLUX BUILD OK' in build
R['toolchain'] = (re.search(r'# toolchain: (.*)', build) or [None, None])[1]
R['mathlib_rev'] = (re.search(r'# Mathlib revision \(lake-manifest.json\): (\S+)', build) or [None, None])[1]

a = re.search(r'AUDIT QW9\.S14bFlux: theorems (\d+), non-standard (\d+)', ax)
R['theorems_audited'] = int(a.group(1)) if a else None
R['non_standard_axioms'] = int(a.group(2)) if a else None
R['axiom_lines_standard'] = sum(1 for l in ax.splitlines()
                                if l.strip().endswith('[propext, Classical.choice, Quot.sound]'))
R['sorry_lines'] = sum(1 for l in ax.splitlines() if 'sorryAx' in l)
s = re.search(r'# lane source scan: .*: (\d+)', build)
R['source_scan_hits'] = int(s.group(1)) if s else None
_m = re.search(r'# twins failing as required: (\d+)/(\d+)', tw)
R['twins_failing'] = [int(_m.group(1)), int(_m.group(2))] if _m else None
_m = re.search(r'# controls compiling as required: (\d+)/(\d+)', tw)
R['controls_compiling'] = [int(_m.group(1)), int(_m.group(2))] if _m else None
R['anchors_unchanged'] = 'before = after: True' in an
R['anchor_count'] = len(re.findall(r'^[0-9a-f]{64}  ', an, re.M))
R['known_answers_ok'] = 'QW9_S14B_FLUX KNOWN ANSWERS OK' in ka
R['known_answers_failed_checks'] = int((re.search(r'# checks failed: (\d+)', ka) or [None, None])[1] or -1)
R['known_answer_mutations_failing'] = len(re.findall(r'FAILS AS REQUIRED', ka))
R['proved_items'] = ['F1 hasFDerivAt_norm', 'F2 hasFDerivAt_unitVec / fderiv_unitVec_apply',
                     'F3 fderiv_homog_smul / fderiv_homog_apply', 'fderiv_norm_apply',
                     'fderiv_prodRadial_apply', 'fderiv_bumpNorm_apply',
                     'integral_eq_polar_closed (polar decomposition of a closed shell)',
                     'ae_iff_closedShellQ_gradedShell', 'sphereBump_eq_one / eq_zero / support',
                     'sphereBump_weight_pos']
R['frozen_not_proved'] = ['F4 SphereTangentialDivergence', 'F5 RayFTC', 'F6 BallFluxReal',
                          'F7 BallFlux', "F7' BallFluxProduct", 'F8 WLevelCorrectedIdentity']
R['termination_line'] = 'qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.'
open(os.path.join(LANE, 'QW9_S14B_FLUX_results.json'), 'w').write(json.dumps(R, indent=1) + '\n')
print(json.dumps({k: R[k] for k in ('record_modules', 'lane_modules', 'theorems_audited',
      'non_standard_axioms', 'axiom_lines_standard', 'source_scan_hits', 'twins_failing',
      'controls_compiling', 'anchors_unchanged', 'anchor_count', 'peak_child_rss_mib',
      'build_ok', 'known_answers_ok', 'known_answers_failed_checks')}, indent=1))
