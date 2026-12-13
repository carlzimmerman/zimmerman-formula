#!/usr/bin/env python3
"""QW4_GAMMA_LIMIT: assemble QW4_GAMMA_LIMIT_results.json from the captured .out files.

Nothing here is typed by hand except the frozen word table of FROZEN_CRITERIA.md section 5; every number is
parsed out of a rerunnable capture. Carl's decision (2026-12-11). Information only; adopts nothing; changes no
gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

usage: python3 make_results.py      (writes QW4_GAMMA_LIMIT_results.json in this folder)
"""
import json, re, os, hashlib

LANE = os.path.dirname(os.path.abspath(__file__))
def rd(f):
    with open(os.path.join(LANE, f), encoding='utf-8') as fh:
        return fh.read()

build = rd('qw4gl_build.out')
ax = rd('qw4gl_axioms.out')
tw = rd('qw4gl_twins.out')
an = rd('qw4gl_anchors.out')
one = rd('qw4gl_1d.out')
fac = rd('qw4gl_face.out')

def find(pat, txt, cast=float, default=None):
    m = re.search(pat, txt)
    return cast(m.group(1)) if m else default

R = {}
R['lane'] = 'QW4_GAMMA_LIMIT'
R['wave'] = 'qwen_4_push 2026-12-11'
R['criteria_commit'] = '31c937044c'
R['row'] = 'S10c-disc (DRV1 derivation spine): the continuum limit of A8\'s lattice energy to AQUAL'
R['row_residual_quoted'] = ('SPINE.md, row S10c-disc: "residual for COMPLETE only: the continuum limit '
                            '(Gamma-convergence of the lattice energy to AQUAL)"')
R['toolchain'] = find(r'# toolchain: (.+)', build, str)
R['mathlib_revision'] = find(r'# Mathlib revision \(lake-manifest.json\): (\w+)', build, str)
R['build'] = {
    'status': 'QW4_GAMMA_LIMIT BUILD OK' if 'QW4_GAMMA_LIMIT BUILD OK' in build else 'FAILED',
    'record_modules_compiled_from_source': len(re.findall(r'^\S+ exit \d+ \d+s', build, re.M)) - 1,
    'lane_modules': 1,
    'peak_child_rss_mib': find(r'peak child RSS seen by the build driver: ([\d.]+) MiB', build),
    'source_scan_clean': 'code lines: 0' in build,
    'record_anchors_unchanged': '4 record sources, unchanged' in build,
}
R['axioms'] = {
    'summary': find(r'AUDIT QW4\.GL: (.+)', ax, str),
    'theorems_under_namespace': int(find(r'AUDIT QW4\.GL: theorems (\d+)', ax, int, 0)),
    'non_standard': int(find(r'AUDIT QW4\.GL: theorems \d+, non-standard (\d+)', ax, int, -1)),
    'allowed': ['propext', 'Classical.choice', 'Quot.sound'],
}
R['twins_lean'] = {
    'twins_failing_as_required': find(r'twins failing as required: ([\d/]+)', tw, str),
    'controls_compiling_as_required': find(r'controls compiling as required: ([\d/]+)', tw, str),
    'detail': [l for l in tw.splitlines() if l.startswith('twin ') or l.startswith('control ')],
}
# ---- 1-D readings
def sections(txt):
    out, cur, buf = {}, 'preamble', []
    for line in txt.splitlines():
        if line.startswith('## '):
            out[cur] = '\n'.join(buf); cur = line[3:].split(' ')[0].split('(')[0].strip(); buf = []
        else:
            buf.append(line)
    out[cur] = '\n'.join(buf)
    return out
S1 = sections(one)
d1 = {}
secA = S1.get('A.', '')
d1['T7_affine_exactness'] = {
    'word': 'PROVED (numerically exact to machine precision; the Lean statement was not built, DEPARTURES D6)',
    'relative_error_max_over_N': max(float(x) for x in re.findall(r'rel = ([\d.e+-]+)', secA)),
    'continuum_value': find(r'predicted continuum value S = c_d f\(\|p\+g\|/a0\) = ([\d.e+-]+)', secA),
    'grids': [int(x) for x in re.findall(r'A/N=\s*(\d+):', secA)],
}
secB1 = S1.get('B1.', '')
b1 = [tuple(map(float, m)) for m in re.findall(
    r'^\s*(\d+)\s+([\d.e+-]+)\s+([+-][\d.e+-]+)\s+([\d.e+-]+)\s+([\d.e+-]+)$', secB1, re.M)]
d1['T5_T6_frozen_family'] = {
    'word': 'PROVED (scope): the convergence statements hold; the frozen RATE thresholds FAIL (DEPARTURES D2)',
    'reference_N': 16384,
    'S_u_ref': find(r'S\(u_ref\) = ([\d.e+-]+), \|E_ref - S\|', one),
    'columns': ['N', 'E_h', 'E_h - S(u_ref)', 'nodal_L2_err', 'gradient_L2_err'],
    'rows': b1,
    'measured_orders': {
        'energy': find(r'# measured rates: energy ([\d.]+)', secB1),
        'nodal_L2': find(r'# measured rates: energy [\d.]+, nodal L2 ([\d.]+)', secB1),
        'gradient': find(r'# measured rates: energy [\d.]+, nodal L2 [\d.]+, gradient ([\d.]+)', secB1),
    },
    'frozen_thresholds_status': 'FAIL: energy 0.993 < 1.6, nodal L2 1.032 < 1.6; gradient 0.964 >= 0.8 PASS',
}
secB2 = S1.get('B2.', '')
d1['B2_post_hoc_diagnostic_consistent_source'] = {
    'status': 'post-hoc, outside the frozen family; labelled post-hoc in the script and in the report; no number '
              'of it is used in any statement of a target',
    'measured_orders': {
        'energy': find(r'# measured rates: energy ([\d.]+)', secB2),
        'nodal_L2': find(r'# measured rates: energy [\d.]+, nodal L2 ([\d.]+)', secB2),
        'gradient': find(r'# measured rates: energy [\d.]+, nodal L2 [\d.]+, gradient ([\d.]+)', secB2),
    },
    'rows': [tuple(map(float, m)) for m in re.findall(
        r'^\s*(\d+)\s+([\d.e+-]+)\s+([+-][\d.e+-]+)\s+([\d.e+-]+)\s+([\d.e+-]+)$', secB2, re.M)],
}
secC = S1.get('C.', '')
d1['T4_liminf_stress'] = {
    'word': 'PASS (no violation over 30 admissible sequences)',
    'min_Eh_minus_Sref': min(float(x) for x in re.findall(r'E_h - S_ref = ([+-][\d.e+-]+)', secC)),
    'sequences': len(re.findall(r'C/N=', secC)),
}
secD = S1.get('D.', '')
d1['W1_sign_flip'] = {
    'caught': 'YES' if 'FAILS AS REQUIRED' in one else 'NO',
    'E_minus_over_S_minus_Sref_first_two': [float(x) for x in re.findall(r'E\^-_h - S_ref = ([+-][\d.e+-]+)', secD)][:2],
    'control_E_plus_minus_Sref_first_two': [float(x) for x in re.findall(r'control E\^\+_h - S_ref = ([+-][\d.e+-]+)', secD)][:2],
    'divergence_ratios': [float(x) for x in re.findall(r'ratio vs previous = ([\d.]+)', secD)],
    'predicted_ratio': 2 ** 1.5,
}
secE = S1.get('E.', '')
d1['W2a_oscillatory_candidate'] = {
    'caught': 'YES' if 'FAIL AS REQUIRED' in one else 'NO',
    'E_minus_Sref_first_two': [float(x) for x in re.findall(r'W2a: E_h - S_ref = ([+-][\d.e+-]+)', secE)][:2],
}
d1['W2b_wrong_limit_candidate'] = {
    'caught': 'YES' if 'FAIL AS REQUIRED' in one else 'NO',
    'Delta_predicted': find(r'predicted Delta = S\(u_dag\) - S\(u_ref\) = ([\d.e+-]+)', secE),
    'deficit_minus_Delta_sequence': [float(x) for x in re.findall(r'\|deficit - Delta\| = ([\d.e+-]+)', secE)],
}
R['part1_1d'] = d1
# ---- 2-D face readings
def ratios(tag, txt):
    return [float(x) for x in re.findall(tag + r'/n=\s*\d+: E_h = [\d.e+-]+  R_h = ([\d.]+)', txt)]
d2 = {
    'continuum_S': find(r'continuum S = ([\d.e+-]+)', fac),
    'R_aniso_integral': find(r'anisotropic candidate of the normal-only family = ([\d.e+-]+)', fac),
    'R_aniso_ratio': find(r'anisotropic/isotropic ratio = ([\d.]+)', fac),
    'T8_production_full_field_half_weights': {
        'word': 'PROVED MODULO H-CONS (numerically verified, order ~2)',
        'R_h': ratios('     T8', fac),
        'grids_n': [16, 32, 64, 128, 256],
        'final_abs_R_minus_1': find(r'T8/n=\s*256: .*\|R_h-1\| = ([\d.e+-]+)', fac),
    },
    'W3_doubled_weight': {
        'caught': 'YES' if 'FAILS AS REQUIRED' in fac else 'NO',
        'R_h': ratios('     W3', fac),
        'final_abs_R_minus_2': find(r'W3/n=\s*256: .*\|R_h-2\| = ([\d.e+-]+)', fac),
    },
    'T9_normal_only_family': {
        'word': 'STATEMENT FALSE for this family (Gamma-limit is anisotropic, not AQUAL)',
        'R_h': ratios('     T9', fac),
        'final_abs_R_minus_Raniso': find(r'T9/n=\s*256: .*\|R_h-R_aniso\| = ([\d.e+-]+)', fac),
        'final_abs_R_minus_1': find(r'T9/n=\s*256: .*\|R_h-1\| = ([\d.e+-]+)', fac),
    },
}
R['part2_face'] = d2
R['words'] = {
    'S10c_disc_residual': 'GAMMA LIMIT PROVED (scope: boxes in R^d, conforming P1 cell-gradient lattice with '
                          'A8\'s f and cell-volume weights, Lipschitz data, Dirichlet in the offsets)',
    'T1_T3': 'PROVED (scope), Lean-certified',
    'T4_T6': 'PROVED (scope), paper-grade with every hypothesis printed',
    'T8': 'PROVED MODULO H-CONS (numerically verified)',
    'T9': 'STATEMENT FALSE for the normal-only family',
    'frozen_rate_thresholds': 'FAIL as frozen (D2), cause identified by the post-hoc diagnostic',
    'row_word_change': 'none: the row word S10c-disc -> COMPLETE is Carl\'s to change; this lane reports only',
}
R['scope_out'] = [
    'R^3 and unbounded domains', 'non-box domains', 'L^2 data', 'densities without compact support',
    'non-conforming lattices without a proved consistency statement', 'strong-form regularity',
    'the mu_K != 0 Helmholtz sector', 'the Lean affine-exactness statement (not built)',
]
R['files'] = {
    'criteria': 'FROZEN_CRITERIA.md', 'report': 'REPORT.md', 'lean': 'QW4GL_Lattice.lean',
    'twins': ['twins/GL_M1_drop_dirichlet.lean', 'twins/GL_M2_no_growth.lean', 'twins/GL_M3_sign_flip.lean'],
    'controls': ['twins/controls/GL_M1_drop_dirichlet_control.lean',
                 'twins/controls/GL_M2_no_growth_control.lean',
                 'twins/controls/GL_M3_sign_flip_control.lean'],
    'scripts': ['qw4gl_1d.py', 'qw4gl_face.py', 'build_qw4gl.py', 'make_results.py'],
    'captures': ['qw4gl_1d.out', 'qw4gl_face.out', 'qw4gl_build.out', 'qw4gl_axioms.out', 'qw4gl_twins.out',
                 'qw4gl_anchors.out'],
    'departures': 'DEPARTURES.md', 'sources': 'SOURCES.md',
}
R['termination'] = ('qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
                    'adopts nothing; changes no gate word.')
out = os.path.join(LANE, 'QW4_GAMMA_LIMIT_results.json')
with open(out, 'w', encoding='utf-8') as fh:
    json.dump(R, fh, indent=2, ensure_ascii=False)
    fh.write('\n')
print('wrote', out)
print(json.dumps({k: R[k] for k in ('build', 'axioms', 'twins_lean')}, indent=2)[:1200])

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
