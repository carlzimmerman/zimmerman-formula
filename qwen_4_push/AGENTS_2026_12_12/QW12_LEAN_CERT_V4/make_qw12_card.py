#!/usr/bin/env python3
"""QW12_LEAN_CERT_V4 Part B — generate `EmpiricalClosureCert.lean` from committed record files.

usage: python3 -B make_qw12_card.py

Every statistic and every frozen line of the 17-row gate card (closure sheet
`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`, form B, both footings) is READ here from a
committed record file — `git show <commit>:<path>`, where <commit> is the last commit touching the
file — by a JSON key path or by a regular expression on a stated line. Nothing numeric is typed into
the Lean file by hand. The row WORDS are not read at all: Lean derives each word from the numbers by
the row's own rule. Rows whose word is a decision or a data label carry the decision file and its
commit as strings (criteria B2).

Writes, into the lane folder:
  * EmpiricalClosureCert.lean          — Part B (imports Mathlib only);
  * twins/T2_g2_inside_band.lean       — the T2 twin: G2's statistic moved inside Arm A's band;
  * qw12_sources.json                  — the source spec and every extracted value (read by the
                                          checker `check_qw12_card.py`).
"""
import hashlib
import json
import os
import re
import subprocess
import sys
from fractions import Fraction

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')

# ----------------------------------------------------------------------------------------------
# The source spec. kind 'json': key path into the JSON (list items by integer index; 'max' takes
# the max of a list). kind 'line': 1-based line number and a regex whose group(g) is the value.
# kind 'present': the regex must match the line; the value is the given constant (used only for
# the structural G5/G7 facts, see DEPARTURES). 'fmt' 'float' compares to 1e-12 relative,
# 'dec' compares the decimal exactly as printed.
# ----------------------------------------------------------------------------------------------
ARA3 = 'closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md'
V3WC = 'rebuild_2026_10_22/V3W_v3s_weak_spots/FROZEN_CRITERIA.md'
SHEET = 'closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md'
SPEC = [
    # G0b letter (beside the NO-GO decision)
    dict(id='g0b_delivered_pct', path='closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md',
         kind='line', line=55, rx=r'delivers 1 to (\d+) %', fmt='dec'),
    # G1
    dict(id='g1_Q2max', path='rebuild_2026_10_22/AX1_action_for_law/v3s/ax1_v3s.json',
         kind='json', key=['extra', 'C6_Q2_max'], fmt='float'),
    dict(id='g1_line', path=ARA3, kind='line', line=39, rx=r'<= ([0-9.]+e-[0-9]+) s\^-2', fmt='dec'),
    # G2
    dict(id='g2_gm1_can', path='covariant_push_2026_10_22/C6_literal_cassini/c6_literal_cassini_results.json',
         kind='json', key=['R3_wide_binary', 'canonical|24', 'gamma_minus_1', 'max'], fmt='float'),
    dict(id='g2_gm1_alt', path='covariant_push_2026_10_22/C6_literal_cassini/c6_literal_cassini_results.json',
         kind='json', key=['R3_wide_binary', 'alt|24', 'gamma_minus_1', 'max'], fmt='float'),
    dict(id='g2_lo_can', path=ARA3, kind='line', line=40, rx=r'\((1\.\d+)-(1\.\d+) canonical, (1\.\d+)-(1\.\d+) alt\)', g=1, fmt='dec'),
    dict(id='g2_hi_can', path=ARA3, kind='line', line=40, rx=r'\((1\.\d+)-(1\.\d+) canonical, (1\.\d+)-(1\.\d+) alt\)', g=2, fmt='dec'),
    dict(id='g2_lo_alt', path=ARA3, kind='line', line=40, rx=r'\((1\.\d+)-(1\.\d+) canonical, (1\.\d+)-(1\.\d+) alt\)', g=3, fmt='dec'),
    dict(id='g2_hi_alt', path=ARA3, kind='line', line=40, rx=r'\((1\.\d+)-(1\.\d+) canonical, (1\.\d+)-(1\.\d+) alt\)', g=4, fmt='dec'),
    # G3
    dict(id='g3_gamma_can', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json',
         kind='json', key=['bounds', 'canonical', '24', 'Cassini_10AU', 'gamma_rem'], fmt='float'),
    dict(id='g3_gamma_alt', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json',
         kind='json', key=['bounds', 'alt', '24', 'Cassini_10AU', 'gamma_rem'], fmt='float'),
    dict(id='g3_beta_can', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json',
         kind='json', key=['bounds', 'canonical', '24', 'beta_rem_Mercury'], fmt='float'),
    dict(id='g3_beta_alt', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json',
         kind='json', key=['bounds', 'alt', '24', 'beta_rem_Mercury'], fmt='float'),
    dict(id='g3_band_lo', path=V3WC, kind='line', line=37, rx=r'band \[([−-][0-9.]+e-\d+), ([0-9.]+e-\d+)\]', g=1, fmt='dec'),
    dict(id='g3_band_hi', path=V3WC, kind='line', line=37, rx=r'band \[([−-][0-9.]+e-\d+), ([0-9.]+e-\d+)\]', g=2, fmt='dec'),
    dict(id='g3_beta_line', path=V3WC, kind='line', line=38, rx=r'\(0\.387 AU\) ≤ ([0-9.]+e-\d+)', fmt='dec'),
    # G4
    dict(id='g4_dv_can', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w4_health_gw.json',
         kind='json', key=['W4a_numbers', 'canonical', 'dv_over_c_100Hz'], fmt='float'),
    dict(id='g4_dv_alt', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w4_health_gw.json',
         kind='json', key=['W4a_numbers', 'alt', 'dv_over_c_100Hz'], fmt='float'),
    dict(id='g4_lo', path='closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md',
         kind='line', line=58, rx=r'in \[(-[0-9.]+e-\d+), ([0-9.]+e-\d+)\]', g=1, fmt='dec'),
    dict(id='g4_hi', path='closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md',
         kind='line', line=58, rx=r'in \[(-[0-9.]+e-\d+), ([0-9.]+e-\d+)\]', g=2, fmt='dec'),
    # G5 (structural: the first-order slip coefficient as derived, read from the derivation's label)
    dict(id='g5_slip1_can', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json',
         kind='json', key=['labels', 'canonical'], rx=r'gamma - 1 = (\d+) at O\(GM\)', fmt='dec'),
    dict(id='g5_slip1_alt', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json',
         kind='json', key=['labels', 'alt'], rx=r'gamma - 1 = (\d+) at O\(GM\)', fmt='dec'),
    # G6
    dict(id='g6_floor_can', path='doors_push_2026_10_22/D10_native_Lstar/d10_native_lstar_results.json',
         kind='json', key=['band_cells', 'canonical|P1|E_mid', 'L95'], fmt='float'),
    dict(id='g6_floor_alt', path='doors_push_2026_10_22/D10_native_Lstar/d10_native_lstar_results.json',
         kind='json', key=['band_cells', 'alt|P1|E_mid', 'L95'], fmt='float'),
    dict(id='g6_Lstar', path=SHEET, kind='line', line=19, rx=r'L\* = (\d+) pc', fmt='dec'),
    # G7 (structural: form B's particle species, read from the final form B decision)
    dict(id='g7_species', path='closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md',
         kind='present', line=11, rx=r'never a particle', value='0', fmt='dec'),
    # G9
    dict(id='g9_alpha2', path='covariant_push_2026_10_22/C8_instantaneous/c8_instantaneous_results.json',
         kind='json', key=['K8', 'L24', 'alpha2_equiv_1AU'], fmt='float'),
    dict(id='g9_bound', path='covariant_push_2026_10_22/C8_instantaneous/README.md',
         kind='line', line=75, rx=r'\|α₂\| < ([0-9.]+e-\d+)', fmt='dec'),
    # G10a
    dict(id='g10a_rms_can', path='closure_2026_11_09/PD1_phantom_is_dust/pd1.json',
         kind='json', key=['canonical', 'P2_SPARC', 'all', 'rms'], fmt='float'),
    dict(id='g10a_rms_alt', path='closure_2026_11_09/PD1_phantom_is_dust/pd1.json',
         kind='json', key=['alt', 'P2_SPARC', 'all', 'rms'], fmt='float'),
    dict(id='g10a_line', path='closure_2026_11_09/PD1_phantom_is_dust/pd1.out',
         kind='line', line=10, rx=r'\(line ([0-9.]+)\)', fmt='dec'),
    # G10b
    dict(id='g10b_t_can', path='closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10b.json',
         kind='json', key=['footings', 'canonical', 'committed'], fmt='float'),
    dict(id='g10b_t_alt', path='closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10b.json',
         kind='json', key=['footings', 'alt', 'committed'], fmt='float'),
    dict(id='g10b_line', path='closure_2026_12_03/RTG10_red_team_g10_rows/FROZEN_CRITERIA.md',
         kind='line', line=9, rx=r'against the ([0-9.]+) line', fmt='dec'),
    # G10c
    dict(id='g10c_agc_best_can', path='closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.json',
         kind='json', key=['rows', 'AGC 114905 [canonical]', 'delta_minus1'], fmt='float'),
    dict(id='g10c_agc_best_alt', path='closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.json',
         kind='json', key=['rows', 'AGC 114905 [alt]', 'delta_minus1'], fmt='float'),
    dict(id='g10c_hud_best_can', path='closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.json',
         kind='json', key=['rows', 'HUD105 [canonical]', 'median_plus1', 2], fmt='float'),
    dict(id='g10c_hud_best_alt', path='closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.json',
         kind='json', key=['rows', 'HUD105 [alt]', 'median_plus1', 2], fmt='float'),
    dict(id='g10c_line', path='closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.out',
         kind='line', line=5, rx=r'; line (\d+)$', fmt='dec'),
    # G10d (beside the NOT DECIDED decision)
    dict(id='g10d_D_can', path='closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10d.json',
         kind='json', key=['footings', 'canonical', 'D_kroupa'], fmt='float'),
    dict(id='g10d_D_alt', path='closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10d.json',
         kind='json', key=['footings', 'alt', 'D_kroupa'], fmt='float'),
    dict(id='g10d_line', path='closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10d.json',
         kind='json', key=['line'], fmt='float'),
    # G11a (the corrected row, decision 2026-12-10 erratum: ISO1's chi2)
    dict(id='g11a_chi2_can', path='closure_2026_12_09/G11R1_g11a_grader_reconciliation/g11r1.json',
         kind='json', key=['walk', 'canonical', 'W1', 'chi2'], fmt='float'),
    dict(id='g11a_chi2_alt', path='closure_2026_12_09/G11R1_g11a_grader_reconciliation/g11r1.json',
         kind='json', key=['walk', 'alt', 'W1', 'chi2'], fmt='float'),
    dict(id='g11a_line', path='closure_2026_12_09/G11R1_g11a_grader_reconciliation/RESULT.md',
         kind='line', line=35, rx=r'against the line ([0-9.]+)\.', fmt='dec'),
    # G11c
    dict(id='g11c_zD1_can', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w3_lensing.json',
         kind='json', key=['D1', 'canonical', 'z'], fmt='float'),
    dict(id='g11c_zD1_alt', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w3_lensing.json',
         kind='json', key=['D1', 'alt', 'z'], fmt='float'),
    dict(id='g11c_zD2_can', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w3_lensing.json',
         kind='json', key=['D2', 'canonical', 'z_used'], fmt='float'),
    dict(id='g11c_zD2_alt', path='rebuild_2026_10_22/V3W_v3s_weak_spots/w3_lensing.json',
         kind='json', key=['D2', 'alt', 'z_used'], fmt='float'),
    dict(id='g11c_line', path=V3WC, kind='line', line=95, rx=r'\|A − 1\| ≤ (\d+)σ_tot on D1', fmt='dec'),
    # G12
    dict(id='g12_chi2F_can', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out',
         kind='line', line=4, rx=r'chi2 form B ([0-9.]+) ', fmt='dec'),
    dict(id='g12_chi2L_can', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out',
         kind='line', line=4, rx=r'\(best ([0-9.]+)\)', fmt='dec'),
    dict(id='g12_chi2F_alt', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out',
         kind='line', line=7, rx=r'chi2 form B ([0-9.]+) ', fmt='dec'),
    dict(id='g12_chi2L_alt', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out',
         kind='line', line=7, rx=r'\(best ([0-9.]+)\)', fmt='dec'),
    dict(id='g12_line', path='closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md',
         kind='line', line=62, rx=r'if Delta <= (-\d+)\.', fmt='dec'),
    dict(id='g12_mwb1_excluded', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out',
         kind='count', line=2, rx=r'EXCLUDED', fmt='dec'),
    # G13a
    dict(id='g13a_Zeasy_can', path='closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json',
         kind='json', key=['cells', 'canonical|0.0615|h0686', 'shift_gen'], fmt='float'),
    dict(id='g13a_Zeasy_alt', path='closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json',
         kind='json', key=['cells', 'alt|0.0615|h0686', 'shift_gen'], fmt='float'),
    dict(id='g13a_Zhead_can', path='closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json',
         kind='json', key=['cells', 'canonical|0.034|h0672', 'shift_gen'], fmt='float'),
    dict(id='g13a_Zhead_alt', path='closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json',
         kind='json', key=['cells', 'alt|0.034|h0672', 'shift_gen'], fmt='float'),
    dict(id='g13a_line', path=SHEET, kind='line', line=52, rx=r'line Z <= (\d+)', fmt='dec'),
    # G14 (H0 free: one fit, footing-independent)
    dict(id='g14_chi2_B', path='closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_B6P.json',
         kind='json', key=['chi2', 'PA'], fmt='float'),
    dict(id='g14_chi2_L', path='closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_L6P.json',
         kind='json', key=['chi2', 'PA'], fmt='float'),
    dict(id='g14_k_B', path='closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_B6P.json',
         kind='json', key=['x', 'len'], fmt='dec'),
    dict(id='g14_k_L', path='closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_L6P.json',
         kind='json', key=['x', 'len'], fmt='dec'),
    dict(id='g14_line', path='closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/FROZEN_CRITERIA.md',
         kind='line', line=88, rx=r'Delta AIC > (\d+)', fmt='dec'),
    # G15 (beside the UNDECIDED data label)
    dict(id='g15_ghat_can', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out',
         kind='line', line=3, rx=r'gamma-hat ([0-9.]+) ', fmt='dec'),
    dict(id='g15_lawfirst_can', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out',
         kind='line', line=4, rx=r'law-first excluded if gamma-hat <= ([0-9.]+);', fmt='dec'),
    dict(id='g15_screened_can', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out',
         kind='line', line=4, rx=r'screened excluded if >= ([0-9.]+);', fmt='dec'),
    dict(id='g15_ghat_alt', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out',
         kind='line', line=10, rx=r'gamma-hat ([0-9.]+) ', fmt='dec'),
    dict(id='g15_lawfirst_alt', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out',
         kind='line', line=11, rx=r'law-first excluded if gamma-hat <= ([0-9.]+);', fmt='dec'),
    dict(id='g15_screened_alt', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out',
         kind='line', line=11, rx=r'screened excluded if >= ([0-9.]+);', fmt='dec'),
]

# Rows whose word is a decision or a data label (criteria B2): the file must contain the stated text.
LABELS = [
    dict(id='dec_g0b', path='closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md',
         rx=r'\*\*G0b\*\* is recorded as \*\*NO-GO \(PROVEN\)\*\*', word='noGo', origin='481a170ed3'),
    dict(id='dec_g8', path='closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md',
         rx=r'Graded by criterion B, one global time with no closed signal loops: \*\*PASSES\*\*',
         word='passes', origin='21f11e37cc (sheet origin)'),
    dict(id='dec_g10b_can', path='closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md',
         rx=r'Move G10b canonical and G10d from FAILS to NOT DECIDED \(RED TEAM\)\?": \*\*"Yes, move both"\*\*',
         word='notDecided', origin='5a82cde42d (sheet origin)'),
    dict(id='dec_g10d', path='closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md',
         rx=r'Move G10b canonical and G10d from FAILS to NOT DECIDED \(RED TEAM\)\?": \*\*"Yes, move both"\*\*',
         word='notDecided', origin='5a82cde42d (sheet origin)'),
    dict(id='dec_g16', path='closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md',
         rx=r'row G16 reads NOT DECIDED for form B', word='notDecided', origin='a65f045012 (sheet origin)'),
    dict(id='lab_g11b', path=SHEET, rx=r'G11b CANNOT BE DECIDED WITH DATA IN HAND', word='notDecided', origin=''),
    dict(id='lab_g13bcd', path=SHEET, rx=r'G13b-d CANNOT BE DECIDED WITH DATA IN HAND', word='notDecided', origin=''),
    dict(id='lab_g15_can', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out',
         rx=r'^\[canonical\] LABEL: UNDECIDED', word='notDecided', origin='c0fc9548db (sheet origin)'),
    dict(id='lab_g15_alt', path='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out',
         rx=r'^\[alt\] LABEL: UNDECIDED', word='notDecided', origin='c0fc9548db (sheet origin)'),
]


def git(*a):
    return subprocess.run(['git', '-C', REPO] + list(a), capture_output=True, text=True, check=True).stdout


def commit_of(path):
    c = git('log', '-1', '--format=%h', '--', path).strip()
    if not c:
        raise SystemExit('not committed: ' + path)
    return c


def read_at(commit, path):
    return subprocess.run(['git', '-C', REPO, 'show', '%s:%s' % (commit, path)],
                          capture_output=True, check=True).stdout


def extract(s, raw):
    """Return the value as a string exactly as printed (dec) or as repr(float) (float)."""
    txt = raw.decode('utf-8')
    if s['kind'] == 'json':
        d = json.loads(txt)
        for k in s['key']:
            if k == 'max':
                d = max(d)
            elif k == 'len':
                d = len(d)
            else:
                d = d[k]
        if 'rx' in s:
            m = re.search(s['rx'], d)
            if not m:
                raise SystemExit('regex miss in %s' % s['id'])
            return m.group(s.get('g', 1))
        return repr(d) if isinstance(d, float) else str(d)
    lines = txt.splitlines()
    ln = lines[s['line'] - 1]
    if s['kind'] == 'present':
        if not re.search(s['rx'], ln):
            raise SystemExit('text not found for %s on line %d' % (s['id'], s['line']))
        return s['value']
    if s['kind'] == 'count':
        return str(len(re.findall(s['rx'], ln)))
    m = re.search(s['rx'], ln)
    if not m:
        raise SystemExit('regex miss in %s on line %d: %r' % (s['id'], s['line'], ln[:160]))
    return m.group(s.get('g', 1)).replace('−', '-')


def lean_lit(v):
    """A Lean `ℚ` literal for the printed decimal; exact (Lean reads it as the exact rational)."""
    v = v.strip()
    neg = v.startswith('-')
    body = v[1:] if neg else v
    return '(-%s : ℚ)' % body if neg else '(%s : ℚ)' % body


def build():
    vals, rec = {}, []
    for s in SPEC:
        c = commit_of(s['path'])
        raw = read_at(c, s['path'])
        v = extract(s, raw)
        Fraction(v)   # must parse as an exact rational
        vals[s['id']] = v
        rec.append(dict(s, commit=c, sha256=hashlib.sha256(raw).hexdigest(), value=v))
    labs = []
    for l in LABELS:
        c = commit_of(l['path'])
        raw = read_at(c, l['path'])
        ok = re.search(l['rx'], raw.decode('utf-8'), re.M) is not None
        if not ok:
            raise SystemExit('decision/label text not found: ' + l['id'])
        labs.append(dict(l, commit=c, sha256=hashlib.sha256(raw).hexdigest()))
    return vals, rec, labs


HEADER = '''/-
# QW12_LEAN_CERT_V4 — EmpiricalClosureCert.lean (Part B): the 17-row gate card from statistics

Lane `qwen_4_push/AGENTS_2026_12_12/QW12_LEAN_CERT_V4`, qwen_4_push wave 2026-12-12.
**Information only: this module adopts nothing and changes no gate word.**
kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

GENERATED by `make_qw12_card.py`: every numeric literal below was read from a committed record file
(path, commit, key or line in `qw12_sources.json` and `SOURCES.md`); none is typed by hand. The
checker `check_qw12_card.py` re-reads every source and compares every literal.

What it certifies. For each gate row of `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`
and each footing, the row WORD is DEFINED from the deciding statistic(s) and the frozen line(s) by
the row's own rule, as exact rationals, and proved by `decide +kernel` (kernel evaluation;
no `native_decide`). Rows whose word is a decision or a
data label are typed `decision` / `noData` with the file and commit as strings (criteria B2); their
underlying statistic, where one exists, is certified beside. The tally is DERIVED from the words.
The words certify the record's state; they are not gate passes.
-/
import Mathlib.Data.Rat.Defs
import Mathlib.Tactic

namespace EmpiricalClosureCert

/-- The gate words of the record (form B), plus the 12-10 NO-GO. -/
inductive Word
  | passes
  | fails
  | notDecided
  | noGo
  deriving DecidableEq, Repr

/-- How a row's word is fixed: by its statistic and line, by a decision file, or by a data label. -/
inductive Basis
  | stat
  | decision (file commit : String)
  | noData (label file commit : String)
  deriving Repr

open Word

/-- One-sided rule: PASSES iff `x ≤ line`. -/
def atMost (x line : ℚ) : Word := if x ≤ line then passes else fails
/-- One-sided rule: PASSES iff `x < line`. -/
def below (x line : ℚ) : Word := if x < line then passes else fails
/-- One-sided rule: PASSES iff `line ≤ x`. -/
def atLeast (x line : ℚ) : Word := if line ≤ x then passes else fails
/-- Two-sided rule: PASSES iff `lo ≤ x ≤ hi`. -/
def inBand (x lo hi : ℚ) : Word := if lo ≤ x ∧ x ≤ hi then passes else fails
/-- Conjunction of two rules: PASSES iff both pass. -/
def both (a b : Word) : Word := if a = passes ∧ b = passes then passes else fails

/-- The parent rule of the sheet (and FRZ1.lean, G10bd.lean): FAILS if any sub-row FAILS; PASSES if
all PASS; otherwise NOT DECIDED. -/
def parent (subs : List Word) : Word :=
  if subs.any (fun w => decide (w = fails)) then fails
  else if subs.all (fun w => decide (w = passes)) then passes else notDecided

/-- The record's tally: (PASSES, FAILS, NOT DECIDED, NO-GO). -/
def count (w : Word) (rs : List Word) : Nat := (rs.filter (fun x => decide (x = w))).length
def tally (rs : List Word) : Nat × Nat × Nat × Nat :=
  (count passes rs, count fails rs, count notDecided rs, count noGo rs)
'''


def gen_lean(vals, labs, mutate_g2=False):
    V = {k: lean_lit(v) for k, v in vals.items()}
    if mutate_g2:
        V['g2_gm1_can'] = '(0.17 : ℚ)'   # T2: G2's statistic set INSIDE Arm A's canonical band
    L = {l['id']: l for l in labs}

    def dec(i):
        return '"%s" "%s"' % (L[i]['path'], L[i]['commit'])

    out = [HEADER]
    out.append('''
/-! ## The literals (generated; `-- SRC <id>` names the entry of `qw12_sources.json`) -/
''')
    for k in vals:
        out.append('def %s : ℚ := %s  -- SRC %s' % (k, V[k], k))
    out.append('''
/-! ## G0 — one covariant action (via G0b): NO-GO by Carl's decision 2026-12-10 -/

/-- G0b's basis: Carl's decision 2026-12-10 (5.41 read as free; G0b NO-GO (PROVEN)). -/
def g0_basis : Basis := Basis.decision %s
/-- G0's word on each footing: the decision's word (never derived as PASS). -/
def g0Can : Word := noGo
def g0Alt : Word := noGo
/-- Beside: the letter of G0b ("rule 6's charge derived from the action's own clock flow") asks for the
full charge (fraction 1); the flow delivers at most `g0b_delivered_pct` percent of it. -/
def g0bLetter : Word := atLeast (g0b_delivered_pct / 100) 1
theorem g0b_letter_fails_beside : g0bLetter = fails := by decide +kernel

/-! ## G1 — Cassini quadrupole: PASSES iff max |Q2| <= the Park line -/
def g1Can : Word := atMost g1_Q2max g1_line
def g1Alt : Word := atMost g1_Q2max g1_line

/-! ## G2 — wide binaries in Arm A's band: PASSES iff 1 + (gamma_v - 1) lies in the band -/
def g2Can : Word := inBand (1 + g2_gm1_can) g2_lo_can g2_hi_can
def g2Alt : Word := inBand (1 + g2_gm1_alt) g2_lo_alt g2_hi_alt

/-! ## G3 — PPN gamma, beta: |gamma - 1| in the Cassini 2-sigma band and |beta - 1| <= the LLR line -/
def g3Can : Word :=
  both (both (inBand g3_gamma_can g3_band_lo g3_band_hi) (inBand (-g3_gamma_can) g3_band_lo g3_band_hi))
    (atMost g3_beta_can g3_beta_line)
def g3Alt : Word :=
  both (both (inBand g3_gamma_alt g3_band_lo g3_band_hi) (inBand (-g3_gamma_alt) g3_band_lo g3_band_hi))
    (atMost g3_beta_alt g3_beta_line)

/-! ## G4 — c_T = c: +-|dv/c| inside the GW170817 window -/
def g4Can : Word := both (inBand g4_dv_can g4_lo g4_hi) (inBand (-g4_dv_can) g4_lo g4_hi)
def g4Alt : Word := both (inBand g4_dv_alt g4_lo g4_hi) (inBand (-g4_dv_alt) g4_lo g4_hi)

/-! ## G5 — lensing slip: PASSES iff the derived first-order slip (gamma - 1 at O(GM)) is exactly 0 -/
def g5Can : Word := inBand g5_slip1_can 0 0
def g5Alt : Word := inBand g5_slip1_alt 0 0

/-! ## G6 — outer globular clusters: PASSES iff the D10 floor L*_95 <= the adopted L* -/
def g6Can : Word := atMost g6_floor_can g6_Lstar
def g6Alt : Word := atMost g6_floor_alt g6_Lstar

/-! ## G7 — no dark-matter particle: PASSES iff form B's particle species number is 0 -/
def g7Can : Word := atMost g7_species 0
def g7Alt : Word := atMost g7_species 0

/-! ## G8 — health H1-H3: PASSES by the owner decision 2026-12-04 (criterion B chosen after the row was
graded under A; the light-cone criterion A FAILS, printed beside). A decision word, never derived. -/
def g8_basis : Basis := Basis.decision %s
def g8Can : Word := passes
def g8Alt : Word := passes

/-! ## G9 — alpha1, alpha2: PASSES iff the alpha2-equivalent at 1 AU is below the bound -/
def g9Can : Word := below g9_alpha2 g9_bound
def g9Alt : Word := below g9_alpha2 g9_bound

/-! ## G10 — rotation curves and the RAR (parent of G10a-d) -/
def g10aCan : Word := atMost g10a_rms_can g10a_line
def g10aAlt : Word := atMost g10a_rms_alt g10a_line
/-- G10b canonical: NOT DECIDED (RED TEAM) by decision 2026-12-08a; alt by its statistic. -/
def g10b_can_basis : Basis := Basis.decision %s
def g10bCan : Word := notDecided
def g10bAlt : Word := atMost g10b_t_alt g10b_line
theorem g10b_can_letter_fails_beside : atMost g10b_t_can g10b_line = fails := by decide +kernel
/-- G10c: PASSES iff the most favourable reading inside +-1 sigma of inclination reaches the line, for
AGC 114905 AND for the 105-HUD median's upper 95 percent bound. -/
def g10cCan : Word := both (atLeast g10c_agc_best_can g10c_line) (atLeast g10c_hud_best_can g10c_line)
def g10cAlt : Word := both (atLeast g10c_agc_best_alt g10c_line) (atLeast g10c_hud_best_alt g10c_line)
/-- G10d: NOT DECIDED (RED TEAM) by decision 2026-12-08a on both footings. -/
def g10d_basis : Basis := Basis.decision %s
def g10dCan : Word := notDecided
def g10dAlt : Word := notDecided
theorem g10d_letter_fails_beside :
    atMost g10d_D_can g10d_line = fails ∧ atMost g10d_D_alt g10d_line = fails := by decide +kernel
def g10Can : Word := parent [g10aCan, g10bCan, g10cCan, g10dCan]
def g10Alt : Word := parent [g10aAlt, g10bAlt, g10cAlt, g10dAlt]

/-! ## G11 — galaxy-galaxy lensing (parent of G11a-c) -/
/-- G11a, the corrected row (decision 2026-12-10 erratum, ISO1's chi2): PASSES iff chi2 <= the p = 0.01
line on 48 points. -/
def g11aCan : Word := atMost g11a_chi2_can g11a_line
def g11aAlt : Word := atMost g11a_chi2_alt g11a_line
/-- G11b: CANNOT BE DECIDED WITH DATA IN HAND (data label). -/
def g11b_basis : Basis := Basis.noData "CANNOT BE DECIDED WITH DATA IN HAND" %s
def g11bCan : Word := notDecided
def g11bAlt : Word := notDecided
/-- G11c: PASSES iff |z_D1| <= 2 and |z_D2| <= 2 (V3W W3's frozen grade). -/
def g11cCan : Word := both (inBand g11c_zD1_can (-g11c_line) g11c_line) (inBand g11c_zD2_can (-g11c_line) g11c_line)
def g11cAlt : Word := both (inBand g11c_zD1_alt (-g11c_line) g11c_line) (inBand g11c_zD2_alt (-g11c_line) g11c_line)
def g11Can : Word := parent [g11aCan, g11bCan, g11cCan]
def g11Alt : Word := parent [g11aAlt, g11bAlt, g11cAlt]

/-! ## G12 — DR4 Milky Way curve: PASSES iff no MWB1 row reads EXCLUDED and LFL1 does not prefer the
predicted halo (Delta = chi2_L - chi2_F > -9) -/
def g12Can : Word := both (atMost g12_mwb1_excluded 0) (below g12_line (g12_chi2L_can - g12_chi2F_can))
def g12Alt : Word := both (atMost g12_mwb1_excluded 0) (below g12_line (g12_chi2L_alt - g12_chi2F_alt))

/-! ## G13 — clusters (parent of G13a-d) -/
/-- G13a: PASSES iff RTG13's easiest cell reaches Z <= 2. -/
def g13aCan : Word := atMost g13a_Zeasy_can g13a_line
def g13aAlt : Word := atMost g13a_Zeasy_alt g13a_line
theorem g13a_headline_beside :
    atMost g13a_Zhead_can g13a_line = fails ∧ atMost g13a_Zhead_alt g13a_line = fails := by decide +kernel
/-- G13b, G13c, G13d: CANNOT BE DECIDED WITH DATA IN HAND (data label). -/
def g13bcd_basis : Basis := Basis.noData "CANNOT BE DECIDED WITH DATA IN HAND" %s
def g13Can : Word := parent [g13aCan, notDecided, notDecided, notDecided]
def g13Alt : Word := parent [g13aAlt, notDecided, notDecided, notDecided]

/-! ## G14 — CMB era: PASSES iff LCDM is not STRONGER (Delta AIC = chi2_B - chi2_L + 2(k_B - k_L) <= 4) -/
def g14Can : Word := atMost (g14_chi2_B - g14_chi2_L + 2 * (g14_k_B - g14_k_L)) g14_line
def g14Alt : Word := atMost (g14_chi2_B - g14_chi2_L + 2 * (g14_k_B - g14_k_L)) g14_line

/-! ## G15 — registered DR4 wide-binary label: UNDECIDED (data label) -/
def g15_basis : Basis := Basis.noData "UNDECIDED" %s
def g15Can : Word := notDecided
def g15Alt : Word := notDecided
/-- Beside: gamma-hat lies strictly between the law-first and screened exclusion lines on each footing
(neither exclusion is reached). -/
theorem g15_between_lines_beside :
    g15_lawfirst_can < g15_ghat_can ∧ g15_ghat_can < g15_screened_can ∧
    g15_lawfirst_alt < g15_ghat_alt ∧ g15_ghat_alt < g15_screened_alt := by decide +kernel

/-! ## G16 — MW vertical field: NOT DECIDED by decision 2026-12-07n -/
def g16_basis : Basis := Basis.decision %s
def g16Can : Word := notDecided
def g16Alt : Word := notDecided

/-! ## The seventeen rows, in order G0, G1, ..., G16 -/
def rowsCan : List Word :=
  [g0Can, g1Can, g2Can, g3Can, g4Can, g5Can, g6Can, g7Can, g8Can, g9Can, g10Can, g11Can, g12Can,
   g13Can, g14Can, g15Can, g16Can]
def rowsAlt : List Word :=
  [g0Alt, g1Alt, g2Alt, g3Alt, g4Alt, g5Alt, g6Alt, g7Alt, g8Alt, g9Alt, g10Alt, g11Alt, g12Alt,
   g13Alt, g14Alt, g15Alt, g16Alt]

/-- Which rows carry a decision or a data label as their word's basis (0-based = gate number):
G0 (decision), G8 (decision), G15 (data label), G16 (decision). Every other row's word is derived
from its statistics (the parents G10, G11, G13 through their sub-rows). -/
def decidedBy : List Nat := [0, 8, 15, 16]

def idx (w : Word) (rs : List Word) : List Nat :=
  ((List.range rs.length).zip rs).filterMap (fun p => if p.2 = w then some p.1 else none)

theorem seventeen_rows : rowsCan.length = 17 ∧ rowsAlt.length = 17 := by decide +kernel

/-! ## Per-row words, derived (each proved by `decide` on the exact rationals) -/
theorem g1_passes : g1Can = passes ∧ g1Alt = passes := by decide +kernel
theorem g2_fails : g2Can = fails ∧ g2Alt = fails := by decide +kernel
theorem g3_passes : g3Can = passes ∧ g3Alt = passes := by decide +kernel
theorem g4_passes : g4Can = passes ∧ g4Alt = passes := by decide +kernel
theorem g5_passes : g5Can = passes ∧ g5Alt = passes := by decide +kernel
theorem g6_passes : g6Can = passes ∧ g6Alt = passes := by decide +kernel
theorem g7_passes : g7Can = passes ∧ g7Alt = passes := by decide +kernel
theorem g9_passes : g9Can = passes ∧ g9Alt = passes := by decide +kernel
theorem g10a_passes : g10aCan = passes ∧ g10aAlt = passes := by decide +kernel
theorem g10b_alt_passes : g10bAlt = passes := by decide +kernel
theorem g10c_fails : g10cCan = fails ∧ g10cAlt = fails := by decide +kernel
theorem g10_fails_through_g10c : g10Can = fails ∧ g10Alt = fails := by decide +kernel
theorem g11a_fails : g11aCan = fails ∧ g11aAlt = fails := by decide +kernel
theorem g11c_passes : g11cCan = passes ∧ g11cAlt = passes := by decide +kernel
theorem g11_fails_through_g11a : g11Can = fails ∧ g11Alt = fails := by decide +kernel
theorem g12_passes : g12Can = passes ∧ g12Alt = passes := by decide +kernel
theorem g13a_fails : g13aCan = fails ∧ g13aAlt = fails := by decide +kernel
theorem g13_fails_through_g13a : g13Can = fails ∧ g13Alt = fails := by decide +kernel
theorem g14_passes : g14Can = passes ∧ g14Alt = passes := by decide +kernel

/-! ## B3 — the tally DERIVED from the words equals the record's current tally (form B, each footing):
10 PASSES / 4 FAILS (G2, G10 via G10c, G11 via G11a, G13 via G13a) / 2 NOT DECIDED (G15, G16) /
1 NO-GO (G0 via G0b) -/
theorem gateCard_canonical : tally rowsCan = (10, 4, 2, 1) := by decide +kernel
theorem gateCard_alt : tally rowsAlt = (10, 4, 2, 1) := by decide +kernel
-- The derived tallies, printed (the build parses these lines; a twin prints its own).
#eval ("TALLY canonical", tally rowsCan)
#eval ("TALLY alt", tally rowsAlt)
#eval ("FAILS canonical", idx fails rowsCan)
theorem fails_are : idx fails rowsCan = [2, 10, 11, 13] ∧ idx fails rowsAlt = [2, 10, 11, 13] := by decide +kernel
theorem not_decided_are :
    idx notDecided rowsCan = [15, 16] ∧ idx notDecided rowsAlt = [15, 16] := by decide +kernel
theorem no_go_is : idx noGo rowsCan = [0] ∧ idx noGo rowsAlt = [0] := by decide +kernel
theorem passes_are :
    idx passes rowsCan = [1, 3, 4, 5, 6, 7, 8, 9, 12, 14] ∧
    idx passes rowsAlt = [1, 3, 4, 5, 6, 7, 8, 9, 12, 14] := by decide +kernel
/-- Of the ten PASSES, nine are derived from statistics; one (G8) is the 2026-12-04 decision word. -/
theorem passes_from_statistics :
    ((idx passes rowsCan).filter (fun i => decide (i ∉ decidedBy))).length = 9 := by decide +kernel
theorem footings_agree_on_row_words : rowsCan = rowsAlt := by decide +kernel

/-- On the letter of G0b (FAILS in place of the NO-GO), the tally reads the FRZ1 card's 10 / 5 / 2. -/
theorem gateCard_letter_canonical :
    tally (fails :: rowsCan.tail) = (10, 5, 2, 0) := by decide +kernel

end EmpiricalClosureCert

/-!
%s
-/
''' % (dec('dec_g0b'), dec('dec_g8'), dec('dec_g10b_can'), dec('dec_g10d'), dec('lab_g11b'),
       dec('lab_g13bcd'), dec('lab_g15_can'), dec('dec_g16'), TERM))
    return '\n'.join(out)


def main():
    vals, rec, labs = build()
    lean = gen_lean(vals, labs)
    open(os.path.join(LANE, 'EmpiricalClosureCert.lean'), 'w', encoding='utf-8').write(lean)
    twin = gen_lean(vals, labs, mutate_g2=True)
    twin = twin.replace('# QW12_LEAN_CERT_V4 — EmpiricalClosureCert.lean (Part B)',
                        '# QW12_LEAN_CERT_V4 — TWIN T2 (G2 canonical statistic set to 0.17, inside the band 1.1614-1.1814)'
                        ).replace('namespace EmpiricalClosureCert', 'namespace TW12T2'
                                  ).replace('end EmpiricalClosureCert', 'end TW12T2')
    os.makedirs(os.path.join(LANE, 'twins'), exist_ok=True)
    open(os.path.join(LANE, 'twins', 'T2_g2_inside_band.lean'), 'w', encoding='utf-8').write(twin)
    json.dump({'lane': 'QW12_LEAN_CERT_V4', 'part': 'B', 'sources': rec, 'labels': labs,
               'termination': TERM},
              open(os.path.join(LANE, 'qw12_sources.json'), 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
    for r in rec:
        print('%-22s %-12s %s  %s' % (r['id'], r['value'], r['commit'], r['path']))
    for l in labs:
        print('%-22s %-12s %s  %s' % (l['id'], l['word'], l['commit'], l['path']))
    print('wrote EmpiricalClosureCert.lean, twins/T2_g2_inside_band.lean, qw12_sources.json')


if __name__ == '__main__':
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
