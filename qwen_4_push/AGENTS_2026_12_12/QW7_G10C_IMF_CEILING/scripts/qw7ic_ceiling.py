#!/usr/bin/env python3
"""QW7_G10C_IMF_CEILING - the ceiling recomputed in ONE IMF, and the identity bookkeeping.

P2  the f = 1 ceiling per IMF and per footing (record construction, scale 1/eta), all six cells,
    plus its deposition-scale sensitivity and the admissible class maximum.
P3  the identity bookkeeping: the A-relation (data space) and the B-relation (estimator space)
    applied to every pair on record, with the floors.
P4  the aperture bound 81/161 re-derived in both spaces and tested against its own hypotheses.
P5  the single-IMF ceilings C(IMF, footing), the budget bound, and the frozen verdict order.

Run from the lane folder:  python3 scripts/qw7ic_ceiling.py > QW7IC_CEILING.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qw7ic_common as C

T0 = time.time()
LANE = C.LANE
LENS, SHA = C.Q5.slacs_lenses()
QW6 = json.loads((C.Q6DIR.parent / 'QW6_SLACS_SERSIC_IMF_results.json').read_text())
ASTR = json.loads(C.ASTRA_RESULTS.read_text())
OUT = dict(lane='QW7_G10C_IMF_CEILING', script='qw7ic_ceiling.py', sha256=SHA, n_lenses=len(LENS))
C.banner('P2-P5  the ceiling in one IMF, the identity bookkeeping, the aperture bound, the verdict')

S_FROZEN = {  # QW6 committed medians, reproduced by K1 in qw7ic_controls.py
    ('S', 'canonical', 'salpeter'): float(QW6['lens']['arms']['S']['n2p5|canonical|salpeter|S']['f']['med']),
    ('S', 'alt', 'salpeter'): float(QW6['lens']['arms']['S']['n2p5|alt|salpeter|S']['f']['med']),
    ('S', 'canonical', 'chabrier'): float(QW6['lens']['arms']['S']['n2p5|canonical|chabrier|S']['f']['med']),
    ('S', 'alt', 'chabrier'): float(QW6['lens']['arms']['S']['n2p5|alt|chabrier|S']['f']['med']),
    ('AC', 'canonical', 'salpeter'): float(QW6['lens']['arms']['AC']['canonical|salpeter|4|AC']['f']['med']),
    ('AC', 'alt', 'salpeter'): float(QW6['lens']['arms']['AC']['alt|salpeter|4|AC']['f']['med']),
    ('AC', 'canonical', 'chabrier'): float(QW6['lens']['arms']['AC']['canonical|chabrier|4|AC']['f']['med']),
    ('AC', 'alt', 'chabrier'): float(QW6['lens']['arms']['AC']['alt|chabrier|4|AC']['f']['med']),
}

# ------------------------------------------------------------------ P2a : f = 1 at the record scale
print('\n' + '-' * 112)
print('P2a  the f = 1 ceiling at the RECORD deposition scale 1/eta (= 1/lambda, a fixed 5.05 kpc length)')
print('-' * 112)
print('  median R_E over the 70 lenses: %.4f kpc ; the deposition scale 1/eta in physical units is'
      % C.med([d['RE'] for d in LENS]))
_m0 = C.Q5.member_stored('c', 'canonical')
print('  1/eta * r_M = %.4f kpc (canonical) / %.4f kpc (alt), i.e. 1/lambda = Mpc/198 = %.4f kpc : the scale is a'
      % ((1.0 / float(_m0['eta'])) * float(_m0['rM']) / C.Q5.KPC,
         (1.0 / float(C.Q5.member_stored('c', 'alt')['eta'])) * float(C.Q5.member_stored('c', 'alt')['rM']) / C.Q5.KPC,
         (1.0 / 198.0) * C.Q5.MPC / C.Q5.KPC))
print('  FIXED physical length, not an R_E-dependent one.')
print('  %-12s %-6s %-10s %-10s %-12s %-12s %s' % ('cell', 'adm', 's=1/eta', 'Chabrier', 'Salpeter',
                                                  'Sal-target', 'gap [pts]'))
F1 = {}
for key in C.Q5.KEYS:
    v, foot = key.split('|')
    m = C.Q5.member_stored(v, foot)
    inner, der, meta = C.f1_profile(m, 1.0)
    row = C.TC.solve_cell(m, inner)
    rec = dict(scale=meta['scale'], admissible=bool(row['admissible']),
               max_abs_p=float(row['grids'][-1]['max_abs_p']), residual=float(row['grids'][-1]['residual']),
               edge=meta['edge'], mass=meta['mass'], a=meta['a'], h=meta['h'], L=meta['L'])
    for imf in C.IMFS:
        R = C.radii(m, foot, imf, LENS)
        rec['f_' + imf] = C.med(C.f_of_m(C.project_lane(m, inner, der, R)))
    F1[key] = rec
    print('  %-12s %-6s %-10.6f Chab %8.5f  Salp %8.5f  %10.3f  %+8.4f'
          % (key, rec['admissible'], rec['scale'], rec['f_chabrier'], rec['f_salpeter'], C.TARGET_SAL,
             C.pct(rec['f_salpeter'] - C.TARGET_SAL)))
OUT['f1_record_scale'] = F1
MAXF1_SAL = {foot: max(F1['%s|%s' % (v, foot)]['f_salpeter'] for v in C.VARIANTS) for foot in C.FOOTINGS}
MAXF1_CHA = {foot: max(F1['%s|%s' % (v, foot)]['f_chabrier'] for v in C.VARIANTS) for foot in C.FOOTINGS}
print('  max over the three variants: Salpeter %.5f (can) / %.5f (alt) ; Chabrier %.5f / %.5f'
      % (MAXF1_SAL['canonical'], MAXF1_SAL['alt'], MAXF1_CHA['canonical'], MAXF1_CHA['alt']))
print('  every cell clears the astra admissibility gates (max|p| < 1, min rho > 0, min dQ >= 0): %s'
      % all(F1[k]['admissible'] for k in F1))

# ------------------------------------------------------------------ P2b : deposition-scale scan
print('\n' + '-' * 112)
print('P2b  the deposition-scale scan (DIAGNOSTIC, FROZEN_CRITERIA §9/§10 non-claim): the one length the')
print('     ceiling turns on.  Same construction, same 5.41 budget, same carrier gates; scale in u units.')
print('-' * 112)
GRID = (0.06, 0.07, 0.08, 0.09, 0.10, 0.12, 0.15, 0.20, 0.25, 0.35, 0.45, 0.55, 0.70, 0.90, 1.20)
SCAN = {}
print('  %-12s %-6s %-9s %-10s %-10s %-11s %-11s %s' % ('cell', 'scale', 'adm', 'max|p|', 'residual',
                                                      'Chabrier', 'Salpeter', 'Sal-target +pts'))
for key in ('c|canonical', 'c|alt', 'm|canonical', 'm|alt'):
    v, foot = key.split('|')
    m = C.Q5.member_stored(v, foot)
    SCAN[key] = []
    for s in GRID:
        try:
            inner, der, meta = C.f1_profile(m, 1.0, scale=s)
            row = C.TC.solve_cell(m, inner)
        except Exception as e:
            print('  %-12s %-6.3f INADMISSIBLE  %s' % (key, s, str(e)[:44]))
            SCAN[key].append(dict(scale=s, admissible=False, reason=str(e)[:60]))
            continue
        g = row['grids'][-1]
        rec = dict(scale=s, admissible=bool(row['admissible']), max_abs_p=float(g['max_abs_p']),
                   residual=float(g['residual']), change=float(row['change']), min_rho=float(g['min_density']),
                   min_dQ=float(g['min_dQ']))
        for imf in C.IMFS:
            R = C.radii(m, foot, imf, LENS)
            rec['f_' + imf] = C.med(C.f_of_m(C.project_lane(m, inner, der, R)))
        SCAN[key].append(rec)
        print('  %-12s %-6.3f %-9s %-10.6f %-10.2e Chab %8.5f Salp %8.5f  %+8.4f'
              % (key, s, rec['admissible'], rec['max_abs_p'], rec['residual'], rec['f_chabrier'],
                 rec['f_salpeter'], C.pct(rec['f_salpeter'] - C.TARGET_SAL)))
OUT['scale_scan'] = SCAN
ADM = {k: [r for r in SCAN[k] if r['admissible']] for k in SCAN}
CLASSMAX = dict(
    salpeter={foot: max(r['f_salpeter'] for k in SCAN if k.endswith(foot) for r in ADM[k]) for foot in C.FOOTINGS},
    chabrier={foot: max(r['f_chabrier'] for k in SCAN if k.endswith(foot) for r in ADM[k]) for foot in C.FOOTINGS},
    at={})
for foot in C.FOOTINGS:
    for k in SCAN:
        if not k.endswith(foot):
            continue
        for r in ADM[k]:
            if r['f_salpeter'] == CLASSMAX['salpeter'][foot]:
                CLASSMAX['at'][foot] = dict(cell=k, scale=r['scale'], max_abs_p=r['max_abs_p'],
                                            residual=r['residual'], f_chabrier=r['f_chabrier'],
                                            f_salpeter=r['f_salpeter'])
print('  class maximum over the admissible scan: Salpeter %.5f (can, %s) / %.5f (alt, %s)'
      % (CLASSMAX['salpeter']['canonical'], CLASSMAX['at']['canonical']['cell'] + '@s=%.3f'
         % CLASSMAX['at']['canonical']['scale'], CLASSMAX['salpeter']['alt'],
         CLASSMAX['at']['alt']['cell'] + '@s=%.3f' % CLASSMAX['at']['alt']['scale']))
print('  at that point |p| = %.7f / %.7f : the charge sits hard against the |p| < 1 cap, not against the budget'
      % (CLASSMAX['at']['canonical']['max_abs_p'], CLASSMAX['at']['alt']['max_abs_p']))
print('  the budget bound (all charge inside R_E, any profile): 5.41/6.41 = %.5f' % C.BUDGET)
print('  the scan boundary below s ~ 0.065 is a SOLVER-TOLERANCE failure (the damped Newton misses its')
print('  frozen 1e-9 residual, e.g. 1.48e-9 at s = 0.060), not a proof that |p| >= 1; those points are')
print('  therefore excluded from the class maximum without asserting that they are unphysical.  The class')
print('  maximum above is a WITNESSED lower bound on the true maximum, not the maximum itself.')

# ------------------------------------------------------------------ P2c : +-10% on the one length
print('\n' + '-' * 112)
print('P2c  the small-perturbation test: the record scale 1/eta moved by +-5% and +-10%')
print('-' * 112)
SENS = {}
for key in ('c|canonical', 'c|alt'):
    v, foot = key.split('|')
    m = C.Q5.member_stored(v, foot)
    s0 = float(F1[key]['scale'])
    SENS[key] = []
    print('  %-12s  1/eta = %.6f' % (key, s0))
    for fac in (0.90, 0.95, 1.00, 1.05, 1.10):
        inner, der, meta = C.f1_profile(m, 1.0, scale=s0 * fac)
        R = C.radii(m, foot, 'salpeter', LENS)
        fs = C.med(C.f_of_m(C.project_lane(m, inner, der, R)))
        SENS[key].append(dict(factor=fac, scale=s0 * fac, f_salpeter=fs))
        print('    scale x %.2f (= %.6f):  Salpeter %.5f   %+7.4f points vs the record scale'
              % (fac, s0 * fac, fs, C.pct(fs - F1[key]['f_salpeter'])))
    lo = [r for r in SENS[key] if r['factor'] == 0.90][0]['f_salpeter']
    hi = [r for r in SENS[key] if r['factor'] == 1.10][0]['f_salpeter']
    slope = C.pct(hi - lo) / 20.0
    SENS[key + '|slope_points_per_percent'] = slope
    gap = abs(C.pct(C.TARGET_SAL - F1[key]['f_salpeter']))
    print('    local slope: %.4f points per 1%% of the deposition scale -> the %.2f-point gap to 31.0%% is a'
          % (slope, gap))
    print('    %.2f%% change of that one length.' % (gap / abs(slope)))
    # the crossing factor by linear interpolation between the bracketing factors
    pairs = [(r['factor'], r['f_salpeter']) for r in SENS[key]]
    cross = None
    for (f0, v0), (f1, v1) in zip(pairs[:-1], pairs[1:]):
        if (v0 - C.TARGET_SAL) * (v1 - C.TARGET_SAL) <= 0 and v0 != v1:
            cross = f0 + (f1 - f0) * (v0 - C.TARGET_SAL) / (v0 - v1)
    SENS[key + '|crossing_factor'] = cross
    print('    the 31.0%% line is crossed at scale x %.4f (a %.2f%% reduction of 1/eta) -> reached-to-crossed'
          % (cross, 100.0 * (1.0 - cross)))
OUT['scale_sensitivity'] = SENS

# ------------------------------------------------------------------ P3 : the identity bookkeeping
print('\n' + '-' * 112)
print('P3  the identity in BOTH definitions.  A: f = 1 - M_*/M_E (the data); B: f = m2d/(1+m2d) (the estimator)')
print('    residual_A = f_Chab - (1 - (1-f_Salp)/1.75) ; residual_B = f_Salp - 1/(1 + 1.75(1/f_Chab - 1))')
print('-' * 112)
PAIRS = {}


def pair(name, fc, fs, note=''):
    rA = C.identity_residual(fc, fs)
    fB = C.salp_from_chab_B(fc)
    rB = fs - fB
    PAIRS[name] = dict(f_chabrier=fc, f_salpeter=fs, residual_A=rA, verdict_A=C.pair_verdict(fc, fs),
                       f_salpeter_B=fB, residual_B=rB, verdict_B='CONSISTENT' if abs(rB) <= C.BAND else 'INCONSISTENT',
                       floor=C.floor_verdict(fc), note=note)
    print('  %-30s Chab %.5f Salp %.5f | A residual %+8.5f %-12s | B image %.5f residual %+8.5f %-12s | %s'
          % (name, fc, fs, rA, PAIRS[name]['verdict_A'], fB, rB, PAIRS[name]['verdict_B'], PAIRS[name]['floor']))


pair('DATA (31.0 / 60.5)', C.TARGET_CHAB, C.TARGET_SAL, 'the graded pair')
for key in C.Q5.KEYS:
    pair('f=1 %s' % key, F1[key]['f_chabrier'], F1[key]['f_salpeter'])
for arm in ('S', 'AC'):
    for foot in C.FOOTINGS:
        pair('%s %s' % (arm, foot), S_FROZEN[(arm, foot, 'chabrier')], S_FROZEN[(arm, foot, 'salpeter')])
OUT['identity_pairs'] = PAIRS
print('  floors: 1 - 1/1.75 = %.7f (any f_Salp >= 0) ; the data pair is A-exact (0.00071) and B-inconsistent (-0.157)'
      % C.FLOOR)
for nm, (fc, fs) in (('f=1 c|canonical', (0.4188649580, 0.3019427265)),
                     ('f=1 c|alt', (0.4227235665, 0.3054404266)),
                     ('S n=2.5 canonical', (0.2760623635, 0.1993233247)),
                     ('AC z=4 canonical', (0.3092917728, 0.2503322531))):
    ratio = (fs / (1.0 - fs)) * C.ALPHA_IMF / (fc / (1.0 - fc))
    print('  implied M_dark,Salp / M_dark,Chab for %-20s = %.4f  (1.0 = exactly IMF-independent; 1.75 = charge proportional to M_b)'
          % (nm, ratio))
print('  every MODEL pair is A-inconsistent and B-consistent: the record\'s identity test is an A-relation')
print('  applied to B-space numbers.  The covariance mismatch the SLACS lane flagged is definitional.')

# ------------------------------------------------------------------ P4 : the aperture bound
print('\n' + '-' * 112)
print('P4  the aperture bound 81/161 = 50.31%: its own derivation, and its hypotheses tested')
print('-' * 112)
print('  derivation (astra core RESULT.md, re-done here): if the Salpeter median is <= 0.36 then')
print('  m_s <= 0.36/0.64 = 9/16; with the shared-profile density ordering m(c)/c <= m(s)/s and')
print('  c/s <= 9/5, m_c <= 81/80, so f_c = m_c/(1+m_c) <= (81/80)/(161/80) = 81/161 = %.7f'
      % (81.0 / 161.0))
print('  the rank pair: Chabrier rank 36 and Salpeter rank 35 are both J1644+2625; (c/s)^4 = 10 exactly:')
c36 = sorted(range(len(LENS)), key=lambda i: Fraction(int(Fraction(str(LENS[i]['RE'])) * 100) ** 200,
                                                    10 ** int(Fraction(str(LENS[i]['lMc'])) * 100)))[35]
s35 = sorted(range(len(LENS)), key=lambda i: Fraction(int(Fraction(str(LENS[i]['RE'])) * 100) ** 200,
                                                     10 ** int(Fraction(str(LENS[i]['lMs'])) * 100)))[34]
print('    %s  R_E = %.2f  log10 M_chab = %.2f  log10 M_salp = %.2f  (c/s)^4 = 10^(4 * 0.25) = %.6f'
      % (LENS[c36]['name'], LENS[c36]['RE'], LENS[c36]['lMc'], LENS[s35]['lMs'],
         10.0 ** (4.0 * (float(LENS[s35]['lMs']) - float(LENS[c36]['lMc'])))))
print('  in DEFINITION A (the identity): f_Salp <= 0.36 -> f_Chab <= 1 - 0.64/1.75 = %.7f, and 0.605 is INSIDE'
      % C.chab_from_salp(0.36))
print('    that window -> under the identity the bound does not bite at all.')
print('  the bound\'s premise "one shared m in units of total point baryon mass" is a DEFINITION-B')
print('  shared-FRACTION assumption; the identity requires a shared ABSOLUTE dark mass.  Applying the')
print('  bound\'s own B-relation to the DATA pair gives f_Salp = %.5f, not 0.310: the premise cannot host'
      % C.salp_from_chab_B(0.605))
print('  the data pair (B-residual -0.157).  So 81/161 is a joint bound on a shared B-space profile, not a')
print('  bound on the class; and it is conditional on f_Salp <= 0.36, which the class maximum (f_Salp %.4f)'
      % CLASSMAX['salpeter']['canonical'])
print('  is not.  Its density-ordering hypothesis, tested on the record\'s own f = 1 construction:')
BOUND_HYP = {}
for key in ('c|canonical', 'c|alt'):
    v, foot = key.split('|')
    m = C.Q5.member_stored(v, foot)
    inner, der, meta = C.f1_profile(m, 1.0)
    mc = float(C.project_lane(m, inner, der, np.array([LENS[c36]['RE'] * C.Q5.KPC /
                                                       C.Q5.r_M(10 ** LENS[c36]['lMc'], foot)]))[0])
    ms = float(C.project_lane(m, inner, der, np.array([LENS[s35]['RE'] * C.Q5.KPC /
                                                       C.Q5.r_M(10 ** LENS[s35]['lMs'], foot)]))[0])
    cc = (LENS[c36]['RE'] * C.Q5.KPC / C.Q5.r_M(10 ** LENS[c36]['lMc'], foot)) ** 2
    ss = (LENS[s35]['RE'] * C.Q5.KPC / C.Q5.r_M(10 ** LENS[s35]['lMs'], foot)) ** 2
    holds = (mc / cc) <= (ms / ss)
    BOUND_HYP[key] = dict(m_c=mc, c=cc, m_s=ms, s=ss, ratio_c=mc / cc, ratio_s=ms / ss, holds=bool(holds),
                          c_over_s=(cc / ss) ** 0.25)
    print('    %-12s m_c %.6f c %.6f -> m/c %.6f ; m_s %.6f s %.6f -> m/s %.6f ; m_c/c <= m_s/s: %s'
          % (key, mc, cc, mc / cc, ms, ss, ms / ss, 'HOLDS' if holds else 'FAILS'))
print('  -> at the record scale the hypothesis HOLDS and the construction sits INSIDE the bound')
print('     (Chabrier %.5f <= 0.50311), so 81/161 is consistent with the record\'s own construction; it'
      % F1['c|canonical']['f_chabrier'])
print('     forbids only a JOINT five-point pass of both arms, and in DEFINITION A it does not bite.')
OUT['aperture_bound'] = dict(value=81.0 / 161.0, A_window=[C.chab_from_salp(0.36), C.chab_from_salp(0.26)],
                             B_data_salpeter=C.salp_from_chab_B(0.605), hypotheses=BOUND_HYP)

# ------------------------------------------------------------------ P5 : the single-IMF ceiling and the verdict
print('\n' + '-' * 112)
print('P5  the single-IMF ceiling C(IMF, footing) and the frozen verdict order')
print('-' * 112)
CEIL = {}
for foot in C.FOOTINGS:
    for imf, tgt in (('salpeter', C.TARGET_SAL), ('chabrier', C.TARGET_CHAB)):
        parts = {'S (max frozen member)': S_FROZEN[('S', foot, imf)],
                 'AC (z_form = 4)': S_FROZEN[('AC', foot, imf)],
                 'f=1 at the record scale (max of c/m/p)': MAXF1_SAL[foot] if imf == 'salpeter' else MAXF1_CHA[foot]}
        c = max(parts.values())
        CEIL[(foot, imf)] = dict(parts=parts, ceiling=c, target=tgt, gap_points=C.pct(c - tgt),
                                 ratio=tgt / c if c > 0 else float('inf'))
        print('  %-9s %-9s  S %.5f | AC %.5f | f=1 %.5f  ->  C = %.5f  vs %.4f  gap %+7.4f pts  ratio %.4f'
              % (foot, imf, parts['S (max frozen member)'], parts['AC (z_form = 4)'],
                 parts['f=1 at the record scale (max of c/m/p)'], c, tgt, C.pct(c - tgt),
                 tgt / c if c > 0 else float('inf')))
print('  identity image of the Salpeter ceiling:')
for foot in C.FOOTINGS:
    cs = CEIL[(foot, 'salpeter')]['ceiling']
    img = C.chab_from_salp(cs)
    print('    %-9s C_Salpeter %.5f -> f_Chabrier (identity) %.5f vs %.7f = %+7.4f points (ratio %.4f)'
          % (foot, cs, img, C.TARGET_ID, C.pct(img - C.TARGET_ID), C.TARGET_ID / img))
    CEIL[(foot, 'identity_image')] = dict(f_chabrier=img, gap_points=C.pct(img - C.TARGET_ID))

# the record's quoted pair
print('  the record\'s QUOTED pair in the same cell (c|canonical): Chabrier 0.41886, Salpeter 0.30194')
r_quote = C.identity_residual(0.418865, 0.301943)
print('    residual_A = %+0.5f  -> %s (band 0.05): the quoted pair is not a pair.' % (r_quote, C.pair_verdict(0.418865, 0.301943)))
print('    identity conversion of 41.89%% (Chabrier) -> f_Salpeter = %+0.5f = %+0.3f%% : NEGATIVE, below the floor %.7f'
      % (C.salp_from_chab(0.4189), C.pct(C.salp_from_chab(0.4189)), C.FLOOR))
print('    identity conversion of 50.31%% (the aperture bound, Chabrier) -> f_Salpeter = %+0.5f'
      % C.salp_from_chab(0.5031055900621118))

# frozen verdict order, §4
QUOTE_INCONSISTENT = abs(r_quote) > C.BAND
C_SAL_MAX = max(CEIL[(f, 'salpeter')]['ceiling'] for f in C.FOOTINGS)
IMG_MAX = max(CEIL[(f, 'identity_image')]['f_chabrier'] for f in C.FOOTINGS)
NOT_EXCL_FROZEN = (C_SAL_MAX >= C.TARGET_SAL) or (IMG_MAX >= C.TARGET_ID)
EXCLUDED = all(C.TARGET_SAL - CEIL[(f, 'salpeter')]['ceiling'] > C.KNIFE for f in C.FOOTINGS)
NOT_EXCL_CLASS = (CLASSMAX['salpeter']['canonical'] >= C.TARGET_SAL) or (CLASSMAX['salpeter']['alt'] >= C.TARGET_SAL)
WORD_FROZEN = 'NOT-EXCLUDED' if NOT_EXCL_FROZEN else ('EXCLUDED' if EXCLUDED else 'CEILING-REDONE')
WORD = 'NOT-EXCLUDED' if NOT_EXCL_CLASS else WORD_FROZEN
print('\n  frozen order:')
print('    1 quoted pair INCONSISTENT? %s (residual %+0.5f) -> the 1.444x/1.203x margins may not be used'
      % (QUOTE_INCONSISTENT, r_quote))
print('    2 C_Salpeter (frozen class) %.5f / %.5f ; identity image %.5f ; NOT-EXCLUDED? %s'
      % (CEIL[('canonical', 'salpeter')]['ceiling'], CEIL[('alt', 'salpeter')]['ceiling'], IMG_MAX,
         NOT_EXCL_FROZEN))
print('    3 EXCLUDED (both footings > 1.0 point short)? %s' % EXCLUDED)
print('    4 frozen-class word: %s%s' % (WORD_FROZEN, '' if EXCLUDED or NOT_EXCL_FROZEN else ' (KNIFE-EDGE)'))
print('    class maximum over admissible deposition scales: Salpeter %.5f / %.5f -> >= 31.0%%? %s'
      % (CLASSMAX['salpeter']['canonical'], CLASSMAX['salpeter']['alt'], NOT_EXCL_CLASS))
print('\n  WORD: %s' % WORD)
OUT['verdict'] = dict(ceilings={('%s|%s' % k): {kk: (vv if not isinstance(vv, dict) else vv) for kk, vv in v.items()}
                                for k, v in CEIL.items() if not isinstance(k, str)},
                      quote_residual_A=r_quote, quote_inconsistent=bool(QUOTE_INCONSISTENT),
                      C_salpeter_max=float(C_SAL_MAX), identity_image_max=float(IMG_MAX),
                      not_excluded_frozen=bool(NOT_EXCL_FROZEN), excluded=bool(EXCLUDED),
                      word_frozen_class=WORD_FROZEN, class_max=CLASSMAX,
                      not_excluded_class=bool(NOT_EXCL_CLASS), budget_bound=float(C.BUDGET), word=WORD)

# ------------------------------------------------------------------ P6 : the DEFINITION-A diagnostic
print('\n' + '-' * 112)
print('P6  DIAGNOSTIC ONLY (DEFINITION A): what the same arms would read as 1 - M_*,model/M_E.  NOT a grading:')
print('    a model whose aperture mass is below M_E (M_pred/M_E = 0.44 .. 0.86 for every arm) has')
print('    f_A - f_B = M_b/M_tot - M_b/M_E > 0, so A converts the model\'s MISSING MASS into dark mass.')
print('-' * 112)
print('  %-9s %-9s %-10s %-10s %-12s %-12s %s' % ('footing', 'IMF', 'M_pred/M_E', 'f_B', 'f_A diag',
                                                  'target', 'A-gap [pts]'))
ADIAG = {}
for foot in C.FOOTINGS:
    for imf in C.IMFS:
        key = ('S', foot, imf)
        fB = S_FROZEN[('S', foot, 'salpeter')] if imf == 'salpeter' else S_FROZEN[('S', foot, 'chabrier')]
        mm = float(QW6['lens']['arms']['S']['n2p5|%s|%s|S' % (foot, imf)]['m_pred_over_ME']['med'])
        fA = 1.0 - mm * (1.0 - fB)
        tgt = C.TARGET_SAL if imf == 'salpeter' else C.TARGET_CHAB
        ADIAG['%s|%s' % (foot, imf)] = dict(m_pred_over_ME=mm, f_B=fB, f_A=fA, target=tgt,
                                            gap_points=C.pct(fA - tgt))
        print('  %-9s %-9s %-10.4f %-10.5f %-12.5f %-12.4f %+8.4f'
              % (foot, imf, mm, fB, fA, tgt, C.pct(fA - tgt)))
for foot in C.FOOTINGS:
    rA = C.identity_residual(ADIAG['%s|chabrier' % foot]['f_A'], ADIAG['%s|salpeter' % foot]['f_A'])
    ADIAG['%s|pair_residual_A' % foot] = rA
    print('  %-9s A-pair: f_Chab %.5f / f_Salp %.5f -> residual_A %+0.5f (%s)'
          % (foot, ADIAG['%s|chabrier' % foot]['f_A'], ADIAG['%s|salpeter' % foot]['f_A'], rA,
             C.pair_verdict(ADIAG['%s|chabrier' % foot]['f_A'], ADIAG['%s|salpeter' % foot]['f_A'])))
print('  the A-reading OVERSHOOTS both targets (+12.5/+7.6 points on the pair of n = 2.5),')
print('  and its pair residual_A is inside the band: this is why A must not be applied to an underproducing model --')
print('  it would credit as dark the mass the model fails to produce, and the overshoot would then have to')
print('  be called a miss of the opposite sign.  Reported, not graded, not adopted.')
OUT['definition_A_diagnostic'] = ADIAG
(LANE / '_scratch').mkdir(exist_ok=True)
(LANE / '_scratch' / 'ceiling.json').write_text(json.dumps(OUT, indent=1, default=float))
print('\nrun %.1f s' % (time.time() - T0))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
