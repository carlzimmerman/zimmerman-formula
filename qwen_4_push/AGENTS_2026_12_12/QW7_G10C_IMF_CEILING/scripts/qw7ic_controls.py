#!/usr/bin/env python3
"""QW7_G10C_IMF_CEILING - controls K1-K6 and the record reproduction C7.

K1  reproduce QW6's committed medians (S arm n = 2.5, AC arm n = 4, z_form = 4), both footings, both IMFs.
K2  reproduce the former member 1.096 / 1.142 / 0.625 / 0.651 per cent (point baryon, stored member charge).
K3  re-run astra_63_push/core/test_core.py UNCHANGED and compare with its committed results.json.
K4  project the same f = 1 construction with the lane's own projector and compare with astra (12 medians).
K5  the aperture-bound arithmetic, 81/161, and its rank pair.
K6  the identity arithmetic and the floor.
C7  the record's f = 1 41.89% / aperture 50.31% printed WITH the IMF label each belongs to, plus the
    identity conversion.  (Reproduction is the control; usability is a finding, not a control failure.)

Run from the lane folder:  python3 scripts/qw7ic_controls.py > QW7IC_CONTROLS.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import math
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qw7ic_common as C

T0 = time.time()
LANE = C.LANE
REPO = C.REPO
ROWS = []


def row(name, measured, reference, thr, ok=None, note=''):
    ok = (abs(measured - reference) <= thr) if ok is None else bool(ok)
    ROWS.append(dict(check=name, measured=float(measured), reference=float(reference), threshold=float(thr),
                     word='PASS' if ok else 'FAIL', note=note))
    print('  %-56s measured %+18.10f  ref %+18.10f  thr %.1e  %s %s'
          % (name, measured, reference, thr, 'PASS' if ok else 'FAIL', note))
    return ok


C.banner('controls K1-K6, record reproduction C7',
         'QW6 arms imported read-only; astra core re-run unchanged; every number printed by this script')

# ------------------------------------------------------------------ C1 / K1 : QW6 committed medians
print('\n-- C1 / K1  QW6_SLACS_SERSIC_IMF committed medians (reference: its committed results JSON)')
import qw6ssi_common as K6

QW6 = json.loads((C.Q6DIR.parent / 'QW6_SLACS_SERSIC_IMF_results.json').read_text())
S6, SHA6 = K6.Q5.slacs_lenses()
X6 = {foot: float(K6.Q5.node('c', foot, 11.35)[0]['X']) for foot in K6.FOOTINGS}
prof25 = K6.make_profile('n2p5')
prof4 = K6.make_profile('n4')
K1 = {}
for foot in C.FOOTINGS:
    for imf in C.IMFS:
        key = 'n2p5|%s|%s|S' % (foot, imf)
        got = C.med([K6.lens_fdm(d, foot, imf, prof25, X6[foot])['f_DM'] for d in S6])
        ref = float(QW6['lens']['arms']['S'][key]['f']['med'])
        K1['S|%s|%s' % (foot, imf)] = row('K1 arm S n=2.5 %s %s' % (foot, imf), got, ref, 5e-5)
        key = '%s|%s|4|AC' % (foot, imf)
        got = C.med([K6.ac_fdm(d, foot, imf, prof4, X6[foot], 4.0)['f_DM'] for d in S6])
        ref = float(QW6['lens']['arms']['AC'][key]['f']['med'])
        K1['AC|z4|%s|%s' % (foot, imf)] = row('K1 arm AC n=4 z=4 %s %s' % (foot, imf), got, ref, 5e-5)
K1OK = all(K1.values())
FROZEN_SIX = [('S', 'n2p5|canonical|salpeter|S', '19.932% (can Salpeter)'),
              ('S', 'n2p5|alt|salpeter|S', '22.365% (alt Salpeter)'),
              ('AC', 'canonical|salpeter|4|AC', '25.033% (can Salpeter, AC z=4)'),
              ('AC', 'alt|salpeter|4|AC', '26.913% (alt Salpeter, AC z=4)'),
              ('S', 'n2p5|canonical|chabrier|S', '27.606% (can Chabrier)'),
              ('S', 'n2p5|alt|chabrier|S', '30.478% (alt Chabrier)')]
print('  K1 summary: %d/%d reproduced ; the six targets named in FROZEN_CRITERIA §4(a):'
      % (sum(K1.values()), len(K1)))
for arm, key, lab in FROZEN_SIX:
    print('    %-34s %.5f%%   committed %s' % (lab, C.pct(QW6['lens']['arms'][arm][key]['f']['med']), lab))

# ------------------------------------------------------------------ C2 / K2 : the former member
print('\n-- C2 / K2  the former member (QW5_MEMBER_VS_LENS, point baryon, stored member charge)')
MEMBER = {('canonical', 'chabrier'): 0.010964, ('canonical', 'salpeter'): 0.006249,
          ('alt', 'chabrier'): 0.011424, ('alt', 'salpeter'): 0.006512}
LENS, SHA = C.Q5.slacs_lenses()
K2 = {}
for foot in C.FOOTINGS:
    m = C.Q5.member_stored('c', foot)
    for imf in C.IMFS:
        R = C.radii(m, foot, imf, LENS)
        got = C.med(C.f_of_m([C.Q5.m2d_dim(m, float(r), ngl=128) for r in R]))
        K2['%s|%s' % (foot, imf)] = row('K2 member f_DM %s %s' % (foot, imf), got,
                                        MEMBER[(foot, imf)], 1e-6)
K2OK = all(K2.values())
print('  K2 summary: %d/4 reproduced ; 1.096%% (can Chabrier) and 1.142%% (alt Chabrier) are the two the task names'
      % sum(K2.values()))

# ------------------------------------------------------------------ C3 / K3 : astra re-run, unchanged
print('\n-- C3 / K3  astra_63_push/core/test_core.py re-run UNCHANGED vs its committed results.json')
committed = json.loads(C.ASTRA_RESULTS.read_text())
t0 = time.time()
proc = subprocess.run([sys.executable, str(C.ASTRA / 'test_core.py')], capture_output=True, text=True, cwd=str(REPO))
print('  subprocess: exit %d, %.1f s, stdout %d bytes, stderr %d lines'
      % (proc.returncode, time.time() - t0, len(proc.stdout), len(proc.stderr.splitlines())))
fresh = json.loads(proc.stdout)
worst = 0.0
nflag = 0
ncases = 0
for key, cell in committed['cells'].items():
    for i, case in enumerate(cell['cases']):
        fcase = fresh['cells'][key]['cases'][i]
        for imf in ('Chabrier', 'Salpeter'):
            worst = max(worst, abs(fcase['dark'][imf] - case['dark'][imf]))
        nflag += int(fcase['admissible'] != case['admissible'])
        ncases += 1
K3 = row('K3 astra worst |fresh - committed| over 30 cases x 2 IMFs', worst, 0.0, 5e-5,
         ok=(worst <= 5e-5 and nflag == 0), note='admissibility mismatches %d' % nflag)
print('  K3 cases compared: %d ; matched cell keys: %d ; matches list identical: %s'
      % (ncases, len(committed['cells']), fresh['matches'] == committed['matches']))
print('  K3 astra matches (fractions passing both targets in all six cells): %s' % (fresh['matches'],))

# ------------------------------------------------------------------ C4 / K4 : the lane's own projector
print('\n-- C4 / K4  the same f = 1 construction through the lane projector (qw5mvl_common.m2d_dim)')
K4 = {}
worst4 = 0.0
for key in C.Q5.KEYS:
    v, foot = key.split('|')
    m = C.Q5.member_stored(v, foot)
    inner, der, meta = C.f1_profile(m, 1.0)
    for imf in C.IMFS:
        R = C.radii(m, foot, imf, LENS)
        got = C.med(C.f_of_m(C.project_lane(m, inner, der, R)))
        ref = [c for c in committed['cells'][key]['cases'] if abs(c['fraction'] - 1.0) < 1e-12][0]['dark'][
            'Chabrier' if imf == 'chabrier' else 'Salpeter']
        worst4 = max(worst4, abs(got - ref))
        K4['%s|%s' % (key, imf)] = row('K4 f=1 %s %s' % (key, imf), got, ref, 1e-5)
K4OK = all(K4.values())
print('  K4 summary: %d/12 reproduced ; worst |own - astra| = %.3e (two independent projectors)'
      % (sum(K4.values()), worst4))

# ------------------------------------------------------------------ C5 / K5 : the aperture bound
print('\n-- C5 / K5  the aperture bound 81/161 and its rank pair')


def scaled(x):
    n = Fraction(str(x)) * 100
    if n.denominator != 1:
        raise ValueError('data precision changed')
    return n.numerator


def key_of(i, lm):
    s = LENS[i]
    return Fraction(scaled(s['RE']) ** 200, 10 ** scaled(s[lm]))


ranks = {}
for imf, lm in (('Chabrier', 'lMc'), ('Salpeter', 'lMs')):
    order = sorted(range(len(LENS)), key=lambda i: key_of(i, lm))
    ranks[imf] = (LENS[order[35]], LENS[order[34]])
c36, s35 = ranks['Chabrier'][0], ranks['Salpeter'][1]
ratio4 = 10.0 ** (4.0 * (float(s35['lMs']) - float(c36['lMc'])))
K5a = row('K5 81/161', 81.0 / 161.0, 0.5031055900621118, 1e-15)
K5b = row('K5 (c/s)^4 at the two medians', ratio4, 10.0, 1e-12,
          note='lens %s vs %s' % (c36['name'], s35['name']))
K5c = row('K5 |dlog10 M| *4 at the pair', 4.0 * abs(float(s35['lMs']) - float(c36['lMc'])),
          1.0, 1e-12, ok=(c36['name'] == s35['name']))
K5c = row('K5 same lens name', 1.0 if c36['name'] == s35['name'] else 0.0, 1.0, 0.0)
K5OK = K5a and K5b and K5c
print('  K5 the bound re-stated: if Salpeter <= 0.36 then m_s <= 9/16; c/s <= 9/5 gives m_c <= 81/80;')
print('     f_c = m/(1+m) <= (81/80)/(161/80) = 81/161 = %.7f  (10.2 points below 60.5%%)' % (81.0 / 161.0))

# ------------------------------------------------------------------ C6 / K6 : the identity
print('\n-- C6 / K6  the identity arithmetic')
K6a = row('K6 identity target', C.TARGET_ID, 0.6057142857142858, 1e-15)
K6b = row('K6 |data 0.605 - identity| (D2: gate 1e-3, the frozen text says 0.0007)',
          abs(C.TARGET_CHAB - C.TARGET_ID), 0.0, 1e-3)
K6c = row('K6 floor 1 - 1/1.75', C.FLOOR, 0.4285714285714286, 1e-15)
K6OK = K6a and K6b and K6c

# ------------------------------------------------------------------ C7 : the record's own numbers
print('\n-- C7  the record\'s f = 1 ceiling and aperture bound, WITH the IMF label each belongs to')
print('  astra core committed medians at f = 1 (its own Chabrier / Salpeter columns, six cells):')
f1c, f1s = [], []
for key, cell in committed['cells'].items():
    case = [c for c in cell['cases'] if abs(c['fraction'] - 1.0) < 1e-12][0]
    f1c.append(case['dark']['Chabrier'])
    f1s.append(case['dark']['Salpeter'])
    print('    %-12s  Chabrier %.5f   Salpeter %.5f   admissible %s' % (key, case['dark']['Chabrier'],
                                                                       case['dark']['Salpeter'], case['admissible']))
print('  -> the record\'s "41.89%%" is the Chabrier column of cell c|canonical; "42.27%%" is c|alt Chabrier.')
print('  -> the SAME scan\'s Salpeter column is 30.19%% (c|canonical) / 30.54%% (c|alt); max over cells %.5f.'
      % C.pct(max(f1s)))
print('  identity conversion of the quoted Chabrier ceiling:')
for lab, fc in (('41.89% (c|canonical)', 0.4189), ('42.27% (c|alt)', 0.4227), ('42.29% (m|alt)', 0.4229)):
    fs = C.salp_from_chab(fc)
    print('    f_Chabrier %-20s -> f_Salpeter by the identity = %+8.5f  (%s ; floor test %s)'
          % (lab, fs, 'NEGATIVE: below the identity floor, not a pair member' if fs < 0 else 'positive',
             C.floor_verdict(fc)))
print('  aperture bound 50.31%% = 81/161 is a CHABRIER-space bound derived under "Salpeter <= 0.36";')
print('    its identity image is f_Salpeter = %.5f.' % C.salp_from_chab(81.0 / 161.0))
print('  the same conversion done in DEFINITION B (shared physical dark mass) for the DATA pair:')
print('    f_Chabrier = 0.605 -> f_Salpeter = %.5f  (negative: the data pair lives in DEFINITION A)' %
      C.salp_from_chab_B(0.605))

# ------------------------------------------------------------------ summary
ok_all = K1OK and K2OK and K3 and K4OK and K5OK and K6OK
OUT = dict(lane='QW7_G10C_IMF_CEILING', script='qw7ic_controls.py',
           k1=K1, k2=K2, k3=dict(worst=worst, flag_mismatches=nflag, cases=ncases, ok=bool(K3),
                                 matches=fresh['matches'], exit=proc.returncode),
           k4=K4, k4_worst=worst4, k5=dict(a=K5a, b=K5b, c=K5c, ratio4=ratio4, lens=c36['name']),
           k6=dict(a=K6a, b=K6b, c=K6c),
           f1_committed=dict(chabrier={k: v for k, v in zip(committed['cells'], f1c)},
                             salpeter={k: v for k, v in zip(committed['cells'], f1s)}),
           all_ok=bool(ok_all), seconds=time.time() - T0, rows=ROWS)
(LANE / '_scratch').mkdir(exist_ok=True)
(LANE / '_scratch' / 'controls.json').write_text(json.dumps(OUT, indent=1, default=float))

npass = sum(1 for r in ROWS if r['word'] == 'PASS')
print('\nQW7IC CONTROLS: %d/%d checks PASS.' % (npass, len(ROWS)))
print('run %.1f s' % (time.time() - T0))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if npass == len(ROWS) else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
