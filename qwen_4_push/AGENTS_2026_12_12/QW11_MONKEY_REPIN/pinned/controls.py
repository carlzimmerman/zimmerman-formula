#!/usr/bin/env python3
"""controls -- the record must be reproduced (FROZEN_CRITERIA §8 C1-C9).

C1-C7 re-verified from data_v3.json; C8 the law genome (R = 1) scores sealed == law_alone
exactly and never clicks; C9 the engine's evaluation accounting is monotone.
Exits non-zero on any failure.  Adopts nothing; changes no gate word.
"""
import json, math, os, sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qwenlib_pinned as Q
import grading as G
import click_engine_v3 as E

tabs, meta = G.load()

print('C1 - footings identified by the record\'s EFE asymptote')
for f in Q.FOOTINGS:
    g = Q.gamma_v(Q.A0[f])[0]
    Q.check(abs(g - Q.GAMMA_FROZEN[f]) <= 1e-9, f'C1 gamma_v ({f})', f'{g:.9f} vs {Q.GAMMA_FROZEN[f]:.9f}')
    Q.check(abs(Q.gamma_v(Q.A0_STALE[f])[0] - Q.GAMMA_FROZEN[f]) > 1e-5, f'C1 stale pair excluded ({f})')

print('C2 - yN ratio on identical-feature rows')
d = json.load(open(os.path.join(HERE, '..', '..', '..', 'QW_MONKEY_LAB', 'click', 'data_mmr1.json')))
rc, ra = d['canonical'], d['alt']
rat = np.array([b['yN'] / a['yN'] for a, b in zip(rc, ra)
                if a['Mb_tot'] == b['Mb_tot'] and a['Sigma_b'] == b['Sigma_b'] and a['V_b'] == b['V_b']])
Q.check(len(rat) == 255 and abs(rat.mean() - Q.A0_CAN / Q.A0_ALT) <= 1e-6, 'C2 yN ratio == a0 ratio',
        f'{rat.mean():.9f} vs {Q.A0_CAN/Q.A0_ALT:.9f} (n={len(rat)})')
Q.check(abs(rat.mean() - Q.A0_STALE['canonical'] / Q.A0_STALE['alt']) > 1e-3, 'C2 stale ratio excluded')

print('C3 - implied a0_can from R*yN*a0*nu_B(yN) cross-footing')
imp = np.array([Q.A0_ALT * (c['R'] * c['yN'] * float(Q.nu_B(c['yN']))) /
                (b['R'] * b['yN'] * float(Q.nu_B(b['yN']))) for b, c in zip(rc, ra)])
Q.check(abs(np.median(imp) / Q.A0_CAN - 1) <= 1e-6, 'C3 implied a0_can median', f'{np.median(imp):.9g}')

print('C4-C6 - stale G13a, HUD mean, SPARC law-alone (from data_v3.json)')
for f, exp in (('canonical', -0.0241), ('alt', -0.0629)):
    m = float(np.mean([math.log10(r['R']) for r in d[f] if r['set'] == 'G13a']))
    Q.check(abs(m - exp) <= 1e-3, f'C4 stale G13a mean ({f})', f'{m:+.4f}')
for f, exp in (('canonical', -0.3917381), ('alt', -0.4297343)):
    m = float(np.mean(tabs[f].y[tabs[f].fam == 'HUD-G10c']))
    Q.check(abs(m - exp) <= 1e-6, f'C5 HUD mean ({f})', f'{m:+.7f}')
for f, exp in (('canonical', 1.428164), ('alt', 1.516738)):
    lw = G.law_alone(tabs[f], {'SPARC': G.fmask(tabs[f], 'SPARC')})
    Q.check(abs(lw - exp) <= 1e-5, f'C6 SPARC law-alone chi2/n ({f})', f'{lw:.6f}')

print('C7 - form B inside the G2 band, band chi2')
for f, exp in (('canonical', 1.360531), ('alt', 1.045217)):
    lo, top = Q.GAMMA_BAND[f]; g = Q.GAMMA_FROZEN[f]
    chi = float(Q.band_chi(math.log10((g / lo) ** 2), f))
    Q.check(lo <= g <= top and abs(chi - exp) <= 1e-5, f'C7 form B in band ({f})', f'{g:.6f} chi2 {chi:.6f}')

print('C8 - the law genome (R = 1): sealed == law_alone exactly, and no click')
class A: pass
ar = A(); ar.seed = 20261215; ar.pop = 200
st = E.new_state(ar, tabs, meta)
for tg, fams in E.TARGET_DEFS.items():
    for f in Q.FOOTINGS:
        split = np.array(st['split'][f]); perm = np.array(st['shuffle'][f])
        pred = np.zeros(len(tabs[f].y))
        s = G.sealed_rule(tabs[f], f, fams, pred, split, perm, pred)
        ok = (not np.isfinite(s['sealed'])) or abs(s['sealed'] - s['law_alone']) <= 1e-12
        Q.check(ok, f'C8 sealed==law_alone ({tg}|{f})', f"{s['sealed']:.9f}")
        Q.check(not s['pass_'], f'C8 law never passes A ({tg}|{f})')
        dt = G.datum_tests(tabs[f], f, fams, pred)
        if 'G2' in dt:
            Q.check(dt['G2']['passed'], f'C8 law inside the G2 band ({f})', f"chi2 {dt['G2']['band_chi']:.6f}")
        if 'G13a' in dt:
            Q.check(not dt['G13a']['passed'], f'C8 law fails the G13a level ({f})', f"z {dt['G13a']['z']:+.3f}")

print('C9 - evaluation accounting monotone (3 generations on one key)')
rng = __import__('random').Random(7)
pop = [E.rand_tree(rng, 2) for _ in range(5)]
data = E.subset(tabs, 'canonical', 'G10c', 'search', st)
class B: pass
br = B(); br.pop = 5
ev0 = st['evals']
for _ in range(3):
    pop, best = E.evolve(rng, pop, data, br, st)
Q.check(st['evals'] == ev0 + 15, 'C9 evals +15 for 3 x pop 5', f"{st['evals'] - ev0}")

print('\nC8 note: the law\'s G2 pass is the band edge by construction (R = 1 <=> gamma = floor);')
print('the law fails G13a by the record\'s own Z (8.5-9.0), which is what a click must fix.')
Q.finish('controls')
