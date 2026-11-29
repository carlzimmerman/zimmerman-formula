#!/usr/bin/env python3
"""QSG3 MUTATE (FROZEN_CRITERIA.md section 8), separate outputs.
M1: isotropic velocity dispersion sigma_v = 0.1 v_c(r_b) planted in V-naive, profile U, spherical: the naive K4 word on
    those rows must flip SURVIVES -> FAILS.
M2: V-action with the cap removed (U(y) -> y) and mu_K -> 0 (no dust pressure), profile U, spherical: the action's K4
    word must flip FAILS -> SURVIVES.

    nice -n 15 env OMP_NUM_THREADS=1 python3 qsg3_mutate.py -> qsg3_mutate.out / qsg3_mutate.json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import json, math, time
from pathlib import Path
import numpy as np
from scipy.special import erf
import qsg3_lib as L

HERE = Path(__file__).resolve().parent
T0 = time.time()
OUT = []
MBS = (1e5, 1e6, 1e7, 1e8, 1e9); ZCS = (10.0, 15.0, 20.0, 30.0); SS = (1.0, 0.1, 0.03)


def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)


def maxwell_cdf(x):
    return erf(x / math.sqrt(2)) - math.sqrt(2 / math.pi) * x * np.exp(-x * x / 2)


P('QSG3 MUTATE. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
RES = {}
for f in L.FOOTINGS:
    cos = L.Cosmo.from_fit(f)
    base, m1, m2 = [], [], []
    r1 = []
    for Mb in MBS:
        for zc in ZCS:
            for s in SS:
                S = L.System(cos, Mb, zc, s, 'U')
                fo = S.focus()
                Mharm = S.naive_mass(1e-3, fo)[1]
                naive = lambda R, S=S, fo=fo: S.naive_mass(R, fo)[0]
                b_sv = L.hole_test(naive, 1, Mmax=Mharm)[0]
                sig = 0.1 * S.vc
                hf = abs(fo['h'])                                   # position spread per unit initial velocity at t_f
                disp = lambda R, Mharm=Mharm, sig=sig, hf=hf: Mharm * maxwell_cdf(np.atleast_1d(R) / (sig * hf))
                m1_sv, _, m1_rat = L.hole_test(disp, 1, Mmax=Mharm)
                # M2: cap removed and mu_K -> 0: the ceiling is gone, the action delivers the naive focus
                m2_sv = L.hole_test(naive, 1, Mmax=Mharm)[0]
                # the frozen action word for the same row (ceiling at mu_K 0.1, the smallest bracket)
                act = lambda R, S=S, naive=naive: np.minimum(np.minimum(S.ceiling(R, f, 0.1)[0], S.ceiling(R, f, 0.1)[3]), naive(R))
                a_sv = L.hole_test(act, 1, Mmax=Mharm)[0]
                base.append(b_sv); m1.append(m1_sv); m2.append(m2_sv)
                r1.append({'Mb': Mb, 'zc': zc, 's': s, 'naive_word': 'SURVIVES' if b_sv else 'FAILS',
                           'M1_word': 'SURVIVES' if m1_sv else 'FAILS', 'M1_best_ratio': m1_rat,
                           'action_word': 'SURVIVES' if a_sv else 'FAILS', 'M2_word': 'SURVIVES' if m2_sv else 'FAILS',
                           'sigma_v': sig, 'focus_size_kpc': sig * hf, 'M_harm': Mharm})
    nb = sum(base); n1 = sum(m1); n2 = sum(m2); na = sum(r['action_word'] == 'SURVIVES' for r in r1)
    flips1 = sum(1 for r in r1 if r['naive_word'] == 'SURVIVES' and r['M1_word'] == 'FAILS')
    flips2 = sum(1 for r in r1 if r['action_word'] == 'FAILS' and r['M2_word'] == 'SURVIVES')
    RES[f] = {'rows': r1, 'naive_survive_rows': nb, 'M1_survive_rows': n1, 'M1_flips': flips1,
              'action_survive_rows': na, 'M2_survive_rows': n2, 'M2_flips': flips2,
              'M1_bites': nb > 0 and n1 == 0, 'M2_bites': na == 0 and n2 > 0}
    P(f'{f}: M1 dispersion: V-naive U rows reading SURVIVES {nb} of {len(r1)} -> {n1} with sigma_v = 0.1 v_c '
      f'({flips1} flips; best delivered/M at R_S {max(r["M1_best_ratio"] for r in r1):.1e}): bites {RES[f]["M1_bites"]}. '
      f'M2 cap off, mu_K 0: V-action U rows SURVIVES {na} -> {n2} ({flips2} flips): bites {RES[f]["M2_bites"]}. '
      f'Focus size with dispersion {min(r["focus_size_kpc"] for r in r1) * 1e3:.3g}-{max(r["focus_size_kpc"] for r in r1) * 1e3:.3g} pc.')
RES['wall_s'] = time.time() - T0
P(f'Wall time {RES["wall_s"]:.1f} s. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
json.dump(RES, open(HERE / 'qsg3_mutate.json', 'w'), indent=1, default=float)
(HERE / 'qsg3_mutate.out').write_text('\n'.join(OUT) + '\n')
