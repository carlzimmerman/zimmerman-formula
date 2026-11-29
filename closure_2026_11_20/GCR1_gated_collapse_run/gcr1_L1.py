#!/usr/bin/env python3
"""GCR1 AMENDMENT A3 (post hoc, reported only): the L1 bracket computed directly at the seed mass M_b,obs / 0.091.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
Run: OMP_NUM_THREADS=1 nice -n 15 python3 gcr1_L1.py -> runs_L1/*.json, gcr1_L1.out, gcr1_L1.json
"""
import json
import math
import time

import numpy as np

import gcr1_lib as L

T0 = time.time()
log = L.Log(L.HERE / 'gcr1_L1.out')
log(f'GCR1 A3: L1 computed directly at the seed mass M_b,obs / 0.091. {L.NOTE}')
OUT = L.HERE / 'runs_L1'
OUT.mkdir(exist_ok=True)
FB = 0.091
res = {'note': L.NOTE, 'rows': {}}
for f in ('canonical', 'alt'):
    for zi in L.ZIS:
        for lM in L.MASSES:
            Mo = 10 ** lM
            Ms = Mo / FB
            s = (Ms / 1e11) ** (1 / 3)
            cos = L.Cosmo(f)
            o = L.collapse(cos, Ms, zi, f_th=f, Xmin=180.0 * s, Xmax=8000.0 * s, mode='self', diag=False, log=lambda x: None)
            rMo = L.r_M(Mo, f)
            Y = {k: float(np.interp(math.log(k * rMo), np.log(o['profile_r']), o['profile_Mcold'])) / Mo for k in (10, 30, 60)}
            key = f'{f}|{zi:g}|{lM}'
            res['rows'][key] = dict(log_seed=math.log10(Ms), Y=Y, steps=o['steps'], wall_s=o['wall_s'],
                                    ejected_cold_over_Mobs=o['ejected_turned_cold_over_Mb'] * Ms / Mo)
            (OUT / f'{f}_z{zi:g}_Mobs{lM:g}.json').write_text(json.dumps(dict(profile_r=o['profile_r'],
                                                                              profile_Mcold=o['profile_Mcold'], Y=Y), default=float))
            log(f'{key}: seed log {math.log10(Ms):.3f}; Y10 {Y[10]:.2f}, Y30 {Y[30]:.2f}, Y60 {Y[60]:.2f} '
                f'(ejected {res["rows"][key]["ejected_cold_over_Mobs"]:.2e} M_b,obs; {o["steps"]} steps, {o["wall_s"]:.1f} s)')
res['runtime_s'] = time.time() - T0
log(f'runtime {res["runtime_s"]:.1f} s')
(L.HERE / 'gcr1_L1.json').write_text(json.dumps(res, indent=1, default=float))
