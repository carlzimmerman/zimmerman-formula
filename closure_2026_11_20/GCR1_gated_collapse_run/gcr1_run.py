#!/usr/bin/env python3
"""GCR1 graded runs: the gated collapse at mu_B1b, both footings, log M_b 9.5-11, z_i 10 / 30 (FROZEN_CRITERIA section 2,
AMENDMENT A1). One run serves every threshold xi (the gate does not enter the dust-branch dynamics; KA6 checks it).
Also MUTATE M4 (self-gravity off). Writes runs/<name>.json (summaries only) and gcr1_run.out.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
Run: OMP_NUM_THREADS=1 nice -n 15 python3 gcr1_run.py
"""
import json
import time

import gcr1_lib as L

T0 = time.time()
log = L.Log(L.HERE / 'gcr1_run.out')
log(f'GCR1 graded runs. {L.NOTE}')
RUNS = L.HERE / 'runs'
L.C_POL = json.load(open(L.HERE / 'gcr1_ka.json'))['KA5']['c_pol']       # AMENDMENT A2 item 4
log(f'fold-layer constant c_pol = {L.C_POL:.5f} (KA5)')
RUNS.mkdir(exist_ok=True)
jobs = []
for f in ('canonical', 'alt'):
    for zi in L.ZIS:
        for lM in L.MASSES:
            jobs.append((f, zi, lM, 'self'))
jobs.append(('canonical', 10.0, 10.5, 'test'))        # MUTATE M4: self-gravity off
for f, zi, lM, mode in jobs:
    name = f'{f}_z{zi:g}_M{lM:g}' + ('_M4test' if mode == 'test' else '')
    cos = L.Cosmo(f)
    Mb = 10 ** lM
    s = (Mb / 1e11) ** (1 / 3)
    log(f'run {name}: Omega_m {cos.Om:.4f}, f_d {cos.fd:.4f}, X {180 * s:.1f}-{8000 * s:.0f} kpc, r_M {L.r_M(Mb, f):.2f} kpc')
    o = L.collapse(cos, Mb, zi, f_th=f, Xmin=180.0 * s, Xmax=8000.0 * s, mode=mode, diag=True, log=log)
    o.update(name=name, footing=f, logMb=lM, r_M=L.r_M(Mb, f), note=L.NOTE)
    (RUNS / f'{name}.json').write_text(json.dumps(o, default=float))
    log(f'   done {name}: {o["steps"]} steps, {o["wall_s"]:.1f} s; ejected turned cold {o["ejected_turned_cold_over_Mb"]:.2e} M_b')
log(f'all runs done; runtime {time.time() - T0:.1f} s')
