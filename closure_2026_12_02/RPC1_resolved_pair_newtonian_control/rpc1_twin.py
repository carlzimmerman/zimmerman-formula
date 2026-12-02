#!/usr/bin/env python3
"""RPC1 twin T1 (FROZEN_CRITERIA section 5): planted gamma = 1.2 must be detected,
gamma = 1.0 must PASS, on synthetic registered-MC catalogues (truth thermal and
truth flat) at N = 3,000 and 10,000, or at N given with --n (the DR4 primary N)."""
import argparse, json, os
import numpy as np
import rpc1_common as C

ap = argparse.ArgumentParser(); ap.add_argument('--n', type=int, nargs='*', default=[3000, 10000])
ap.add_argument('--out', default='rpc1_twin.json'); a = ap.parse_args()

th = C.model_population(seed=3, n=3_000_000, ecc='thermal')
fl = C.model_population(seed=4, n=3_000_000, ecc='flat')
vth, vfl = C.model_vt(th), C.model_vt(fl)
med_w, R_w = C.mixture_tables(vth, vfl)
res, ok_all = [], True
for N in a.n:
    for k, truth in enumerate(('thermal', 'flat')):
        s = C.model_population(seed=100 + 7 * N % 97 + k, n=max(400_000, 60 * N), ecc=truth, chunks=2)
        idx = np.random.default_rng(N + k).choice(len(s['pmx']), N, replace=False)
        s = {kk: v[idx] for kk, v in s.items()}
        for planted in (1.0, 1.2):
            v = C.model_vt(s, planted)
            gt, st, n, _ = C.gamma_hat(v, vth); gf, sf, _, _ = C.gamma_hat(v, vfl)
            lp = C.label_primary(gt, st, gf, sf, n, 0.0)
            m = C.gamma_mix_boot(v, med_w, R_w)
            ls = C.label(m['gamma'], m['sigma'], n, 0.0)
            if planted == 1.0:
                ok = (lp == 'PASS') and (ls in ('PASS',))
            else:
                ok = (lp != 'PASS') and (abs(m['gamma'] - 1.2) <= max(2 * m['sigma'], 0.02)) and (ls == 'FAIL HIGH')
            ok_all &= ok
            r = dict(N=N, truth=truth, planted=planted, gamma_th=gt, sigma_th=st, gamma_fl=gf, sigma_fl=sf,
                     primary=lp, gamma_mix=m['gamma'], sigma_mix=m['sigma'], w=m['w'], secondary=ls, ok=bool(ok))
            res.append(r)
            print(f"N={N:6d} truth={truth:7s} planted={planted:.1f} | th {gt:.4f}+-{st:.4f} fl {gf:.4f}+-{sf:.4f} "
                  f"-> {lp:9s} | mix {m['gamma']:.4f}+-{m['sigma']:.4f} (w={m['w']:.2f}) -> {ls:16s} {'OK' if ok else 'TWIN FAILS'}")
print('TWIN', 'PASSES' if ok_all else 'FAILS')
json.dump(dict(rows=res, twin_ok=bool(ok_all)), open(os.path.join(C.HERE, a.out), 'w'), indent=1)
