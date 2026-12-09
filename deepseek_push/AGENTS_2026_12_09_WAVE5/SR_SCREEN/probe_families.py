#!/usr/bin/env python3
"""SR_SCREEN probe: random multi-start + Nelder-Mead on every template in the
grammar, against the frozen ALT1 anchors (reading G6, P4 = SCREEN; both footings
are scored, the search is on the canonical band set and every finalist is
re-scored on the alt footing).

This is a probe of the landscape, not the no-go.  The exhaustive statement is
enum3.py; the stochastic statements are gp3.py and pysr_screen.py.
"""
import json
import math
import os
import sys
import time
from multiprocessing import get_context

import numpy as np
from scipy.optimize import minimize

import screen_lib as S
from anchor_bands import anchor_bands

HERE = os.path.dirname(os.path.abspath(__file__))
NU, NG = 25, 5
A_CAN, U_CAN, G_CAN = S.make_grids('canonical', 1, NU, NG)
A_ALT, U_ALT, G_ALT = S.make_grids('alt', 1, NU, NG)
A_FINE, U_FINE, G_FINE = S.make_grids('canonical', 1, 81, 17)


def sample_params(t, rng, n):
    out = []
    for _ in range(n):
        q = []
        for k, (lo, hi) in zip(t['kinds'], t['bounds']):
            if k == 'P':
                q.append(math.exp(rng.uniform(math.log(lo), math.log(hi))))
            elif k in ('U', 'G'):
                q.append(rng.uniform(lo, hi))
            else:
                q.append(rng.uniform(lo, hi))
        out.append(tuple(q))
    return out


def eval_loss(ti, plist, U=U_CAN, G=G_CAN, bands=A_CAN):
    n_ok, sumv, smin, smax, ok = S.score_batch(S.eval_batch(ti, plist, U, G), bands)
    return S.loss_from(n_ok, sumv), n_ok, sumv, smin, smax


def search(ti, n_rand=20000, n_polish=24, seed=0, fine=False):
    t = S.TEMPLATES[ti]
    rng = np.random.default_rng(seed * 100003 + ti)
    plist = sample_params(t, rng, n_rand)
    best = []
    step = 2000
    for i in range(0, len(plist), step):
        val, n_ok, sumv, smin, smax = eval_loss(ti, plist[i:i + step])
        j = np.argsort(val)[:4]
        for k in j:
            best.append((float(val[k]), tuple(plist[i + k])))
    best.sort(key=lambda z: z[0])
    seeds = [p for _, p in best[:n_polish]]

    def f(q):
        v, n_ok, sumv, _, _ = eval_loss(ti, [tuple(q)])
        return float(v[0])

    polished = []
    for q0 in seeds:
        try:
            res = minimize(f, np.array(q0, float), method='Nelder-Mead',
                           bounds=t['bounds'], options=dict(maxiter=600, xatol=1e-6, fatol=1e-8))
            q = tuple(float(x) for x in res.x)
        except Exception:
            q = q0
        polished.append((f(q), q))
    polished.sort(key=lambda z: z[0])
    out = []
    for v, q in polished[:5]:
        n_ok, sumv, smin, smax, ok = S.score_batch(S.eval_batch(ti, [q], U_CAN, G_CAN), A_CAN)
        n_ok_f, sumv_f, smin_f, smax_f, ok_f = S.score_batch(S.eval_batch(ti, [q], U_FINE, G_FINE), A_FINE)
        n_ok_a, sumv_a, _, _, _ = S.score_batch(S.eval_batch(ti, [q], U_ALT, G_ALT), A_ALT)
        out.append(dict(template=t['name'], npar=t['npar'], expr=t['expr'],
                        params=[float(x) for x in q],
                        n_ok=int(n_ok[0]), sumv=float(sumv[0]),
                        n_ok_fine=int(n_ok_f[0]), sumv_fine=float(sumv_f[0]),
                        n_ok_alt=int(n_ok_a[0]), sumv_alt=float(sumv_a[0]),
                        per_band={a['name']: [round(float(smin[0, k]), 6), round(float(smax[0, k]), 6)]
                                  for k, a in enumerate(A_CAN)}))
    out.sort(key=lambda r: (-r['n_ok_fine'], r['sumv_fine']))
    return dict(ti=ti, name=t['name'], npar=t['npar'], best=out)


def main():
    quick = '--quick' in sys.argv
    n_rand = 3000 if quick else 20000
    nproc = min(8, os.cpu_count() or 4)
    t0 = time.time()
    idx = [i for i, t in enumerate(S.TEMPLATES) if t['npar'] <= 3]
    print(f"[probe] {len(idx)} templates with <=3 params, {n_rand} random starts each, nproc={nproc}", flush=True)
    with get_context('fork').Pool(nproc) as pool:
        res = pool.starmap(search, [(i, n_rand, 20 if not quick else 6, 7) for i in idx])
    rows = []
    for r in res:
        rows.extend(r['best'])
    rows.sort(key=lambda r: (-r['n_ok_fine'], r['sumv_fine'], r['npar']))
    json.dump(dict(nu=NU, ng=NG, nu_fine=81, ng_fine=17, n_random=n_rand,
                   rows=rows, wall_s=round(time.time() - t0, 1)),
              open(os.path.join(HERE, 'probe_families.json'), 'w'), indent=1)
    print(f"  wall {time.time()-t0:.1f}s   best rows:")
    print("  %-22s %3s %4s %9s %9s  %s" % ('template', 'np', 'ok', 'viol', 'okFine', 'params'))
    for r in rows[:40]:
        print("  %-22s %3d %4d %9.4g %9d  %s" % (r['template'], r['npar'], r['n_ok'],
                                                 r['sumv'], r['n_ok_fine'],
                                                 '[' + ', '.join('%.4g' % x for x in r['params']) + ']'))
    n5 = [r for r in rows if r['n_ok_fine'] == 5]
    print(f"  5/5 on the fine grid: {len(n5)} rows; <=3 params 5/5: "
          f"{len([r for r in n5 if r['npar'] <= 3])}")


if __name__ == '__main__':
    main()
