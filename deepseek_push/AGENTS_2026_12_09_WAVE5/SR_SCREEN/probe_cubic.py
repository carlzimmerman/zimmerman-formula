#!/usr/bin/env python3
"""SR_SCREEN focused probe: polynomial-field screens of degree 2 and 3.

The alternation Newton/law/Newton/law needs a level set that crosses u at least
three times.  A cubic field P(U) = A U + B U^3 + C has three crossings for a
range of C, so it is the cheapest nested composition that can in principle do
it.  This script optimises the two cubic families hard (many starts + NM +
fine grids) and reports the best achievable margins.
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

HERE = os.path.dirname(os.path.abspath(__file__))
A_CAN, U_CAN, G_CAN = S.make_grids('canonical', 1, 41, 7)
A_FIN, U_FIN, G_FIN = S.make_grids('canonical', 1, 121, 25)
A_ALT, U_ALT, G_ALT = S.make_grids('alt', 1, 41, 7)
A_ALF, U_ALF, G_ALF = S.make_grids('alt', 1, 121, 25)


def cub1(U, G, p):
    return S.sig(p[0] * U + p[1] * U ** 3 + p[2])


def cub2(U, G, p):
    return S.sig(p[0] * U + p[1] * U ** 3 + p[2] * G)


def cub2b(U, G, p):
    return S.sig(p[0] * U + p[1] * U ** 3 + p[2] * G + p[3])


FAMILIES = {
    'cubic_T': (cub1, ['A', 'B', 'C'], [(-80, 80), (-80, 80), (-80, 80)]),
    'cubic_TG': (cub2, ['A', 'B', 'C'], [(-80, 80), (-80, 80), (-80, 80)]),
}


def score(f, p, U, G, bands, grid):
    Sarr = f(U, G, [np.asarray([q], float).reshape(1, 1, 1, 1) for q in p])
    n_ok, sumv, smin, smax, ok = S.score_batch(Sarr, bands)
    return int(n_ok[0]), float(sumv[0]), smin[0], smax[0], bool(ok[0])


def margins(f, p):
    """Worst signed slack over all five bands (positive = pass), fine grid, both footings."""
    out = {}
    for tag, U, G, bands in (('can', U_FIN, G_FIN, A_FIN), ('alt', U_ALF, G_ALF, A_ALF)):
        n_ok, sumv, smin, smax, ok = score(f, p, U, G, bands, None)
        slacks = []
        for k, a in enumerate(bands):
            if a['state'] == 1:
                slacks.append(float(smin[k] - 0.98))
            else:
                slacks.append(float(0.02 - smax[k]))
        out[tag] = dict(n_ok=n_ok, sumv=sumv, slack=slacks,
                        bands={a['name']: [round(float(smin[k]), 6), round(float(smax[k]), 6)]
                               for k, a in enumerate(bands)})
    return out


def obj(f, p, fine=False):
    U, G, bands = (U_FIN, G_FIN, A_FIN) if fine else (U_CAN, G_CAN, A_CAN)
    n_ok, sumv, smin, smax, ok = score(f, p, U, G, bands, None)
    # minimax: worst band violation dominates, count second
    return (5 - n_ok) * 10.0 + sumv


def worker(args):
    name, seed, n_rand = args
    f, pn, bounds = FAMILIES[name]
    rng = np.random.default_rng(seed * 7919 + 11)
    lo = np.array([b[0] for b in bounds], float)
    hi = np.array([b[1] for b in bounds], float)
    P = rng.uniform(lo, hi, size=(n_rand, len(pn)))
    vals = np.array([obj(f, q) for q in P])
    order = np.argsort(vals)[:60]
    best = []
    for i in order:
        q0 = P[i]
        res = minimize(lambda q: obj(f, q), q0, method='Nelder-Mead', bounds=bounds,
                       options=dict(maxiter=1200, xatol=1e-8, fatol=1e-10))
        q = res.x
        best.append((obj(f, q, fine=True), [float(x) for x in q]))
        # local restart with a kick
        for kick in (0.02, 0.2):
            q1 = q * (1 + kick * rng.standard_normal(len(q)))
            q1 = np.clip(q1, lo, hi)
            res2 = minimize(lambda z: obj(f, z), q1, method='Nelder-Mead', bounds=bounds,
                            options=dict(maxiter=800, xatol=1e-8, fatol=1e-10))
            best.append((obj(f, res2.x, fine=True), [float(x) for x in res2.x]))
    best.sort(key=lambda z: z[0])
    return dict(name=name, seed=seed, best=best[:6], n_rand=n_rand)


def main():
    t0 = time.time()
    jobs = [(n, s, 4000) for n in FAMILIES for s in range(8)]
    with get_context('fork').Pool(8) as pool:
        res = pool.map(worker, jobs)
    allb = []
    for r in res:
        for v, p in r['best']:
            allb.append((v, r['name'], p))
    allb.sort(key=lambda z: z[0])
    print(f"[cubic probe] {len(jobs)*4000} random starts, {time.time()-t0:.1f}s")
    print("  %-10s %9s  %s" % ('family', 'obj', 'params'))
    seen = set()
    rows = []
    for v, name, p in allb:
        key = (name, tuple(round(x, 4) for x in p))
        if key in seen:
            continue
        seen.add(key)
        f = FAMILIES[name][0]
        m = margins(f, p)
        rows.append(dict(family=name, params=p, obj_fine=float(v), canonical=m['can'], alt=m['alt']))
        print("  %-10s %9.5f  %s" % (name, v, ['%.4f' % x for x in p]))
        print("       can %d/5 viol %.3g slack %s" % (m['can']['n_ok'], m['can']['sumv'],
                                                      ['%.4f' % x for x in m['can']['slack']]))
        if len(rows) >= 25:
            break
    json.dump(dict(families=list(FAMILIES), n_starts=len(jobs) * 4000,
                   rows=rows, wall_s=round(time.time() - t0, 1)),
              open(os.path.join(HERE, 'probe_cubic.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
