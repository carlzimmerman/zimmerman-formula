#!/usr/bin/env python3
"""SR_SCREEN -- the pinned-boxiness band-pass audit, m = 8 .. 24.

    S(T) = [1 - exp(-|(log10 T - U0 + 25)/w|^m)] / [1 + 10^(m (U2 - U))]

Three constants (U0, w, U2) are optimised; the boxiness m is PINNED to each value
in the scan.  The point of the scan:
  * m <= 14  : every point fails the anchors (the wide-binary band is too wide
               to be flat while the Pal-4 window is screen),
  * m = 15,16: 5/5 and the narrowest transition is 0.225 / 0.211 dex (passes the
               0.2 bar),
  * m >= 17  : 5/5 anchors but the low-tide transition is < 0.2 dex (theatre).

So the 5/5 object needs FOUR parameters: three continuous ones and the pinned m,
and the feasible window in m is two integers wide.  m is therefore fitted in all
but name; the lane's audit counts it.
"""
import json
import os
import time
from multiprocessing import get_context

import numpy as np
from scipy.optimize import minimize

import expr_eval as E
import screen_lib as S

HERE = os.path.dirname(os.path.abspath(__file__))
MS = [8, 10, 11, 12, 13, 14, 14.3, 14.6, 15, 15.3, 15.6, 16, 16.3, 16.6, 16.9, 17, 18, 20, 22, 24]
U0_LO, U0_HI = -8.0, 3.0
W_LO, W_HI = 0.5, 6.0
U2_LO, U2_HI = -8.0, -1.0


def fun(m):
    def f(u, g, p):
        U = np.asarray(u, float) + 25.0 + 0.0 * np.asarray(g, float)
        dip = 1.0 - np.exp(-np.power(np.abs((U - p[0]) / p[1]), m))
        kill = 1.0 / (1.0 + np.power(10.0, np.clip(m * (p[2] - U), -300, 300)))
        return dip * kill
    return f


def worker(m):
    f = fun(m)
    rng = np.random.default_rng(int(1000 + 10 * m))

    def obj(p):
        return E.band_loss(lambda u, g: f(u, g, p), nu=41, ng=9)
    best = (1e9, None)
    for s in range(30):
        if s == 0:
            p0 = np.array([0.33, 2.79, -3.90])          # known feasible region
        elif s == 1:
            p0 = np.array([0.28, 2.77, -3.83])
        else:
            p0 = np.array([rng.uniform(U0_LO, U0_HI), math_exp(rng, W_LO, W_HI),
                           rng.uniform(U2_LO, U2_HI)])
        res = minimize(obj, p0, method='Nelder-Mead',
                       bounds=[(U0_LO, U0_HI), (W_LO, W_HI), (U2_LO, U2_HI)],
                       options=dict(maxiter=600, xatol=1e-9, fatol=1e-11))
        if res.fun < best[0]:
            best = (float(res.fun), res.x)
    fbest = lambda u, g: f(u, g, best[1])
    ex = E.exact(fbest, nu=601, ng=61)
    wh = S.width_normal(fbest, u_lo=-33.0, u_hi=-11.86, g_lo=-11.48, g_hi=-9.72, step=0.004)
    wg = S.width_normal(fbest, u_lo=-38.0, u_hi=-5.0, g_lo=-14.0, g_hi=-7.0, step=0.008)
    return dict(m=m, npar_fitted=3, boxiness_pinned=m, obj=best[0],
                params=[float(x) for x in best[1]],
                canonical=ex['canonical'], alt=ex['alt'], in_unit=ex['in_unit'],
                width_hull=wh['width_dex'], width_global=wg['width_dex'],
                width_where=wh['where'],
                meets_anchors=bool(ex['canonical']['n_ok'] == 5 and ex['alt']['n_ok'] == 5),
                meets_width=bool(wh['width_dex'] is not None and wh['width_dex'] >= 0.2),
                acceptable=bool(ex['canonical']['n_ok'] == 5 and ex['alt']['n_ok'] == 5
                                and wh['width_dex'] is not None and wh['width_dex'] >= 0.2))


def math_exp(rng, lo, hi):
    import math
    return math.exp(rng.uniform(math.log(lo), math.log(hi)))


def main():
    t0 = time.time()
    with get_context('fork').Pool(8) as pool:
        rows = pool.map(worker, MS)
    rows.sort(key=lambda r: r['m'])
    out = dict(family='(1-exp(-|(U-U0)/w|^m))/(1+10^(m(U2-U)))', ms=MS, rows=rows,
               n_fitted=3, boxiness_note='m pinned per row; feasible window is the set of m rows with '
                                         'meets_anchors and meets_width',
               wall_s=round(time.time() - t0, 1))
    json.dump(out, open(os.path.join(HERE, 'probe_template_m.json'), 'w'), indent=1)
    print("  m   fitted  anchors  width  acceptable   U0        w       U2")
    for r in rows:
        print("  %4.1f   3       %s   %6s   %-5s   %8.4f %7.4f %8.4f" % (
            r['m'], '5/5' if r['meets_anchors'] else '%d/5' % r['canonical']['n_ok'],
            ('%.4f' % r['width_hull']) if r['width_hull'] is not None else 'None',
            'YES' if r['acceptable'] else 'no',
            r['params'][0], r['params'][1], r['params'][2]))
    print(f"  wall {time.time()-t0:.1f}s")


if __name__ == '__main__':
    main()
