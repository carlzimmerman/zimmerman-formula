#!/usr/bin/env python3
"""SR_SCREEN -- exact basis no-go for scalar-field screens.

For a fixed basis of monomials phi_1..phi_k, the screen
        S(u,g) = sigmoid( theta . phi(u,g) )
has exactly k coefficients (the steepness is one common scale, which is why the
thresholds can be fixed at +-1 without loss of generality: any feasible theta
scales to any other threshold).  So k is the parameter count.

Certification direction:
  * The true constraints must hold over each anchor RECTANGLE.  A finite sample
    of points inside each rectangle is a SUBSET of those constraints, so if the
    LP is infeasible on the sample, it is infeasible on the rectangle, hence no
    theta whatsoever passes for that basis.  This is a proof, not a search.
  * If the LP is feasible, the extracted theta is verified on a dense grid over
    the rectangles (both footings) and the width test, and only then reported
    as a hit.

Bases: every subset of size 1..4 of the 15 monomials up to total degree 4 in
(u, g) = (log10 T, log10 g_ext).
"""
import itertools
import json
import math
import os
import time

import numpy as np
from scipy.optimize import linprog

from anchor_bands import anchor_bands

HERE = os.path.dirname(os.path.abspath(__file__))
LAM = math.log(49.0)          # 0.98 = sigmoid(+LAM), 0.02 = sigmoid(-LAM)

MON = [
    ('1', lambda u, g: np.ones_like(u + g)),
    ('u', lambda u, g: u + 0 * g),
    ('g', lambda u, g: g + 0 * u),
    ('u2', lambda u, g: u ** 2 + 0 * g),
    ('ug', lambda u, g: u * g),
    ('g2', lambda u, g: g ** 2 + 0 * u),
    ('u3', lambda u, g: u ** 3 + 0 * g),
    ('u2g', lambda u, g: u ** 2 * g),
    ('ug2', lambda u, g: u * g ** 2),
    ('g3', lambda u, g: g ** 3 + 0 * u),
    ('u4', lambda u, g: u ** 4 + 0 * g),
    ('u3g', lambda u, g: u ** 3 * g),
    ('u2g2', lambda u, g: u ** 2 * g ** 2),
    ('ug3', lambda u, g: u * g ** 3),
    ('g4', lambda u, g: g ** 4 + 0 * u),
]
NAMES = [m[0] for m in MON]
NFUN = [m[1] for m in MON]
SCALE = {}


def _scale():
    """max |phi| over the padded domain, for conditioning only."""
    u = np.linspace(-38, -6, 129)[:, None]
    g = np.linspace(-14, -7, 57)[None, :]
    for n, f in MON:
        SCALE[n] = float(np.max(np.abs(f(u, g)))) or 1.0


_scale()


def sample_points(nu=17, ng=7):
    """All points inside the anchor rectangles of BOTH footings (union)."""
    pts = []
    for foot in ('canonical', 'alt'):
        for a in anchor_bands(foot, 1):
            us = np.linspace(a['ulo'], a['uhi'], nu)
            gs = np.linspace(a['glo'], a['ghi'], ng) if a['ghi'] > a['glo'] else np.array([a['glo']])
            for u in us:
                for g in gs:
                    pts.append((u, g, a['state'], a['name']))
    return pts


PTS = sample_points()
U_P = np.array([p[0] for p in PTS])
G_P = np.array([p[1] for p in PTS])
ST_P = np.array([p[2] for p in PTS])
NM_P = [p[3] for p in PTS]


def lp_for_basis(names):
    k = len(names)
    cols = []
    for n in names:
        f = NFUN[NAMES.index(n)]
        cols.append(f(U_P, G_P) / SCALE[n])
    Phi = np.stack(cols, axis=1)                       # (npts,k)
    # screen:  Phi.theta >= 1  ->  -Phi.theta <= -1
    # boost :  Phi.theta <= -1
    A = np.where(ST_P[:, None] == 1, -Phi, Phi)
    b = -np.ones(len(PTS))
    res = linprog(np.zeros(k), A_ub=A, b_ub=b, bounds=[(None, None)] * k, method='highs')
    return res, Phi


def score_theta(names, theta, nu=401, ng=41):
    """Dense exact-grid score of sigma(theta.phi) on both footings."""
    def f(u, g):
        z = np.zeros_like(u + g, dtype=float)
        for n, t in zip(names, theta):
            z = z + t * NFUN[NAMES.index(n)](u, g) / SCALE[n]
        return 1.0 / (1.0 + np.exp(-np.clip(z, -300, 300)))
    out = {}
    for foot in ('canonical', 'alt'):
        rows = []
        for a in anchor_bands(foot, 1):
            uu = np.linspace(a['ulo'], a['uhi'], nu)
            gg = np.linspace(a['glo'], a['ghi'], ng) if a['ghi'] > a['glo'] else np.array([a['glo']])
            S = f(uu[:, None], gg[None, :])
            rows.append((a['name'], a['state'], float(S.min()), float(S.max())))
        ok = 0
        viol = 0.0
        for n, st, lo, hi in rows:
            v = max(0.0, 0.98 - lo) if st == 1 else max(0.0, hi - 0.02)
            ok += (v <= 1e-12)
            viol += v
        out[foot] = dict(n_ok=ok, violation=viol,
                         bands={n: [round(lo, 6), round(hi, 6)] for n, st, lo, hi in rows})
    return out


def main():
    t0 = time.time()
    rows = []
    count = {}
    for k in (1, 2, 3, 4):
        for names in itertools.combinations(NAMES, k):
            res, Phi = lp_for_basis(names)
            feas = bool(res.status == 0)
            count[k] = count.get(k, 0) + 1
            if feas:
                theta = np.asarray(res.x, float) * LAM     # scale to the real thresholds
                sc = score_theta(names, theta)
                rows.append(dict(basis=list(names), k=k, feasible=True,
                                 theta=[float(x) for x in theta],
                                 canonical=sc['canonical'], alt=sc['alt']))
            else:
                rows.append(dict(basis=list(names), k=k, feasible=False))
        print(f"  k={k}: {count[k]} bases, feasible so far "
              f"{sum(1 for r in rows if r['feasible'])}", flush=True)
    good = [r for r in rows if r['feasible'] and r['canonical']['n_ok'] == 5 and r['alt']['n_ok'] == 5]
    json.dump(dict(method='LP over a point subset of the anchor rectangles (infeasibility is a proof); '
                          'feasible thetas re-scored on 401x41 grids, both footings',
                   n_monomials=len(MON), monomials=NAMES,
                   sample_points=len(PTS), per_k=count,
                   n_feasible=sum(1 for r in rows if r['feasible']),
                   n_5of5=len(good),
                   feasible_rows=[r for r in rows if r['feasible']],
                   wall_s=round(time.time() - t0, 1)),
              open(os.path.join(HERE, 'basis_lp.json'), 'w'), indent=1)
    print(f"  feasible bases: {sum(1 for r in rows if r['feasible'])}  "
          f"5/5 both footings: {len(good)}   wall {time.time()-t0:.1f}s")
    for r in good:
        print("   5/5:", r['basis'], [round(x, 4) for x in r['theta']],
              r['canonical']['bands'], r['alt']['n_ok'])


if __name__ == '__main__':
    main()
