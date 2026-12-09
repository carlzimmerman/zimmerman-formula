#!/usr/bin/env python3
"""SR_SCREEN -- cubic / polynomial audit.

The alternation Newton/law/Newton/law needs a field P(u) whose level set crosses
u three times.  A cubic has three monotone branches, so the cubic family is the
cheapest *polynomial* structure that could do it.  This script records what
happens, with the parameter count and the narrowest-transition width for each:

  A. 3-coefficient cubic subsets {1,u,u^3}, {1,u,u^2}, {u,u^2,u^3}:
     the LP in basis_lp.py proves all three infeasible (they have at most one
     extremum inside the anchor window).
  B. the 4-coefficient cubic {1,u,u^2,u^3}: 5/5 anchors, but the narrowest neck.
  C. sigma(A*U + B*U^3 + C) with U = u + s: 3 optimised constants PLUS the shift
     s.  At a good s it is 5/5 anchors; the width decides.

No tuning here: the points are taken from basis_lp.json and from the focused
probe (probe_cubic.json).  The script only re-scores them exactly.
"""
import json
import os

import numpy as np

import basis_lp as B
import expr_eval as E
import screen_lib as S

HERE = os.path.dirname(os.path.abspath(__file__))
HULL = dict(u_lo=-33.0, u_hi=-11.86, g_lo=-11.48, g_hi=-9.72, step=0.004)
GLOB = dict(u_lo=-38.0, u_hi=-5.0, g_lo=-14.0, g_hi=-7.0, step=0.008)


def score_and_width(f):
    ex = E.exact(f, nu=801, ng=81)
    wh = S.width_normal(f, **HULL)
    wg = S.width_normal(f, **GLOB)
    return dict(canonical=ex['canonical'], alt=ex['alt'], in_unit=ex['in_unit'],
                width_hull=wh['width_dex'], width_global=wg['width_dex'],
                width_where=wh['where'], width_grad=wh['grad_max'])


def lp_theta(basis):
    d = json.load(open(os.path.join(HERE, 'basis_lp.json')))
    for r in d['feasible_rows']:
        if r['basis'] == basis:
            return r['theta']
    return None


def basis_fun(terms):
    def f(u, g):
        uu = np.asarray(u, float)
        gg = np.asarray(g, float)
        z = np.zeros_like(uu + gg)
        for n, t in zip([t[0] for t in terms], [t[1] for t in terms]):
            z = z + t * B.NFUN[B.NAMES.index(n)](uu, gg) / B.SCALE[n]
        return 1.0 / (1.0 + np.exp(-np.clip(z, -300, 300)))
    return f


def main():
    out = {}
    # A. the three 3-coefficient cubic subsets: LP status
    d = json.load(open(os.path.join(HERE, 'basis_lp.json')))
    three = {}
    for r in d['feasible_rows']:
        three['+'.join(r['basis'])] = True
    for basis in (['1', 'u', 'u3'], ['1', 'u', 'u2'], ['u', 'u2', 'u3']):
        out['3term_' + '+'.join(basis)] = dict(
            lp_feasible=any(r['basis'] == basis for r in d['feasible_rows']))
    # B. the 4-coefficient cubic
    th = lp_theta(['1', 'u', 'u2', 'u3'])
    if th is not None:
        terms = list(zip(['1', 'u', 'u2', 'u3'], th))
        r = score_and_width(basis_fun(terms))
        r['theta'] = [float(x) for x in th]
        out['cubic4_lp'] = r
    # C. the shifted cubic, from the focused probe
    p = [-33.3498, 1.1983, -60.0096]
    s = 25.0

    def fshift(u, g):
        U = np.asarray(u, float) + s + 0.0 * np.asarray(g, float)
        return S.sig(p[0] * U + p[1] * U ** 3 + p[2])
    out['cubic_shifted_s25'] = score_and_width(fshift)
    out['cubic_shifted_s25'].update(params=p, shift=s, n_literals=4,
                                    note='A, B, C optimised; the shift s is a fourth literal')
    # the same family at other shifts, scored exactly at the same (A,B,C) shape
    shifts = []
    for sh in (12, 15, 18, 20, 22, 24, 25, 26, 28, 30, 33, 36, 40):

        def fs(u, g, sh=sh):
            U = np.asarray(u, float) + sh + 0.0 * np.asarray(g, float)
            return S.sig(p[0] * U + p[1] * U ** 3 + p[2])
        ex = E.exact(fs, nu=201, ng=41)
        shifts.append(dict(shift=sh, n_ok=ex['canonical']['n_ok'],
                           violation=ex['canonical']['violation'],
                           width_hull=S.width_normal(fs, **HULL)['width_dex']))
    out['shift_scan_fixed_shape'] = shifts
    json.dump(out, open(os.path.join(HERE, 'audit_cubic.json'), 'w'), indent=1)
    for k, v in out.items():
        if isinstance(v, dict) and 'canonical' in v:
            print(f"  {k}: can {v['canonical']['n_ok']}/5 alt {v['alt']['n_ok']}/5  "
                  f"width hull {v['width_hull']}  global {v['width_global']}  where {v['width_where']}")


if __name__ == '__main__':
    main()
