#!/usr/bin/env python3
"""SR_SCREEN -- the width audit of every 5/5 LP-feasible 4-term polynomial base.

For each 4-term base that is 5/5 on both footings, the narrowest transition is
measured along the normal of the S = 0.5 surface (7.784/|grad logit S|, minimum
over the surface), over the anchor hull and over the padded domain.  All of them
are below the 0.2-dex bar; this file records the numbers behind that statement.
"""
import json
import os

import basis_lp as B
import screen_lib as S

HERE = os.path.dirname(os.path.abspath(__file__))
HULL = dict(u_lo=-33.0, u_hi=-11.86, g_lo=-11.48, g_hi=-9.72, step=0.004)
GLOB = dict(u_lo=-38.0, u_hi=-5.0, g_lo=-14.0, g_hi=-7.0, step=0.008)


def make_fun(terms):
    def f(u, g):
        uu = __import__('numpy').asarray(u, float)
        gg = __import__('numpy').asarray(g, float)
        z = 0.0 * (uu + gg)
        for n, t in terms:
            z = z + t * B.NFUN[B.NAMES.index(n)](uu, gg) / B.SCALE[n]
        return 1.0 / (1.0 + __import__('numpy').exp(-__import__('numpy').clip(z, -300, 300)))
    return f


def main():
    d = json.load(open(os.path.join(HERE, 'basis_lp.json')))
    rows = [r for r in d['feasible_rows']
            if r['canonical']['n_ok'] == 5 and r['alt']['n_ok'] == 5]
    out = []
    for r in rows:
        terms = list(zip(r['basis'], [float(x) for x in r['theta']]))
        f = make_fun(terms)
        wh = S.width_normal(f, **HULL)
        wg = S.width_normal(f, **GLOB)
        out.append(dict(basis=r['basis'], theta=[float(x) for x in r['theta']],
                        width_hull=wh['width_dex'], width_global=wg['width_dex'],
                        where_hull=wh['where'],
                        canonical=r['canonical']['bands'], alt=r['alt']['bands']))
    out.sort(key=lambda z: z['width_hull'] if z['width_hull'] is not None else 0)
    res = dict(n=len(out), measure='narrowest transition along the normal of S=0.5; '
                                   '7.784/|grad logit S| minimum over the surface',
               max_width_hull=max(z['width_hull'] for z in out),
               min_width_hull=min(z['width_hull'] for z in out),
               n_meeting_0p2=sum(1 for z in out if z['width_hull'] is not None and z['width_hull'] >= 0.2),
               rows=out)
    json.dump(res, open(os.path.join(HERE, 'basis_lp_widths.json'), 'w'), indent=1)
    print(f"  {len(out)} 5/5 four-term bases; normal width hull "
          f"{res['min_width_hull']:.4f} .. {res['max_width_hull']:.4f} dex; "
          f"meeting 0.2: {res['n_meeting_0p2']}")


if __name__ == '__main__':
    main()
