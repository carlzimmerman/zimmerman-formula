#!/usr/bin/env python3
"""TSK1 step 0 -- how tightly do the five ALT1 anchors pin T0 and T2 of HALI2's 5/5 screen?

S(T) = [1 - exp(-|log10(T/T0)/w|^m)] / [1 + (T2/T)^m]   (HALI2 REPORT section 4)
Anchors: ALT1 alt1.json bands (T-only, footing-independent), margins 0.98 / 0.02.
Scans (u0 = log10 T0, w, u2 = log10 T2) at fixed m; reports the projected 5/5 range of
u0, u2 and u0 - u2 (conditional on the winner's other numbers, and profiled over them).
No network.  Reads only the committed alt1.json.
"""
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
ALT1 = os.path.join(ROOT, 'closure_2026_12_08', 'ALT1_screen_alternation_g2_g6', 'alt1.json')
WIN = dict(u0=-24.70, w=2.78, m=15.0, u2=-28.92)


def anchors(footing):
    b = json.load(open(ALT1))['footings'][footing]['bands']
    rows = [('SS', 1, b['SS']), ('WB', 0, b['WB']), ('P4', 1, b['P4']), ('DW', 0, b['DW_MW']), ('SP', 0, b['SP'])]
    return [dict(name=n, state=s, ulo=math.log10(bb['T'][0]), uhi=math.log10(bb['T'][1])) for n, s, bb in rows]


def S(u, u0, w, m, u2):
    dip = 1.0 - np.exp(-np.power(np.abs((u - u0) / w), m))
    kill = 1.0 / (1.0 + np.power(10.0, np.clip(m * (u2 - u), -300, 300)))
    return dip * kill


def ok_grid(A, u0, w, m, u2, npts):
    """u0, w broadcastable arrays; u2 scalar. Returns bool array of 5/5."""
    good = np.ones(np.broadcast(u0, w).shape, bool)
    for a in A:
        uu = np.linspace(a['ulo'], a['uhi'], npts)
        s = S(uu[None, None, :], u0[..., None], w[..., None], m, u2)
        good &= (s.min(-1) >= 0.98) if a['state'] == 1 else (s.max(-1) <= 0.02)
    return good


def ok_one(A, u0, w, m, u2, npts=4001):
    return bool(ok_grid(A, np.array([[u0]]), np.array([[w]]), m, u2, npts)[0, 0])


def main():
    out = {}
    for footing in ('canonical', 'alt'):
        A = anchors(footing)
        res = dict(anchors=[{k: (round(v, 4) if isinstance(v, float) else v) for k, v in a.items()} for a in A])
        # conditional ranges: vary one scale, others at the winner (0.001 dex, 4001-pt bands)
        cond = {}
        for key, grid in (('u0', np.arange(-26.0, -23.5, 0.001)), ('u2', np.arange(-29.5, -28.3, 0.001))):
            okv = []
            for g in grid:
                p = dict(WIN); p[key] = g
                okv.append(ok_one(A, p['u0'], p['w'], p['m'], p['u2']))
            okv = np.array(okv)
            cond[key] = [round(float(grid[okv].min()), 4), round(float(grid[okv].max()), 4)] if okv.any() else None
        res['conditional_m15'] = cond
        # profiled ranges: joint scan, m in {15, 16} (HALI2's 0.2-dex-floor family) and m in 15..24 (sensitivity)
        u0g = np.arange(-25.6, -23.8, 0.01)
        wg = np.arange(2.40, 3.20, 0.01)
        u2g = np.arange(-29.10, -28.60, 0.005)
        U0, W = np.meshgrid(u0g, wg, indexing='ij')
        prof = {}
        for m in (15, 16, 17, 18, 20, 24):
            pts = []
            for u2 in u2g:
                g = ok_grid(A, U0, W, float(m), float(u2), 161)
                ii = np.argwhere(g)
                for i, j in ii:
                    pts.append((u0g[i], wg[j], u2))
            # re-verify every coarse hit at 4001 points per band
            pts = [p for p in pts if ok_one(A, p[0], p[1], float(m), p[2])]
            if pts:
                P = np.array(pts)
                r = P[:, 0] - P[:, 2]
                prof[str(m)] = dict(n=len(pts), u0=[round(P[:, 0].min(), 3), round(P[:, 0].max(), 3)],
                                    w=[round(P[:, 1].min(), 3), round(P[:, 1].max(), 3)],
                                    u2=[round(P[:, 2].min(), 4), round(P[:, 2].max(), 4)],
                                    ratio_dex=[round(r.min(), 4), round(r.max(), 4)])
            else:
                prof[str(m)] = dict(n=0)
            print(footing, m, prof[str(m)], flush=True)
        res['profiled'] = prof
        out[footing] = res
        print(footing, 'conditional', cond, flush=True)
    json.dump(out, open(os.path.join(HERE, 'tolerance_scan.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
