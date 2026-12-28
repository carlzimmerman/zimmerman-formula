"""Beside, no vote, written after the reading. python3 after.py fixed | maps <extra scatter, dex>
fixed: reading one again with the centre speed held at Rubin's own. maps: how sharp hydrogen maps of all 55 discs would be with measured scatter and McGaugh's star masses"""
import pathlib, sys
todo_ = sys.argv[1:]; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent)); sys.argv = ['x', 'none']
import rubin as B
import numpy as np, pandas as pd
if todo_[0] == 'fixed':
    def fit0(f, q, sin, D, rd):
        x, v, e = B.points(q['name']); r = np.abs(x) * D * B.KPC; k = r >= .5 * r.max(); m = np.sign(x[k]) * B.law(f, q['ms'], q['mh'], r[k], rd) * sin; d = v[k] - B.VO[q['name']]; w = np.ones(len(m)); sides = len(set(np.sign(x[k])))
        for _ in range(40): c = (w * m * d).sum() / (w * m * m).sum(); w = 1 / np.maximum(np.abs(d - c * m), 3.)
        return np.log10(max(abs(c), 1e-2)), sides
    T = pd.read_csv(B.E_ / 'rubins.csv'); G = T[~T.in55 & ((T.Rp > 1460) | (T.D > 20)) & (T.inc > 40) & (T.reach >= 1.5)].to_dict('records')
    for f in B.A0:
        for n, Q in (('outside', G), ('Virgo', B.virgo())):
            a = []; one = []
            for q in Q: e, z = B.miss(f, q, 'one', 'sdss'); e0, sides = fit0(f, q, B.slant(q, 'sdss'), q['D'], q['Re'] / 1.678 if np.isfinite(q['Re']) else None); a.append((e0, z)); one += [q['name']] if sides < 2 else []
            d = np.array([x - np.median(z) for x, z in a]); print(f"{f:9s} {n}: {len(Q)} discs, middle {np.median(d):+.3f}, spread {1.483 * np.median(np.abs(d - np.median(d))):.3f}, 0.15 under: {int((d < -.15).sum())}; outer half on one side only: {one}", flush=True)
            if n == 'Virgo': print('    ' + B.judge(f, Q, 'one', 'main', a)[1])
else:
    s = float(todo_[1]); f = 'canonical'; V = pd.read_csv(B.E_ / 'discs55.csv'); b = B.rd('alfalfa_sdss_durbala2020_t2.tsv').set_index('AGC'); Q = []
    for v in V.itertuples(): gap = b.logMsM[v.AGC] - b.logMsT[v.AGC]; ms = v.ms + (gap if 0 < gap < .8 else .29); Q.append(dict(ms=ms, mh=v.mh, mb=np.log10(10**ms + 1.33 * 10**v.mh), Rp=v.Rp, reach=v.Rh, Re=np.nan))
    Z = []
    for q in Q: z = np.array([B.miss_s(f, p, .5 * q['reach'], q['reach'], True) for p in B.likes(q)]); Z.append(z[np.isfinite(z)][:25])
    way = B.places('two', f, 'main', Q, 'one'); g = np.random.default_rng(6); res = []
    for _ in range(40): e = np.array([g.choice(z) + g.normal(0, s) if g.random() > B.ODD else np.median(z) + g.normal(0, B.FAR_) for z in Z]) + g.normal(0, .02); res.append([B.ln_odds(e, Z, way[k], s) for k in ('KIND', 'PLAIN')])
    r = np.array(res); print(f"hydrogen maps of all {len(Q)} ({sum(q['mb'] < 9 for q in Q)} below 1e9 on this mass scale), {s} dex on top of SPARC's scatter, law kept: ln odds over KIND {np.quantile(r[:, 0], [.05, .5, .95]).round(1)}, 4.5 or more in {np.mean(r[:, 0] >= 4.5):.2f}; over PLAIN {np.quantile(r[:, 1], [.05, .5, .95]).round(1)}, 4.5 or more in {np.mean(r[:, 1] >= 4.5):.2f}")
