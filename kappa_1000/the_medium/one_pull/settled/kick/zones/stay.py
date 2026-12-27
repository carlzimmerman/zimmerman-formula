"""The long stay of LINE_BACK.md: a galaxy with the cold matter it had when alone goes round the cluster's centre at 1.5 Mpc, law off everywhere, for 4 billion years. python3 stay.py <canonical|alt> -> _external_data/kick_zones/stay_<footing>.npz : cold mass inside r, mean of years 2 to 4; beside it the same galaxy alone"""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; av, sys.argv = sys.argv, ['x']; __file__ = str(H / 'cold_one.py'); exec(compile((H / 'cold_one.py').read_text(), __file__, 'exec')); f = av[1]; out = {}
def round_orbit(x, away=1500., end=4., h=.0025):
    g = Galaxy(f, x, 'path'); c = cluster(f, 14.25) if away else None; K = Cold(f, x, g); w = np.sqrt(G * float(c.m_at(away)) / away**3) if away else 0.; t = 0.; P = []
    for n in range(int(round(end / h))):
        b = K.body(); m = b.m[0] + b.m[1]; p = K.x; d2 = (p * p).sum(1); a = (LAM - G * np.interp(.5 * np.log(np.maximum(d2, 1.)), b.lr, m) * np.minimum(np.sqrt(d2), 1.)**3 / (d2 + 9.)**1.5)[:, None] * p
        if away: q = away * np.array([np.cos(w * t), np.sin(w * t), 0.]); e = p + q; r2 = (e * e).sum(1); a -= (G * np.interp(.5 * np.log(r2), c.lr, c.m[0] + c.m[1]) / r2**1.5)[:, None] * e; a += w * w * q
        K.v += h * a; K.x = p = p + h * K.v; t += h; k = np.flatnonzero(~K.back); k = k[(p[k] * K.v[k]).sum(1) < 0]
        if len(k): y = p[k]; r = np.sqrt((y * y).sum(1)); e = y / r[:, None]; s = K.t[k]; s = s - (s * e).sum(1)[:, None] * e; s /= np.sqrt((s * s).sum(1))[:, None]; K.v[k] += s * (K.own[k] * np.sqrt(G * np.interp(np.log(r), b.lr, m) / r))[:, None]; K.back[k] = True
        if t > 2.: P.append(K.grid())
    return g, np.mean(P, 0)
Round.m_at = lambda s, r: np.interp(np.log(r), s.lr, s.m[0] + s.m[1])
for x in RE:
    g, p = round_orbit(x); _, q = round_orbit(x, 0.); out[f'{x:g}'] = p; show = lambda y: ' '.join(f'{np.interp(r, g.r, y) / 10**x:.2f}' for r in (10, 30, 100)); print(f'{f} 10^{x:g}: cold mass over ordinary inside 10, 30, 100 kpc, mean of years 2 to 4: on a round orbit at 1.5 Mpc {show(p)}; alone {show(q)}; never had the law {show(g.off)}', flush=True)
np.savez_compressed(OUT / f'stay_{f}.npz', r=g.r, **out)
