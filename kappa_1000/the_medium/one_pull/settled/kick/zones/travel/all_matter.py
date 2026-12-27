"""Looked at AFTER the grading, no vote: the row "all matter read" of LINE_TRAVEL.md came out at the edge of passing. How does it fare in other clusters, on finer grids, and do lone galaxies light at all with it?
python3 all_matter.py run <one|two> <canonical|alt> <row> <log mass> | lone | sum"""
import importlib, sys
import numpy as np
mine = sys.argv[1:]; sys.argv = ['x']
BASE = dict(what='all', lo=12.75, hi=13.25); FINE = {'one': dict(nx=600), 'two': dict(ns=560, nm=96, lmax=60, fine=(1000, 240, 180))}
ROWS = {'cluster 14': dict(cl=14.), 'cluster 14.5': dict(cl=14.5), 'all cold': dict(cold='all'), 'bare': dict(own='bare'), 'finer': None, 'lower 12.6': dict(lo=12.6, hi=13.1), 'softer 12.5 13.28': dict(lo=12.5, hi=13.28)}
TWO = {'all cold': dict(cold=2), 'bare': dict(bare=True)}      # the same rows under program two's own names
if mine[0] == 'run':
    p, f, w, x = mine[1], mine[2], mine[3], float(mine[4]); T = importlib.import_module('travel_' + p); k = {**BASE, **(FINE[p] if ROWS[w] is None else TWO.get(w, ROWS[w]) if p == 'two' else ROWS[w])}; o = T.run(f, x, **k); np.savez(T.OUT / f'{p}_{f}_am_{w.replace(" ", "_")}_{x:g}.npz', **o); importlib.import_module('travel_one').tell(f, 'all matter, ' + w, x, o, 0)
if mine[0] == 'lone':
    import travel_one as T, ways as Y
    for f in T.A0:
        z = np.load(T.O.OUT / f'gal_{f}.npz'); r = z['r']; print(f'== {f}: a lone galaxy before its law comes on, all matter read, step 10^12.75 to 10^13.25 Msun, beyond 10 kpc and inside its zone (300 kpc at most)')
        for x in ('10', '10.5', '11', '11.5', '12'):
            e = min(300., float(z[x + ' 300 edge'])); w = (r > 10) & (r < e); M = np.log10(Y.heaviness(r, z[x + ' 0'][0] + z[x + ' 0'][1])); h = T.step(M * np.log(10), 12.75, 13.25)[0]; q = r[w]; dark = q[h[w] < .5]; v = np.gradient(q**3); one = T.step(np.log10(Y.heaviness(r, z[x + ' 300'][0] + z[x + ' 300'][1])) * np.log(10), 12.75, 13.25)[0]
            print(f'   10^{x}: reads {np.median(M[w]):.2f} in the middle, {M[w].max():.2f} at most (at {q[M[w].argmax()]:.0f} kpc); law off in {100 * (v * (h[w] < .5)).sum() / v.sum():.0f} per cent of that ball' + (f', {dark.min():.0f} to {dark.max():.0f} kpc' if dark.size else '') + f'; once the law has driven the cold matter out: off in {100 * (v * (one[w] < .5)).sum() / v.sum():.0f} per cent')
if mine[0] == 'sum':
    import travel_sum as Q, rest_sum as S; D = S.D
    for f in Q.K.A0:
        E = D.O.ready(f); I = [D.place(q)[0] < 1 for q in E]; z3 = lambda n: float(np.concatenate([D.on(S.table(f, n), q)[i] for q, i in zip(E, I)]).mean()); print(f'== {f}, all matter read; no vote')
        for w in ['(as graded)'] + list(ROWS):
            lo, hi = [{**BASE, **(ROWS.get(w) or {})}[k] for k in ('lo', 'hi')]; T, a, b = Q.K.word(Q.measured(f, lo, hi, 1)[0])
            for p in ('one', 'two'):
                z = {x: np.load(Q.OUT / (f'{p}_{f}_all_matter_{x:g}.npz' if w[0] == '(' else f'{p}_{f}_am_{w.replace(" ", "_")}_{x:g}.npz')) for x in Q.X}; m = np.mean([z[x]['n'][1:] for x in Q.X[1:]], 0); n = z3({x: z[x]['n'][1:] for x in Q.X}); push = z3({x: z[x]['pushed'] for x in Q.X}); e2, e3, eh = abs(m[0] - .005) / .03, *[abs(S.READ - k * n) / S.ERR for k in (.75, .5)]; P = np.mean([z[x]['depth'] for x in Q.X[1:]]); h = np.mean([z[x]['hill'] for x in Q.X[1:]]); s = .44 * max(q['n'][0] for q in z.values()); W = T, Q.safe(s), Q.word(e2), Q.word(e3), Q.hard(P)
                print(f'   {w:18s} program {p}: T {T} | Z1 {s:.4f} {W[1]} | Z2 {m[0]:+.3f}, {e2:.1f} {W[2]} | Z3 {.75 * n:+.3f}, {e3:.1f} errors {W[3]}, one in two {eh:.1f}, with the push {.75 * push:+.3f} | P {P:.2f} {W[4]}, hill {h:.2f} | at 10, 20, 30 kpc ' + ' '.join(f'{y:+.2f}' for y in m[1:]) + f' -> {Q.verdict(*W)}', flush=True)
