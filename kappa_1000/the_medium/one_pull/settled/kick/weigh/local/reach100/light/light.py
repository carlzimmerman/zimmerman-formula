"""Small discs inside light clusters: could they test the local action with a reach of 100 kpc? A count and a forecast. NO line width of a disc in a cluster is opened.
python3 light.py model <one|two> <canonical|alt> <x> | count | sharp <canonical|alt>"""
import pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; UP = H.parents[1]; V = UP / 'virgo'; R0 = H.parents[8]; ME = sys.argv[1:]; DS = (1500., 1150., 900., 700., 500., 300.); EDGE = 1210.; ROW = 'r100_13.5'
if ME[0] == 'model':        # the program of the Virgo page, a cluster of 10^13.5 Msun of ordinary matter (2e14 in all, edge 1.21 Mpc), reach 100 kpc
    t = (V / 'model.py').read_text()
    for a, b in (("ROWS = {", f"ROWS = {{'{ROW}': (5., 100., 13.5), "), ("DS = (2500., 1750., 1250., 900., 600., 400.)", f"DS = {DS}")): assert t.count(a) == 1, a; t = t.replace(a, b)
    sys.argv = ['x', ME[1], ME[2], ROW, ME[3]]; sys.path[:0] = [str(UP), str(V)]; exec(compile(t, 'model', 'exec'), dict(__name__='__main__', __file__=str(V / 'model.py'))); sys.exit()
sys.path[:0] = [str(V), str(H.parents[3] / 'zones'), str(UP)]; sys.argv = ['x', 'none']
import discs as D, true_clusters as T, pandas as pd
C = 299792.458
def lights(lo=.7e14, hi=3.5e14):
    """hot-gas clusters by all matter inside r200 (h = 0.7), Virgo left out; nearby groups of Kourkchi and Tully 2017 beside"""
    c = T.clusters(least=2e13, zmax=.06); m = c[:, 4]**3 * 100 * 70**2 / 4.30091e-9; k = (m > lo) & (m < hi) & ~((np.abs(c[:, 0] - 187.7) < 6) & (np.abs(c[:, 1] - 12.4) < 6) & (c[:, 2] < .01)); return np.c_[c, m][k]
if ME[0] == 'count':
    d = D.table('logMsM'); assert 'W50' not in d and 'W20' not in d; u = np.array(d.u.tolist()); print(f'{len(d)} ALFALFA discs, tilt 45 to 85 degrees; widths thrown away')
    for lo, hi in ((.7e14, 3.5e14), (1e14, 3e14)):
        c = lights(lo, hi); p, w = T.place(u, d.Vhel.values, c); sky = [((d.RAJ2000 - q[0]).abs() < 3) & ((d.DEJ2000 - q[1]).abs() < 3) for q in c]; seen = sum(s.any() for s in sky)
        print(f'clusters of {lo:.1e} to {hi:.1e} Msun in all, z < 0.06: {len(c)}, {seen} of them where ALFALFA looked')
        for a, b in ((8.5, 9.5), (9.5, 10.), (10., 10.5), (10.5, 11.)):
            k = d.mb.between(a, b, inclusive='left').values; print(f'   10^{a:g} to 10^{b:g} Msun: ' + ', '.join(f'inside {x:g} of the edge {int((k & (p < x)).sum())}' for x in (.5, .93, 1.5)))
        k = (d.mb < 10.5).values & (d.mb >= 8.5).values & (p < .93); j, n = np.unique(w[k], return_counts=True)
        print('   where, up to 10^10.5 inside 0.93: ' + '; '.join(f'{c[i, 0]:.1f} {c[i, 1]:+.1f} z {c[i, 2]:.4f} {c[i, 6]:.1e}: {m}' for i, m in sorted(zip(j, n), key=lambda q: -q[1])[:14]))
if ME[0] == 'more':        # hydrogen sources of FASHI (places, redshift, hydrogen mass only) and the groups of Kourkchi and Tully
    q = pd.read_csv(R0 / '_external_data' / 'fashi_dr2_2026_10_18' / 'fashi_dr2.csv', usecols=['ra', 'dec', 'v_opt', 'mass']); q = q[q.v_opt.between(500, 18000)]; mh = q.mass.values; mh = np.where(mh > 100, np.log10(np.maximum(mh, 1)), mh); u = T.xyz(q.ra.values, q.dec.values); c = lights(); p, w = T.place(u, q.v_opt.values, c)
    print(f'{len(q)} FASHI sources to z = 0.06; hydrogen inside 0.93 of the edge of a light cluster: ' + ', '.join(f'10^{a:g} to 10^{a + .5:g}: {int(((mh >= a) & (mh < a + .5) & (p < .93)).sum())}' for a in (8., 8.5, 9., 9.5, 10.)))
    k = (p < .93) & (mh < 9.75) & (mh > 8.); j, n = np.unique(w[k], return_counts=True); print(f'   hydrogen 10^8 to 10^9.75: {k.sum()} in {len(j)} clusters; ' + '; '.join(f'{c[i, 0]:.1f} {c[i, 1]:+.1f} z {c[i, 2]:.4f} {c[i, 6]:.1e}: {m}' for i, m in sorted(zip(j, n), key=lambda t: -t[1])[:12]))
    far = np.abs(q.dec - 18) < 18; print(f'   of these where ALFALFA looked (0 to 36 degrees): {int((k & far.values).sum())}')
if ME[0] == 'sharp':        # made-up samples from discs far from every cluster; widths of all discs near a cluster are wiped before anything else
    f = ME[1]; SC = 1460. / EDGE; D.DS = np.array(DS) * SC; g = np.random.default_rng(7); d = D.table(widths=True); K = T.clusters(least=2e13); near = T.place(np.array(d.u.tolist()), d.Vhel.values, K, 3)[0] < 3; near |= (d.own | ((d.sep < 15) & (d.Vhel < 3500))).values; d.loc[near, ['W50', 'W20', 'e_W50', 'SNR']] = np.nan
    F = D.sets(d, low=8.5)[1]; F = F[F.W50.notna() & F.W20.notna()].reset_index(drop=True); c = lights(); real = d[(d.mb < 10.5) & (d.mb >= 8.5)]; p = T.place(np.array(real.u.tolist()), real.Vhel.values, c)[0]; A = real[p < .93].copy(); A['Rp'] = p[p < .93] * 1460.
    q = pd.read_csv(R0 / '_external_data' / 'fashi_dr2_2026_10_18' / 'fashi_dr2.csv', usecols=['ra', 'dec', 'v_opt', 'mass']); q = q[q.v_opt.between(500, 18000)]; mh = q.mass.values; mh = np.where(mh > 100, np.log10(np.maximum(mh, 1)), mh); p = T.place(T.xyz(q.ra.values, q.dec.values), q.v_opt.values, c)[0]; k = (p < .93) & (mh > 8) & (mh < 9.75); mh, p = mh[k], p[k]
    keep = g.random(len(mh)) < .5; mh, p = mh[keep], p[keep]; pool = F[F.mb < 10.5].reset_index(drop=True); pick = [g.choice(np.argsort(np.abs(pool.mh.values - x))[:40]) for x in mh]; B = pool.iloc[pick].reset_index(drop=True).copy(); B['Rp'] = p * 1460.      # half are taken to have a usable tilt and picture
    print(f'# {f}, reach 100 kpc, light clusters; {len(F)} far discs to compare with', flush=True)
    todo = [('FASHI, only the 33 with tilt and star mass on disk, stand-in discs', B.iloc[:33].reset_index(drop=True))] if ME[2:] == ['disk'] else [('ALFALFA, the discs there are', A.reset_index(drop=True)), ('FASHI, half of its sources with stand-in discs', B)]
    if ME[2:] == ['real']:      # the discs found with pictures.py: their own stars, hydrogen, tilt and place
        z = pd.read_csv(R0 / '_external_data' / 'light_clusters' / 'discs.csv'); z = z[z.use].copy(); y = z.ba0.fillna(z.ba); z['ms'] = z.msT.fillna(z.ms - .06); z['mb'] = np.log10(10**z.ms + 1.33 * 10**z.mh); z['inc'] = np.degrees(np.arccos(np.sqrt(np.clip((y**2 - .04) / .96, 0, 1)))); z['sin'] = np.sin(np.radians(z.inc)); z['Rp'] = z.p * 1460.
        todo = [(n, x.reset_index(drop=True)) for n, x in (('FASHI, real discs', z), ('FASHI, real discs, one galaxy only', z[z.alone]))]; print('   ordinary mass under 10^9.5, to 10^10, to 10^10.5, above: ' + ' '.join(str(int(((z.mb >= a) & (z.mb < b)).sum())) for a, b in ((0, 9.5), (9.5, 10), (10, 10.5), (10.5, 13))))
    for name, V in todo:
        near_ = D.like(V, F, 150)
        for n, col, how in (('one', 'W50', .5), ('two', 'W20', .2)):
            ef = D.miss(f, F, col, how); ef = np.where(np.isfinite(ef), ef, np.nanmedian(ef)); Q = ef[near_]
            for prog in ('one', 'two') if n == 'two' else ('two',):
                way = D.ways(prog, f, ROW, V, how); res = {}; vs = 'KIND', 'PLAIN'
                if n == 'one':
                    for world in ('law', 'KIND', 'PLAIN'):
                        s = []
                        for _ in range(24):
                            e = Q[np.arange(len(V)), g.integers(0, 150, len(V))] + g.normal(0, .02)
                            if world != 'law': m, w, part = way[world]; e = e + (g.random(len(V)) < part) * m[np.arange(len(V)), [g.choice(60, p=x) for x in w]]
                            s.append([D.odds(e, Q, way[v]) for v in vs])
                        s = np.array(s); res[world] = '; '.join(f'over {v} {np.median(s[:, i]):+.1f} ({np.quantile(s[:, i], .1):+.1f} to {np.quantile(s[:, i], .9):+.1f}), 4.5 reached {(s[:, i] >= 4.5).mean():.2f}' for i, v in enumerate(vs))
                    print(f'{name}: {len(V)} discs, reading one, ln odds of the law'); [print(f'   if {k} is right: {v}', flush=True) for k, v in res.items()]
                else:
                    P = [D.chance(Q)] + [D.chance(Q, way[v]) for v in vs]; mid = int(round(P[0].sum())); print(f'{name}: reading two, program {prog}, slow discs expected: law {P[0].sum():.1f}, KIND {P[1].sum():.1f}, PLAIN {P[2].sum():.1f}; chance of {mid} or fewer under KIND {D.atmost(mid, P[1]):.1e}, PLAIN {D.atmost(mid, P[2]):.1e}', flush=True)
if ME[0] == 'pictures':     # which of the FASHI sources in light clusters have star mass and tilt on disk already (tables of Durbala and others 2020)
    P = R0 / '_external_data' / 'fashi_dr2_2026_10_18'; q = pd.read_csv(P / 'fashi_dr2.csv', usecols=['fashi_id', 'ra', 'dec', 'v_opt', 'mass', 'snr']); q = q[q.v_opt.between(500, 18000)].reset_index(drop=True); mh = q.mass.values; mh = np.where(mh > 100, np.log10(np.maximum(mh, 1)), mh); c = lights(); p, w = T.place(T.xyz(q.ra.values, q.dec.values), q.v_opt.values, c); k = (p < .93) & (mh > 8) & (mh < 9.75); q = q[k]; w = w[k]
    a, b = D.rd('alfalfa_sdss_durbala2020_t1.tsv'), D.rd('alfalfa_sdss_durbala2020_t2.tsv'); t = a[['AGC', 'RAJ2000', 'DEJ2000', 'b/a']].merge(b[['AGC', 'logMsM']], on='AGC').dropna(); s = np.degrees(np.arccos(np.clip(T.xyz(q.ra.values, q.dec.values) @ T.xyz(t.RAJ2000.values, t.DEJ2000.values).T, -1, 1))); hit = s.min(1) < 1.5 / 60; ba = t['b/a'].values[s.argmin(1)]; inc = np.degrees(np.arccos(np.sqrt(np.clip((ba**2 - .04) / .96, 0, 1)))); ok = hit & (inc >= 45) & (inc <= 85)
    near = [(np.degrees(np.arccos(np.clip(T.xyz(np.array([x]), np.array([y])) @ T.xyz(q.ra.values, q.dec.values).T, -1, 1))) < 3 / 60).sum() > 1 for x, y in zip(q.ra, q.dec)]
    print(f'{len(q)} sources in {len(set(w))} clusters; star mass and tilt on disk for {hit.sum()}, of these tilt 45 to 85: {ok.sum()} ({ok.sum() / hit.sum():.2f}); another source within 3 arcmin: {sum(near)}; signal over noise under 7: {(q.snr < 7).sum()}, middle {q.snr.median():.0f}')
    r = p[k]; print('   place over the edge, sources in 0 to 0.25, to 0.5, to 0.75, to 0.93: ' + ' '.join(str(int(((r >= x) & (r < y)).sum())) for x, y in ((0, .25), (.25, .5), (.5, .75), (.75, .93))))
