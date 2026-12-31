"""CRR1: do galaxy clusters share one acceleration relation, and is there one trend for clusters and single galaxies alike? (FROZEN_CRITERIA.md)
python3 -I crr1.py known | read | mutate | grade
known reads no acceleration of a cluster (one mass per cluster for the unit checks, and SPARC); read and mutate do.
For each body: A, the scale the law's own curve g = gb nu(gb / A) needs to fit it alone. Samples: X-COP (Ettori and others 2019), CLASH (Tian and others 2020),
HIFLUGCS (Chen and others 2007, as CLR1 transcribed it), SPARC (Lelli and others 2016)."""
import os, sys, json, pathlib
import numpy as np
from astropy.io import fits
H = pathlib.Path(__file__).resolve().parent; R0 = H.parents[1]; DATA = R0 / 'real_research' / 'data'; ARG = sys.argv[1:]
G, MS, KPC, MP, KEV = 6.6743e-11, 1.98892e30, 3.0857e19, 1.67262e-27, 1.602177e-16
LA0 = {'canonical': np.log10(9.3603e-11), 'alt': np.log10(1.1312e-10)}
GRID = np.arange(-12., -7., .001)
def nu(y): return .5 + np.sqrt(.25 + 1 / y)
def fitA(gb, go, sig):
    """log A by least squares in log g, A alone free; and its error from chi^2 + 1"""
    gb, go, sig = map(np.asarray, (gb, go, sig)); A = 10**GRID[:, None]; m = np.log10(gb[None] * nu(gb[None] / A)); c = (((np.log10(go)[None] - m) / sig[None])**2).sum(1); i = int(c.argmin())
    ok = GRID[c <= c[i] + 1]; return float(GRID[i]), float(max(ok.max() - ok.min(), .002) / 2)
def resid(gb, go, la): return np.log10(go) - np.log10(gb * nu(gb / 10**la))
# ---------------------------------------------------------------- samples
def li(r, m, t): r, m = np.asarray(r, float), np.asarray(m, float); k = (r > 0) & (m > 0); return np.where((t >= r[k][0]) & (t <= r[k][-1]), 10**np.interp(np.log10(t), np.log10(r[k]), np.log10(m[k])), np.nan)
def xcop(model='FORW', lo=-1., shift=0.):
    """each cluster: radii (kpc), g_bar, g_obs, errors of log g_obs, and its characteristics"""
    R5 = json.load(open(DATA / 'xcop' / 'xcop_r500_ettori2019.json')); out = []
    for name in sorted(os.listdir(DATA / 'xcop')):
        p = DATA / 'xcop' / name
        if not (p / f'{name}_mstar.fits').exists(): continue
        with fits.open(p / f'{name}_hydro_mass.fits') as h: hm = h[1].data.copy(); r500 = float(h[1].header['R500'])
        with fits.open(p / f'{name}_fgas_profile.fits') as h: gas = h[1].data.copy(); rg = float(h[1].header['R500'])
        with fits.open(p / f'{name}_mstar.fits') as h: st = h[2].data.copy()
        r = r500 * 10**np.linspace(lo, 0, 10); M = li(hm['RADIUS'], hm['M_' + model], r); eM = li(hm['RADIUS'], hm['EM_' + model], r); Mg = li(gas['RADIUS'] * rg, gas['MGAS'], r); Mst = li(st['RADIUS'], st['MSTAR'], r)
        k = np.isfinite(M + eM + Mg + Mst); r, M, eM, Mg, Mst = r[k], M[k], eM[k], Mg[k], Mst[k]; g = lambda m: G * m * MS / (r * KPC)**2
        e = R5.get(name, {}); M5 = li(hm['RADIUS'], hm['M_' + model], np.array([r500]))[0]
        out.append(dict(name=name, r=r, gb=g(Mg + Mst), go=g(M) * 10**shift, sig=np.maximum(eM / M / np.log(10), .02), coh=eM / M, M500=e.get('M500', np.nan) * 1e14, z=e.get('z', np.nan), fgas=float(Mg[-1] / M[-1]) if r[-1] >= .99 * r500 else np.nan,
                        Mb=float(Mg[-1] + Mst[-1]), V=float(np.sqrt(G * M5 * MS / (r500 * KPC)) / 1e3), M5own=float(M5), r500=r500))
    return out
def clash(drop_inner=False):
    rows = [l.rstrip('\n').split('\t') for l in open(DATA / 'clash_rar_tian2020_fig2.tsv') if not l.startswith('#') and l.strip()]; rows = [x for x in rows[3:] if len(x) >= 7]; C = {}
    for x in rows: C.setdefault(x[1].strip(), []).append([float(v) for v in x[2:7]])
    out = []
    for n, v in C.items():
        v = np.array(sorted(v)); v = v[1:] if drop_inner else v
        if len(v) < 2: continue
        r, lb, lt, eb, et = v.T; out.append(dict(name=n, r=r, gb=10**lb, go=10**lt, sig=np.hypot(et, .75 * eb), coh=np.log(10) * et.mean() * np.ones(len(r)), Mb=float(10**lb[-1] * (r[-1] * KPC)**2 / G / MS), Mt=float(10**lt[-1] * (r[-1] * KPC)**2 / G / MS), V=float(np.sqrt(10**lt[-1] * r[-1] * KPC) / 1e3)))
    return out
def hiflugcs(stars=0., lo=np.log10(.2), shift_mass=None):
    """single beta model, isothermal at Th; h = 0.5 -> 0.7: lengths x 5/7, n_e x sqrt(7/5)"""
    L = [l.rstrip('\n').split(',') for l in open(R0 / 'closure_2026_11_14/CLR1_combes_cluster_residual/clr1_chen2007_inputs.csv') if not l.startswith('#')]; hd = L[0]; out = []
    for x in L[1:]:
        c = dict(zip(hd, x)); f = lambda k: float(c[k]) if c.get(k, '').strip() not in ('', 'nan') else np.nan
        b, rc, n0, T, Tp, Tm, r5 = f('beta'), f('rc_kpc') * 5 / 7, f('ncenter_1e2cm3') * 1e-2 * np.sqrt(7 / 5), f('Th'), f('Th_ep'), f('Th_em'), f('r500_Mpc') * 1e3 * 5 / 7
        if not np.all(np.isfinite([b, rc, n0, T, r5])): continue
        r = r5 * 10**np.linspace(lo, 0, 8); Mh = lambda rr, TT: 3 * b * TT * KEV * (rr * KPC)**3 / (G * .6 * MP * ((rc * KPC)**2 + (rr * KPC)**2)) / MS
        s = np.linspace(0, r5 * 1.0001, 4001); rho = 1.17 * MP * n0 * 1e6 * (1 + (s / rc)**2)**(-1.5 * b); Mg_s = np.cumsum(4 * np.pi * rho * (s * KPC)**2) * (s[1] - s[0]) * KPC / MS; Mg = np.interp(r, s, Mg_s) * (1 + stars)
        dT = np.nanmean([Tp, Tm]) / 1.645 if np.isfinite(Tp) else .05 * T; M = Mh(r, T); g = lambda m: G * m * MS / (r * KPC)**2
        out.append(dict(name=c['name'], r=r, gb=g(Mg), go=g(M), sig=np.full(len(r), .03), coh=np.full(len(r), dT / T), Th=T, M500=f('M500_1e14') * 1e14 * 5 / 7, z=f('z'), fgas=float(np.interp(r5, s, Mg_s) / Mh(r5, T)), cc=bool(f('tcool_1e10yr') <= .1),
                        Mb=float(np.interp(r5, s, Mg_s) * (1 + stars)), V=float(np.sqrt(G * Mh(r5, T) * MS / (r5 * KPC)) / 1e3), M5own=float(Mh(r5, T)), Mgas_chen=f('Mgas500_1e13') * 1e13 * (5 / 7)**2.5))
    if shift_mass is not None:
        for q in out: q['go'] = q['go'] * 10**(.25 * (np.log10(q['M500']) - 14.5))
    return out
def sparc(ml=.5):
    out = []
    for l in open(DATA / 'SPARC_Lelli2016c.mrt'):
        w = l.split()
        if len(w) < 18 or not (DATA / 'sparc_data' / f'{w[0]}_rotmod.dat').exists(): continue
        try: inc, Lum, MHI, Vf, Q = float(w[5]), float(w[7]), float(w[13]), float(w[15]), int(w[17])
        except ValueError: continue
        if Q > 2 or inc < 30: continue
        d = np.loadtxt(DATA / 'sparc_data' / f'{w[0]}_rotmod.dat', usecols=range(6), ndmin=2); r, vo, ev, vg, vd, vb = d.T; u = 1e6 / KPC
        gb = (vg * np.abs(vg) + ml * vd**2 + .7 * vb**2) / r * u; go = vo**2 / r * u; k = (gb > 0) & (go > 0) & (r > 0)
        if k.sum() < 5: continue
        out.append(dict(name=w[0], r=r[k], gb=gb[k], go=go[k], sig=np.hypot(2 * ev[k] / np.maximum(vo[k], 1) / np.log(10), .02), coh=np.zeros(k.sum()), Mb=(ml * Lum + 1.33 * MHI) * 1e9, V=Vf if Vf > 0 else np.nan))
    return out
def scales(S):
    """log A and its error (the fit's own, with a common shift of all g_obs by the listed error)"""
    for q in S:
        la, e = fitA(q['gb'], q['go'], q['sig']); c = float(np.mean(q['coh']))
        if c > 0: up, _ = fitA(q['gb'], q['go'] * (1 + c), q['sig']); dn, _ = fitA(q['gb'], q['go'] / (1 + c), q['sig']); e = float(np.hypot(e, abs(up - dn) / 2))
        q['la'], q['ela'] = la, e
    return S
# ---------------------------------------------------------------- statistics
def tau(x, s):
    """spread beyond errors by maximum likelihood, with its 95 per cent interval from the profile"""
    T = np.arange(0, 1.5, .002); L = []
    for t in T: w = 1 / (s**2 + t**2); m = (w * x).sum() / w.sum(); L.append(-.5 * (np.log(s**2 + t**2) + (x - m)**2 * w).sum())
    L = np.array(L); i = int(L.argmax()); ok = T[L >= L[i] - 1.92]; return float(T[i]), float(ok.min()), float(ok.max())
def rob(x, y, k=1.5):
    A = np.c_[np.ones(len(x)), x]; w = np.ones(len(y))
    for _ in range(50): p = np.linalg.lstsq(A * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]; r = y - A @ p; s = 1.4826 * np.median(np.abs(r - np.median(r))) + 1e-9; w = np.minimum(1, k * s / np.maximum(np.abs(r), 1e-12))
    return p
def boot(f, n, times=1000, seed=3):
    g = np.random.default_rng(seed); return np.array([f(g.integers(0, n, n)) for _ in range(times)])
def shape(S):
    """slope of what is left against log g_bar inside bodies (each centred), weighted, and its error over bodies"""
    P = [(np.log10(q['gb']) - np.log10(q['gb']).mean(), resid(q['gb'], q['go'], q['la']), 1 / q['sig']**2) for q in S if len(q['r']) >= 3]
    f = lambda j: sum((P[i][2] * P[i][0] * P[i][1]).sum() for i in j) / sum((P[i][2] * P[i][0]**2).sum() for i in j); return float(f(range(len(P)))), float(boot(f, len(P), 400).std())
def med(x): return float(np.median(x)), float(1.25 * np.std(x) / np.sqrt(len(x)))
def trend(S, key, log=True):
    x = np.array([np.log10(q[key]) if log else float(q[key]) for q in S]); y = np.array([q['la'] for q in S]); k = np.isfinite(x) & np.isfinite(y); x, y = x[k], y[k]
    if key == 'cc': f = lambda j: np.median(y[j][x[j] == 1]) - np.median(y[j][x[j] == 0]) if (x[j] == 1).any() and (x[j] == 0).any() else np.nan; b = boot(f, len(x)); return float(f(np.arange(len(x)))), float(np.nanstd(b)), int(len(x))
    p = rob(x - x.mean(), y); b = boot(lambda j: rob(x[j] - x[j].mean(), y[j])[1], len(x)); return float(p[1]), float(b.std()), int(len(x))
def onetrend(S, Gx, key):
    """Q4: clusters' own line carried to the galaxies; and the slope that joins them against the galaxies' own"""
    lv = lambda Q: (np.array([np.log10(q[key]) for q in Q]), np.array([q['la'] for q in Q]))
    xc, yc = lv(S); xg, yg = lv(Gx); kc, kg = np.isfinite(xc), np.isfinite(xg); xc, yc, xg, yg = xc[kc], yc[kc], xg[kg], yg[kg]
    X0, Xg = xc.mean(), np.median(xg); p = rob(xc - X0, yc); bt = boot(lambda j: (lambda q: q[0] + q[1] * (Xg - X0))(rob(xc[j] - X0, yc[j])), len(xc)); pred, epred = float(p[0] + p[1] * (Xg - X0)), float(bt.std())
    og, eog = med(yg); bjoin = (np.median(yc) - og) / (np.median(xc) - Xg); bg = rob(xg - xg.mean(), yg)[1]; ebg = boot(lambda j: rob(xg[j] - xg[j].mean(), yg[j])[1], len(xg), 500).std()
    e1 = np.hypot(epred, eog); c1 = abs(pred - og) <= .15; c2 = abs(bg - bjoin) <= 3 * ebg
    w = 'ONE TREND' if c1 and c2 else 'NO ONE TREND' if (not c2) or (abs(pred - og) > .15 and abs(pred - og) > 3 * e1) else 'CANNOT TELL'
    return dict(pred=pred, epred=epred, obs=og, eobs=eog, bjoin=float(bjoin), bgal=float(bg), ebgal=float(ebg), bcl=float(p[1]), word=w)
def words(S, Gx, tag, keys):
    S = [q for q in S if np.isfinite(q['la'])]; x = np.array([q['la'] for q in S]); s = np.array([q['ela'] for q in S]); t = tau(x, s); sh = shape(S); m = med(x); o = dict(n=len(S), tau=t, shape=sh, median=m)
    o['Q1'] = 'ONE RELATION' if t[2] <= .2 else 'NOT ONE' if t[1] > .2 else 'CANNOT TELL'
    o['Q1b'] = 'THE SHAPE HOLDS' if abs(sh[0]) < .1 or abs(sh[0]) <= 3 * sh[1] else 'THE SHAPE FAILS'
    o['Q2'] = {f: ('SAME' if abs(m[0] - LA0[f]) <= .1 else 'DIFFERENT' if abs(m[0] - LA0[f]) > .3 and abs(m[0] - LA0[f]) > 3 * m[1] else 'CANNOT TELL') for f in LA0}
    o['Q3'] = {k: (lambda r: dict(slope=r[0], err=r[1], n=r[2], word='A TREND' if abs(r[0]) > 3 * r[1] else 'NO TREND'))(trend(S, k, k not in ('z', 'cc'))) for k in keys}
    if Gx is not None: o['Q4'] = {k: onetrend(S, [q for q in Gx if np.isfinite(q['la'])], k) for k in ('Mb', 'V')}
    return o
def say(*a): print(*a, flush=True)
def show(tag, o):
    say(f'== {tag}: {o["n"]} bodies | middle log A {o["median"][0]:+.3f} +- {o["median"][1]:.3f} | Q1 tau {o["tau"][0]:.3f} ({o["tau"][1]:.3f} to {o["tau"][2]:.3f}) {o["Q1"]} | Q1b slope {o["shape"][0]:+.3f} +- {o["shape"][1]:.3f} {o["Q1b"]} | Q2 canonical {o["Q2"]["canonical"]}, alt {o["Q2"]["alt"]}')
    for k, v in o['Q3'].items(): say(f'      Q3 {k:5s}: {v["slope"]:+.3f} +- {v["err"]:.3f} ({v["n"]}) {v["word"]}')
    for k, v in o.get('Q4', {}).items(): say(f'      Q4 {k:3s}: clusters\' line at the galaxies {v["pred"]:+.3f} +- {v["epred"]:.3f}, galaxies {v["obs"]:+.3f} +- {v["eobs"]:.3f}; slope joining {v["bjoin"]:+.3f}, galaxies\' own {v["bgal"]:+.3f} +- {v["ebgal"]:.3f}, clusters\' own {v["bcl"]:+.3f} -> {v["word"]}')
SAMPLES = {'X-COP': (lambda **k: xcop(**k), ('M500', 'z', 'fgas')), 'CLASH': (lambda **k: clash(**k), ('Mt', 'Mb')), 'HIFLUGCS': (lambda **k: hiflugcs(**k), ('Th', 'M500', 'z', 'fgas', 'cc'))}
ROWS = [('X-COP', 'NFW fit', dict(model='NFW')), ('X-COP', 'from 0.2 R500', dict(lo=np.log10(.2))), ('HIFLUGCS', 'stars 0.15 of gas', dict(stars=.15)), ('HIFLUGCS', 'from 0.1 R500', dict(lo=-1.)), ('CLASH', 'without innermost radius', dict(drop_inner=True))]
if __name__ == '__main__':
    what = ARG[0]
    if what == 'known':
        ok = {}
        rc, b, r5 = 150., .65, 1200.; r = r5 * 10**np.linspace(-1, 0, 10); s = np.linspace(0, r5, 4001); rho = (1 + (s / rc)**2)**(-1.5 * b); Mg = np.cumsum(rho * s**2); Mg = 1e14 * np.interp(r, s, Mg) / Mg[-1]; gb = G * Mg * MS / (r * KPC)**2
        for A in (2e-9, 1e-10): la, e = fitA(gb, gb * nu(gb / A), np.full(len(r), .03)); say(f'K1 made-up cluster, A {A:.1e}: back {10**la:.3e} ({la - np.log10(A):+.4f} dex)'); ok[f'K1 {A}'] = abs(la - np.log10(A)) <= .02
        rr = np.linspace(.5, 15, 20); Md = 1e10 * (1 - (1 + rr / 2) * np.exp(-rr / 2)); gb = G * Md * MS / (rr * KPC)**2; la, e = fitA(gb, gb * nu(gb / 1.2e-10), np.full(len(rr), .02)); say(f'K2 made-up disc: back {10**la:.3e} ({la - np.log10(1.2e-10):+.4f} dex)'); ok['K2'] = abs(la - np.log10(1.2e-10)) <= .02
        g = np.random.default_rng(5)
        for t0 in (0., .4): x = -9. + g.normal(0, t0, 30) + g.normal(0, .1, 30); t = tau(x, np.full(30, .1)); say(f'K3 30 made-up clusters, tau {t0}: {t[0]:.3f} ({t[1]:.3f} to {t[2]:.3f})'); ok[f'K3 {t0}'] = (t[2] <= .2) if t0 == 0 else (t[1] > .2)
        X = xcop(); q = np.array([c['M5own'] / c['M500'] for c in X]); say(f'K4 X-COP: own mass at R500 over Ettori and others\' M500, middle {np.median(q):.3f}, range {q.min():.2f} to {q.max():.2f}'); ok['K4 X-COP'] = abs(np.median(q) - 1) <= .1
        Hf = hiflugcs(); q = np.array([c['M5own'] / c['M500'] for c in Hf]); qg = np.array([c['Mb'] / c['Mgas_chen'] for c in Hf]); say(f'K4 HIFLUGCS: {len(Hf)} clusters; rebuilt isothermal mass at R500 over Chen\'s M500, middle {np.median(q):.3f} (16 to 84 per cent {np.quantile(q, .16):.2f} to {np.quantile(q, .84):.2f}); beside, rebuilt gas mass over Chen\'s, middle {np.median(qg):.3f}'); ok['K4 HIFLUGCS'] = abs(np.median(q) - 1) <= .2
        Sg = scales(sparc()); m = med([q['la'] for q in Sg]); say(f'K5 SPARC: {len(Sg)} galaxies, middle log A {m[0]:+.3f} +- {m[1]:.3f} (line: within 0.10 of -9.95)'); ok['K5'] = abs(m[0] + 9.95) <= .1
        say('known answers: ' + ', '.join(f'{k} {"PASS" if v else "FAIL"}' for k, v in ok.items()))
    if what in ('read', 'mutate'):
        js = {}; Gs = {ml: scales(sparc(ml)) for ml in (.5, .4, .6)}; o = words(Gs[.5], None, 'SPARC', ()); show('SPARC galaxies, mass-to-light 0.5', o); js['SPARC'] = o
        if what == 'read':
            for ml in (.4, .6): o = words(Gs[ml], None, '', ()); show(f'SPARC row, mass-to-light {ml}', o); js[f'SPARC | ml {ml}'] = o
        for nm, (fn, keys) in SAMPLES.items():
            if what == 'mutate' and nm != 'HIFLUGCS': continue
            S = scales(fn(**(dict(shift_mass=True) if what == 'mutate' else {}))); o = words(S, Gs[.5], nm, keys); show(nm + (' (sabotage M1)' if what == 'mutate' else ''), o); js[nm] = o
            if what == 'read':
                for ml in (.4, .6): o2 = words(S, Gs[ml], nm, ()); js[f'{nm} | SPARC ml {ml}'] = o2; say(f'      row SPARC mass-to-light {ml}: Q4 ' + ', '.join(f'{k} {v["word"]}' for k, v in o2['Q4'].items()))
                import csv
                with open(H / f'bodies_{nm}.csv', 'w', newline='') as fh:
                    w = csv.writer(fh); w.writerow(['name', 'logA', 'err', 'Mb', 'V'] + list(keys)); [w.writerow([q['name'], round(q['la'], 3), round(q['ela'], 3), f'{q["Mb"]:.3e}', round(q['V'], 1)] + [q.get(k) for k in keys]) for q in S]
        if what == 'read':
            for nm, row, kw in ROWS: S = scales(SAMPLES[nm][0](**kw)); o = words(S, Gs[.5], nm, SAMPLES[nm][1]); show(f'{nm} row: {row}', o); js[f'{nm} | {row}'] = o
            with open(H / 'bodies_SPARC.csv', 'w') as fh: fh.write('name,logA,err,Mb,V\n' + ''.join(f'{q["name"]},{q["la"]:.3f},{q["ela"]:.3f},{q["Mb"]:.3e},{q["V"]}\n' for q in Gs[.5]))
        json.dump(js, open(H / f'{what}.json', 'w'), indent=0, default=float)
    if what == 'grade':
        r = json.load(open(H / 'read.json')); u = json.load(open(H / 'mutate.json')) if (H / 'mutate.json').exists() else None
        for nm in SAMPLES:
            o = r[nm]; say(f'== {nm}: Q1 {o["Q1"]}; Q1b {o["Q1b"]}; Q2 canonical {o["Q2"]["canonical"]}, alt {o["Q2"]["alt"]}; Q3 ' + ', '.join(f'{k} {v["word"]}' for k, v in o['Q3'].items()) + '; Q4 ' + ', '.join(f'{k} {v["word"]}' for k, v in o['Q4'].items()))
            for k in [x for x in r if x.startswith(nm + ' |')]:
                p = r[k]; ch = [f'Q1 {p["Q1"]}' if p['Q1'] != o['Q1'] else '', f'Q1b {p["Q1b"]}' if p['Q1b'] != o['Q1b'] else ''] + [f'Q2 {f} {p["Q2"][f]}' for f in LA0 if p['Q2'][f] != o['Q2'][f]] + [f'Q3 {q} {p["Q3"][q]["word"]}' for q in p.get('Q3', {}) if q in o['Q3'] and p['Q3'][q]['word'] != o['Q3'][q]['word']] + [f'Q4 {q} {p["Q4"][q]["word"]}' for q in p.get('Q4', {}) if p['Q4'][q]['word'] != o['Q4'][q]['word']]
                ch = [c for c in ch if c]; say(f'   row {k.split(" | ")[1]}: ' + ('; '.join(ch) if ch else 'no word changes'))
        if u: a, b = r['HIFLUGCS']['Q3']['M500']['slope'], u['HIFLUGCS']['Q3']['M500']['slope']; say(f'sabotage M1: the slope of log A against log M500 moves by {b - a:+.3f} (line: +0.35 or more): ' + ('BITES' if b - a >= .35 else 'DOES NOT BITE'))
