"""Second program for LINE_CLUSTERS.md: ../second_kick.py's solver (fixed radii, no code shared with kick.c), its own reading of the files, the standard halo shape for the cold dark energy. python3 -W ignore second_clusters.py runs <canonical|alt> <v_k> ... | read"""
import csv, json, pathlib, sys
from multiprocessing import get_context
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x']; _p = HERE.parent / 'second_kick.py'; __file__ = str(_p); exec(compile(_p.read_text().split("if __name__ == '__main__' and W == 'test'")[0], str(_p), 'exec')); BASE = HERE.parents[5]; KEEPS = BASE / '_external_data' / 'kick_clusters'
MASS = (12.5, 13., 13.5, 13.75, 14., 14.25, 14.5, 14.75); GK = 4.30091e-6; UNIT = 3.0857e13      # (km/s)^2/kpc in one m/s^2
def zones(f, v):
    """for each lump: is the law on at each radius today, and at z = 0.2"""
    d = np.load(KEEPS / f'second_{f}_{v:g}.npz'); return {z: {m: (d[f'{m:g} {z} r'], d[f'{m:g} {z} q']) for m in MASS if f'{m:g} {z} r' in d} for z in ('0', '0.2')}
def law2(g, a): return .5 * g * (1 + np.sqrt(1 + 4 * a / g))
def halo(r, R, m, c):
    h = lambda y: np.log1p(y) - y / (1 + y); return m * h(c * r / R) / h(c)
def tab(p):
    L = [l.rstrip('\n') for l in open(p) if l[:1] != '#' and l.strip()]; return list(csv.DictReader(L, delimiter='\t'))
def switched(Z, x, r):
    k = min(Z, key=lambda m: abs(m - x)); R, q = Z[k]; return np.interp(r * 10**((k - x) / 3), R, q) > .5
def logline(T, a, b, y): return 10**np.interp(np.log10(y), np.log10(np.array(T[a], float)), np.log10(np.array(T[b], float)))
def systems():
    from astropy.table import Table
    X = BASE / 'real_research' / 'data'; S = []; J = json.load(open(X / 'xcop' / 'xcop_r500_ettori2019.json')); part = {}
    for n, i in J.items():
        d = X / 'xcop' / n
        if not (d / f'{n}_hydro_mass.fits').exists(): continue
        t = Table.read(d / f'{n}_hydro_mass.fits', hdu=1); g = Table.read(d / f'{n}_fgas_profile.fits', hdu=1); R = 1000 * i['R500']; r = R * np.array([.15, .3, .5, 1.]); gm = logline(g, 'RADIUS', 'MGAS', r / R); s = d / f'{n}_mstar.fits'
        if s.exists(): part[n] = logline(Table.read(s, hdu=2), 'RADIUS', 'MSTAR', r) / gm
        S.append(['gas', n, r, GK * logline(t, 'RADIUS', 'M_FORW', r) / r**2, gm, R])
    m = np.mean(list(part.values()), 0)
    for s in S: s[4] = s[4] * (1 + part.get(s[1], m))
    L = {}
    for w in tab(X / 'clash_rar_tian2020_fig2.tsv'):
        if w['recno'].strip().isdigit(): L.setdefault(w['AName'].strip(), []).append([float(w[k]) for k in ('Rad', 'log(gtot)', 'log(gbar)')])
    for n, q in L.items():
        q = np.array(sorted(q)); q = q[q[:, 0] > 90]
        if q[-1, 0] > 590: r = q[:, 0]; S.append(['light', n, r, 10**q[:, 1] * UNIT, 10**q[:, 2] * UNIT * r * r / GK, 1100.])
    for w in tab(X / 'lovisari2015_groups.tsv'):
        r = np.array([float(w['R2500_kpc']), float(w['R500_kpc'])]); S.append(['groups', w['name'], r, GK * 1e13 * np.array([float(w['M2500_1e13']), float(w['M500_1e13'])]) / r**2, 1.4e12 * np.array([float(w['Mgas2500_1e12']), float(w['Mgas500_1e12'])]), r[1]])
    return S
def job(j): return j, one(j)
def runs(f, V):
    T = [(f, m, 5.41, float(np.interp(m, [12, 13, 14.5], [1.5, 1., .5])), 160, v) for v in V for m in MASS]; O = {v: {} for v in V}
    with get_context("fork").Pool(4) as p:
        for j, (_, o, K, _t) in p.imap(job, T):
            m, v = j[1], j[5]; lab = f'{m:g} 0'
            for k in K:
                if k[0] in (0, .2):
                    for name, y in zip('rbcq', k[1:5]): O[v][f'{m:g} {k[0]:g} {name}'] = y
            q = O[v].get(lab + ' q'); s = 'no answer'
            if q is not None:
                r = O[v][lab + ' r']; on = r[q > .5]; s = f'law on from {on[0]:.0f} to {on[-1]:.0f} kpc, in {len(on)} of {(r <= on[-1]).sum()} rings' if len(on) else 'law on nowhere'
            print(f'{f}, v_k {v:g}, 10^{m:g}: {s}', flush=True); np.savez_compressed(KEEPS / f'second_{f}_{v:g}.npz', **O[v])
def read():
    S = systems(); FOOT = {'canonical': 9.3603e-11 * UNIT, 'alt': 1.1312e-10 * UNIT}
    for f, a in FOOT.items():
        for v in (None, 0., 200., 300., 350., 400., 500.):
            if v and not (KEEPS / f'second_{f}_{v:g}.npz').exists(): continue
            Z = zones(f, v) if v else None; D = {}
            for kind, n, r, g, mb, R in S:
                gb = GK * mb / r**2; c = 3. if kind != 'light' else 3. * r[-1] / R; full = gb + GK * halo(r, r[-1], 5.41 * mb[-1], c) / r**2
                x = np.log10(mb[-1] / (.55 if kind != 'light' else .3))      # ordinary mass of the whole lump: about .55 of it lies inside R500, .3 inside 600 kpc
                on = np.ones(len(r), bool) if v is None else np.zeros(len(r), bool) if v == 0 else switched(Z['0.2' if kind == 'light' else '0'], x, r); d = np.log(g / np.where(on, law2(gb, a), full))
                for k, s in ((('inner', slice(0, 2)), ('outer', slice(2, 4))) if kind != 'groups' else (('R2500', slice(0, 1)), ('R500', slice(1, 2)))): D.setdefault(f'{kind} {k}', []).append(d[s].mean())
            E = {k: (np.mean(d), np.hypot(np.std(d, ddof=1) / len(d)**.5, .2 if 'groups' in k else .25 if 'inner' in k else .15)) for k, d in D.items()}; w = max(abs(m / e) for k, (m, e) in E.items() if 'groups' not in k)
            print(f'[{f}] ' + ('the law alone' if v is None else 'law off everywhere' if v == 0 else f'v_k {v:g}') + ': ' + ', '.join(f'{k} {m:+.2f} +- {e:.2f}' for k, (m, e) in E.items()) + f' -> worst of the four {w:.1f} errors', flush=True)
if __name__ == '__main__' and mine:
    runs(mine[1], [float(x) for x in mine[2:]]) if mine[0] == 'runs' else read()
