"""Do Rubin's curves of small discs in Virgo show the loss of the local action? (LINE_RUBIN.md)
python3 rubin.py outside | power <canonical|alt> | read <one|two> <canonical|alt> | grade
outside and power open no speed of a disc inside r200 of Virgo. Curves: Rubin, Waterman and Kenney 1999, points of the vector plots. Compared with SPARC's curves (Lelli and others 2016) over the same stretch of radius, foretold in the same way: from the mass of stars and of hydrogen only."""
import gzip, io, json, pathlib, re, sys, tarfile
import numpy as np, pandas as pd
todo = sys.argv[1:]; H_ = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H_.parent)); sys.argv = ['x', 'none']
from discs import *
TOP = H_.parents[8]; E_ = TOP / '_external_data' / 'virgo_curves'; REAL = TOP / 'real_research' / 'data'; KPC = 1e3 / 206265    # kpc per arcsec and Mpc
def law(f, ms, mh, r, rd=None):
    """speed the law asks for at radius r (kpc). Stars and hydrogen spread as on the last page: hydrogen to the radius its mass sets, stars on a disc of scale rd (kpc), or the usual one for their mass"""
    RH = 10**(.506 * mh - 3.293) / 2; R = np.linspace(.01, 1.6, 400) * RH; s = 1 / (np.exp((R / RH - .62) / .17) + 1); g_ = np.cumsum(s * R); g_ = 1.33 * 10**mh * g_ / g_[-1]; x = R / (10**(.25 * (ms - 10) + .55) if rd is None else rd); y = O.KP * (10**ms * (1 - (1 + x) * np.exp(-x)) + g_) / R**2 / O.AK
    a = A0[f] / O.A0C; return np.interp(r, R, np.sqrt((y / 2 + np.sqrt(y * y / 4 + a * y)) * O.AK * R))
F = r'(-?[\d.]+)'; _p = {}
def points(name):
    """arcsec along the slit, speed along the sight (km/s) and an empty column, read from the vector plot"""
    store = E_ / 'rubin_points.npz'
    if not _p and store.exists(): z = np.load(store); _p.update({k: tuple(z[k]) for k in z.files})
    if not _p:
        t = tarfile.open(E_ / 'rubin1999_arxiv_9904050_source.tar.gz')
        for n in 'abcd':
            q = t.extractfile(f'Rubin.fig4{n}new.ps').read().decode('latin1').split('showpage')[0]
            lab = [(float(m[1]), float(m[2]), m[3]) for m in re.finditer(F + r'\s+' + F + r'\s+[\d.]+\s+-?\d+\s+[\d.-]+\s+[\d.-]+\s+\((.*?)\)\s*putlabel', q)]; dot = np.array([(float(m[1]), float(m[2])) for m in re.finditer(F + r'\s+' + F + r'\s+[^\n]*DoDot', q)])
            seg = np.array([list(map(float, m.groups())) for m in re.finditer(F + r'\s+' + F + r'\s+M\s+' + F + r'\s+' + F + r'\s+L', q)]); up = seg[(seg[:, 0] == seg[:, 2])]; tall = np.unique(np.c_[up[:, 0], np.minimum(up[:, 1], up[:, 3]), np.maximum(up[:, 1], up[:, 3])][np.abs(up[:, 3] - up[:, 1]) > 60], axis=0)
            for x, y, w in lab:
                if not re.match(r'(N|U|VCC )\d+$', w): continue
                l, r = [e for e in tall if e[0] < x and e[1] <= y <= e[2]][-1], [e for e in tall if e[0] > x and e[1] <= y <= e[2]][0]; num = [(X_, Y_, float(T)) for X_, Y_, T in lab if re.match(r'-?\d+$', T)]
                hx = {(X_, T) for X_, Y_, T in num if l[0] - 3 <= X_ <= r[0] + 3 and l[1] - 14 < Y_ < l[1] - 1}; hy = {(Y_, T) for X_, Y_, T in num if l[0] - 9 < X_ < l[0] - 1 and l[1] - 1 <= Y_ <= l[2] + 1}
                if len(hx) < 2 or len(hy) < 2: _p[w.replace('VCC ', 'V')] = None; continue
                ax, ay = np.polyfit(*np.array(sorted(hx)).T, 1), np.polyfit(*np.array(sorted(hy)).T, 1); k = dot[(dot[:, 0] >= l[0]) & (dot[:, 0] <= r[0]) & (dot[:, 1] >= l[1]) & (dot[:, 1] <= l[2])]; k = np.unique(k, axis=0)
                _p.setdefault(w.replace('VCC ', 'V'), (np.polyval(ax, k[:, 0]), np.polyval(ay, k[:, 1]), np.zeros(len(k))))
        np.savez(store, **{k: np.array(v) for k, v in _p.items() if v is not None})
    return _p[name]
_s = []
def sparc():
    """SPARC discs of quality 1 and 2, tilt 40 to 87: masses (0.5 per light at 3.6 micron), half-light radius, measured curve"""
    if not _s:
        for l in open(REAL / 'SPARC_Lelli2016c.mrt'):
            w = l.split()
            if len(w) < 18 or not (REAL / 'sparc_data' / f'{w[0]}_rotmod.dat').exists(): continue
            try: D, inc, L, Re, MH, Q = float(w[2]), float(w[5]), float(w[7]), float(w[9]), float(w[13]), int(w[17])
            except ValueError: continue
            if Q > 2 or not 40 <= inc <= 87 or MH <= 0: continue
            c = np.loadtxt(REAL / 'sparc_data' / f'{w[0]}_rotmod.dat', usecols=(0, 1, 2)); c = c[c[:, 1] > 0]; _s.append(dict(name=w[0], D=D, inc=inc, ms=np.log10(.5 * L * 1e9), mh=np.log10(MH * 1e9), Re=Re, r=c[:, 0], v=c[:, 1]))
        for q in _s: q['mb'] = np.log10(10**q['ms'] + 1.33 * 10**q['mh'])
    return _s
def miss_s(f, q, lo, hi, size=False, last=False):
    """log of measured over asked speed, middle of the points between lo and hi kpc (last: at hi)"""
    rd = q['Re'] / 1.68 if size else None
    if q['r'].min() > lo * 1.5 or q['r'].max() < hi * .9: return np.nan
    if last: return np.log10(np.interp(hi, q['r'], q['v']) / law(f, q['ms'], q['mh'], hi, rd))
    k = (q['r'] >= lo * .95) & (q['r'] <= hi * 1.05); r = q['r'][k] if k.sum() > 1 else np.array([lo, hi]); return float(np.median(np.log10(np.interp(r, q['r'], q['v']) / law(f, q['ms'], q['mh'], r, rd))))
def tsv(p): l = [x.rstrip('\n').split('\t') for x in open(p) if not x.startswith('#') and x.strip()]; return pd.DataFrame([r for r in l[3:] if len(r) == len(l[0])], columns=l[0]).map(str.strip)
def side(q):
    """half-light radius along the long axis over that in round apertures, thin exponential disc seen with axis ratio q"""
    R = np.linspace(.005, 14, 1500); c = np.cos((np.arange(90) + .5) / 90 * np.pi / 2); s = np.sqrt(1 - c * c); x = R[:, None]; e = np.exp(-np.sqrt((x * c)**2 + (x * s / q)**2)).mean(1); g = np.cumsum(e * R); return 1.678 / np.interp(.5, g / g[-1], R)
def rubins():
    """Rubin's galaxies with masses from ALFALFA and SDSS, tilt, own size, place; no speeds"""
    E, R3 = tsv(E_ / 'evcc_sizes.txt'), tsv(E_ / 'rc3.txt'); h = lambda s: sum(float(x) / 60**i for i, x in enumerate(s.replace('+', '').split())); P = {}
    for q in R3.itertuples():
        for a in (q.name, q.altname):
            m = re.match(r'(NGC|UGC)\s*(\d+)', a)
            if m: P[m[1][0] + m[2]] = (15 * h(q.RA2000), h(q.DE2000))
    for q in E.itertuples():
        if q.VCC: P['V' + q.VCC] = float(q.RAJ2000), float(q.DEJ2000)
        if q.NGC: P.setdefault('N' + q.NGC, (float(q.RAJ2000), float(q.DEJ2000)))
    a, b, c = rd('alfalfa_a100_haynes2018.tsv').drop(columns=['W50', 'W20', 'e_W50', 'SNR']), rd('alfalfa_sdss_durbala2020_t1.tsv'), rd('alfalfa_sdss_durbala2020_t2.tsv'); d = a.merge(b[['AGC', 'RAJ2000', 'DEJ2000', 'b/a']], on='AGC').merge(c[['AGC', 'logMsT', 'logMsM']], on='AGC'); d = d[d.HI == 1]
    own = pd.read_csv(E_ / 'match.csv').fillna(''); in55 = {k: v.AGC for v in own.itertuples() for k in v.names.split()}; rows = {l.split(',')[0]: l.strip().split(',') for l in open(E_ / 'rubin_rows.csv')}; points('N4374'); o = []; far = lambda ra, de, T: 3600 * np.hypot((T.RAJ2000.astype(float) - ra) * np.cos(np.radians(de)), T.DEJ2000.astype(float) - de)
    for n in _p:
        if n not in P and n not in in55: continue
        ra, de = P.get(n, (0, 0)); q = d[d.AGC == in55[n]].iloc[0] if n in in55 else d.loc[far(ra, de, d).idxmin()]
        if n not in in55 and far(ra, de, d).min() > 45: continue
        ra, de = q.RAJ2000, q.DEJ2000; Rp = float(np.arccos(np.clip(xyz(np.array([ra]), np.array([de]))[0] @ xyz(*[np.array([z]) for z in M87])[0], -1, 1))) * DV * 1e3; dist = DV if 15.5 <= q.Dist <= 18 else q.Dist; up = 2 * np.log10(dist / q.Dist); inc = np.degrees(np.arccos(np.sqrt(np.clip((q['b/a']**2 - .04) / .96, 0, 1)))); s = far(ra, de, E); z = E.loc[s.idxmin()] if s.min() < 30 else None
        size = float(z.R50) * side(max(q['b/a'], .2)) * dist * KPC if z is not None and z.R50 else np.nan; gap = q.logMsM - q.logMsT; ms, mh = (q.logMsM if 0 < gap < .8 else q.logMsT + .29) + up, q.logMHI + up      # McGaugh's scale, the one like SPARC's; where it is missing or odd, the other one + 0.29, its usual distance
        o.append(dict(name=n, AGC=int(q.AGC), in55=n in in55, D=dist, Rp=Rp, ms=ms, mT=q.logMsT + up, mh=mh, mb=np.log10(10**ms + 1.33 * 10**mh), inc=inc, tilt=float(rows[n][2].strip(':')) if re.match(r'\d', rows[n][2]) else np.nan, Re=size, reach=np.abs(points(n)[0]).max() * dist * KPC))
    return pd.DataFrame(o)
def fit(f, q, sin, D, frac=.5, lo=0., rd=None):
    """reading one: log amplitude of the law's own curve that fits the outer half of both sides at once, centre speed free; middle-weighted (iterated)"""
    x, v, e = points(q['name']); r = np.abs(x) * D * KPC; k = r >= max(frac * r.max(), lo); m = np.sign(x[k]) * law(f, q['ms'], q['mh'], r[k], rd) * sin; w = np.ones(k.sum())
    for _ in range(40): A = np.c_[m, np.ones(len(m))]; c = np.linalg.lstsq(A * w[:, None], v[k] * w, rcond=None)[0]; z = np.abs(v[k] - A @ c); w = 1 / np.sqrt(np.maximum(z, 3.))
    return np.log10(max(abs(c[0]), 1e-2))
def tip(q, D):
    """reading two: speed along the sight at the last places of the curve against Rubin's own centre speed: mean over the two last points of each side that reaches 0.8 of the way"""
    x, v, e = points(q['name']); r = np.abs(x) * D * KPC; o = []
    for s in (-1, 1):
        k = np.where((np.sign(x) == s) & (r >= .8 * r.max()))[0]
        if len(k): k = k[np.argsort(r[k])][-2:]; o.append((r[k].mean(), v[k].mean() - VO[q['name']]))
    a = np.array(o); return a[:, 0].mean(), (abs(a[0, 1] - a[1, 1]) / 2 if len(a) == 2 else abs(a[0, 1]))
VO = {l.split(',')[0]: float(l.split(',')[5]) for l in open(E_ / 'rubin_rows.csv') if len(l.split(',')) > 5 and re.match(r'-?\d+$', l.split(',')[5].strip())}
def slant(q, how):
    a, b = q['inc'], q['tilt']; b = b if np.isfinite(b) else a; return np.sin(np.radians({'sdss': a, 'rubin': b, 'both': (a + b) / 2}[how]))
def likes(q, D=None):
    return sorted(sparc(), key=lambda p: (p['ms'] - q['ms'])**2 + (p['mh'] - q['mh'])**2)
def miss(f, q, read, tilt='both', size=True, n=25):
    """miss of one Rubin disc and those of the 25 SPARC discs most like it, over the same stretch; reading one: law's curve fitted to the outer half; reading two: the tip"""
    sin = slant(q, tilt); own = size and np.isfinite(q['Re']); rd_ = q['Re'] / 1.678 if own else None; r = q['reach']
    if read == 'one': e = fit(f, q, sin, q['D'], rd=rd_); z = [miss_s(f, p, .5 * r, r, own) for p in likes(q)]
    else: r, v = tip(q, q['D']); e = np.log10(max(v, 2.) / sin / law(f, q['ms'], q['mh'], r, rd_)); z = [miss_s(f, p, .5 * r, r, own, True) for p in likes(q)]
    z = np.array(z); return e, z[np.isfinite(z)][:n]
# what Rubin's discs outside Virgo taught (choose.out): beyond the scatter of the like discs, 0.083 dex more in reading one, 0.115 in reading two; one in ten is far off (0.4 dex); a common shift is free within 0.04 dex
EXTRA = {'one': .083, 'two': .115}; ODD, FAR_, OFFS, FREE = .10, .4, np.linspace(-.12, .12, 25), .04
from scipy.stats import norm
def loss(prog, f, rule, mb, r):
    """what the action does to the log speed over the outer half of the curve (reading two: r is one place), for six distances from the middle of Virgo"""
    k = 'L', prog, f, rule
    if k not in _L: t = np.array([np.load(W / f'vir_{prog}_{f}_{rule}_{x:g}.npz')['each'] for x in X]); _L[k] = np.where(np.isfinite(t), t, 0.)
    r = np.clip(np.atleast_1d(r), 2, 30); return np.array([.5 * RI((X, np.log(RAD)), _L[k][:, n])(np.c_[np.full(len(r), np.clip(mb, 9, 11)), np.log(r)]).mean() for n in range(len(DS))])
def places(prog, f, rule, Q, read):
    """PLAIN and KIND of the page before: change of log speed at 60 places along the sight, their weights, the share that is inside"""
    z = (np.arange(60) + .5) / 60 * 2500; o = {}; L = [loss(prog, f, rule, q['mb'], np.linspace(.5, 1, 6) * q['reach'] if read == 'one' else .92 * q['reach']) for q in Q]
    for n, rc, part in (('PLAIN', 500., .75), ('KIND', 1500., .5)):
        r = np.array([np.sqrt(q['Rp']**2 + z**2) for q in Q]); w = (1 + (r / rc)**2)**-1.5 * (r < 2500); o[n] = np.array([np.interp(a, DS[::-1], b[::-1]) for a, b in zip(r, L)]), w / w.sum(1)[:, None], part
    return o
def dens(e, Z, s): """density of a miss e (any shape per disc) given the like discs Z of each disc"""; return np.array([(1 - ODD) * norm.pdf(np.asarray(a)[..., None], z, s).mean(-1) + ODD * norm.pdf(a, np.median(z), FAR_) for a, z in zip(e, Z)])
def ln_odds(e, Z, way, s):
    m, w, part = way; p = -.5 * (OFFS / FREE)**2; p0 = dens(e[:, None] - OFFS, Z, s); p1 = (dens(e[:, None, None] - OFFS[None, :, None] - m[:, None, :], Z, s) * w[:, None, :]).sum(2); return float((np.log(p0).sum(0) + p).max() - (np.log((1 - part) * p0 + part * p1).sum(0) + p).max())
SLOW_ = -.15; _L = {}
def slow_chance(Z, s, way=None):
    c = lambda y, z: (1 - ODD) * norm.cdf(np.asarray(y)[..., None], z, s).mean(-1) + ODD * norm.cdf(y, np.median(z), FAR_); p0 = np.array([c(np.median(z) + SLOW_, z) for z in Z])
    if way is None: return p0
    m, w, part = way; return (1 - part) * p0 + part * np.array([(c(np.median(z) + SLOW_ - a, z) * b).sum() for z, a, b in zip(Z, m, w)])
def virgo(**k):
    T = pd.read_csv(E_ / 'rubins.csv'); lo, hi, tilt = k.get('low', 8.5), k.get('high', 11.), k.get('tilt', 40.); T = T[(T.in55 | (k.get('more', False) & (T.D == DV) & (T.Rp < 1460))) & ~T.name.isin(['N4567', 'N4568']) & (T.reach >= k.get('reach', 1.5)) & T.mb.between(lo, hi) & (T.inc >= tilt)]; return T.to_dict('records')
if __name__ == '__main__' and todo[0] == 'look':
    S_ = sparc(); print(len(S_), 'SPARC discs;', sum(8.5 < q['mb'] < 10.7 for q in S_), 'of 10^8.5 to 10^10.7')
    for f in A0:
        for lo, hi in ((1, 2), (1, 3), (1.5, 5), (3, 8), (5, 15)):
            for a_, b_ in ((8.3, 9.5), (9.5, 10.7)):
                o = []
                for kw in ({}, dict(size=True), dict(last=True), dict(last=True, size=True)): e = np.array([miss_s(f, q, lo, hi, **kw) for q in S_ if a_ < q['mb'] < b_]); e = e[np.isfinite(e)]; o.append(f'{np.median(e):+.3f} +- {1.483 * np.median(np.abs(e - np.median(e))):.3f} (16 to 84: {np.ptp(np.quantile(e, [.16, .84])) / 2:.3f})')
                print(f'{f:9s} {lo} to {hi} kpc, 10^{a_} to {b_}, {len(e)} discs: usual size, middle {o[0]}; own size {o[1]} | at the last radius: usual size {o[2]}; own size {o[3]}')
    for n in ('N4374', 'N4321'): x, v, e = points(n); print(n, len(x), 'arcsec', x.min().round(1), x.max().round(1), 'speeds along the sight', v.min().round(), v.max().round(), 'middle error', np.nanmedian(e).round(1), 'without error', int(np.isnan(e).sum()))
    points('N4374'); print('plots without a scale:', [k for k, v in _p.items() if v is None])

if __name__ == '__main__' and todo[0] == 'outside':
    a = rd('alfalfa_sdss_durbala2020_t2.tsv').merge(rd('alfalfa_a100_haynes2018.tsv')[['AGC', 'Dist']], on='AGC').set_index('AGC'); z = []
    for q in sparc():
        m = re.match(r'(UGC|NGC)0*(\d+)$', q['name']); R3 = globals().setdefault('_r3', tsv(E_ / 'rc3.txt')); k = int(m[2]) if m and m[1] == 'UGC' else None
        if k is None and m: w = [re.sub(r'\D', '', x.altname) for x in R3.itertuples() if re.sub(r'\s+', '', x.name) == f'NGC{m[2]}' and x.altname.startswith('UGC')]; k = int(w[0]) if w else None
        if k in a.index and np.isfinite(a.logMsT[k]): up = 2 * np.log10(q['D'] / a.Dist[k]); z.append((q['name'], round(q['ms'] - a.logMsT[k] - up, 2), round(q['mh'] - a.logMHI[k] - up, 2), round(q['ms'] - a.logMsM[k] - up, 2)))
    z_ = np.array([w[1:] for w in z]); print(len(z), 'SPARC discs that are also in ALFALFA: SPARC mass less ours, middle and spread: stars %+.3f +- %.3f, hydrogen %+.3f +- %.3f, stars by McGaugh %+.3f +- %.3f' % sum([(np.median(z_[:, i]), 1.483 * np.median(np.abs(z_[:, i] - np.median(z_[:, i])))) for i in range(3)], ()))
    T = rubins(); T.to_csv(E_ / 'rubins.csv', index=False); V = T[T.in55]; print(len(T), 'with masses,', len(V), 'of the 55; with own size', int(V.Re.notna().sum())); s = sparc(); y = lambda m, r: np.log10(r) - .3 * (m - 9.5); print('size less 0.3 times mass: SPARC %.3f, Virgo %.3f, Rubin outside %.3f' % (np.median([y(q['ms'], q['Re']) for q in s if 8 < q['ms'] < 10.5]), np.median(y(V.ms, V.Re).dropna()), np.median(y(T[~T.in55].ms, T[~T.in55].Re).dropna())))
    G = T[~T.in55 & ((T.Rp > 1460) | (T.D > 20)) & (T.inc > 40)]; print('Rubin outside Virgo, canonical (less the like discs):'); acc = []
    for q in G.itertuples():
        q = q._asdict(); r = q['reach']; sin = np.sin(np.radians(q['inc'])); like_ = sorted(sparc(), key=lambda p: (p['ms'] - q['ms'])**2 + (p['mh'] - q['mh'])**2); n = np.array([miss_s('canonical', p, .5 * r, r, True) for p in like_]); n = n[np.isfinite(n)][:25]; e = fit('canonical', q, sin, q['D'], rd=q['Re'] / 1.68 if np.isfinite(q['Re']) else None); print(f"   {q['name']:6s} D {q['D']:.1f} Rp {q['Rp']:.0f} mass {q['mb']:.2f} tilt {q['inc']:.0f} ({q['tilt']:.0f}) reach {r:.1f} kpc, miss {e:+.3f}, like discs {np.median(n):+.3f} +- {np.ptp(np.quantile(n, [.16, .84])) / 2:.3f}, less that {e - np.median(n):+.3f}"); acc.append(e - np.median(n))
    print(len(acc), 'discs, middle %+.3f, spread %.3f' % (np.median(acc), 1.483 * np.median(np.abs(np.array(acc) - np.median(acc)))))

if __name__ == '__main__' and todo[0] == 'choose':
    T = pd.read_csv(E_ / 'rubins.csv'); G = T[~T.in55 & ((T.Rp > 1460) | (T.D > 20)) & (T.inc > 40) & (T.reach >= 1.5)].to_dict('records'); print(len(G), 'Rubin discs outside Virgo, reach 1.5 kpc or more; each number: miss less that of the like discs')
    for f in A0:
        for read in ('one', 'two'):
            for tilt in ('sdss', 'rubin', 'both'):
                for size in (True, False):
                    a = [miss(f, q, read, tilt, size) for q in G]; e = np.array([x - np.median(z) for x, z in a]); m = np.median(e); s = np.array([np.ptp(np.quantile(z, [.16, .84])) / 2 for x, z in a]); print(f"{f:9s} reading {read}, tilt {tilt:5s}, {'own' if size else 'usual'} size: middle {m:+.3f}, spread {1.483 * np.median(np.abs(e - m)):.3f} (16 to 84: {np.ptp(np.quantile(e, [.16, .84])) / 2:.3f}), like discs' own {np.median(s):.3f}; 0.15 below the middle: {int((e - m < -.15).sum())}, above: {int((e - m > .15).sum())}", flush=True)

if __name__ == '__main__' and todo[0] == 'power':
    f = todo[1]; Q = virgo(); g = np.random.default_rng(5); print(f"{f}: {len(Q)} Virgo discs with a curve to 1.5 kpc or more, {sum(q['mb'] < 9 for q in Q)} below 1e9, {sum(q['mb'] < 9.5 for q in Q)} below 10^9.5; with NGC and UGC ones the 55 leave out: {len(virgo(more=True))}")
    for read in ('one', 'two'):
        s = EXTRA[read]; Z = []
        for q in Q: own = np.isfinite(q['Re']); z = np.array([miss_s(f, p, .5 * q['reach'], q['reach'], own, read == 'two') for p in likes(q)]); Z.append(z[np.isfinite(z)][:25])
        way = {p: places(p, f, 'main', Q, read) for p in ('one', 'two')}; res = {}
        for world in ('law', 'KIND', 'PLAIN'):
            o = []
            for _ in range(60 if read == 'one' else 400):
                e = np.array([g.choice(z) + g.normal(0, s) if g.random() > ODD else np.median(z) + g.normal(0, FAR_) for z in Z]) + g.normal(0, .02)
                if world != 'law': m, w, part = way['two'][world]; e = e + (g.random(len(Q)) < part) * np.array([a[g.choice(60, p=b)] for a, b in zip(m, w)])
                o.append((ln_odds(e, Z, way['two']['KIND'], s), ln_odds(e, Z, way['two']['PLAIN'], s)) if read == 'one' else (sum(a - np.median(z) < SLOW_ for a, z in zip(e, Z)),) * 2)
            res[world] = np.array(o)
        q_ = lambda a: ' '.join(f'{x:.1f}' for x in np.quantile(a, [.05, .5, .95]))
        if read == 'one': print('  reading one, ln odds of the law over KIND | over PLAIN (5, 50, 95 per cent): ' + '; '.join(f'if {k} {q_(v[:, 0])} | {q_(v[:, 1])}' for k, v in res.items()) + f"; law kept: over 4.5 against KIND {np.mean(res['law'][:, 0] >= 4.5):.2f}, PLAIN {np.mean(res['law'][:, 1] >= 4.5):.2f}")
        else:
            c = {k: slow_chance(Z, s, None if k == 'law' else way['two'][k]) for k in ('law', 'KIND', 'PLAIN')}; ok = lambda k, l: np.mean([atmost(int(x), c[k]) <= l for x in res['law'][:, 0]]); print('  reading two, discs 0.15 dex under their like: expected ' + ', '.join(f'{k} {v.sum():.1f}' for k, v in c.items()) + '; made-up Virgos: ' + '; '.join(f'if {k} {q_(v[:, 0])}' for k, v in res.items()) + f"; law kept: chance under KIND below 0.05 in {ok('KIND', .05):.2f}, under PLAIN below 0.00135 in {ok('PLAIN', .00135):.2f}, below 0.05 in {ok('PLAIN', .05):.2f}")
RULES = ['light', 'heavy', 'reach100', 'reach50', 'reach400', 'l1', 'l10']
def judge(f, Q, read, rule='main', got=None, **kw):
    """numbers of one row; of the action's two programs the weaker evidence counts"""
    s = EXTRA[read]; a = got or [miss(f, q, read, kw.get('tilt', 'sdss'), kw.get('size', True)) for q in Q]; e, Z = np.array([x for x, z in a]), [z for x, z in a]; c = np.array([np.median(z) for z in Z]); W_ = [places(p, f, rule, Q, read) for p in ('one', 'two')]
    if read == 'one': o = [min((ln_odds(e, Z, w[k], s) for w in W_), key=abs) for k in ('KIND', 'PLAIN')]; return o, f'{len(Q):3d} discs, middle {np.median(e - c):+.3f} | ln odds, law over the action: KIND {o[0]:+.2f}, PLAIN {o[1]:+.2f}', a
    k = int((e - c < SLOW_).sum()); p0 = slow_chance(Z, s); ch = {z: [slow_chance(Z, s, w[z]) for w in W_] for z in ('KIND', 'PLAIN')}; P = [max(atmost(k, q) for q in ch[z]) for z in ('KIND', 'PLAIN')]; many = 1 - atmost(k - 1, p0) if k else 1.
    return [k, *P, many], f'{len(Q):3d} discs, middle {np.median(e - c):+.3f} | {k} slow; expected law {p0.sum():.1f}, KIND {min(q.sum() for q in ch["KIND"]):.1f}, PLAIN {min(q.sum() for q in ch["PLAIN"]):.1f}; chance of so few under KIND {P[0]:.2g}, PLAIN {P[1]:.2g}, of so many under the law {many:.2g}', a
def shifted(Q, dm=0., scale=1.):
    o = []
    for q in Q: q = dict(q); q['ms'] += dm + 2 * np.log10(scale); q['mh'] += 2 * np.log10(scale); q['mb'] = np.log10(10**q['ms'] + 1.33 * 10**q['mh']); q['D'] *= scale; q['Re'] *= scale; q['reach'] *= scale; q['Rp'] *= scale; o.append(q)
    return o
def light_mass(Q): return [dict(q, ms=q['mT'], mb=np.log10(10**q['mT'] + 1.33 * 10**q['mh'])) for q in Q]
if __name__ == '__main__' and todo[0] == 'dry':      # known answers: discs outside Virgo put 0.9 Mpc from M87 in thought. As they are: the law. Slowed by the action's own loss: the action
    T = pd.read_csv(E_ / 'rubins.csv'); G = T[~T.in55 & ((T.Rp > 1460) | (T.D > 20)) & (T.inc > 40) & (T.reach >= 1.5)].to_dict('records'); G = [dict(q, Rp=600.) for q in G]
    for read in ('one', 'two'):
        o, s_, a = judge('canonical', G, read); print('as they are,', read, s_, flush=True)
        for rule in ('main', 'reach400'): L = [loss('two', 'canonical', rule, 9., .8 * q['reach'])[3] for q in G]; H9 = [dict(q, mb=9.) for q in G]; b = [(x + l, z) for (x, z), l in zip(a, L)]; print(f'   {rule}: read as if 1e9 Msun, untouched:', judge('canonical', H9, read, rule, a)[1]); print(f'   {rule}: the same slowed by {np.median(L):+.2f}:', judge('canonical', H9, read, rule, b)[1], flush=True)
if __name__ == '__main__' and todo[0] == 'read':
    read, f = todo[1:3]; js = {}; Q = virgo(); one = lambda n, o: (js.update({n: o[0]}), print(f'{f:9s} {read} | {n:34s} {o[1]}', flush=True)); main = judge(f, Q, read); one('MAIN', main)
    for n, q, kw in (('up to 10^10', virgo(high=10.), {}), ('up to 10^9.5', virgo(high=9.5), {}), ('curve to 2.5 kpc or more', virgo(reach=2.5), {}), ('tilt 55 to 85', virgo(tilt=55.), {}), ("Rubin's tilt", Q, dict(tilt='rubin')), ('usual sizes', Q, dict(size=False)), ('lighter star masses (first scale)', light_mass(Q), {}), ('star masses 0.15 dex up', shifted(Q, .15), {}), ('Virgo 5 per cent nearer', shifted(Q, 0, .95), {}), ('Virgo 5 per cent farther', shifted(Q, 0, 1.05), {}), ('with small discs the 55 leave out', virgo(more=True), {})): one(n, judge(f, q, read, **kw))
    for r in RULES: one('rule ' + r, judge(f, Q, read, r, main[2]))
    json.dump(js, open(H_ / f'read_{read}_{f}.json', 'w'), indent=0)
    if f == 'canonical':
        w = places('two', f, 'main', Q, read)['PLAIN']; print('each disc: name, mass, kpc on the sky from M87, reach kpc, tilt, miss less that of its like, change the action asks for if inside')
        for i in np.argsort([q['mb'] for q in Q]): q = Q[i]; print(f"   {q['name']:6s} {q['mb']:5.2f} {q['Rp']:5.0f} {q['reach']:4.1f} {q['inc']:3.0f} {main[2][i][0] - np.median(main[2][i][1]):+.3f} {(w[0][i] * w[1][i]).sum():+.3f}")
if __name__ == '__main__' and todo[0] == 'grade':
    for f in A0:
        a, b = [json.load(open(H_ / f'read_{n}_{f}.json')) for n in ('one', 'two')]; w = {k: 'RULED OUT' if a[k][0] >= 4.5 and b[k][1] <= .05 else 'HARD PRESSED' if a[k][1] >= 4.5 and b[k][2] <= .00135 else 'SEEN' if a[k][0] <= -4.5 and b[k][3] <= .00135 else 'CANNOT TELL' for k in a}
        d = [k for k in w if not k.startswith('rule') and w[k] != w['MAIN']]; print(f"== {f}: {w['MAIN']}" + (', FRAGILE: ' + '; '.join(f'{k} {w[k]}' for k in d) if d else ', no row of the data changes it')); [print(f'   {k:36s} {v}') for k, v in w.items()]
