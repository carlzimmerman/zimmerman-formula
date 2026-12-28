"""Do small hydrogen discs inside Virgo turn as slowly as the local action says? (LINE_VIRGO.md)
python3 discs.py count | forecast | power | read <one|two>
count and forecast open no line width; power opens those of discs OUTSIDE Virgo only; read opens Virgo's.
Discs: ALFALFA (Haynes and others 2018) with star masses and axis ratios of Durbala and others 2020. Line: ../../../../../../../closure_2026_12_24/OPD1's disc and line builder (stars and hydrogen of the disc itself, turned by the law, seen at its tilt)."""
import os, pathlib, sys
import numpy as np, pandas as pd
from scipy.interpolate import RegularGridInterpolator as RI
H = pathlib.Path(__file__).resolve().parent; R0 = H.parents[7]; W = R0 / '_external_data' / 'one_pull_settled_weigh'; mine = sys.argv[1:]; sys.argv = ['x']; D_ = R0 / 'closure_2026_12_24' / 'OPD1_outside_pull_on_discs'; sys.path.insert(0, str(D_)); os.chdir(D_); import opd1_lib as O; os.chdir(H)
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}; C = 299792.458; X = np.array([9., 9.5, 10., 10.5, 11.]); RAD = np.array([2., 3., 4.5, 7., 10., 15., 20., 30.]); DS = np.array([2500., 1750., 1250., 900., 600., 400.]); LS, LH = np.arange(6., 11.6, .5), np.arange(7.5, 10.6, .5); SI = np.array([.7, .8, .9, 1.]); DV = 16.5; M87 = 187.706, 12.391; R200 = {'main': 1.46, 'light': 1.0, 'heavy': 1.77}
def rd(n):
    l = [x.rstrip('\n').split('\t') for x in open(R0 / 'real_research' / 'data' / n) if not x.startswith('#') and x.strip()]; return pd.DataFrame(l[3:], columns=l[0]).apply(lambda q: pd.to_numeric(q.str.strip(), errors='coerce'))
xyz = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
def table(light='logMsT', widths=False):
    """every ALFALFA disc of code 1 with star mass, axis ratio, tilt 45 to 85 degrees; Virgo's own put at 16.5 Mpc. Without widths the two columns are thrown away at once"""
    h, a, b = rd('alfalfa_a100_haynes2018.tsv'), rd('alfalfa_sdss_durbala2020_t1.tsv'), rd('alfalfa_sdss_durbala2020_t2.tsv'); d = h.merge(a[['AGC', 'RAJ2000', 'DEJ2000', 'b/a']], on='AGC').merge(b[['AGC', 'logMsT', 'logMsM']], on='AGC'); d = d[(d.HI == 1) & d.logMHI.notna() & d[light].notna() & d['b/a'].notna()].copy()
    if not widths: d = d.drop(columns=['W50', 'W20', 'e_W50', 'SNR'])
    d['inc'] = np.degrees(np.arccos(np.sqrt(np.clip((d['b/a']**2 - .04) / .96, 0, 1)))); d = d[(d.inc >= 45) & (d.inc <= 85)].copy(); u = xyz(d.RAJ2000.values, d.DEJ2000.values); d['sep'] = np.degrees(np.arccos(np.clip(u @ xyz(*[np.array([q]) for q in M87])[0], -1, 1)))
    d['own'] = d.Dist.between(15.5, 18.) & (d.sep < 12) & (d.Vhel < 3000); D = np.where(d.own, DV, d.Dist); up = 2 * np.log10(D / d.Dist); d['D'] = D; d['ms'], d['mh'] = d[light] + up, d.logMHI + up; d['mb'] = np.log10(10**d.ms + 1.33 * 10**d.mh); d['Rp'] = np.radians(d.sep) * DV * 1e3; d['sin'] = np.sin(np.radians(d.inc)); d['u'] = list(u); return d.reset_index(drop=True)
_g = {}
def widths(f, how, loss=None):
    """log line width on (stars, hydrogen, sine of tilt); loss = change of log pull (function of ordinary mass and radius)"""
    o = np.zeros((len(LS), len(LH), len(SI))); a = A0[f] / O.A0C
    for i, s in enumerate(LS):
        for j, h in enumerate(LH):
            R, w, y = O.curve(s, h); g = y / 2 + np.sqrt(y * y / 4 + a * y); g = g if loss is None else g * 10**loss(np.log10(10**s + 1.33 * 10**h), R)
            for k, z in enumerate(SI): o[i, j, k] = np.log10(O.width(R, w, np.sqrt(g * O.AK * R), how, sin=z))
    return o
def at(o, d): c = lambda v, a: np.clip(v, a[0], a[-1]); return RI((LS, LH, SI), o)(np.c_[c(d.ms, LS), c(d.mh, LH), c(d['sin'], SI)])
def expect(f, d, how):
    if (f, how) not in _g: _g[f, how] = widths(f, how)
    return at(_g[f, how], d)
def fall(prog, f, row, how=.5):
    """change of log width for each of the six distances from the middle"""
    k = prog, f, row, how
    if k not in _g:
        t = np.array([np.load(W / f'vir_{prog}_{f}_{row}_{x:g}.npz')['each'] for x in X]); t = np.where(np.isfinite(t), t, 0.); base = widths(f, how); o = []      # a place left out counts as no loss
        for n in range(len(DS)): I = RI((X, np.log(RAD)), t[:, n]); o.append(widths(f, how, lambda mb, R, I=I: I(np.c_[np.full(len(R), np.clip(mb, 9, 11)), np.log(np.clip(R, 2, 30))])) - base)
        _g[k] = o
    return _g[k]
def forecast(prog, f, row, d, how=.5):
    """each disc's change of log width, averaged over where along the line of sight it can be: PLAIN three in four within 2.5 Mpc, crowding towards the middle; KIND one in two, hardly crowding. The rest: no change"""
    v = np.array([at(o, d) for o in fall(prog, f, row, how)]); z = np.linspace(0, 2500, 251); r = np.sqrt(d.Rp.values[:, None]**2 + z**2); out = []
    for rc, part in ((500., .75), (1500., .5)): w = (1 + (r / rc)**2)**-1.5 * (r < 2500); m = np.array([np.interp(q, DS[::-1], v[::-1, i]) for i, q in enumerate(r)]); out.append(part * (w * m).sum(1) / w.sum(1))
    return out
def sets(d, row='main', low=9., high=11., tilt=45.):
    """Virgo inside r200 on the sky; and discs far from every cluster, 15 to 100 Mpc, whose hydrogen would still be seen if the line were 0.2 dex broader than the law asks"""
    if 'zones' not in sys.modules.get('true_clusters', object).__class__.__name__ and str(H.parents[2] / 'zones') not in sys.path: sys.path.insert(0, str(H.parents[2] / 'zones'))
    import true_clusters as TC
    k = d.mb.between(low, high) & (d.inc >= tilt); V = d[k & d.own & (d.Rp < R200[row] * 1e3)]; K = TC.clusters(); u = np.array(d.u.tolist()); p = TC.place(u, d.Vhel.values, K, 3)[0]; w = expect('canonical', d, .5) + .2; lim = np.where(w < 2.5, .5 * w - 1.207, w - 2.457); far = k & (p > 4) & d.D.between(15, 100) & ~((d.sep < 15) & (d.Vhel < 3500)) & (np.log10(d.HIflux) > lim); return V.reset_index(drop=True), d[far].reset_index(drop=True)
def like(V, F, n=40):
    """for each Virgo disc the n far discs nearest to it in stars, hydrogen and tilt"""
    s = lambda q: np.c_[q.ms / .3, q.mh / .3, q['sin'] / .1]; a, b = s(V), s(F); return np.argsort(((a[:, None] - b[None])**2).sum(2), 1)[:, :n]
def rob(A, y, k=1.5):
    w = np.ones(len(y))
    for _ in range(60): p = np.linalg.solve((A.T * w) @ A, (A.T * w) @ y); r = y - A @ p; s = 1.4826 * np.median(np.abs(r - np.median(r))); w = np.minimum(1, k * s / np.maximum(np.abs(r), 1e-9))
    return p, s
def first(V, F, ev, ef):
    """reading one: one robust fit of all discs, misses of log width against stars, hydrogen, tilt and "is in Virgo" """
    T = pd.concat([V, F]); y = np.r_[ev, ef]; a, b, c = T.ms - 9., T.mh - 9., T['sin'] - .9; i = np.r_[np.ones(len(V)), np.zeros(len(F))]; return rob(np.c_[i, np.ones(len(T)), a, b, c, a * a, b * b, a * b], y)[0][0]
def second(V, F, ev, ef, n=40): return float(np.median(ev - np.median(ef[like(V, F, n)], 1)))      # reading two: each disc against its like, then the middle one
def mock(V, F, ef, how, times=200, seed=1):
    """error: far discs, like Virgo's in stars, hydrogen and tilt, read as if they were Virgo's"""
    g = np.random.default_rng(seed); L = like(V, F, 25); o = []
    for _ in range(times): j = np.unique(L[np.arange(len(V)), g.integers(0, 25, len(V))]); m = np.ones(len(F), bool); m[j] = False; o.append(how(F.iloc[j], F[m], ef[j], ef[m]))
    return float(np.std(o)), float(np.mean(o))
def miss(f, d, col, how): return np.log10(d[col].values / (1 + d.Vhel.values / C)) - expect(f, d, how)
def ways(prog, f, row, d, how):
    """for each disc: changes of log width at 60 places along the line of sight and their weights, PLAIN and KIND (as in forecast), and the share that is inside at all"""
    v = np.array([at(o, d) for o in fall(prog, f, row, how)]); z = (np.arange(60) + .5) / 60 * 2500; r = np.sqrt(d.Rp.values[:, None]**2 + z**2); m = np.array([np.interp(q, DS[::-1], v[::-1, i]) for i, q in enumerate(r)]); o = {}
    for n, rc, part in (('PLAIN', 500., .75), ('KIND', 1500., .5)): w = (1 + (r / rc)**2)**-1.5 * (r < 2500); o[n] = m, w / w.sum(1)[:, None], part
    return o
WIDE = .035; OUT_ = .02; OFF = np.linspace(-.06, .06, 25)
def bell(e, like_e):
    """how likely a miss e is for a disc like these: their own misses, each a bell of 0.035 dex, and 2 per cent for anything at all"""
    e = np.asarray(e); return (1 - OUT_) * np.exp(-.5 * ((e[..., None] - like_e) / WIDE)**2).mean(-1) / (WIDE * 2.5066) + OUT_ * np.exp(-.5 * (e / .5)**2) / (.5 * 2.5066)
def odds(ev, near, way):
    """ln of likelihood, law kept in all against the rule: positive = the law. One common offset (Virgo's distance, lost gas) of 0.02 dex is let free in both"""
    m, w, part = way; out = []; prior = -.5 * (OFF / .02)**2; L0, L1 = [], []
    for s in OFF: p0 = np.array([bell(e - s, q) for e, q in zip(ev, near)]); p1 = np.array([(bell(e - s - a, q) * b).sum() for e, q, a, b in zip(ev, near, m, w)]); L0.append(np.log(p0).sum()); L1.append(np.log((1 - part) * p0 + part * p1).sum())
    return float((L0 + prior).max() - (L1 + prior).max())
SLOW = -.15
def slow(ev, near): return int((ev - np.median(near, 1) < SLOW).sum())
def chance(near, way=None):
    """for each disc the chance to lie 0.15 dex under its like, under the law or under the rule"""
    c = np.median(near, 1)[:, None]; F0 = lambda y: (near - c < y[..., None]).mean(-1) if y.ndim == 2 else (near - c < y).mean(1)
    p0 = (near - c < SLOW).mean(1)
    if way is None: return p0
    m, w, part = way; return (1 - part) * p0 + part * np.array([sum(b * (q - z < SLOW - a).mean() for a, b in zip(mm, ww)) for q, z, mm, ww in zip(near, c[:, 0], m, w)])
def atmost(k, p):
    """chance of k or fewer among discs of unequal chance"""
    o = np.array([1.])
    for q in p: o = np.convolve(o, [1 - q, q])
    return float(o[:k + 1].sum())
if __name__ == '__main__':
    if mine[0] == 'count':
        d = table()
        for r in R200: V, F = sets(d, r); print(f'{r}: Virgo inside {R200[r]} Mpc on the sky, 10^9 to 10^11 Msun of ordinary matter: {len(V)} discs; by mass ' + ' '.join(f'{int(((V.mb >= a) & (V.mb < a + .5)).sum())}' for a in X[:-1]) + f'; far from every cluster {len(F)}; hydrogen radius of Virgo\'s, kpc, middle and range ' + ' '.join(f'{q:.1f}' for q in np.quantile(10**(.506 * V.mh - 3.293) / 2, [.5, .1, .9])) + f'; hydrogen over stars, middle {np.median(V.mh - V.ms):+.2f}, like far discs {np.median((F.mh - F.ms).values[like(V, F, 25)]):+.2f} dex')
        print('10^8.5 to 10^9 beside: ' + str(len(sets(d, low=8.5, high=9.)[0])))
    if mine[0] == 'forecast':
        d = table()
        for f in A0:
            for r in ('main', 'light', 'heavy', 'reach100', 'reach50', 'reach400', 'l1', 'l10'):
                V, _ = sets(d, r if r in R200 else 'main')
                for p in ('one', 'two', 'old') if r in R200 else ('one', 'two'): a, b = forecast(p, f, r, V); s = V.mb < 10; print(f'{f:9s} {r:9s} {p}: {len(V)} discs, change of log width PLAIN {a.mean():+.3f} KIND {b.mean():+.3f} | under 10^10 {a[s].mean():+.3f} {b[s].mean():+.3f}, above {a[~s].mean():+.3f} {b[~s].mean():+.3f}', flush=True)
    if mine[0] == 'power':
        d = table(widths=True); d.loc[d.own | ((d.sep < 15) & (d.Vhel < 3500)), ['W50', 'W20', 'e_W50', 'SNR']] = np.nan
        for low in (9., 8.5):
            V, F = sets(d, low=low); near_ = like(V, F, 150)
            for f in A0:
                for n, col, how in (('one', 'W50', .5), ('two', 'W20', .2)):
                    ef = miss(f, F, col, how); ef = np.where(np.isfinite(ef), ef, np.nanmedian(ef)); Q = ef[near_]; way = ways('two', f, 'main', V, how); g = np.random.default_rng(4); res = {}
                    for world in ('law', 'KIND', 'PLAIN'):
                        s = []
                        for _ in range(60 if n == 'one' else 300):
                            j = g.integers(0, 150, len(V)); e = Q[np.arange(len(V)), j] + g.normal(0, .02)
                            if world != 'law': m, w, part = way[world]; k = np.array([g.choice(60, p=x) for x in w]); e = e + (g.random(len(V)) < part) * m[np.arange(len(V)), k]
                            s.append(odds(e, Q, way['KIND']) if n == 'one' else slow(e, Q))
                        res[world] = np.quantile(s, [.05, .5, .95])
                    say = lambda q: ' '.join(f'{x:.1f}' for x in q); more = '' if n == 'one' else f'; expected law {chance(Q).sum():.1f}, KIND {chance(Q, way["KIND"]).sum():.1f}, PLAIN {chance(Q, way["PLAIN"]).sum():.1f}; chance of the law\'s middle count or fewer under KIND {atmost(int(res["law"][1]), chance(Q, way["KIND"])):.1e}'
                    print(f'from 10^{low:g}, {len(V)} discs, {f:9s} reading {n}, ' + ('ln odds law over KIND' if n == 'one' else 'discs 0.15 dex under their like') + ', made-up Virgos (5, 50, 95 per cent): ' + '; '.join(f'if {k} {say(q)}' for k, q in res.items()) + more, flush=True)
    if mine[0] == 'read':
        n = mine[1]; col, how = {'one': ('W50', .5), 'two': ('W20', .2)}[n]; d = table(widths=True); d2 = table('logMsM', True); u = np.array(d.u.tolist())
        near = lambda q: np.array([((np.arccos(np.clip(u @ v, -1, 1)) < np.radians(4 / 60)) & (np.abs(d.Vhel.values - c) < 300)).sum() < 2 for v, c in zip(q.u, q.Vhel)]); half = lambda q: q.Rp.values < 730; moved = lambda k: d.assign(ms=d.ms + 2 * np.log10(k) * d.own, mh=d.mh + 2 * np.log10(k) * d.own, mb=d.mb + 2 * np.log10(k) * d.own)
        def judge(f, V, F, c_, h_, rule='main', progs=('one', 'two')):
            """the weaker of the two programs' evidence; reading one: ln odds of the law over KIND, over PLAIN; reading two: count of slow discs, chance of so few under KIND, PLAIN, and of so many under the law"""
            ev, Q = miss(f, V, c_, h_), miss(f, F, c_, h_)[like(V, F, 150)]; W_ = [ways(p, f, rule, V, h_) for p in progs]
            if n == 'one':
                o = [min((odds(ev, Q, w[k]) for w in W_), key=abs) for k in ('KIND', 'PLAIN')]; return o, f'shift of all {first(V, F, ev, miss(f, F, c_, h_)):+.3f} | ln odds, law over the rule: KIND {o[0]:+.1f}, PLAIN {o[1]:+.1f}'
            k = slow(ev, Q); p0 = chance(Q); P = [max(atmost(k, chance(Q, w[z])) for w in W_) for z in ('KIND', 'PLAIN')]; many = 1 - atmost(k - 1, p0) if k else 1.; return (k, *P, many), f'shift of the middle disc {second(V, F, ev, miss(f, F, c_, h_)):+.3f} | {k} slow discs; expected if the law is kept {p0.sum():.1f}, KIND {min(chance(Q, w["KIND"]).sum() for w in W_):.1f}, PLAIN {min(chance(Q, w["PLAIN"]).sum() for w in W_):.1f}; chance of so few under KIND {P[0]:.1e}, PLAIN {P[1]:.1e}; of so many under the law {many:.1e}'
        ROW = [('MAIN', d, {}, None, 0), ('from 10^9', d, dict(low=9.), None, 0), ('from 10^8', d, dict(low=8.), None, 0), ('up to 10^10', d, dict(high=10.), None, 0), ('tilt 60 to 85', d, dict(tilt=60.), None, 0), ('inner half of r200', d, {}, half, 0), ('no other hydrogen in 4 arcmin', d, {}, near, 0), ('star masses, McGaugh', d2, {}, None, 0), ('Virgo 5 per cent nearer', moved(.95), {}, None, 0), ('Virgo 5 per cent farther', moved(1.05), {}, None, 0), ('the other width', d, {}, None, 1)]; js = {}
        for f in A0:
            for name, T, kw, pick, other in ROW:
                c_, h_ = (('W20', .2) if n == 'one' else ('W50', .5)) if other else (col, how); V, F = [q[(q[c_] > 0).values].reset_index(drop=True) for q in sets(T, **dict(dict(low=8.5), **kw))]; V = V if pick is None else V[pick(V)].reset_index(drop=True); o, s = judge(f, V, F, c_, h_); js[f'{f} | {name}'] = o; print(f'{f:9s} {n} | {name:30s} {len(V):3d} discs | {s}', flush=True)
                if name == 'MAIN': keep = V, F
            for r in ('light', 'heavy', 'reach100', 'reach50', 'reach400', 'l1', 'l10', 'old main', 'old light', 'old heavy'):
                o, s = judge(f, *keep, col, how, r.split()[-1], ('old',) if r.startswith('old') else ('one', 'two')); js[f'{f} | rule {r}'] = o; print(f'{f:9s} {n} | rule: {r:24s} {len(keep[0]):3d} discs | {s}', flush=True)
        import json; json.dump(js, open(H / f'read_{n}.json', 'w'), indent=0)
        if n == 'one':
            V, F = keep; ev, ef = [miss('canonical', q, col, how) for q in (V, F)]; m = np.median(ef[like(V, F, 150)], 1); w = ways('two', 'canonical', 'main', V, how)['PLAIN']; print('each disc, canonical: AGC, log ordinary mass, kpc from the middle on the sky, hydrogen radius kpc, tilt, miss less that of its like, change the rule asks for if it is inside'); [print(f'   {int(V.AGC[i]):7d} {V.mb[i]:5.2f} {V.Rp[i]:5.0f} {10**(.506 * V.mh[i] - 3.293) / 2:5.1f} {V.inc[i]:3.0f} {ev[i] - m[i]:+.3f} {(w[0][i] * w[1][i]).sum():+.3f}') for i in np.argsort(V.mb.values)]
    if mine[0] == 'grade':
        import json; a, b = [json.load(open(H / f'read_{n}.json')) for n in ('one', 'two')]
        def word(x, y):
            (k1, p1), (c, k2, p2, many) = x, y
            return 'RULED OUT' if k1 >= 4.5 and k2 <= .05 else 'HARD PRESSED' if p1 >= 4.5 and p2 <= .00135 else 'SEEN' if k1 <= -4.5 and many <= .00135 else 'CANNOT TELL'
        for f in A0:
            w = {k.split(' | ')[1]: word(a[k], b[k]) for k in a if k.startswith(f)}; main = w['MAIN']; data = [k for k in w if not k.startswith('rule') and w[k] != main]; print(f'== {f}: {main}' + (', FRAGILE: ' + '; '.join(f'{k} {w[k]}' for k in data) if data else ', no row of the data changes it')); [print(f'   {k:32s} {v}') for k, v in w.items()]
