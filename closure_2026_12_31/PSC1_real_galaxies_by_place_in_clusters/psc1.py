"""PSC1: do real gas discs inside clusters turn slower according to where they sit and how fast they move along the line of sight? (FROZEN_CRITERIA.md)
python3 -I psc1.py count | forecast | known | power | read | mutate | grade
count, forecast, known and power open no line width of a disc within 3 r200 of a cluster; read and mutate do.
Discs and line builder: the Virgo lane of kappa_1000 (ALFALFA, Haynes and others 2018; star masses and axis ratios, Durbala and others 2020;
OPD1's builder of a disc's line under the law, seen at its tilt). Clusters with hot gas: the zones lane's list (eRASS1, Bulbul and others 2024,
redshifts not photometric, and well-known clusters by name), and Virgo."""
import os, sys, pathlib, json
import numpy as np, pandas as pd
from scipy.interpolate import RegularGridInterpolator as RI
H = pathlib.Path(__file__).resolve().parent; R0 = H.parents[1]; ARG = sys.argv[1:]
VDIR = R0 / 'kappa_1000/the_medium/one_pull/settled/kick/weigh/local/virgo'; ZDIR = R0 / 'kappa_1000/the_medium/one_pull/settled/kick/zones'
sys.path[:0] = [str(VDIR), str(ZDIR)]; import discs as VD; import true_clusters as TC; os.chdir(H); sys.argv = ['psc1.py'] + ARG
from astropy.io import fits
O = VD.O; C = 299792.458; A0 = VD.A0; G = 4.30091e-6; KPC = 3.0857e19; H0 = 70.; FOOT = ('canonical', 'alt')
VIR = dict(name='Virgo', ra=187.706, dec=12.391, cz=1100., sig=750., r200=1460., D=16.5)      # place of M87; mean speed and spread rounded, from memory
SYS = .022; MOCKS = 300; LIKE = 150
# ---------------------------------------------------------------- clusters
def m200(r200_kpc, z=0.): return 100 * (H0 / 1e3)**2 * (.3 * (1 + z)**3 + .7) * r200_kpc**3 / G
def clusters(zmax=.065):
    """name, ra, dec, z, cz, spread, r200 (kpc), M200 (Msun), distance (Mpc); eRASS1 with M500 over 5e13 and a redshift that is not photometric, plus the zones lane's named clusters"""
    t = fits.open(R0 / '_external_data/erass1_clusters_bulbul2024/erass1cl_primary_v3.2.fits')[1].data
    ra, de, z, m, ty = [np.asarray(t[n]) for n in ('RA', 'DEC', 'BEST_Z', 'M500', 'BEST_Z_TYPE')]; ra, de, z, m = [np.asarray(q, float) for q in (ra, de, z, m)]; m = m * 1e13
    k = (z > .005) & (z < zmax) & (m > 5e13) & np.isfinite(m) & np.array([not s.strip().startswith('photo') for s in ty]); ra, de, z, m = ra[k], de[k], z[k], m[k]
    r2 = 1e3 * (1.4 * m * 4.30091e-9 / (100 * H0**2 * (.3 * (1 + z)**3 + .7)))**(1 / 3); s = 10 * H0 * np.sqrt(.3 * (1 + z)**3 + .7) * r2 / 1e3 / np.sqrt(3)
    a = np.array(list(TC.N.values())); nm = list(TC.N.keys()); d = np.arccos(np.clip(TC.xyz(ra, de) @ TC.xyz(a[:, 0], a[:, 1]).T, -1, 1)) * C * a[:, 2] / H0 * 1e3; r2n = np.sqrt(3) * a[:, 3] / 700 * 1e3
    same = ((d < .5 * r2n) & (np.abs(z[:, None] - a[:, 2]) < .004)).any(1); o = []
    for i in range(len(a)):
        if a[i, 2] < zmax: o.append(dict(name=nm[i], ra=a[i, 0], dec=a[i, 1], z=a[i, 2], cz=C * a[i, 2], sig=a[i, 3], r200=r2n[i], M=m200(r2n[i], a[i, 2]), D=C * a[i, 2] / H0))
    for i in np.flatnonzero(~same): o.append(dict(name=f'eRASS1 {ra[i]:.2f}{de[i]:+.2f}', ra=ra[i], dec=de[i], z=z[i], cz=C * z[i], sig=s[i], r200=r2[i], M=1.4 * m[i], D=C * z[i] / H0))
    return o
def gpull(r, cl, c=4.):
    """the cluster's whole pull at 3-d distance r (kpc), (km/s)^2 / kpc; NFW of concentration c"""
    mu = lambda x: np.log1p(x) - x / (1 + x); return G * cl['M'] * mu(c * r / cl['r200']) / mu(c) / np.maximum(r, 1.)**2
# ---------------------------------------------------------------- discs
def guard(d): w = VD.expect('canonical', d, .5) + .2; lim = np.where(w < 2.5, .5 * w - 1.207, w - 2.457); return np.log10(d.HIflux.values) > lim
def sample(light='logMsT', widths=False, low=8.5, high=11., tilt=45., reach=3., use_guard=True, which='all'):
    """discs within reach r200 on the sky and 3 spreads of speed of a cluster (Virgo: ALFALFA's own members at Virgo's distance, within 12 degrees),
    put at the cluster's distance; and the record's far discs. Columns added: cl (index), x = R / r200, yv = |dv| / spread, Pi = x yv"""
    d = VD.table(light, widths); K = clusters(); u = np.array(d.u.tolist()); keep = d.mb.between(low, high) & (d.inc >= tilt)
    F = VD.sets(d, low=low, high=high, tilt=tilt)[1]
    vir = d[keep & d.own].copy(); vir['cl'] = -1; vir['R'] = vir.Rp; vir['x'] = vir.R / VIR['r200']; vir['dv'] = vir.Vhel - VIR['cz']; vir['yv'] = np.abs(vir.dv) / VIR['sig']
    P = np.c_[[[q['ra'], q['dec'], q['z'], q['sig'], q['r200'] / 1e3] for q in K]]; best, w = TC.place(u, d.Vhel.values, P, wide=3)
    o = d[keep & ~d.own & ~((d.sep < 15) & (d.Vhel < 3500)) & (best < reach)].copy(); wi = w[o.index]; o['cl'] = wi
    zc = np.array([K[i]['z'] for i in wi]); Dc = np.array([K[i]['D'] for i in wi]); up = 2 * np.log10(Dc / o.Dist.values)
    o['ms'] = o[light] + up; o['mh'] = o.logMHI + up; o['mb'] = np.log10(10**o.ms + 1.33 * 10**o.mh); o['D'] = Dc
    o['R'] = best[o.index] * np.array([K[i]['r200'] for i in wi]); o['x'] = best[o.index]; o['dv'] = (o.Vhel - C * zc) / (1 + zc); o['yv'] = np.abs(o.dv) / np.array([K[i]['sig'] for i in wi])
    S = pd.concat([vir[vir.x < reach], o]) if which == 'all' else vir[vir.x < reach] if which == 'virgo' else o
    S = S.reset_index(drop=True); S['Pi'] = S.x * S.yv
    if use_guard: S = S[guard(S)].reset_index(drop=True)
    return S, F, K
def clof(S, K, i): return VIR if S.cl[i] == -1 else K[int(S.cl[i])]
# ---------------------------------------------------------------- what each reading forecasts
LS, LH, SI = np.arange(6., 11.6, .5), np.arange(7.5, 10.6, .5), np.array([.7, .8, .9, 1.]); LE = np.linspace(-3.5, .5, 9)
toN = lambda x: x * x / (1 + x)                  # actual pull -> the Newtonian one that the law turns into it (in a0)
def nu(y): return .5 + np.sqrt(.25 + 1 / y)
def nu_cm22(z, e, b=1.1, g=1.2):
    """boost of a disc of own ordinary pull z in an outside Newtonian pull e (both in a0); Chae and Milgrom 2022, eq. 15, with the law's own nu"""
    if e <= 0: return nu(z)
    Y = np.sqrt(z * z + (b * e)**2); n = nu(Y); nh = -1 / (Y * n * np.sqrt(1 + 4 / Y)); return n * (1 + np.tanh(b * e / z)**g * nh / 3)
def nu_c20(z, eN):
    """the same by Chae and others 2020, eq. 6, as OPD1's c20 writes it: that formula takes the ACTUAL outside pull, so the Newtonian eN is turned into it first (eN nu(eN))"""
    e = eN * nu(eN) if eN > 0 else 0.; A, B = e * (1 + e / 2) / (1 + e), 1 + e; h = .5 - A / z; return h + np.sqrt(h * h + B / z)
_G = {}
def grids(f, how=.5, form='cm22'):
    """change of log width on (stars, hydrogen, sine of tilt, log outside Newtonian pull): outside pull against none; and Newton on ordinary matter alone against the law"""
    k = f, how, form
    if k in _G: return _G[k]
    a = A0[f] / O.A0C; E = np.zeros((len(LS), len(LH), len(SI), len(LE))); N = np.zeros((len(LS), len(LH), len(SI))); fn = nu_cm22 if form == 'cm22' else nu_c20
    for i, s in enumerate(LS):
        for j, h in enumerate(LH):
            R, w, y = O.curve(s, h); z = y / a; V0 = np.sqrt(y * nu(z) * O.AK * R); VN = np.sqrt(y * O.AK * R)
            for m, si in enumerate(SI):
                w0 = O.width(R, w, V0, how, sin=si); N[i, j, m] = np.log10(O.width(R, w, VN, how, sin=si) / w0)
                for l, e in enumerate(LE): E[i, j, m, l] = np.log10(O.width(R, w, np.sqrt(y * fn(z, 10**e) * O.AK * R), how, sin=si) / w0)
    _G[k] = RI((LS, LH, SI, LE), E), RI((LS, LH, SI), N); return _G[k]
def cl3(S): c = lambda v, a: np.clip(v, a[0], a[-1]); return np.c_[c(S.ms.values, LS), c(S.mh.values, LH), c(S['sin'].values, SI)]
def full_loss(S, f, how=.5): return grids(f, how)[1](cl3(S))
DEPRO = {'PLAIN': (3., 2.5), 'KIND': (1.5, 3.5)}    # concentration of where discs are, and how far out (r200) they may be along the line of sight
def p2(S, K, f, how=.5, form='cm22', source='actual', depro='PLAIN', c=4., vmass=1.):
    """reading 2: each disc's change of log width from the cluster's pull at its place, averaged along the line of sight"""
    E, _ = grids(f, how, form); a_ = A0[f] * KPC / 1e6; cg, L = DEPRO[depro]; X = cl3(S); o = np.zeros(len(S))
    for i in range(len(S)):
        cl = dict(clof(S, K, i)); R = S.R[i]
        if cl['name'] == 'Virgo' and vmass != 1.: cl['r200'] = VIR['r200'] * vmass**(1 / 3)
        cl['M'] = m200(cl['r200'], cl.get('z', 0.))
        zz = np.linspace(0, L * cl['r200'], 400); r = np.sqrt(R * R + zz * zz); rs = cl['r200'] / cg; w = (r < L * cl['r200']) / ((r / rs) * (1 + r / rs)**2)
        if w.sum() == 0: r, w = np.array([R]), np.array([1.])
        x = gpull(r, cl, c) / a_; e = {'actual': toN(x), 'ordinary': x / 6.41, 'newtonian': x}[source]
        v = E(np.c_[np.repeat(X[i:i + 1], len(r), 0), np.clip(np.log10(np.maximum(e, 1e-9)), LE[0], LE[-1])]); v = np.where(e < 10**LE[0], 0., v); o[i] = (w * v).sum() / w.sum()
    return o
SHARE = {'PLAIN': (.6, .3, .1), 'KIND': (.3, .15, .05)}    # share of discs that have passed the middle, by Pi = x yv: under 0.1, 0.1 to 0.4, over 0.4
def p3(S, f, how=.5, share='PLAIN'):
    s = SHARE[share]; z = np.where(S.Pi < .1, s[0], np.where(S.Pi < .4, s[1], s[2])); return z * full_loss(S, f, how)
# ---------------------------------------------------------------- the reading
def far_e(F, f, col, how):
    """each far disc's miss less the middle miss of its 150 like far discs (itself left out), and the 25 far discs most like each"""
    from scipy.spatial import cKDTree
    m = VD.miss(f, F, col, how); s = lambda q: np.c_[q.ms / .3, q.mh / .3, q['sin'] / .1]; a = s(F); L = cKDTree(a).query(a, LIKE + 1)[1][:, 1:]; return m - np.median(m[L], 1), m
def shortfall(S, F, mF, f, col, how): return VD.miss(f, S, col, how) - np.median(mF[VD.like(S, F, LIKE)], 1)
def fit(y, P2, P3):
    A = np.c_[np.ones(len(y)), P2, P3]; p, s = VD.rob(A, y); return p
def stat_S(y, S): return float(np.median(y[S.x.values < 1]))
def mocks(S, F, eF, P2, P3, add=None, times=MOCKS, seed=7):
    """made-up cluster samples: each cluster disc replaced by one of its 25 likest far discs (law kept, no cluster); add = forecast to put in"""
    g = np.random.default_rng(seed); L = VD.like(S, F, 25); o = []
    for _ in range(times):
        y = eF[L[np.arange(len(S)), g.integers(0, 25, len(S))]] + (0 if add is None else add); o.append([*fit(y, P2, P3), stat_S(y, S)])
    return np.array(o)
def word(b, sb, Sv, sS, fS):
    """b, its error; S, its error (with the common 0.022), the reading's forecast of S"""
    shape_out, mean_out = b + 3 * sb < 1, Sv > fS + 2 * sS
    if shape_out and mean_out: return 'RULED OUT'
    if shape_out or Sv > fS + 3 * sS: return 'HARD PRESSED'
    if b - 3 * sb > 0: return 'SEEN' if abs(b - 1) < 2 * sb else 'A LOSS, NOT AS FORECAST'
    return 'CANNOT TELL'
def word1(b2, s2, b3, s3, Sv, sS): return 'NOT SEEN TO FAIL' if abs(b2) < 3 * s2 and abs(b3) < 3 * s3 and abs(Sv) < 3 * sS else 'PRESSED'
# ---------------------------------------------------------------- main
FORMS2 = [('main', {}), ('KIND', dict(depro='KIND')), ('ordinary source', dict(source='ordinary')), ('Newtonian source', dict(source='newtonian')), ('c20 form', dict(form='c20')), ('Virgo 1.1e14', dict(vmass=1.1 / 3.6)), ('Virgo 6.4e14', dict(vmass=6.4 / 3.6)), ('c = 7', dict(c=7.))]
ROWS = [('MAIN', {}, ('W50', .5)), ('the other width', {}, ('W20', .2)), ('star masses, McGaugh', dict(light='logMsM'), ('W50', .5)), ('Virgo only', dict(which='virgo'), ('W50', .5)),
        ('other clusters only', dict(which='others'), ('W50', .5)), ('from 10^9', dict(low=9.), ('W50', .5)), ('tilt 60 to 85', dict(tilt=60.), ('W50', .5)), ('no guard on cluster discs', dict(use_guard=False), ('W50', .5)), ('within 2 r200', dict(reach=2.), ('W50', .5))]
def say(*a): print(*a, flush=True)
if __name__ == '__main__':
    what = ARG[0]
    if what == 'count':
        S, F, K = sample(); say(f'{len(K)} clusters with hot gas nearer than z 0.065 (photometric redshifts left out), and Virgo; far discs {len(F)}')
        for nm, q in (('all', S), ('Virgo', S[S.cl == -1]), ('others', S[S.cl != -1])):
            say(f'{nm:7s} {len(q):4d} discs within 3 r200 | inside 1 r200 {int((q.x < 1).sum())}, 1 to 2 {int(q.x.between(1, 2).sum())}, 2 to 3 {int((q.x >= 2).sum())} | Pi under 0.1 {int((q.Pi < .1).sum())}, 0.1 to 0.4 {int(q.Pi.between(.1, .4).sum())}, over 0.4 {int((q.Pi > .4).sum())} | ordinary mass middle {q.mb.median():.2f}')
        cs = S[S.cl != -1].cl.value_counts(); say('discs per cluster: ' + ', '.join(f'{K[int(i)]["name"]} {n}' for i, n in cs.items()))
        V0 = VD.sets(VD.table(), low=8.5)[0]; say(f'known answer K3: the Virgo lane\'s cuts give {len(V0)} discs inside 1.46 Mpc before the listed width is asked for (its reading had 55 with a width)')
    if what == 'forecast':
        S, F, K = sample(); js = {}
        for f in FOOT:
            L_ = full_loss(S, f); P3 = p3(S, f); P3k = p3(S, f, share='KIND'); inn = S.x.values < 1
            say(f'{f}: full loss (Newton on ordinary matter against the law), middle {np.median(L_):+.3f}, 10 and 90 per cent {np.quantile(L_, .1):+.3f} {np.quantile(L_, .9):+.3f}')
            say(f'   reading 3 PLAIN: middle inside 1 r200 {np.median(P3[inn]):+.3f}; Pi under 0.1 {P3[S.Pi < .1].mean():+.3f}, over 0.4 {P3[S.Pi > .4].mean():+.3f} | KIND inside {np.median(P3k[inn]):+.3f}')
            for nm, kw in FORMS2:
                P2 = p2(S, K, f, **kw); js[f'{f} | {nm}'] = P2.tolist(); say(f'   reading 2 {nm:17s}: middle inside 1 r200 {np.median(P2[inn]):+.3f}, mean {P2[inn].mean():+.3f}; x under 0.5 {P2[S.x < .5].mean():+.3f}; 2 to 3 r200 {P2[S.x >= 2].mean():+.3f}; correlation with reading 3 {np.corrcoef(P2, P3)[0, 1]:+.2f}')
        json.dump(js, open(H / 'forecast.json', 'w'))
    if what == 'known':
        a = A0['canonical']; ok = []
        z = np.logspace(-3, 1, 50); k1 = max(abs(nu_cm22(q, 0.) - nu(q)) for q in z); k1b = max(abs(nu_c20(q, 0.) - nu(q)) for q in z); say(f'K1 outside pull nothing gives the law: largest difference {k1:.1e} (cm22), {k1b:.1e} (c20)'); ok.append(k1 < 1e-9 and k1b < 1e-9)
        for f in FOOT: E, N = grids(f); vals = N.values; say(f'K1 {f}: Newton alone is narrower at every grid point: {bool((vals < 0).all())}, range {vals.min():+.3f} {vals.max():+.3f}; outside pull never widens by more than the builder\'s own noise of 0.001 dex: {bool((E.values <= 1e-3).all())} (largest {E.values.max():+.1e})'); ok.append(bool((vals < 0).all()) and bool((E.values <= 1e-3).all()))
        Ms, mpc = m200(1460.) * 1.98892e30, 3.0857e22; say(f'K2 Virgo: M200 from r200 = 1.46 Mpc and H0 = 70 is {m200(1460.):.3e} Msun (the Virgo lane rounds it to 3.6e14)'); g_si = 6.6743e-11 * Ms / (1.46 * mpc)**2; g_pr = gpull(np.array([1460.]), dict(VIR, M=m200(1460.)))[0] * 1e6 / KPC; say(f'K2 Virgo\'s pull at r200, SI {g_si:.4e} m/s^2, program {g_pr:.4e}, ratio {g_pr / g_si:.4f}; in canonical a0 {g_si / a:.3f}'); ok.append(abs(g_pr / g_si - 1) < .01)
        say('K3: see count.out'); say('K4 and K5: see power.out'); say('known answers K1, K2: ' + ('PASS' if all(ok) else 'FAIL'))
    if what == 'power':
        d = VD.table(widths=True); S, F, K = sample()
        Fw = VD.sets(d, low=8.5)[1]; assert len(Fw) == len(F) and (Fw.AGC.values == F.AGC.values).all(); fc = json.load(open(H / 'forecast.json'))
        for f in FOOT:
            eF, mF = far_e(Fw, f, 'W50', .5); say(f'== {f}: far discs {len(Fw)}; K5 middle of their own shortfall {np.median(eF):+.4f} (line: within 0.005)')
            P2 = np.array(fc[f'{f} | main']); P3 = p3(S, f); P3k = p3(S, f, share='KIND')
            for nm, add in (('law kept', None), ('reading 2 PLAIN', P2), ('reading 3 PLAIN', P3), ('reading 2 KIND', np.array(fc[f'{f} | KIND'])), ('reading 3 KIND', P3k)):
                M = mocks(S, F.assign(), eF, P2, P3, add); q = lambda j: f'{np.median(M[:, j]):+.3f} +- {M[:, j].std():.3f}'; say(f'   {nm:16s}: offset {q(0)} | b2 {q(1)} | b3 {q(2)} | S inside 1 r200 {q(3)}')
            M0 = mocks(S, F, eF, P2, P3); s2, s3 = M0[:, 1].std(), M0[:, 2].std(); sS = np.hypot(M0[:, 3].std(), SYS)
            for nm, add, j in (('reading 2 PLAIN', P2, 1), ('reading 3 PLAIN', P3, 2)):
                Ma = mocks(S, F, eF, P2, P3, add, seed=11); fS = stat_S(add, S); w0 = [word(m[j], s2 if j == 1 else s3, m[3], sS, fS) for m in M0]; wa = [word(m[j], s2 if j == 1 else s3, m[3], sS, fS) for m in Ma]
                say(f'   power, {nm}: if the law is kept, words {pd.Series(w0).value_counts().to_dict()}; if {nm} is true, words {pd.Series(wa).value_counts().to_dict()}')
    if what in ('read', 'mutate'):
        js = {}
        for f in FOOT:
            for nm, kw, (col, how) in ROWS:
                S, F, K = sample(widths=True, **kw); S = S[(S[col] > 0).values].reset_index(drop=True); F = F[(F[col] > 0).values].reset_index(drop=True)
                eF, mF = far_e(F, f, col, how); y = shortfall(S, F, mF, f, col, how); P3 = p3(S, f, how)
                for fn, fk in (FORMS2 if nm == 'MAIN' else FORMS2[:1]):
                    P2 = p2(S, K, f, how, **fk); P3u = P3 if fn != 'KIND' else p3(S, f, how, 'KIND')
                    if what == 'mutate': y_ = y + P2
                    else: y_ = y
                    b = fit(y_, P2, P3u); M0 = mocks(S, F, eF, P2, P3u); s = M0[:, :3].std(0); Sv = stat_S(y_, S); sS = np.hypot(M0[:, 3].std(), SYS)
                    w2 = word(b[1], s[1], Sv, sS, stat_S(P2, S)); w3 = word(b[2], s[2], Sv, sS, stat_S(P3u, S)); w1 = word1(b[1], s[1], b[2], s[2], Sv, sS)
                    key = f'{f} | {nm} | {fn}'; js[key] = dict(n=len(S), offset=b[0], b2=b[1], s2=s[1], b3=b[2], s3=s[2], S=Sv, sS=sS, f2=stat_S(P2, S), f3=stat_S(P3u, S), w1=w1, w2=w2, w3=w3)
                    say(f'{f:9s} | {nm:26s} | {fn:17s} | {len(S):3d} discs | offset {b[0]:+.3f} +- {s[0]:.3f} | b2 {b[1]:+.2f} +- {s[1]:.2f} | b3 {b[2]:+.2f} +- {s[2]:.2f} | S {Sv:+.3f} +- {sS:.3f} (forecast 2: {stat_S(P2, S):+.3f}, 3: {stat_S(P3u, S):+.3f}) | words: 1 {w1}; 2 {w2}; 3 {w3}')
                if nm == 'MAIN' and what == 'read':
                    for lo, hi in ((0, .5), (.5, 1), (1, 2), (2, 3)):
                        k = (S.x >= lo) & (S.x < hi); say(f'      beside: x {lo} to {hi}: {int(k.sum())} discs, middle shortfall {np.median(y[k]) if k.any() else np.nan:+.3f}; with |dv| under the spread {np.median(y[k & (S.yv < 1)]) if (k & (S.yv < 1)).any() else np.nan:+.3f}, over {np.median(y[k & (S.yv >= 1)]) if (k & (S.yv >= 1)).any() else np.nan:+.3f}')
                    for lo, hi in ((0, .1), (.1, .4), (.4, 9)): k = (S.Pi >= lo) & (S.Pi < hi); say(f'      beside: Pi {lo} to {hi}: {int(k.sum())} discs, middle shortfall {np.median(y[k]):+.3f}')
                    hm = np.array([m200(clof(S, K, i)['r200']) for i in range(len(S))]); k = hm > np.median(hm); say(f'      beside: heavier half of clusters by disc {np.median(y[k]):+.3f}, lighter half {np.median(y[~k]):+.3f}')
                    pd.DataFrame(dict(AGC=S.AGC, cluster=[clof(S, K, i)['name'] for i in range(len(S))], mb=S.mb, x=S.x, yv=S.yv, Pi=S.Pi, shortfall=y, P2=P2 if fn == 'main' else p2(S, K, f, how), P3=P3)).round(4).to_csv(H / f'discs_{f}.csv', index=False)
        json.dump(js, open(H / f'{what}.json', 'w'), indent=0)
    if what == 'grade':
        r = json.load(open(H / 'read.json'))
        for f in FOOT:
            m = r[f'{f} | MAIN | main']; say(f'== {f}: reading 1 {m["w1"]}; reading 2 {m["w2"]}; reading 3 {m["w3"]}')
            for w in ('w1', 'w2', 'w3'):
                rows = [k.split(' | ')[1] for k in r if k.startswith(f) and k.endswith('| main') and r[k][w] != m[w]]; say(f'   {w}: ' + ('FRAGILE: ' + '; '.join(f'{x} {r[f"{f} | {x} | main"][w]}' for x in rows) if rows else 'no row of the data changes it'))
            say('   reading 2, forms of the forecast: ' + '; '.join(f'{k.split(" | ")[2]} {r[k]["w2"]}' for k in r if k.startswith(f + ' | MAIN')))
        if (H / 'mutate.json').exists():
            u = json.load(open(H / 'mutate.json'))
            for f in FOOT: a, b = r[f'{f} | MAIN | main']['b2'], u[f'{f} | MAIN | main']['b2']; say(f'mutation {f}: reading 2 put into the real shortfalls moves b2 by {b - a:+.2f} (line: +0.70 or more): ' + ('BITES' if b - a >= .7 else 'DOES NOT BITE'))
