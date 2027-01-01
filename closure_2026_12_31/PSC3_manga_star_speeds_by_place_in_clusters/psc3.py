"""PSC3: do galaxies in clusters hold their stars with less pull according to where they sit and how fast they move along the line of sight?
Star speeds from MaNGA: the dynamical models of DynPop (Zhu and others 2023, SDSS DR17), mass inside the half-light radius from the stars' own motions.
Same question, same clusters with hot gas, same forecast rules and the same two tests (trend and mean against like galaxies far from clusters) as PSC1. (FROZEN_CRITERIA.md)
python3 -I psc3.py count | forecast | known | power | read | mutate | grade
count, forecast and known open no mass and no star speed. power opens them for galaxies far from clusters only (as PSC1 did with its far discs).
read and mutate open them for the galaxies in clusters. The guard is the function speeds() below.
Clusters with hot gas and the forecast rules (NFW pull, the actual-field reading, Chae and Milgrom 2022 with the law's nu, PLAIN and KIND) are PSC1's, imported."""
import os, sys, pathlib, json
import numpy as np, pandas as pd
from scipy.special import gammaincinv, k0
from scipy.integrate import quad
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
from astropy.coordinates import SkyCoord
import astropy.units as u_
H = pathlib.Path(__file__).resolve().parent; R0 = H.parents[1]; ARG = sys.argv[1:]
sys.path.insert(0, str(R0 / 'closure_2026_12_31/PSC1_real_galaxies_by_place_in_clusters')); import psc1 as P; os.chdir(H); sys.argv = ['psc3.py'] + ARG
VD, TC = P.VD, P.TC; A0 = VD.A0; C = 299792.458; G = 4.30091e-6; KPC = 3.0857e19; FOOT = ('canonical', 'alt')
CAT = R0 / '_external_data/lam1_dynpop_2026_11_03/SDSSDR17_MaNGA_JAM_v2.fits'
COSMO = FlatLambdaCDM(67.7, .31)   # the catalogue's DA follows this within 0.06 per cent; only ratios of distance are used
BELL = (-.306, 1.097)              # log M/L in r from g - r, Bell and others 2003 (diet Salpeter), from memory
MSUN_R = 4.65                      # the Sun in SDSS r (AB), from memory; used only for known answer K5
NEAR = 25; MOCKS = 300; SYS = .010
OPEN_ALL = bool(ARG) and ARG[0] in ('read', 'mutate')
MODEL = {'cyl': 2, 'sph': 3, 'nfw': 4, 'gnfw': 8}    # extensions: JAM cylindrical and spherical with mass following light; cylindrical with an NFW halo; with a free inner slope
def say(*a): print(*a, flush=True)
# ---------------------------------------------------------------- data
def base():
    """light, size, shape, colour, place and quality of every MaNGA galaxy; no mass, no star speed. One entry per galaxy (best quality, then widest coverage)."""
    h = fits.open(CAT); a = h[1].data
    d = pd.DataFrame({n: np.asarray(a[n]).astype(float) for n in ('obj_ra', 'obj_dec', 'z', 'DA', 'Re_arcsec_MGE', 'Lum_tot_MGE', 'Eps_MGE', 'nsa_sersic_n', 'Qual', 'rmax_arcsec')})
    d['plateifu'] = [s.strip() for s in np.asarray(a['plateifu']).astype(str)]; d['mangaid'] = [s.strip() for s in np.asarray(a['mangaid']).astype(str)]
    ab = np.asarray(a['nsa_elpetro_absmag']).astype(float); d['gr'] = ab[:, 3] - ab[:, 4]; d['Mr_nsa'] = ab[:, 4]
    d['rhalf_arcsec'] = np.asarray(h[2].data['rhalf_arcsec']).astype(float); d['row'] = np.arange(len(d))
    d = d.sort_values(['Qual', 'rmax_arcsec'], ascending=False).drop_duplicates('mangaid').sort_values('row').reset_index(drop=True)
    d['l_gal'] = SkyCoord(d.obj_ra.values * u_.deg, d.obj_dec.values * u_.deg).galactic.l.deg
    return d
def speeds(rows, model='cyl', where='Re', allowed=None):
    """log total mass (Msun, at the catalogue's distance) inside a sphere of the half-light radius (where='Re') or of the 3-d half-light radius (where='rhalf'), or the star speed
    inside Re (model='sigma', km/s). rows: catalogue rows. Outside read and mutate only rows in `allowed` (galaxies far from clusters) may be opened."""
    rows = np.asarray(rows)
    if not OPEN_ALL:
        if allowed is None or not np.isin(rows, allowed).all(): raise SystemExit('speeds(): a galaxy in a cluster may not be opened before the reading')
    h = fits.open(CAT)
    if model == 'sigma': return np.asarray(h[1].data['Sigma_Re']).astype(float)[rows]
    return np.asarray(h[MODEL[model]].data['log_Mt_Re' if where == 'Re' else 'log_Mt_rhalf']).astype(float)[rows]
def jam_light(rows):
    """light inside a sphere of Re in the model where mass follows light: log_Mt_Re less log_ML_dyn (the mass-to-light ratio cancels); for known answer K6 at the reading"""
    if not OPEN_ALL: raise SystemExit('jam_light(): only at the reading')
    x = fits.open(CAT)[2].data; return (np.asarray(x['log_Mt_Re']).astype(float) - np.asarray(x['log_ML_dyn']).astype(float))[np.asarray(rows)]
# ---------------------------------------------------------------- light inside a sphere: a Sersic law seen on the sky, turned into 3-d
def bn(n): return gammaincinv(2 * n, .5)
def frac3(n, r=1.):
    """share of a Sersic galaxy's light inside a sphere of radius r (in Re): L(<r) = -4 int I'(R) h(R, r) dR, h = pi R^2 / 4 for R < r and
    (R^2 asin(r / R) - r sqrt(R^2 - r^2)) / 2 beyond (Abel's inversion with the order of integration swapped); over the whole light 2 pi int R I dR"""
    b = bn(n); up = max((60. / b)**n, 2 * r) + 5; R = np.logspace(-8, np.log10(up), 40001); I = np.exp(-b * (R**(1 / n) - 1)); dI = -I * b / n * R**(1 / n - 1)
    hh = np.where(R <= r, np.pi * R * R / 4, .5 * (R * R * np.arcsin(np.minimum(r / R, 1.)) - r * np.sqrt(np.maximum(R * R - r * r, 0.))))
    return -4 * np.trapz(dI * hh, R) / (2 * np.pi * np.trapz(R * I, R))
_NG = np.arange(.4, 8.01, .05); _FG = None
def f3(n):
    global _FG
    if _FG is None: _FG = np.array([frac3(q) for q in _NG])
    return np.interp(np.clip(n, _NG[0], _NG[-1]), _NG, _FG)
# ---------------------------------------------------------------- samples
def clusters_list(zmax=.065): return P.clusters(zmax)
def sample(q=1., reach=3., far_sky='all', ml=1., gas=1., drop=None):
    """galaxies within reach r200 on the sky and 3 spreads of speed of a cluster with hot gas (PSC1's list and rule), put at that cluster's distance; and far galaxies:
    0.01 < z < 0.055, farther than 5 r200 from every cluster of the list out to z 0.08 within 3 spreads, from the whole sky, or only from eRASS1's half (galactic longitude 180 to 360) if far_sky='half'"""
    d = base(); K = clusters_list(); K8 = clusters_list(.08)
    ok = (d.Qual >= q) & (d.z > .005) & np.isfinite(d.Lum_tot_MGE) & (d.Re_arcsec_MGE > 0) & (d.nsa_sersic_n > 0) & (np.abs(d.gr - .7) < .7) & (d.DA > 0)
    d = d[ok].reset_index(drop=True); u = TC.xyz(d.obj_ra.values, d.obj_dec.values); cz = C * d.z.values
    Pm = lambda L: np.c_[[[c['ra'], c['dec'], c['z'], c['sig'], c['r200'] / 1e3] for c in L]]
    best, w = TC.place(u, cz, Pm(K), wide=3); b8, _ = TC.place(u, cz, Pm(K8), wide=3)
    S = d[best < reach].copy(); S['x'] = best[best < reach]; S['cl'] = w[best < reach]
    if drop is not None: keep = np.array([K[int(i)]['name'] != drop for i in S.cl]); S = S[keep]
    far = (b8 > 5) & (d.z > .01) & (d.z < .055)
    if far_sky == 'half': far &= d.l_gal >= 180
    F = d[far].copy(); F['t'] = 0.
    zc = np.array([K[int(i)]['z'] for i in S.cl]); S['t'] = np.log10(COSMO.angular_diameter_distance(zc).value / COSMO.angular_diameter_distance(S.z.values).value)
    S['cname'] = [K[int(i)]['name'] for i in S.cl]; S['R'] = S.x * np.array([K[int(i)]['r200'] for i in S.cl])
    S['dv'] = (C * S.z - C * zc) / (1 + zc); S['yv'] = np.abs(S.dv) / np.array([K[int(i)]['sig'] for i in S.cl]); S['Pi'] = S.x * S.yv
    for T in (S, F):
        kpa = T.DA * 10**T.t * 1e3 * np.pi / 180 / 3600; T['Re_k'] = T.Re_arcsec_MGE * kpa; T['rh_k'] = T.rhalf_arcsec * kpa; T['logL'] = T.Lum_tot_MGE + 2 * T.t
        T['mls'] = BELL[0] + BELL[1] * T.gr + np.log10(ml); T['mb'] = T.mls + T.logL + np.log10(gas)      # log ordinary mass (all light)
    return S.reset_index(drop=True), F.reset_index(drop=True), K
# ---------------------------------------------------------------- the law at the half-light radius
def own(T, f, where='Re'):
    """own ordinary pull at the radius (in a0): G M_b(<r) / r^2, M_b(<r) = share of light inside the sphere times the ordinary mass"""
    r = T.Re_k.values if where == 'Re' else T.rh_k.values; s = f3(T.nsa_sersic_n.values) if where == 'Re' else .5
    return G * s * 10**T.mb.values / r**2 * 1e6 / KPC / A0[f]
def miss(T, f, model='cyl', where='Re', allowed=None):
    """log speed the stars show less the law's speed at the radius (dex of speed): half of log(M_t / M_b) - log nu, at the assigned distance; or, for the star speed,
    log sigma - half of log(G M_b nu / r) (a constant between the two is left free by the fit and by the likeness)"""
    y = own(T, f, where); r = T.Re_k.values if where == 'Re' else T.rh_k.values; s = f3(T.nsa_sersic_n.values) if where == 'Re' else .5; lmb = T.mb.values + np.log10(s)
    if model == 'sigma': return np.log10(speeds(T.row.values, 'sigma', allowed=allowed)) - .5 * np.log10(G * 10**lmb * P.nu(y) / r)
    return .5 * (speeds(T.row.values, model, where, allowed=allowed) + T.t.values - lmb - np.log10(P.nu(y)))
def full_loss(T, f, where='Re'): return -.5 * np.log10(P.nu(own(T, f, where)))
def ncm(z, e, b=1.1, g=1.2):
    """PSC1's nu_cm22 for an array of outside pulls e (Newtonian, a0) at own pull z"""
    e = np.asarray(e, float); ep = np.maximum(e, 1e-300); Y = np.sqrt(z * z + (b * ep)**2); n = P.nu(Y); nh = -1 / (Y * n * np.sqrt(1 + 4 / Y))
    return np.where(e > 0, n * (1 + np.tanh(b * ep / z)**g * nh / 3), P.nu(z))
def nc20(z, eN):
    """PSC1's nu_c20 for an array"""
    eN = np.asarray(eN, float); e = np.where(eN > 0, np.maximum(eN, 1e-300) * P.nu(np.maximum(eN, 1e-300)), 0.); A, B = e * (1 + e / 2) / (1 + e), 1 + e; h = .5 - A / z; return h + np.sqrt(h * h + B / z)
def p2(T, K, f, form='cm22', source='actual', depro='PLAIN', c=4., where='Re'):
    """reading 2: change of log speed at the radius from the cluster's pull at each galaxy's place, averaged along the line of sight (PSC1's rule)"""
    a_ = A0[f] * KPC / 1e6; cg, L = P.DEPRO[depro]; fn = ncm if form == 'cm22' else nc20; Z = own(T, f, where); o = np.zeros(len(T))
    for i in range(len(T)):
        cl = dict(K[int(T.cl[i])]); cl['M'] = P.m200(cl['r200'], cl['z']); R = T.R[i]
        zz = np.linspace(0, L * cl['r200'], 400); r = np.sqrt(R * R + zz * zz); rs = cl['r200'] / cg; w = (r < L * cl['r200']) / ((r / rs) * (1 + r / rs)**2)
        if w.sum() == 0: r, w = np.array([R]), np.array([1.])
        x = P.gpull(r, cl, c) / a_; e = {'actual': P.toN(x), 'ordinary': x / 6.41, 'newtonian': x}[source]
        v = .5 * np.log10(fn(Z[i], e) / P.nu(Z[i])); o[i] = (w * v).sum() / w.sum()
    return o
def p3(T, f, share='PLAIN', where='Re'):
    s = P.SHARE[share]; z = np.where(T.Pi < .1, s[0], np.where(T.Pi < .4, s[1], s[2])); return z * full_loss(T, f, where)
# ---------------------------------------------------------------- likeness, shortfall, fit, errors
def feats(T, colour=True, sersic=True):
    cols = [T.logL.values / .15, np.log10(T.Re_k.values) / .1]
    if colour: cols.append(T.gr.values / .08)
    if sersic: cols.append(np.log10(T.nsa_sersic_n.values) / .1)
    return np.c_[tuple(cols)]
def dfar(T, colour=True, sersic=True):
    """the field relation's terms: offset; light, size, colour, Sersic index (each optional) and redshift; every square and product of the first four"""
    v = [T.logL.values - 10., np.log10(T.Re_k.values) - .5]
    if colour: v.append(T.gr.values - .7)
    if sersic: v.append(np.log10(T.nsa_sersic_n.values) - .4)
    q = [v[i] * v[j] for i in range(len(v)) for j in range(i, len(v))]; return np.c_[tuple([np.ones(len(T))] + v + q + [(T.z.values - .03) / .01])]
def far_fit(F, mF, **lk):
    """one robust fit of the far galaxies' misses against the field relation's terms"""
    p, s = VD.rob(dfar(F, **lk), mF); return p
def far_e(F, mF, p, **lk): return mF - dfar(F, **lk) @ p
def likest(S, F, n, **lk): return cKDTree(feats(F, **lk)).query(feats(S, **lk), n)[1]
def shortfall(S, mS, p, F, eF, **lk):
    """the miss less the field relation, less the mean of the same for its 25 likest far galaxies"""
    return mS - dfar(S, **lk) @ p - eF[likest(S, F, NEAR, **lk)].mean(1)
def fit(y, P2, P3, oz=None):
    A = np.c_[np.ones(len(y)), P2, P3] if oz is None else np.c_[np.ones(len(y)), oz - np.median(oz), P2, P3]
    p, s = VD.rob(A, y); return p[[0, -2, -1]]
def stat_S(y, S): return float(np.median(y[S.x.values < 1]))
def mocks(S, F, eF, P2, P3, add=None, times=MOCKS, seed=7, oz=None, check=False, **lk):
    """made-up cluster samples: each galaxy in a cluster replaced by one of its 25 likest far galaxies and read against the other 24 (law kept, no cluster); add = a forecast put in.
    check=True: replaced instead by one of its 26th to 50th likest and read against the 25 likest (known answer K4b: is a galaxy a little less alike read as if alike?)"""
    g = np.random.default_rng(seed); L = likest(S, F, 2 * NEAR if check else NEAR, **lk); i = np.arange(len(S)); o = []; tot = eF[L[:, :NEAR]].sum(1)
    for _ in range(times):
        if check: y = eF[L[i, g.integers(NEAR, 2 * NEAR, len(S))]] - tot / NEAR
        else: e = eF[L[i, g.integers(0, NEAR, len(S))]]; y = e - (tot - e) / (NEAR - 1)
        y = y + (0 if add is None else add); o.append([*fit(y, P2, P3, oz), stat_S(y, S)])
    return np.array(o)
def boot(S, y, P2, P3, times=MOCKS, seed=5, oz=None):
    """the real sample drawn again cluster by cluster"""
    g = np.random.default_rng(seed); code = pd.factorize(S.cl)[0]; groups = [np.flatnonzero(code == k) for k in range(code.max() + 1)]; o = []
    for _ in range(times):
        idx = np.concatenate([groups[k] for k in g.integers(0, len(groups), len(groups))]); T = S.iloc[idx]
        o.append([*fit(y[idx], P2[idx], P3[idx], None if oz is None else oz[idx]), stat_S(y[idx], T) if (T.x < 1).any() else np.nan])
    return np.array(o)
def word(b, sb, Sv, sS, fS):
    """PSC1's lines: b, its error; S, its error, the reading's forecast of S"""
    shape_out, mean_out = b + 3 * sb < 1, Sv > fS + 2 * sS
    if shape_out and mean_out: return 'RULED OUT'
    if shape_out or Sv > fS + 3 * sS: return 'HARD PRESSED'
    if b - 3 * sb > 0: return 'SEEN' if abs(b - 1) < 2 * sb else 'A LOSS, NOT AS FORECAST'
    return 'CANNOT TELL'
def word1(b2, s2, b3, s3, Sv, sS): return 'NOT SEEN TO FAIL' if abs(b2) < 3 * s2 and abs(b3) < 3 * s3 and abs(Sv) < 3 * sS else 'PRESSED'
FORMS2 = [('main', {}), ('KIND', dict(depro='KIND')), ('ordinary source', dict(source='ordinary')), ('Newtonian source', dict(source='newtonian')), ('c20 form', dict(form='c20')), ('c = 7', dict(c=7.))]
# rows of the data: (name, sample keywords, miss keywords, likeness keywords)
ROWS = [('MAIN', {}, {}, {}), ('JAM spherical', {}, dict(model='sph'), {}), ('mass with an NFW halo', {}, dict(model='nfw'), {}), ('mass with a free inner slope', {}, dict(model='gnfw'), {}),
        ('inside the 3-d half-light radius', {}, dict(where='rhalf'), {}), ('star speed inside Re in place of mass', {}, dict(model='sigma'), {}), ('quality 2 or better', dict(q=2.), {}, {}),
        ('within 2 r200', dict(reach=2.), {}, {}), ('star M/L 0.6 times', dict(ml=.6), {}, {}), ('star M/L 1.5 times', dict(ml=1.5), {}, {}), ('ordinary matter 1.3 times the stars', dict(gas=1.3), {}, {}),
        ('colour left out of the likeness', {}, {}, dict(colour=False)), ('Sersic index left out of the likeness', {}, {}, dict(sersic=False)),
        ('far galaxies from eRASS1\'s half only', dict(far_sky='half'), {}, {}), ('Coma left out', dict(drop='Coma'), {}, {}), ('a term in own pull', {}, {}, dict(own=True))]
# ---------------------------------------------------------------- main
if __name__ == '__main__':
    what = ARG[0]
    if what == 'count':
        d = base(); S, F, K = sample(); Sq, Fq, _ = sample(q=2.)
        say(f'MaNGA DynPop: {len(d)} galaxies after one entry per galaxy; quality 1 or better {int((d.Qual >= 1).sum())}, 2 or better {int((d.Qual >= 2).sum())}')
        say(f'{len(K)} clusters with hot gas nearer than z 0.065 (PSC1\'s list)')
        say(f'MAIN, in clusters (within 3 r200 and 3 spreads, quality 1 or better): {len(S)} galaxies in {S.cl.nunique()} clusters | inside 1 r200 {int((S.x < 1).sum())}, 1 to 2 {int(S.x.between(1, 2).sum())}, 2 to 3 {int((S.x >= 2).sum())} | Pi under 0.1 {int((S.Pi < .1).sum())}, 0.1 to 0.4 {int(S.Pi.between(.1, .4).sum())}, over 0.4 {int((S.Pi > .4).sum())}')
        say('galaxies per cluster: ' + ', '.join(f'{n} {c}' for n, c in S.cname.value_counts().items()))
        say(f'far galaxies: {len(F)} (whole sky); from eRASS1\'s half only {len(sample(far_sky="half")[1])} | quality 2 or better: {len(Sq)} in clusters, {len(Fq)} far | Coma left out: {len(sample(drop="Coma")[0])} in clusters')
        for nm, T in (('in clusters', S), ('far', F)):
            y = own(T, 'canonical'); say(f'{nm}: log light (r) middle {T.logL.median():.2f} (10, 90 per cent {T.logL.quantile(.1):.2f} {T.logL.quantile(.9):.2f}); Re middle {T.Re_k.median():.1f} kpc; g - r middle {T.gr.median():.3f}; Sersic n middle {T.nsa_sersic_n.median():.2f}, under 2.5: {int((T.nsa_sersic_n < 2.5).sum())}; z middle {T.z.median():.4f}; own ordinary pull at Re, canonical, middle {np.median(y):.2f} a0 (10, 90 per cent {np.quantile(y, .1):.2f} {np.quantile(y, .9):.2f})')
        k5 = d.Lum_tot_MGE - (-.4 * (d.Mr_nsa + 5 * np.log10(.677) - MSUN_R)); k5 = k5[np.isfinite(k5)]
        say(f'K5: log light of the models (Lum_tot_MGE) less the light from NSA\'s r magnitude (h = 0.677, Sun {MSUN_R}): middle {np.median(k5):+.3f}, robust spread {1.4826 * np.median(np.abs(k5 - np.median(k5))):.3f} (line: middle within 0.15): ' + ('PASS' if abs(np.median(k5)) < .15 else 'FAIL'))
    if what == 'forecast':
        S, F, K = sample(); js = {}; inn = S.x.values < 1
        for f in FOOT:
            z = own(S, f); L_ = full_loss(S, f); P3 = p3(S, f); P3k = p3(S, f, 'KIND')
            say(f'{f}: own ordinary pull at Re, middle {np.median(z):.2f} a0 (10 and 90 per cent {np.quantile(z, .1):.2f} {np.quantile(z, .9):.2f}); full loss (Newton on stars against the law) middle {np.median(L_):+.3f}, 10 and 90 per cent {np.quantile(L_, .1):+.3f} {np.quantile(L_, .9):+.3f}')
            say(f'   reading 3 PLAIN: middle inside 1 r200 {np.median(P3[inn]):+.4f}; Pi under 0.1 {P3[S.Pi < .1].mean():+.4f}, over 0.4 {P3[S.Pi > .4].mean():+.4f}; spread {P3.std():.4f} | KIND inside {np.median(P3k[inn]):+.4f}')
            for nm, kw in FORMS2:
                P2 = p2(S, K, f, **kw); js[f'{f} | {nm}'] = P2.tolist()
                say(f'   reading 2 {nm:17s}: middle inside 1 r200 {np.median(P2[inn]):+.4f}, mean {P2[inn].mean():+.4f}; x under 0.5 {P2[S.x < .5].mean():+.4f}; 2 to 3 r200 {P2[S.x >= 2].mean():+.4f}; spread {P2.std():.4f}; correlation with reading 3 {np.corrcoef(P2, P3)[0, 1]:+.2f}, with light {np.corrcoef(P2, S.logL)[0, 1]:+.2f}')
            lo = z < 1; say(f'   galaxies with own pull under 1 a0: {int(lo.sum())}; their reading 2 main mean {np.array(js[f"{f} | main"])[lo].mean():+.4f}, reading 3 mean {P3[lo].mean():+.4f}')
        json.dump(js, open(H / 'forecast.json', 'w'))
    if what == 'known':
        ok = []; z = np.logspace(-3, 1.5, 60); E = np.logspace(-4, 1, 40)
        d1 = max(max(abs(P.nu_cm22(q, 0.) - P.nu(q)), abs(P.nu_c20(q, 0.) - P.nu(q))) for q in z); up = max(.5 * np.log10(fn(q, e) / P.nu(q)) for fn in (P.nu_cm22, P.nu_c20) for q in z for e in E)
        dv = max(max(abs(ncm(q, E) - np.array([P.nu_cm22(q, e) for e in E])).max(), abs(nc20(q, E) - np.array([P.nu_c20(q, e) for e in E])).max()) for q in z)
        say(f'K1: no outside pull gives the law, largest difference {d1:.1e}; an outside pull never speeds the stars up by more than 0.001 dex: largest {up:+.1e}; Newton alone is slower at every own pull: {bool((P.nu(z) > 1).all())}; this program\'s array forms against PSC1\'s: largest difference {dv:.1e}')
        ok.append(d1 < 1e-9 and up < 1e-3 and dv < 1e-9)
        hN = 1.; Re1 = bn(1.) * hN; ex = 2 / (np.pi * hN**3) * quad(lambda s: s * s * k0(s / hN), 0, Re1, limit=400)[0]; mine = frac3(1.); tot = frac3(4., 200.)
        rh = [np.interp(.5, [frac3(n, r) for r in np.arange(1.2, 1.5, .01)], np.arange(1.2, 1.5, .01)) for n in (1., 4.)]
        say(f'K2: light inside a sphere of Re, exponential disc: this program {mine:.4f}, the closed form with K0 {ex:.4f} (line: within 0.5 per cent); n = 4 out to 200 Re: {tot:.4f} of the whole (line: within 0.5 per cent of 1); 3-d half-light radius over Re for n = 1 and 4: {rh[0]:.3f}, {rh[1]:.3f} (line: 1.30 to 1.40, from memory)')
        ok.append(abs(mine / ex - 1) < .005 and abs(tot - 1) < .005 and all(1.3 < q < 1.4 for q in rh))
        S, F, K = sample(); cl = dict(K[int(S.cl.value_counts().index[0])]); cl['M'] = P.m200(cl['r200'], cl['z']); Ms, kp = cl['M'] * 1.98892e30, 3.0857e19
        g_si = 6.6743e-11 * Ms / (cl['r200'] * kp)**2; g_pr = P.gpull(np.array([cl['r200']]), cl)[0] * 1e6 / kp
        say(f'K3: {cl["name"]} (most galaxies): pull at r200 worked out in SI {g_si:.4e}, program {g_pr:.4e} m/s^2, ratio {g_pr / g_si:.4f} (line: within 1 per cent); = {g_pr / A0["canonical"]:.2f} a0 canonical'); ok.append(abs(g_pr / g_si - 1) < .01)
        i = int(np.argmin(np.abs(S.Re_k - S.Re_k.median()))); T = S.iloc[[i]]; Msun = 1.98892e30
        g_si = 6.6743e-11 * f3(T.nsa_sersic_n.values)[0] * 10**T.mb.values[0] * Msun / (T.Re_k.values[0] * kp)**2
        say(f'K3b: own ordinary pull at Re of one galaxy ({T.plateifu.values[0]}), SI {g_si / A0["canonical"]:.4f} a0, program {own(T, "canonical")[0]:.4f} a0 (line: within 1 per cent)'); ok.append(abs(own(T, 'canonical')[0] / (g_si / A0['canonical']) - 1) < .01)
        say('K4: see power.out; K5: see count.out; K6 comes at the reading'); say('known answers K1 to K3b: ' + ('PASS' if all(ok) else 'FAIL'))
    if what == 'power':
        S, F, K = sample(); fc = json.load(open(H / 'forecast.json')); al = F.row.values; say(f'{len(S)} galaxies in clusters, {len(F)} far; made-up samples draw far galaxies\' own misses (no galaxy in a cluster is opened)')
        for f in FOOT:
            mF = miss(F, f, allowed=al); pf = far_fit(F, mF); eF = far_e(F, mF, pf); P2 = np.array(fc[f'{f} | main']); P3 = p3(S, f); say(f'== {f}: far galaxies\' misses about the field relation: robust spread {1.4826 * np.median(np.abs(eF - np.median(eF))):.4f} dex of speed')
            M0 = mocks(S, F, eF, P2, P3); s2, s3 = M0[:, 1].std(), M0[:, 2].std(); sS = np.hypot(M0[:, 3].std(), SYS)
            say(f'   errors: b2 {s2:.3f}, b3 {s3:.3f}, S {M0[:, 3].std():.4f} (with the common {SYS}: {sS:.4f}); forecasts of S: reading 2 {stat_S(P2, S):+.4f}, reading 3 {stat_S(P3, S):+.4f}')
            for nm, add in (('law kept', None), ('reading 2 PLAIN', P2), ('reading 3 PLAIN', P3), ('reading 2 KIND', np.array(fc[f'{f} | KIND'])), ('reading 3 KIND', p3(S, f, 'KIND'))):
                M = mocks(S, F, eF, P2, P3, add, seed=11); say(f'   {nm:16s}: b2 {M[:, 1].mean():+.3f} +- {M[:, 1].std():.3f} | b3 {M[:, 2].mean():+.3f} +- {M[:, 2].std():.3f} | S {M[:, 3].mean():+.4f} +- {M[:, 3].std():.4f}')
            K4 = [abs(M0[:, 1].mean()) < .3 * s2, abs(M0[:, 2].mean()) < .3 * s3]
            for j, add in ((1, P2), (2, P3)): Ma = mocks(S, F, eF, P2, P3, add, seed=11); K4.append(abs(Ma[:, j].mean() - 1) < .3 * (s2, s3)[j - 1])
            say(f'   K4 (a forecast put in comes back, mean of {MOCKS} within 0.3 errors): ' + ('PASS' if all(K4) else 'FAIL'))
            Mc = mocks(S, F, eF, P2, P3, check=True, seed=17); k4b = [abs(Mc[:, 1].mean()) < .5 * s2, abs(Mc[:, 2].mean()) < .5 * s3, abs(Mc[:, 3].mean()) < .5 * M0[:, 3].std()]
            say(f'   K4b (the 26th to 50th likest far galaxy in place of each, read against the 25 likest; means within 0.5 errors of 0): b2 {Mc[:, 1].mean():+.3f}, b3 {Mc[:, 2].mean():+.3f}, S {Mc[:, 3].mean():+.4f}: ' + ('PASS' if all(k4b) else 'FAIL'))
            for nm, add, j in (('reading 2 PLAIN', P2, 1), ('reading 3 PLAIN', P3, 2)):
                Ma = mocks(S, F, eF, P2, P3, add, seed=13); s = (s2, s3)[j - 1]; fS = stat_S(add, S)
                say(f'   power, {nm}: if the law is kept, words {pd.Series([word(m[j], s, m[3], sS, fS) for m in M0]).value_counts().to_dict()}; if {nm} is true, words {pd.Series([word(m[j], s, m[3], sS, fS) for m in Ma]).value_counts().to_dict()}')
    if what in ('read', 'mutate'):
        js = {}
        for f in FOOT:
            for nm, skw, mkw, lk in ROWS:
                S, F, K = sample(**skw); wh = mkw.get('where', 'Re'); mS, mF = miss(S, f, **mkw), miss(F, f, **mkw)
                gS, gF = np.isfinite(mS), np.isfinite(mF); S, mS, F, mF = S[gS].reset_index(drop=True), mS[gS], F[gF].reset_index(drop=True), mF[gF]
                lk = dict(lk); oz = np.log10(own(S, f, wh)) if lk.pop('own', False) else None; pf = far_fit(F, mF, **lk); eF = far_e(F, mF, pf, **lk); y0 = shortfall(S, mS, pf, F, eF, **lk); P3 = p3(S, f, where=wh)
                for fn, fk in (FORMS2 if nm == 'MAIN' else FORMS2[:1]):
                    P2 = p2(S, K, f, where=wh, **fk); P3u = P3 if fn != 'KIND' else p3(S, f, 'KIND', where=wh); y = y0 + P2 if what == 'mutate' else y0
                    b = fit(y, P2, P3u, oz); M0 = mocks(S, F, eF, P2, P3u, oz=oz, **lk); Bt = boot(S, y, P2, P3u, oz=oz); sm, sb = M0[:, :4].std(0), np.nanstd(Bt, 0)
                    s = np.maximum(sm, sb); Sv = stat_S(y, S); sS = np.hypot(s[3], SYS); f2, f3_ = stat_S(P2, S), stat_S(P3u, S)
                    w2 = word(b[1], s[1], Sv, sS, f2); w3 = word(b[2], s[2], Sv, sS, f3_); w1 = word1(b[1], s[1], b[2], s[2], Sv, sS); key = f'{f} | {nm} | {fn}'
                    js[key] = dict(n=len(S), ncl=int(S.cl.nunique()), nfar=len(F), offset=b[0], b2=b[1], s2=s[1], b3=b[2], s3=s[2], S=Sv, sS=sS, f2=f2, f3=f3_, s_mock=sm.tolist(), s_boot=sb.tolist(), w1=w1, w2=w2, w3=w3)
                    say(f'{f:9s} | {nm:38s} | {fn:16s} | {len(S):3d} in {S.cl.nunique():2d} clusters, {len(F)} far | b2 {b[1]:+.2f} +- {s[1]:.2f} | b3 {b[2]:+.2f} +- {s[2]:.2f} | S {Sv:+.4f} +- {sS:.4f} (forecast 2: {f2:+.4f}, 3: {f3_:+.4f}) | words: 1 {w1}; 2 {w2}; 3 {w3}')
                if nm == 'MAIN' and what == 'read':
                    say(f'      errors, made-up samples / drawn again by cluster: b2 {sm[1]:.2f} / {sb[1]:.2f}, b3 {sm[2]:.2f} / {sb[2]:.2f}, S {sm[3]:.4f} / {sb[3]:.4f}')
                    for lo, hi in ((0, .5), (.5, 1), (1, 2), (2, 3)):
                        k = (S.x >= lo) & (S.x < hi); say(f'      beside: x {lo} to {hi}: {int(k.sum())} galaxies, middle shortfall {np.median(y0[k]) if k.any() else np.nan:+.4f}')
                    for lo, hi in ((0, .1), (.1, .4), (.4, 99)): k = (S.Pi >= lo) & (S.Pi < hi); say(f'      beside: Pi {lo} to {hi}: {int(k.sum())} galaxies, middle shortfall {np.median(y0[k]) if k.any() else np.nan:+.4f}')
                    lo = own(S, f) < 1; say(f'      beside: own pull under 1 a0: {int(lo.sum())} galaxies, middle shortfall {np.median(y0[lo]):+.4f}; over 1 a0: {np.median(y0[~lo]):+.4f}')
                    pd.DataFrame(dict(plateifu=S.plateifu, cluster=S.cname, x=S.x, yv=S.yv, Pi=S.Pi, logL=S.logL, own_a0=own(S, f), shortfall=y0, P2=p2(S, K, f), P3=P3)).round(4).to_csv(H / f'galaxies_{f}.csv', index=False)
                    if f == FOOT[0]:
                        jl = jam_light(S.row.values) + S.t.values * 2; mine = S.logL.values + np.log10(f3(S.nsa_sersic_n.values)); k6 = jl - mine; k6 = k6[np.isfinite(k6)]
                        say(f'K6: light inside a sphere of Re, the models\' own (mass following light) less this program\'s (Sersic share): middle {np.median(k6):+.3f}, robust spread {1.4826 * np.median(np.abs(k6 - np.median(k6))):.3f} (line: middle within 0.10): ' + ('PASS' if abs(np.median(k6)) < .1 else 'FAIL'))
        if what == 'read':
            for lane in ('PSC1_real_galaxies_by_place_in_clusters', 'PSC2_optical_discs_by_place_in_abell_clusters'):
                r1 = json.load(open(R0 / 'closure_2026_12_31' / lane / 'read.json'))
                for f in FOOT:
                    a, b = js[f'{f} | MAIN | main'], r1[f'{f} | MAIN | main']
                    for q in ('2', '3'): d_ = a['b' + q] - b['b' + q]; e_ = np.hypot(a['s' + q], b['s' + q]); say(f'beside {lane[:4]}, {f}: b{q} here {a["b" + q]:+.2f} +- {a["s" + q]:.2f}, there {b["b" + q]:+.2f} +- {b["s" + q]:.2f}, difference {d_:+.2f} = {d_ / e_:+.1f} combined errors (not pooled)')
            for f in FOOT: a = js[f'{f} | MAIN | main']; say(f'beside DHC1, {f}: S here in dex of mass {2 * a["S"]:+.4f} +- {2 * a["sS"]:.4f} (DHC1: +0.011 +- 0.009 with its own list, +0.016 +- 0.014 with clusters with hot gas; the same MaNGA models, much the same galaxies)')
        json.dump(js, open(H / f'{what}.json', 'w'), indent=0)
    if what == 'grade':
        r = json.load(open(H / 'read.json'))
        for f in FOOT:
            m = r[f'{f} | MAIN | main']; say(f'== {f}: reading 1 {m["w1"]}; reading 2 {m["w2"]}; reading 3 {m["w3"]}')
            for w in ('w1', 'w2', 'w3'):
                rows = [k.split(' | ')[1] for k in r if k.startswith(f) and k.endswith('| main') and r[k][w] != m[w]]
                say(f'   {w}: ' + ('FRAGILE: ' + '; '.join(f'{x} {r[f"{f} | {x} | main"][w]}' for x in rows) if rows else 'no row of the data changes it'))
            say('   reading 2, forms of the forecast: ' + '; '.join(f'{k.split(" | ")[2]} {r[k]["w2"]}' for k in r if k.startswith(f + ' | MAIN')))
            say('   reading 3, KIND: ' + r[f'{f} | MAIN | KIND']['w3'])
        if (H / 'mutate.json').exists():
            u = json.load(open(H / 'mutate.json'))
            for f in FOOT: a, b = r[f'{f} | MAIN | main']['b2'], u[f'{f} | MAIN | main']['b2']; say(f'mutation {f}: reading 2 put into the real shortfalls moves b2 by {b - a:+.2f} (line: +0.70 or more): ' + ('BITES' if b - a >= .7 else 'DOES NOT BITE'))
