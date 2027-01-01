"""PSC2: do disc galaxies in 35 Abell clusters turn slower according to where they sit and how fast they move along the line of sight?
Optical rotation speeds of Dale and others (1999, AJ 118, 1468). Same question, same clusters with hot gas, same forecast rules as PSC1. (FROZEN_CRITERIA.md)
python3 -I psc2.py count | forecast | known | power | read | mutate | grade
count, forecast, known and power never load a width (the columns Wobs, W, Wcor, log(Wcor), e_log(Wcor) are thrown away when the table is read); read and mutate do.
Data: _external_data/psc1_dale1999_2026_12_31 (VizieR J/AJ/118/1468 tables 4 and 5, galaxies; J/AJ/118/1489, one row per cluster, for the published scatter).
Clusters with hot gas and the forecast rules (NFW pull, the actual-field reading, Chae and Milgrom 2022 with the law's nu, PLAIN and KIND) are PSC1's, imported."""
import os, sys, pathlib, json
import numpy as np, pandas as pd
from scipy.special import i0, i1, k0, k1, ellipk
H = pathlib.Path(__file__).resolve().parent; R0 = H.parents[1]; ARG = sys.argv[1:]
sys.path.insert(0, str(R0 / 'closure_2026_12_31/PSC1_real_galaxies_by_place_in_clusters')); import psc1 as P; os.chdir(H); sys.argv = ['psc2.py'] + ARG
VD, TC = P.VD, P.TC; A0 = VD.A0; C = 299792.458; G = 4.30091e-6; KPC = 3.0857e19; FOOT = ('canonical', 'alt')
DD = R0 / '_external_data/psc1_dale1999_2026_12_31'
WCOLS = ('Wobs', 'W', 'Wcor', 'log(Wcor)', 'e_log(Wcor)')
MSUN_I = 4.08          # the Sun in the I band (Cousins, Vega), from memory
SLOPE = 7.68           # magnitudes per dex of width, the I-band template of Giovanelli and others 1997, from memory; used only to turn the published scatter into dex
MOCKS = 300
def say(*a): print(*a, flush=True)
# ---------------------------------------------------------------- data
def tsv(name):
    L = [l.rstrip('\n') for l in open(DD / name) if not l.startswith('#') and l.strip()]
    h = [c.strip() for c in L[0].split('\t')]; return pd.DataFrame([[x.strip() for x in l.split('\t')] for l in L[3:]], columns=h)
def sexa(s, ra):
    t = s.replace('+', ' ').split(); v = abs(float(t[0])) + float(t[1]) / 60 + (float(t[2]) if len(t) > 2 else 0.) / 3600
    return 15 * v if ra else (-v if s.strip().startswith('-') else v)
def dale(widths=False):
    """the 341 galaxies of tables 4 and 5; without widths the five width columns are thrown away at once"""
    a, b = tsv('J_AJ_118_1468_table4.tsv'), tsv('J_AJ_118_1468_table5.tsv')
    if not widths: a = a.drop(columns=[c for c in WCOLS if c in a.columns])
    d = a.drop(columns=['recno', 'Note']).merge(b.drop(columns=['recno', 'Note']), on=['Cluster', 'Galaxy'])
    for c in d.columns:
        if c not in ('Cluster', 'Galaxy', 'RAB1950', 'DEB1950', '_RA.icrs', '_DE.icrs', 'f_Wobs', 'Bar'): d[c] = pd.to_numeric(d[c], errors='coerce')
    d['ra'] = [sexa(s, 1) for s in d['_RA.icrs']]; d['dec'] = [sexa(s, 0) for s in d['_DE.icrs']]; d['radio'] = d.f_Wobs == 'b'
    return d
def published():
    """the authors' own scatter (J/AJ/118/1489, 52 clusters): galaxies about the template within a cluster (middle of sigma_a), and clusters' offsets (robust spread of a - a_TF), in dex of width"""
    t = tsv('J_AJ_118_1489_sample.tsv'); s = pd.to_numeric(t['sigmaa'], errors='coerce').dropna(); o = pd.to_numeric(t['a-aTF'], errors='coerce').dropna()
    return float(np.median(s)) / SLOPE, 1.4826 * float(np.median(np.abs(o - np.median(o)))) / SLOPE, len(s)
# ---------------------------------------------------------------- sample
def psc1_discs():
    """positions and speeds of PSC1's own discs (its main sample), to keep the two samples apart"""
    q = pd.read_csv(R0 / 'closure_2026_12_31/PSC1_real_galaxies_by_place_in_clusters/discs_canonical.csv'); t = VD.table()
    t = t[t.AGC.isin(q.AGC)]; return t[['AGC', 'RAJ2000', 'DEJ2000', 'Vhel']].reset_index(drop=True), set(q.cluster)
def sample(ml=1., gas=1., ropt='measured', tilt=(45., 90.), reach=3., keep_psc1=False, drop_shared=False, optical_only=False, widths=False):
    """galaxies within reach r200 on the sky and 3 spreads of speed of a cluster with hot gas (PSC1's list and its rule), put at that cluster's distance"""
    d = dale(widths); K = P.clusters(); u = TC.xyz(d.ra.values, d.dec.values)
    Pm = np.c_[[[q['ra'], q['dec'], q['z'], q['sig'], q['r200'] / 1e3] for q in K]]; best, w = TC.place(u, d.HRV.values, Pm, wide=3)
    d['x'], d['cl'] = best, w
    ok = (d.x < reach) & d.Incl.between(*tilt) & np.isfinite(d.mcor) & (d.Rd > 0) & (d.Ropt > 0)
    if optical_only: ok &= ~d.radio
    S = d[ok].reset_index(drop=True)
    T, used = psc1_discs(); ut = TC.xyz(T.RAJ2000.values, T.DEJ2000.values); us = TC.xyz(S.ra.values, S.dec.values)
    sep = np.degrees(np.arccos(np.clip(us @ ut.T, -1, 1))) * 3600; S['in_psc1'] = ((sep < 20) & (np.abs(S.HRV.values[:, None] - T.Vhel.values[None, :]) < 300)).any(1)
    S['cname'] = [K[int(i)]['name'] for i in S.cl]; S['shared'] = S.cname.isin(used)
    if not keep_psc1: S = S[~S.in_psc1]
    if drop_shared: S = S[~S.shared]
    S = S.reset_index(drop=True)
    zc = np.array([K[int(i)]['z'] for i in S.cl]); Dc = np.array([K[int(i)]['D'] for i in S.cl]); sg = np.array([K[int(i)]['sig'] for i in S.cl]); r2 = np.array([K[int(i)]['r200'] for i in S.cl])
    S['D'] = Dc; S['R'] = S.x * r2; S['dv'] = (S.HRV - C * zc) / (1 + zc); S['yv'] = np.abs(S.dv) / sg; S['Pi'] = S.x * S.yv
    kpa = Dc * 1e3 * np.pi / 180 / 3600; S['Rd_k'] = S.Rd * kpa; S['Ro_k'] = S.Ropt * kpa if ropt == 'measured' else 3.2 * S.Rd * kpa
    S['MI'] = S.mcor - 5 * np.log10(Dc) - 25; S['ms'] = np.log10(ml) - .4 * (S.MI - MSUN_I); S['mb'] = S.ms + np.log10(gas)
    return S, K
# ---------------------------------------------------------------- the law's speed at the optical radius, and what each reading forecasts
def vn2(M, Rd, R):
    """Newtonian speed squared in the plane of a thin exponential disc (Freeman 1970), (km/s)^2"""
    y = R / (2 * Rd); return 2 * G * M / Rd * y * y * (i0(y) * k0(y) - i1(y) * k1(y))
def own(S, f):
    """own ordinary pull at the optical radius, in a0"""
    return vn2(10**S.mb.values, S.Rd_k.values, S.Ro_k.values) / S.Ro_k.values / (A0[f] * KPC / 1e6)
def law_logv(S, f): z = own(S, f); return .5 * np.log10(vn2(10**S.mb.values, S.Rd_k.values, S.Ro_k.values) * P.nu(z))
def full_loss(S, f): return -.5 * np.log10(P.nu(own(S, f)))
def p2(S, K, f, form='cm22', source='actual', depro='PLAIN', c=4.):
    """reading 2: change of log speed at the optical radius from the cluster's pull at each galaxy's place, averaged along the line of sight (PSC1's rule)"""
    a_ = A0[f] * KPC / 1e6; cg, L = P.DEPRO[depro]; fn = P.nu_cm22 if form == 'cm22' else P.nu_c20; Z = own(S, f); o = np.zeros(len(S))
    for i in range(len(S)):
        cl = dict(K[int(S.cl[i])]); cl['M'] = P.m200(cl['r200'], cl['z']); R = S.R[i]
        zz = np.linspace(0, L * cl['r200'], 400); r = np.sqrt(R * R + zz * zz); rs = cl['r200'] / cg; w = (r < L * cl['r200']) / ((r / rs) * (1 + r / rs)**2)
        if w.sum() == 0: r, w = np.array([R]), np.array([1.])
        x = P.gpull(r, cl, c) / a_; e = {'actual': P.toN(x), 'ordinary': x / 6.41, 'newtonian': x}[source]; n0 = P.nu(Z[i])
        v = np.array([.5 * np.log10(fn(Z[i], ee) / n0) if ee > 1e-12 else 0. for ee in e]); o[i] = (w * v).sum() / w.sum()
    return o
def p3(S, f, share='PLAIN'):
    s = P.SHARE[share]; z = np.where(S.Pi < .1, s[0], np.where(S.Pi < .4, s[1], s[2])); return z * full_loss(S, f)
# ---------------------------------------------------------------- the reading
def design(S, P2, P3, lum=True, percl=False, oz=None):
    """offset (or one for each cluster), brightness, optionally log own pull at the optical radius, then the two forecasts"""
    cols = [pd.get_dummies(S.cl).values.astype(float)] if percl else [np.ones((len(S), 1))]
    if lum: cols.append((S.MI.values + 21)[:, None])
    if oz is not None: cols.append((oz - np.median(oz))[:, None])
    return np.hstack(cols + [P2[:, None], P3[:, None]])
def fit(y, S, P2, P3, **kw):
    p, s = VD.rob(design(S, P2, P3, **kw), y); return p[-2], p[-1], p, s
def mocks(S, P2, P3, sg, sc, add=None, times=MOCKS, seed=7, **kw):
    """made-up samples: each galaxy's miss drawn with the galaxies' scatter sg plus one offset for its cluster (scatter sc); add = a forecast put in"""
    g = np.random.default_rng(seed); code = pd.factorize(S.cl)[0]; A = design(S, P2, P3, **kw); o = []
    for _ in range(times):
        y = g.normal(0, sg, len(S)) + g.normal(0, sc, code.max() + 1)[code] + (0 if add is None else add); p, _ = VD.rob(A, y); o.append([p[-2], p[-1]])
    return np.array(o)
def word(b, sb):
    if b + 3 * sb < 1: return 'RULED OUT'
    if b + 2 * sb < 1: return 'HARD PRESSED'
    if b - 3 * sb > 0: return 'SEEN' if abs(b - 1) < 2 * sb else 'A LOSS, NOT AS FORECAST'
    return 'CANNOT TELL'
def word1(b2, s2, b3, s3): return 'NOT SEEN TO FAIL' if abs(b2) < 3 * s2 and abs(b3) < 3 * s3 else 'PRESSED'
FORMS2 = [('main', {}), ('KIND', dict(depro='KIND')), ('ordinary source', dict(source='ordinary')), ('Newtonian source', dict(source='newtonian')), ('c20 form', dict(form='c20')), ('c = 7', dict(c=7.))]
ROWS = [('MAIN', {}, {}), ('M/L 0.6', dict(ml=.6), {}), ('M/L 1.5', dict(ml=1.5), {}), ('ordinary matter 1.3 x stars', dict(gas=1.3), {}), ('optical radius 3.2 Rd', dict(ropt='3.2'), {}),
        ('optical widths only', dict(optical_only=True), {}), ('tilt 60 to 85', dict(tilt=(60., 85.)), {}), ('within 2 r200', dict(reach=2.), {}),
        ('clusters shared with PSC1 left out', dict(drop_shared=True), {}), ('PSC1 discs kept in', dict(keep_psc1=True), {}), ('no brightness term', {}, dict(lum=False)), ('an offset for each cluster', {}, dict(percl=True)), ('a term in own pull', {}, dict(own=True))]
def fkw_of(fkw, S, f):
    k = dict(fkw)
    if k.pop('own', False): k['oz'] = np.log10(own(S, f))
    return k
# ---------------------------------------------------------------- known answers worked out apart
def ring_check(Rd=3., M=5e10):
    """in SI: the pull in the plane of a thin exponential disc at 2.2 Rd, from a sum over rings (potential by elliptic integrals, then a difference), against Freeman's formula"""
    Gs, Ms, kp = 6.6743e-11, 1.98892e30, 3.0857e19; Rd_m, M_kg = Rd * kp, M * Ms; S0 = M_kg / (2 * np.pi * Rd_m**2)
    def phi(R):
        a = (np.arange(200000) + .5) / 200000 * 30 * Rd_m; dm = S0 * np.exp(-a / Rd_m) * 2 * np.pi * a * (a[1] - a[0]); m = 4 * a * R / (a + R)**2
        return -(2 * Gs / np.pi * dm * ellipk(np.minimum(m, 1 - 1e-15)) / (a + R)).sum()
    R = 2.2 * Rd_m; h = .01 * Rd_m; g_ring = (phi(R + h) - phi(R - h)) / (2 * h)   # size of the inward pull
    g_fr = vn2(M, Rd, 2.2 * Rd) / (2.2 * Rd) * 1e6 / kp; return g_ring, g_fr
if __name__ == '__main__':
    what = ARG[0]
    if what == 'count':
        d = dale(); S, K = sample(); A, _ = sample(keep_psc1=True)
        say(f'Dale and others 1999: {len(d)} galaxies (tables 4 and 5 joined), {d.Cluster.nunique()} cluster labels; tilt 45 degrees or more: {int((d.Incl >= 45).sum())}; widths from 21 cm: {int(d.radio.sum())}')
        say(f'{len(K)} clusters with hot gas nearer than z 0.065 (PSC1\'s list)')
        say(f'within 3 r200 and 3 spreads of a cluster with hot gas, tilt 45 to 90: {len(A)}; of them PSC1\'s own discs (20 arcsec, 300 km/s): {int(A.in_psc1.sum())}; in clusters PSC1 also used: {int(A.shared.sum())}')
        say(f'MAIN (PSC1\'s discs left out): {len(S)} galaxies in {S.cl.nunique()} clusters | inside 1 r200 {int((S.x < 1).sum())}, 1 to 2 {int(S.x.between(1, 2).sum())}, 2 to 3 {int((S.x >= 2).sum())} | Pi under 0.1 {int((S.Pi < .1).sum())}, 0.1 to 0.4 {int(S.Pi.between(.1, .4).sum())}, over 0.4 {int((S.Pi > .4).sum())}')
        say('galaxies per cluster: ' + ', '.join(f'{n} {c}' for n, c in S.cname.value_counts().items()))
        say(f'I-band absolute magnitude at the cluster\'s distance: middle {S.MI.median():.2f}, 10 and 90 per cent {S.MI.quantile(.1):.2f} {S.MI.quantile(.9):.2f}; log star mass (M/L 1) middle {S.ms.median():.2f}')
        say(f'optical radius: middle {S.Ro_k.median():.1f} kpc = {np.median(S.Ropt / S.Rd):.2f} scale lengths')
        k5 = (S.MI - S.Mcor).values; say(f'K5: my magnitude less the authors\' Mcor: middle {np.median(k5):+.3f}, robust spread {1.4826 * np.median(np.abs(k5 - np.median(k5))):.3f} (expected -5 log(100/70) = -0.775 if Mcor is M - 5 log h with the cluster\'s speed; line: middle within 0.10): ' + ('PASS' if abs(np.median(k5) + .775) < .1 else 'FAIL'))
        sg, sc, n = published(); say(f'published scatter ({n} clusters of J/AJ/118/1489): galaxies about the template {sg * SLOPE:.2f} mag = {sg:.4f} dex; clusters\' offsets {sc * SLOPE:.3f} mag = {sc:.4f} dex (at {SLOPE} mag per dex)')
    if what == 'forecast':
        S, K = sample(); js = {}; inn = S.x.values < 1
        for f in FOOT:
            z = own(S, f); L_ = full_loss(S, f); P3 = p3(S, f); P3k = p3(S, f, 'KIND')
            say(f'{f}: own ordinary pull at the optical radius, middle {np.median(z):.2f} a0 (10 and 90 per cent {np.quantile(z, .1):.2f} {np.quantile(z, .9):.2f}); full loss (Newton on stars against the law) middle {np.median(L_):+.3f}, 10 and 90 per cent {np.quantile(L_, .1):+.3f} {np.quantile(L_, .9):+.3f}')
            say(f'   reading 3 PLAIN: middle inside 1 r200 {np.median(P3[inn]):+.3f}; Pi under 0.1 {P3[S.Pi < .1].mean():+.3f}, over 0.4 {P3[S.Pi > .4].mean():+.3f}; spread {P3.std():.3f} | KIND inside {np.median(P3k[inn]):+.3f}')
            for nm, kw in FORMS2:
                P2 = p2(S, K, f, **kw); js[f'{f} | {nm}'] = P2.tolist()
                say(f'   reading 2 {nm:17s}: middle inside 1 r200 {np.median(P2[inn]):+.3f}, mean {P2[inn].mean():+.3f}; x under 0.5 {P2[S.x < .5].mean():+.3f}; 2 to 3 r200 {P2[S.x >= 2].mean():+.3f}; spread {P2.std():.3f}; correlation with reading 3 {np.corrcoef(P2, P3)[0, 1]:+.2f}, with brightness {np.corrcoef(P2, S.MI)[0, 1]:+.2f}')
        json.dump(js, open(H / 'forecast.json', 'w'))
    if what == 'known':
        ok = []; z = np.logspace(-3, 1.5, 60); E = np.logspace(-4, 1, 40)
        d1 = max(max(abs(P.nu_cm22(q, 0.) - P.nu(q)), abs(P.nu_c20(q, 0.) - P.nu(q))) for q in z); up = max(.5 * np.log10(fn(q, e) / P.nu(q)) for fn in (P.nu_cm22, P.nu_c20) for q in z for e in E)
        say(f'K1: no outside pull gives the law, largest difference {d1:.1e}; an outside pull never speeds a disc up by more than 0.001 dex: largest {up:+.1e}; Newton alone is slower at every own pull: {bool((P.nu(z) > 1).all())}'); ok.append(d1 < 1e-9 and up < 1e-3)
        g1, g2 = ring_check(); say(f'K2: pull in the plane of a thin exponential disc at 2.2 Rd (Rd 3 kpc, 5e10 Msun), SI: sum over rings {g1:.4e}, Freeman\'s formula {g2:.4e} m/s^2, ratio {g2 / g1:.4f} (line: within 0.5 per cent)'); ok.append(abs(g2 / g1 - 1) < .005)
        S, K = sample(); cl = dict(K[int(S.cl.value_counts().index[0])]); cl['M'] = P.m200(cl['r200'], cl['z']); Ms, kp = cl['M'] * 1.98892e30, 3.0857e19
        g_si = 6.6743e-11 * Ms / (cl['r200'] * kp)**2; g_pr = P.gpull(np.array([cl['r200']]), cl)[0] * 1e6 / kp
        say(f'K3: {cl["name"]} (most galaxies): pull at r200 worked out in SI {g_si:.4e}, program {g_pr:.4e} m/s^2, ratio {g_pr / g_si:.4f} (line: within 1 per cent); = {g_pr / A0["canonical"]:.2f} a0 canonical'); ok.append(abs(g_pr / g_si - 1) < .01)
        say('K4: see power.out; K5: see count.out'); say('known answers K1 to K3: ' + ('PASS' if all(ok) else 'FAIL'))
    if what == 'power':
        S, K = sample(); fc = json.load(open(H / 'forecast.json')); sg, sc, _ = published(); say(f'made-up samples: galaxies\' scatter {sg:.4f} dex, clusters\' offsets {sc:.4f} dex (the authors\' published ones); {len(S)} galaxies')
        for f in FOOT:
            P2 = np.array(fc[f'{f} | main']); P3 = p3(S, f); say(f'== {f}')
            M0 = mocks(S, P2, P3, sg, sc); s2, s3 = M0[:, 0].std(), M0[:, 1].std()
            for nm, add in (('law kept', None), ('reading 2 PLAIN', P2), ('reading 3 PLAIN', P3), ('reading 2 KIND', np.array(fc[f'{f} | KIND'])), ('reading 3 KIND', p3(S, f, 'KIND'))):
                M = mocks(S, P2, P3, sg, sc, add, seed=11); say(f'   {nm:16s}: b2 {M[:, 0].mean():+.3f} +- {M[:, 0].std():.3f} | b3 {M[:, 1].mean():+.3f} +- {M[:, 1].std():.3f}')
            K4 = [abs(M0[:, 0].mean()) < .3 * s2, abs(M0[:, 1].mean()) < .3 * s3]
            for j, add in ((0, P2), (1, P3)): Ma = mocks(S, P2, P3, sg, sc, add, seed=11); K4.append(abs(Ma[:, j].mean() - 1) < .3 * (s2, s3)[j])
            say(f'   K4 (a forecast put in comes back, mean of {MOCKS} within 0.3 errors): ' + ('PASS' if all(K4) else 'FAIL'))
            for nm, add, j in (('reading 2 PLAIN', P2, 0), ('reading 3 PLAIN', P3, 1)):
                Ma = mocks(S, P2, P3, sg, sc, add, seed=13); s = (s2, s3)[j]
                say(f'   power, {nm}: if the law is kept, words {pd.Series([word(m[j], s) for m in M0]).value_counts().to_dict()}; if {nm} is true, words {pd.Series([word(m[j], s) for m in Ma]).value_counts().to_dict()}')
            M1 = mocks(S, P2, P3, 1.5 * sg, 1.5 * sc); say(f'   with 1.5 times the published scatter: errors b2 {M1[:, 0].std():.3f}, b3 {M1[:, 1].std():.3f}')
            for nm, _, fkw in ROWS[-3:]: Mr = mocks(S, P2, P3, sg, sc, **fkw_of(fkw, S, f)); say(f'   row {nm}: errors b2 {Mr[:, 0].std():.3f}, b3 {Mr[:, 1].std():.3f}')
    if what in ('read', 'mutate'):
        js = {}; _, sc, _ = published()
        for f in FOOT:
            for nm, skw, fkw in ROWS:
                S, K = sample(widths=True, **skw); S = S[S.Wcor > 0].reset_index(drop=True); y0 = np.log10(S.Wcor.values / 2) - law_logv(S, f); P3 = p3(S, f)
                for fn, fk in (FORMS2 if nm == 'MAIN' else FORMS2[:1]):
                    P2 = p2(S, K, f, **fk); P3u = P3 if fn != 'KIND' else p3(S, f, 'KIND'); y = y0 + P2 if what == 'mutate' else y0
                    kw = fkw_of(fkw, S, f); b2, b3, p, s = fit(y, S, P2, P3u, **kw); M0 = mocks(S, P2, P3u, s, sc, **kw); s2, s3 = M0[:, 0].std(), M0[:, 1].std()
                    w1, w2, w3 = word1(b2, s2, b3, s3), word(b2, s2), word(b3, s3); key = f'{f} | {nm} | {fn}'
                    js[key] = dict(n=len(S), b2=b2, s2=s2, b3=b3, s3=s3, scatter=s, offset=p[0], w1=w1, w2=w2, w3=w3)
                    say(f'{f:9s} | {nm:34s} | {fn:17s} | {len(S):3d} galaxies | scatter {s:.3f} | b2 {b2:+.2f} +- {s2:.2f} | b3 {b3:+.2f} +- {s3:.2f} | words: 1 {w1}; 2 {w2}; 3 {w3}')
                if nm == 'MAIN' and what == 'read':
                    A = design(S, P2 * 0, P3 * 0)[:, :-2]; pl, _ = VD.rob(A, y0); r = y0 - A @ pl
                    for lo, hi in ((0, .5), (.5, 1), (1, 2), (2, 3)):
                        k = (S.x >= lo) & (S.x < hi); say(f'      beside: x {lo} to {hi}: {int(k.sum())} galaxies, middle miss after the brightness line {np.median(r[k]) if k.any() else np.nan:+.3f}')
                    for lo, hi in ((0, .1), (.1, .4), (.4, 99)): k = (S.Pi >= lo) & (S.Pi < hi); say(f'      beside: Pi {lo} to {hi}: {int(k.sum())} galaxies, middle miss {np.median(r[k]) if k.any() else np.nan:+.3f}')
                    pd.DataFrame(dict(cluster=S.Cluster, galaxy=S.Galaxy, hot_gas_cluster=S.cname, MI=S.MI, x=S.x, yv=S.yv, Pi=S.Pi, miss=y0, P2=p2(S, K, f), P3=P3)).round(4).to_csv(H / f'galaxies_{f}.csv', index=False)
        if what == 'read':
            r1 = json.load(open(R0 / 'closure_2026_12_31/PSC1_real_galaxies_by_place_in_clusters/read.json'))
            for f in FOOT:
                a, b = js[f'{f} | MAIN | main'], r1[f'{f} | MAIN | main']
                for q in ('2', '3'): d_ = a['b' + q] - b['b' + q]; e_ = np.hypot(a['s' + q], b['s' + q]); say(f'beside PSC1, {f}: b{q} here {a["b" + q]:+.2f} +- {a["s" + q]:.2f}, PSC1 {b["b" + q]:+.2f} +- {b["s" + q]:.2f}, difference {d_:+.2f} = {d_ / e_:+.1f} combined errors (not pooled)')
            A, _ = sample(widths=True, keep_psc1=True); A = A[A.in_psc1 & (A.Wcor > 0)]; T = VD.table(widths=True)
            if len(A):
                ua, ut = TC.xyz(A.ra.values, A.dec.values), TC.xyz(T.RAJ2000.values, T.DEJ2000.values); j = np.argmax(ua @ ut.T, 1); t = T.iloc[j]
                dw = np.log10(A.Wcor.values) - np.log10(t.W50.values / (1 + t.Vhel.values / C) / np.sin(np.radians(t.inc.values)))
                say(f'beside: {len(A)} galaxies in both samples: log of the authors\' corrected width less ALFALFA\'s W50 (over 1 + z and sin of tilt): middle {np.median(dw):+.3f}, robust spread {1.4826 * np.median(np.abs(dw - np.median(dw))):.3f}')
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
            for f in FOOT: a, b = r[f'{f} | MAIN | main']['b2'], u[f'{f} | MAIN | main']['b2']; say(f'mutation {f}: reading 2 put into the real misses moves b2 by {b - a:+.2f} (line: +0.70 or more): ' + ('BITES' if b - a >= .7 else 'DOES NOT BITE'))
