"""Builds the two samples of PAGE.md section 3 from the raw catalogues (blind second program)."""
import json, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(HERE))
NUM = json.load(open(os.path.join(HERE, 'given', 'numbers.json')))
C = 299792.458
P = lambda *a: os.path.join(TOP, *a)

def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)]
def chord(arcsec): return 2*np.sin(np.radians(np.asarray(arcsec)/3600.)/2)

def atlas():
    a = pd.read_csv(P('_external_data/dtf1_desi_tf/sga.csv'), low_memory=False)
    g, r = a.g_mag_sb26.values, a.r_mag_sb26.values
    ok = (g > 5) & (g < 25) & (r > 5) & (r < 25)
    g = g - 3.214*a.ebv; r = r - 2.165*a.ebv
    a['gr'] = g - r; a['r0'] = r
    a['good'] = ok & (a.gr >= -0.3) & (a.gr <= 1.6)
    a['cz'] = np.where(a.z_leda > -1, a.z_leda*C, np.nan)
    return a

def logms(r0, gr, D):
    s = NUM['star_light']
    return np.log10(0.5*10**(0.4*(22.5-r0))*D**2) + s['c0'] + s['c1']*(gr-0.6)
def tilt(q):
    return np.degrees(np.arccos(np.sqrt(np.clip((q*q-0.04)/0.96, 0, 1))))
def mbx(lms, lmhi):
    lmg = lmhi + np.log10(1.33)
    mb = np.log10(10**lms + 10**lmg)
    return mb, lmg - lms - np.polyval(NUM['usual_gas_share'], np.clip(mb, 8.5, 11.5))

def fashi(a, tree, snr_lo=15, snr_hi=1e9, log=print):
    f = pd.read_csv(P('_external_data/fashi_dr2_2026_10_18/fashi_dr2.csv'))
    both = set(pd.read_csv(P('_external_data/fashi_dr2_2026_10_18/fashi_alfalfa.csv')).FASHI_ID)
    cal = set(NUM['calibrators_fashi_id'])
    f = f[(f.snr >= snr_lo) & (f.snr < snr_hi)]
    log('  FASHI rows in this snr range', len(f))
    f = f[~f.fashi_id.isin(both) & ~f.fashi_id.isin(cal)].reset_index(drop=True)
    log('  not shared, not a calibrator', len(f))
    f = f[(f.distance > 15) & (f.mass > 7) & (f.W_50_err < 0.10*f.W_50)].reset_index(drop=True)
    log('  distance, hydrogen, width error', len(f))
    near = tree.query_ball_point(unit(f.ra, f.dec), chord(180.))
    acz, d26 = a.cz.values, a.d26.values; axyz = unit(a.ra, a.dec)
    fx = unit(f.ra, f.dec); idx = np.full(len(f), -1); nb = np.zeros(len(f), bool)
    for i, l in enumerate(near):
        if not l: continue
        l = np.array(l); dv = np.abs(acz[l]-f.v_opt.values[i])
        dist = np.linalg.norm(axyz[l]-fx[i], axis=1)
        c = l[(dist <= chord(90.)) & ~(dv > 500)]
        if len(c) == 0: continue
        k = c[np.argmax(d26[c])]; idx[i] = k
        nb[i] = np.any((l != k) & ~(dv > 1000))
    f['k'] = idx; f['nb'] = nb
    f = f[f.k >= 0].reset_index(drop=True); log('  atlas partner', len(f))
    s = a.iloc[f.k.values].reset_index(drop=True)
    d = pd.DataFrame(dict(id=f.fashi_id, ra=s.ra, dec=s.dec, D=f.distance, cz=f.v_opt, lmhi=f.mass, W=f.W_50,
        inc=tilt(s.ba.values), snr=f.snr, egas=f.mass_err, r0=s.r0, gr=s.gr, col=s.gr, ebv=s.ebv, good=s.good,
        nb=f.nb, d26=s.d26, ell=f.ell_maj, k=f.k, zm=s.z_mag_sb26, w1=s.flux_w1, morph=s.morphtype, sersic=s.sersic, W20=f.W_20, rr=s.r_sma50))
    d['lms'] = logms(d.r0, d.gr, d.D); d['mb'], d['x'] = mbx(d.lms, d.lmhi)
    for n, c in (('star mass', d.good), ('tilt', (d.inc >= 45) & (d.inc <= 80)), ('ebv', d.ebv < 0.15), ('no neighbour', ~d.nb), ('mb', (d.mb >= 9) & (d.mb <= 11.5))):
        d = d[c.reindex(d.index)]; log('  ', n, len(d))
    return d.reset_index(drop=True)

def tsv(name):
    L = [l.rstrip('\n') for l in open(P('real_research/data', name)) if not l.startswith('#') and l.strip()]
    h = L[0].split('\t'); d = pd.DataFrame([l.split('\t') for l in L[3:]], columns=h)
    d['AGC'] = d.AGC.str.strip().str.lstrip('0')
    for c in h[1:]: d[c] = pd.to_numeric(d[c].str.strip(), errors='coerce')
    return d

def alfalfa(a, tree, log=print):
    h = tsv('alfalfa_a100_haynes2018.tsv')
    t1 = tsv('alfalfa_sdss_durbala2020_t1.tsv')[['AGC', 'RAJ2000', 'DEJ2000', 'b/a']]
    t2 = tsv('alfalfa_sdss_durbala2020_t2.tsv')[['AGC', 'g-i', 'logMsT', 'logMsM']]
    h = h.merge(t1, on='AGC').merge(t2, on='AGC'); log('  ALFALFA joined', len(h))
    h['snw'] = h.SNR*np.sqrt(h.W50/200)
    h = h[(h.HI == 1) & (h.snw >= 12) & (h.Dist > 15) & (h.e_W50 < 0.2*h.W50) & (h.logMHI > 7) & ~h.AGC.isin(set(map(str, NUM['calibrators_alfalfa_agc'])))].reset_index(drop=True)
    log('  code, snr, D, width error, hydrogen, calibrators', len(h))
    ux = unit(h.RAJ2000, h.DEJ2000); axyz = unit(a.ra, a.dec); idx = np.full(len(h), -1)
    for i, l in enumerate(tree.query_ball_point(ux, chord(9*a.d26.max()))):
        if not l: continue
        l = np.array(l); dist = np.linalg.norm(axyz[l]-ux[i], axis=1)
        ok = (dist <= chord(np.maximum(10., 9*a.d26.values[l]))) & ~(np.abs(a.cz.values[l]-h.Vhel.values[i]) > 500)
        if ok.any(): idx[i] = l[ok][np.argmin(dist[ok])]
    h['k'] = idx; h = h[h.k >= 0].reset_index(drop=True); log('  atlas partner', len(h))
    s = a.iloc[h.k.values].reset_index(drop=True)
    d = pd.DataFrame(dict(id=h.AGC, ra=h.RAJ2000, dec=h.DEJ2000, D=h.Dist, cz=h.Vhel, lmhi=h.logMHI, W=h.W50, inc=tilt(h['b/a'].values),
        inca=tilt(s.ba.values), snr=h.snw, egas=0.06, r0=s.r0, gr=s.gr, col=h['g-i'], ebv=s.ebv, good=s.good, d26=s.d26,
        morph=s.morphtype, sersic=s.sersic, W20=h.W20, k=h.k, zm=s.z_mag_sb26, w1=s.flux_w1, lmsM=h.logMsM, lmsT=h.logMsT, rr=s.r_sma50))
    d['lms'] = logms(d.r0, d.gr, d.D); d['mb'], d['x'] = mbx(d.lms, d.lmhi)
    for n, c in (('star mass', d.good), ('tilt', (d.inc >= 45) & (d.inc <= 80)), ('tilts agree', (d.inc-d.inca).abs() <= 8), ('mb', (d.mb >= 9) & (d.mb <= 11.5))):
        d = d[c.reindex(d.index)]; log('  ', n, len(d))
    return d.reset_index(drop=True)

if __name__ == '__main__':
    os.makedirs(os.path.join(HERE, 'scratch'), exist_ok=True)
    out = open(os.path.join(HERE, 'b_samples.out'), 'w')
    def log(*x): print(*x); print(*x, file=out)
    a = atlas(); tree = cKDTree(unit(a.ra, a.dec)); log('atlas', len(a), 'good light', int(a.good.sum()), 'z_leda within 1e-4 of 0:', int((a.z_leda.abs() < 1e-4).sum()))
    S = {}
    log('FASHI (page: 8523)'); S['F'] = fashi(a, tree, log=log)
    log('ALFALFA (page: 3525)'); S['A'] = alfalfa(a, tree, log=log)
    log('FASHI fresh, snr 8 to 15'); S['N'] = fashi(a, tree, 8, 15, log=log)
    for k, v in S.items():
        v.to_pickle(os.path.join(HERE, 'scratch', 's_%s.pkl' % k))
        log(k, 'n', len(v), 'in 20-120 Mpc', int(((v.D >= 20) & (v.D <= 120)).sum()), 'north of 32.375:', int((v.dec > 32.375).sum()), 'repeat ids', int(v.id.duplicated().sum()), 'repeat places', int(v[['ra', 'dec']].duplicated().sum()))
    np.save(os.path.join(HERE, 'scratch', 'atlas.npy'), a[['ra', 'dec', 'cz']].values)
    log('against the page: FASHI %+.2f per cent, ALFALFA %+.2f per cent' % (100*(len(S['F'])/8523-1), 100*(len(S['A'])/3525-1)))
    log('Adopts nothing. kappa = 1/2 FITTED; not theory closed.')
