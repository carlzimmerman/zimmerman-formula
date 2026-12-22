"""Second program, step 1: SDSS main sample, fresh-sky mask, DESI star-mass scale, red call.
No companion speeds here. Writes tmp/gal.npz."""
import os, sys, time, numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
t0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
EXT = os.path.join(REPO, '..', '_external_data'); EXT2 = os.path.join(REPO, '_external_data')
def unit(ra, de):
    ra, de = np.radians(ra), np.radians(de)
    return np.c_[np.cos(de)*np.cos(ra), np.cos(de)*np.sin(ra), np.sin(de)]
def chord(deg): return 2*np.sin(np.radians(deg)/2)

d = fits.open(os.path.join(EXT, 'sdss_wisconsin_pca', 'wisconsin_pca_bc03-26.fits.gz'), memmap=False)[1].data
print('rows', len(d))
main = (d['LEGACY_TARGET1'] & (64 | 128 | 256)) != 0
ok = main & (d['SPECPRIMARY'] == 1) & (d['MSTELLAR_MEDIAN'] > 8)
print('main', main.sum(), 'main+primary+mass', ok.sum())
d = d[ok]
g = dict(ra=np.array(d['RA'], float), dec=np.array(d['DEC'], float), z=np.array(d['Z'], float), zerr=np.array(d['Z_ERR'], float),
         mw=np.array(d['MSTELLAR_MEDIAN'], float), vd=np.array(d['VDISP_MEDIAN'], float), vde=np.array(d['VDISP_ERR'], float),
         warn=np.array(d['WARNING'], int), sn=np.array(d['SN_MEDIAN'], float),
         ca=np.array(d['CALPHA'], float), cn=np.array(d['CALPHA_NORM'], float))
# duplicates on the sky
u = unit(g['ra'], g['dec']); T = cKDTree(u)
dup = T.query_pairs(chord(1.0/3600), output_type='ndarray')
print('pairs of rows closer than 1 arcsec', len(dup))
keep = np.ones(len(u), bool); keep[dup[:, 1]] = False
g = {k: v[keep] for k, v in g.items()}; u = u[keep]
D = fits.open(os.path.join(EXT2, 'desi_dr1_bgs_groups_v1.0', 'bgs-groups-dr1-v1.0.fits'), memmap=True)[1].data
Dra, Dde, Dz = (np.array(D[k], float) for k in ('RA', 'DEC', 'Z'))
Dq = np.array(D['QUIESCENT'], bool); Dm = np.array(D['LOGMSTAR'], float); Df = np.array(D['Z_ASSIGNED_FLAG'], int)
print('DESI rows', len(Dra), 'flags', dict(zip(*np.unique(Df, return_counts=True))), 'mass range', np.nanpercentile(Dm, [0, 1, 50, 99, 100]))
TD = cKDTree(unit(Dra, Dde))
dist, j = TD.query(u, distance_upper_bound=chord(0.5))
g['fresh'] = ~np.isfinite(dist)
print('fresh-sky galaxies', g['fresh'].sum(), 'of', len(u), ' (criteria say 451,727)')
hit = np.isfinite(dist) & (dist < chord(1.5/3600)); jj = np.where(hit, j, 0)
hit &= np.abs(Dz[jj] - g['z']) < 0.001
mm = np.where(hit, Dm[jj], np.nan); ff = np.where(hit, Df[jj], -99); qq = np.where(hit, Dq[jj], False)
print('matched to DESI', hit.sum(), 'flag counts', dict(zip(*np.unique(ff[hit], return_counts=True))))
same = hit & (ff == -1)
print('flag -1: share with |LOGMSTAR - Wisconsin| < 0.002, quiescent', np.mean(np.abs(mm - g['mw'])[same & qq] < .002), 'other', np.mean(np.abs(mm - g['mw'])[same & ~qq] < .002))
# star mass scale, per colour, on flag 0
co = {}
for nm, q in (('red', True), ('blue', False)):
    s = hit & (ff == 0) & (qq == q) & (g['z'] > .02) & (g['z'] < .16) & (g['mw'] > 10) & np.isfinite(mm) & (mm > 5)
    x, zz, y = g['mw'][s], g['z'][s], (mm - g['mw'])[s]; k = np.ones(len(x), bool)
    for _ in range(20):
        A = np.c_[np.ones(k.sum()), x[k] - 11, zz[k] - .08]; c = np.linalg.lstsq(A, y[k], rcond=None)[0]
        r = y - (c[0] + c[1]*(x - 11) + c[2]*(zz - .08)); sd = r[k].std(); k2 = np.abs(r - r[k].mean()) < 4*sd
        if (k2 == k).all(): break
        k = k2
    co[nm] = c; print('mass scale', nm, 'n', k.sum(), 'd = %.4f %+.4f (m-11) %+.4f (z-0.08), scatter %.3f' % (*c, sd))
# red call from the spectral components
from sklearn.ensemble import HistGradientBoostingClassifier
X = np.c_[g['ca'], np.log10(np.clip(g['cn'], 1e-6, None))]
good = np.isfinite(X).all(1)
tr = hit & (g['z'] > .02) & (g['z'] < .16) & good & (g['mw'] > 9)
X7 = np.where(np.isfinite(g['ca']), g['ca'], 0)
rng = np.random.default_rng(1); half = rng.random(len(u)) < .5
c1 = HistGradientBoostingClassifier(max_iter=120, random_state=1).fit(X7[tr & half], qq[tr & half])
p = c1.predict_proba(X7)[:, 1]
test = tr & ~half
print('red call, components only, on the unused half: right', np.mean((p > .5)[test] == qq[test]))
for a, b in ((10.6, 10.9), (10.9, 11.2), (11.2, 11.8)):
    t = test & (g['mw'] > a) & (g['mw'] < b); r = p > .5
    print('  mass %.1f-%.1f right %.3f purity of red %.3f completeness %.3f n %d' % (a, b, np.mean(r[t] == qq[t]), qq[t & r].mean(), r[t & qq].mean(), t.sum()))
g['pred'] = p; g['red'] = p > .5
g['hit'] = hit; g['dq'] = qq; g['dflag'] = ff; g['dm'] = mm
def dfun(c): return c[0] + c[1]*(g['mw'] - 11) + c[2]*(np.clip(g['z'], .02, .16) - .08)
g['m'] = g['mw'] + np.where(g['red'], dfun(co['red']), dfun(co['blue']))
g['co'] = np.array([co['red'], co['blue']])
np.savez(os.path.join(HERE, 'tmp', 'gal.npz'), **{k: v for k, v in g.items() if k not in ('ca', 'cn')})
print('Z_ERR km/s, percentiles 5 50 95 of main sample', np.percentile(g['zerr'][g['z'] < .15]*299792.458, [5, 50, 95]))
print('seconds %.0f' % (time.time() - t0))
