"""Step 1b: what the frozen count 451,727 may include; redshift errors from SDSS against DESI and from repeats."""
import os, numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); g = np.load(os.path.join(HERE, 'tmp', 'gal.npz'))
f, z, w, m = g['fresh'], g['z'], g['warn'], g['m']
print('fresh', f.sum(), 'WARNING 0', (f & (w == 0)).sum(), 'values', dict(zip(*[x[:6] for x in np.unique(w, return_counts=True)])))
for lo, hi in ((.005, .16), (.01, .16), (.01, .2), (.01, .15), (.02, .2), (.01, .25), (.005, .2), (.015, .2), (.02, .16), (.0, .2), (.01, .18), (.01, .17)):
    s = f & (z > lo) & (z < hi); print(lo, hi, s.sum(), (s & (w == 0)).sum())
EXT2 = os.path.join(HERE, '..', '..', '..', '_external_data')
D = fits.open(os.path.join(EXT2, 'desi_dr1_bgs_groups_v1.0', 'bgs-groups-dr1-v1.0.fits'), memmap=True)[1].data
def unit(ra, de):
    ra, de = np.radians(ra), np.radians(de); return np.c_[np.cos(de)*np.cos(ra), np.cos(de)*np.sin(ra), np.sin(de)]
s = np.array(D['Z_ASSIGNED_FLAG']) == 0
T = cKDTree(unit(np.array(D['RA'], float)[s], np.array(D['DEC'], float)[s])); Dz = np.array(D['Z'], float)[s]
k = (z > .02) & (z < .14) & g['hit'] & (g['dflag'] == 0)
q, j = T.query(unit(g['ra'][k], g['dec'][k]))
dv = (z[k] - Dz[j])/(1 + z[k])*299792.458; b = np.abs(dv) < 250; ze = g['zerr'][k]*299792.458
print('SDSS less DESI redshift: n', b.sum(), 'median %.1f km/s, robust sd %.1f' % (np.median(dv[b]), 1.4826*np.median(np.abs(dv[b] - np.median(dv[b])))), 'sd clipped %.1f' % np.std(dv[b][np.abs(dv[b]) < 120]))
for r, n in ((True, 'red'), (False, 'blue')):
    for a, c in ((9, 10.3), (10.3, 10.9), (10.9, 11.8)):
        t = b & (g['red'][k] == r) & (m[k] > a) & (m[k] < c); x = dv[t]
        print('  ', n, a, c, 'n', t.sum(), 'median %.1f robust sd %.1f, formal median %.1f' % (np.median(x), 1.4826*np.median(np.abs(x - np.median(x))), np.median(ze[t])), 'percentiles 16/84 %.1f %.1f' % tuple(np.percentile(x, [16, 84])), 'share beyond 60: %.3f' % np.mean(np.abs(x) > 60))
