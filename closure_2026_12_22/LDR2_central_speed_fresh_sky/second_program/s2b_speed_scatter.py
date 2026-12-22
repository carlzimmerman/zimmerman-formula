"""Step 2b: is the catalogue's error of the central speed true? SDSS speed against MaNGA's Sigma_Re, by formal error."""
import os, numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); g = np.load(os.path.join(HERE, 'tmp', 'gal.npz')); c = np.load(os.path.join(HERE, 'tmp', 'weigh.npz'))['sigc']
t = fits.open(os.path.join(HERE, '..', '..', '..', '_external_data', 'lam1_dynpop_2026_11_03', 'SDSSDR17_MaNGA_JAM_v2.fits'))[1].data
un = lambda r, e: np.c_[np.cos(np.radians(e))*np.cos(np.radians(r)), np.cos(np.radians(e))*np.sin(np.radians(r)), np.sin(np.radians(e))]
d, j = cKDTree(un(g['ra'], g['dec'])).query(un(np.array(t['obj_ra'], float), np.array(t['obj_dec'], float))); s = np.array(t['Sigma_Re'], float)
k = (d < np.radians(2/3600)) & (t['Qual'] >= 1) & g['red'][j] & (g['m'][j] > 10.6) & (g['m'][j] < 11.8) & (g['vd'][j] > 70) & (s > 50); j = j[k]; s = s[k]
f = g['vde'][j]/g['vd'][j]; r = np.log(s) - np.log(10)*np.polyval(c, np.log10(g['vd'][j]) - 2.3)
for a, b in ((0, .04), (.04, .06), (.06, .08), (.08, .11), (.11, .15), (.15, .4)):
    q = (f > a) & (f < b)
    if q.sum() > 15: x = r[q]; print('formal error %.2f-%.2f: n %d, median formal %.3f, robust scatter of ln(Sigma_Re/predicted) %.3f, offset %.3f' % (a, b, q.sum(), np.median(f[q]), 1.4826*np.median(np.abs(x - np.median(x))), np.median(x)))
for a, b in ((70, 190), (190, 225), (225, 450)):
    S = 10**np.polyval(c, np.log10(g['vd'][j]) - 2.3)*200/200; q = (S > a) & (S <= b); T = s[q]; print('called %d-%d by the SDSS speed: MaNGA says below 190 %.2f, 190-225 %.2f, above 225 %.2f (n %d)' % (a, b, np.mean(T <= 190), np.mean((T > 190) & (T <= 225)), np.mean(T > 225), q.sum()))
