"""Step 1c: what the catalogue's error of the central speed is, for the hosts."""
import os, numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); d = fits.open(os.path.join(HERE, '..', '..', '..', '..', '_external_data', 'sdss_wisconsin_pca', 'wisconsin_pca_bc03-26.fits.gz'), memmap=False)[1].data
s = ((d['LEGACY_TARGET1'] & 448) != 0) & (d['SPECPRIMARY'] == 1) & (d['MSTELLAR_MEDIAN'] > 10.9) & (d['MSTELLAR_MEDIAN'] < 12) & (d['Z'] > .02) & (d['Z'] < .14) & (d['VDISP_MEDIAN'] > 70); d = d[s]
v, e, h = d['VDISP_MEDIAN'], d['VDISP_ERR'], (d['VDISP_P84'] - d['VDISP_P16'])/2; e95 = (d['VDISP_P97P5'] - d['VDISP_P2P5'])/4
print('VDISP_ERR / half of (P84 - P16): median %.3f; quarter of (P97.5 - P2.5) / same: %.3f' % (np.median(e/h), np.median(e95/h)))
for a, b in ((70, 120), (120, 190), (190, 225), (225, 400)): k = (v > a) & (v < b); print('  Vdisp %d-%d: n %d, VDISP_ERR/V percentiles 5 50 95: %s; share below 7%%: %.3f; (P84-P16)/2/V median %.3f' % (a, b, k.sum(), np.round(np.percentile((e/v)[k], [5, 50, 95]), 3), np.mean((e/v)[k] < .07), np.median((h/v)[k])))
