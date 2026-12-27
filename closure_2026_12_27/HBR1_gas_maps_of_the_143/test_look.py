"""Known-answer tests of look_agc113949.py on made-up cubes: nothing in, a source in, the same source at a wrong speed, two frames."""
import os, sys, tempfile, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
import look_agc113949 as L
def cube(p, amp, cz, frame, vc, seed):
    n, nz = 661, 120; r = np.random.default_rng(seed); s = (30/6/2.355, 15/6/2.355)
    h = fits.Header(); f0 = L.F0/(1+L.CZ/L.C)
    for k, v in dict(CTYPE1='RA---NCP', CTYPE2='DEC--NCP', CTYPE3='FREQ', CRPIX1=331, CRPIX2=331, CRPIX3=60, CRVAL1=27.6, CRVAL2=30.53,
        CRVAL3=f0, CDELT1=-6/3600, CDELT2=6/3600, CDELT3=36621.09, CUNIT1='deg', CUNIT2='deg', CUNIT3='Hz', BMAJ=30/3600, BMIN=15/3600, BUNIT='JY/BEAM').items(): h[k] = v
    h['DATE-OBS'] = '2020-03-01T12:00:00'
    if frame: h['SPECSYS'] = frame
    d = np.array([gaussian_filter(r.normal(size=(n, n)), s) for _ in range(nz)]); d *= 1.86e-3/d.std()
    x, y = WCS(h).celestial.all_world2pix(L.RA, L.DE, 0); g = np.zeros((n, n)); g[int(round(float(y))), int(round(float(x)))] = 1
    g = gaussian_filter(g, s); g /= g.max(); f = f0 + (np.arange(nz)-59)*36621.09
    v = L.C*(L.F0*(1+vc/L.C)/f-1); d += (amp*np.exp(-.5*((v-cz)/20)**2))[:, None, None]*g
    fits.writeto(p, d.astype('>f4'), h, overwrite=True)
from astropy.coordinates import SkyCoord, EarthLocation; from astropy.time import Time; import astropy.units as u
VC = SkyCoord(L.RA, L.DE, unit='deg').radial_velocity_correction('heliocentric', obstime=Time('2020-03-01T12:00:00'), location=EarthLocation.from_geodetic(6.6033*u.deg, 52.9147*u.deg, 16*u.m)).to(u.km/u.s).value
ok = True
with tempfile.TemporaryDirectory() as t:
    for name, a, cz, fr, vc, want in (('nothing', 0, L.CZ, 'TOPOCENT', VC, 'not SEEN'), ('source', 8e-3, L.CZ, 'TOPOCENT', VC, 'SEEN'), ('source, Sun frame', 8e-3, L.CZ, 'BARYCENT', 0, 'SEEN'), ('source, wrong speed', 8e-3, L.CZ+150, '', VC, 'not SEEN')):
        print('---', name); p = os.path.join(t, 'c.fits'); cube(p, a, cz, fr, vc, 5); w, s = L.look(p)
        exp = 8e-3*np.exp(-.5*(np.arange(-28, 29, 7.9)/20)**2).sum()/(1.86e-3*8**.5); good = (w == 'SEEN') == (want == 'SEEN'); ok &= good
        print(f'want {want}, got {w}, {s:.1f} (put in: about {exp if want == "SEEN" else 0:.1f})', 'ok' if good else 'WRONG')
print('ALL OK' if ok else 'FAILED'); sys.exit(not ok)
