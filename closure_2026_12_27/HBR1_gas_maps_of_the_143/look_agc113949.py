"""The one look at AGC 113949 in the Apertif cube, by LOOK_RULES_agc113949.md. Usage: look_agc113949.py CUBE.fits
Written and tested on made-up cubes (test_look.py) before the real cube arrived."""
import sys, csv, os, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
import astropy.units as u
C = 299792.458; F0 = 1420.40575e6
RA, DE, CZ, HALF = 27.4108, 30.6808, 7381.45, 32.0
HERE = os.path.dirname(os.path.abspath(__file__))
LIST = os.path.join(HERE, '../../_external_data/fashi_dr2_2026_10_18/fashi_alfalfa.csv')

def known():
    p = []
    for r in csv.DictReader(open(LIST)):
        for a, d in (('FASHI_RA', 'FASHI_DEC'), ('ALFALFA_RA', 'ALFALFA_DEC')):
            try: p.append((float(r[a]), float(r[d])))
            except ValueError: pass
    return np.array(p)

def look(path, out=print):
    h = fits.getheader(path); w = WCS(h).celestial
    k = [i for i in range(1, h['NAXIS'] + 1) if h[f'CTYPE{i}'].startswith('FREQ')]
    assert k == [3], f'frequency axis not third: {k}'
    n = h['NAXIS3']; f = h['CRVAL3'] + (np.arange(n) + 1 - h['CRPIX3']) * h['CDELT3']
    tgt = SkyCoord(RA, DE, unit='deg'); cen = SkyCoord(h['CRVAL1'], h['CRVAL2'], unit='deg')
    frame = str(h.get('SPECSYS', '')).strip().upper(); date = str(h.get('DATE-OBS', '')).strip() or '2020-03-01T12:00:00'
    vc = 0.0
    if frame not in ('BARYCENT', 'HELIOCEN'):
        assert frame in ('', 'TOPOCENT'), f'frame {frame} not foreseen'
        wsrt = EarthLocation.from_geodetic(6.6033 * u.deg, 52.9147 * u.deg, 16 * u.m)
        vc = tgt.radial_velocity_correction('heliocentric', obstime=Time(date), location=wsrt).to(u.km / u.s).value
    cz = C * (F0 * (1 + vc / C) / f - 1)            # Sun's frame: 1+z_sun = (1+z_seen)(1+vc/c)
    ch = np.where(np.abs(cz - CZ) <= HALF)[0]; dv = abs(np.median(np.diff(cz)))
    out(f"cube {h['NAXIS1']}x{h['NAXIS2']}x{n}; frame '{frame}' date '{date}' shift to Sun {vc:+.2f} km/s; unit {h.get('BUNIT')}")
    out(f"beam {h.get('BMAJ', 0)*3600:.1f} x {h.get('BMIN', 0)*3600:.1f} arcsec; target {tgt.separation(cen).deg:.3f} deg from centre")
    out(f"channels {ch.min()}..{ch.max()} ({len(ch)}), {dv:.2f} km/s each")
    with fits.open(path, memmap=True) as hd:
        d = hd[0].data; d = d[0] if d.ndim == 4 else d
        lo, hi = max(ch.min() - 12, 0), min(ch.max() + 13, n); sub = np.array(d[lo:hi], float)
    bad = [int(c) for c in ch if not np.isfinite(sub[c - lo]).any() or np.nanstd(sub[c - lo]) == 0]
    out(f'empty channels in the window: {bad}')
    assert not bad, 'window has empty channels: stop, rules do not foresee it'
    m = sub[ch.min() - lo:ch.max() + 1 - lo].sum(0) * dv     # Jy/beam km/s
    yy, xx = np.indices(m.shape); s = w.pixel_to_world(xx, yy); s = SkyCoord(s.ra, s.dec)
    lon, lat = s.spherical_offsets_to(cen); X, Y = -lon.arcsec, -lat.arcsec
    kn = known(); kn = kn[(np.abs(kn[:, 1] - cen.dec.deg) < 1) & (np.abs(kn[:, 0] - cen.ra.deg) < 1.5)]
    ks = SkyCoord(np.vstack([kn, [RA, DE]]), unit='deg'); a, b = ks.spherical_offsets_to(cen); KX, KY = -a.arcsec, -b.arcsec
    disc = np.hypot(X, Y) < 0.35 * 3600
    for a, b in zip(KX, KY): disc &= np.hypot(X - a, Y - b) > 120
    v = m[disc & np.isfinite(m)]; sig = 1.4826 * np.median(np.abs(v - np.median(v)))
    def top(a, b):
        q = np.where((np.hypot(X - a, Y - b) <= 30), m, np.nan)
        return (np.nan, None) if np.isnan(q).all() else (np.nanmax(q), np.unravel_index(np.nanargmax(q), q.shape))
    blanks = []; step = 62.0
    for j, b in enumerate(np.arange(-1260, 1261, step * 3 ** .5 / 2)):
        for a in np.arange(-1260, 1261, step) + (j % 2) * step / 2:
            if np.hypot(a, b) > 1230 or (np.hypot(KX - a, KY - b) < 150).any(): continue
            blanks.append(top(a, b)[0])
    blanks = np.array(blanks); blanks = blanks[np.isfinite(blanks)]; N = len(blanks); assert N >= 500, N
    t, at = top(KX[-1], KY[-1]); nb = int((blanks >= t).sum()); snr = t / sig
    out(f'known sources left out (incl. target): {int((np.hypot(KX, KY) < 1410).sum())}; blank places {N}')
    out(f'noise of the sum {sig*1e3:.2f} mJy/beam km/s; highest blank {blanks.max()/sig:.2f} times it, median {np.median(blanks)/sig:.2f}')
    word = 'SEEN' if nb / N < 1 / 500 and snr >= 5 else 'HINT' if nb / N < 1 / 50 else 'NOT SEEN'
    out(f'TARGET {t*1e3:.2f} mJy/beam km/s = {snr:.2f} times the noise; blank places as high {nb} of {N}; peak {np.hypot(X[at]-KX[-1], Y[at]-KY[-1]):.0f} arcsec from the place')
    out('spectrum at that pixel (cz, mJy/beam): ' + ' '.join(f'{cz[i]:.0f}:{sub[i-lo][at]*1e3:+.1f}' for i in range(lo, hi)))
    out(f'WORD: {word}'); return word, snr
if __name__ == '__main__': look(sys.argv[1])
