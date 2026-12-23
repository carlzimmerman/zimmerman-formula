"""Check 1. The compiled loop against a plain full-array sum, and Sigma_crit against astropy."""
import numpy as np
from astropy.cosmology import FlatLambdaCDM
from astropy.constants import c, G
import astropy.units as u
from common import EDGES, RESP, ZS, da, inv_sigcrit, north
from engine import Shapes, Mask, Sample

co = FlatLambdaCDM(H0=70, Om0=0.3)
worst = 0
for zl in (0.09, 0.2, 0.3, 0.44):
    a = 1 / (c ** 2 / (4 * np.pi * G) * co.angular_diameter_distance(ZS) / co.angular_diameter_distance(zl)
             / co.angular_diameter_distance_z1z2(zl, ZS)).to(u.Msun / u.pc ** 2).value
    b = inv_sigcrit(zl)[0]
    k = b > 0
    assert (k == (ZS - zl > 0.2)).all()
    worst = max(worst, np.abs(b[k] / a[k] - 1).max())
print('inverse critical density against astropy: worst relative difference %.1e' % worst)

sh = Shapes()
sh.rotate(1)
rng = np.random.default_rng(3)
with np.load(__import__('common').STORE + '/lenses.npz') as L:
    ra, dec, z = L['s_ra'], L['s_dec'], L['s_z']
i = rng.choice(np.flatnonzero(Mask().usable(ra, dec, z)), 25)
t = sh.rings(ra[i], dec[i], z[i])
sr, ss = sh.ra, np.arcsin(sh.sd)
worst = 0
for j, k in enumerate(i):
    a0, d0 = np.radians(ra[k]), np.radians(dec[k])
    near = np.flatnonzero(np.abs(ss - d0) < 0.006)
    a, d = sr[near], ss[near]
    # great circle distance and bearing, textbook formulas
    r = 2 * np.arcsin(np.sqrt(np.sin((d - d0) / 2) ** 2 + np.cos(d) * np.cos(d0) * np.sin((a - a0) / 2) ** 2))
    th = np.arctan2(np.sin(a - a0) * np.cos(d), np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0))
    phi = np.pi / 2 - th                   # bearing is from north to east; phi from east to north
    ed = EDGES / 1000 / da(z[k])
    b = sh.bin[near].astype(int)
    ic = inv_sigcrit(z[k])[0][b]
    R = RESP[north(ra[k:k + 1], dec[k:k + 1])[0]][b]
    w, g1, g2 = (x[near].astype(float) for x in (sh.w, sh.g1, sh.g2))
    for q in range(5):
        m = (r >= ed[q]) & (r < ed[q + 1]) & (ic > 0)
        a_ = w * ic / R
        ref = [m.sum(), (w * ic ** 2)[m].sum(), (a_ ** 2 * sh.s2[b])[m].sum(), -(a_ * g1 * np.cos(2 * phi))[m].sum(),
               -(a_ * g2 * np.sin(2 * phi))[m].sum(), (a_ * g1 * np.sin(2 * phi))[m].sum(), -(a_ * g2 * np.cos(2 * phi))[m].sum()]
        ref = np.array(ref)
        scale = np.array([1, ref[1], ref[2]] + [np.sqrt(ref[2])] * 4)
        bad = np.abs(t[j, q] - ref) / np.where(scale > 0, scale, 1)
        assert np.isfinite(bad).all()
        worst = max(worst, bad.max())
print('ring sums against a plain sum, 25 places, 5 rings, 7 sums: worst difference %.1e (of the value or of the noise)' % worst)
assert worst < 0.01
print('PASS')
