"""Second way for the clock: astropy's coordinates and scipy's DOP853 in place of our matrix and leaps; middle values, no error draws."""
import numpy as np, warnings; warnings.filterwarnings('ignore')
import astropy.units as u, astropy.coordinates as c
from scipy.integrate import solve_ivp
import nlg2_lib as N
fr = c.Galactocentric(galcen_distance=8.18*u.kpc, z_sun=20*u.pc, galcen_v_sun=c.CartesianDifferential([11, 248, 7]*u.km/u.s)); rows = N.dwarf_rows()
X, V = N.start(rows, 1, 0); rp = N.nearest(X, V, 'main'); t, R, w = N.back(X, V, 'main'); worst = [0, 0, 0]
print('%-18s %8s %8s | %8s %8s   (kpc; million years since last nearest approach)' % ('dwarf', 'near', '2nd way', 'since', '2nd way'))
for i, x in enumerate(rows):
    g = c.SkyCoord(ra=float(x['ra'])*u.deg, dec=float(x['dec'])*u.deg, distance=float(x['distance'])*u.kpc, pm_ra_cosdec=float(x['pmra'])*u.mas/u.yr, pm_dec=float(x['pmdec'])*u.mas/u.yr, radial_velocity=float(x['vlos_systemic'])*u.km/u.s).transform_to(fr)
    p = g.cartesian.xyz.to_value(u.kpc); v = g.velocity.d_xyz.to_value(u.km/u.s)
    def f(s, y): r = np.sqrt(y[:3]@y[:3]); return np.r_[y[3:]*N.KM, -N.vc2(r, 'main')/r**2*y[:3]*N.KM]
    ev = lambda s, y: y[:3]@y[3:]
    ev.direction = 1
    o = solve_ivp(f, (0, 6000), np.r_[p, -v], method='DOP853', rtol=1e-9, atol=1e-9, events=ev)
    a = o.t_events[0]; near = np.linalg.norm(o.y_events[0][0][:3]) if len(a) else np.nan; s2 = a[0] if len(a) else np.inf
    r = R[:, i, 0]; k = np.nonzero((r[1:-1] < r[:-2]) & (r[1:-1] <= r[2:]))[0]; s1 = t[k[0]+1] if len(k) else np.inf
    d = [np.linalg.norm(p-X[i, 0])/np.linalg.norm(p), abs(near-rp[i, 0])/rp[i, 0] if len(a) else 0, abs(s1-s2) if np.isfinite(s1+s2) else 0]; worst = np.maximum(worst, d)
    if x['key'] in ('eridanus_4', 'ursa_major_1', 'ursa_major_2', 'willman_1', 'segue_1', 'horologium_1', 'carina_3', 'draco_1', 'ursa_minor_1', 'leo_1', 'grus_1', 'centaurus_1'): print('%-18s %8.1f %8.1f | %8.0f %8.0f' % (x['key'], rp[i, 0], near, s1, s2))
print('worst over 43: place %.1e, nearest approach %.1e (both as a share), time %.1f million years' % tuple(worst))
