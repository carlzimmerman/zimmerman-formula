"""CIR1 lists. python3 -B cir1_list.py -> _external_data/cir1/list.npz (claim A) and bgs.npz (claim B). Prints counts only; no sense of motion is formed.
list.npz: every galaxy with a measured redshift below 0.1 (CGS1's union of DESI DR1, SDSS, the Siena atlas and 2MRS, once each), star masses on one scale, flags.
bgs.npz: the DESI DR1 bright-galaxy group catalogue v1.0 below z 0.22, galaxies with their own redshift (flag 0 DESI, -1 SDSS) and, apart, those without."""
from cir1_lib import *; from scipy.spatial import cKDTree; from astropy.io import fits; import glob, pandas as pd
z = np.load(os.path.join(X, "cgs1", "near.npz")); u, cz, lm, src = (z[k] for k in ("u", "cz", "lm", "src")); Z = np.load(os.path.join(X, "sup2", "sdss.npz")); q = Z["z"] < .105; us, zs, ls = xyz(Z["ra"][q], Z["dec"][q]), Z["z"][q] * C, Z["lm"][q]; TS = cKDTree(us)
d, i = TS.query(u, distance_upper_bound=3 / 206265); ok = np.isfinite(d); ok[ok] &= np.abs(zs[i[ok]] - cz[ok]) < 300
# star masses: the SDSS list first; the others are on the atlas's scale in near.npz and are moved to the SDSS list's scale by the middle offset in galaxies that have both
m = np.full(len(u), np.nan); g = np.isfinite(lm) & (src == 0); m[g] = lm[g] - np.interp(lm[g] - .09, (9., 9.75, 10.25, 10.75, 11.25), (.05, .062, .095, .116, .091)); g = np.isfinite(lm) & (src > 0); m[g] = lm[g] - np.interp(lm[g] - .1, (9., 9.75, 10.25, 10.75, 11.25), (.30, .238, .135, .073, .034)); m[ok] = ls[i[ok]]
s = pd.concat([pd.read_csv(f, comment="#") for f in sorted(glob.glob(os.path.join(X, "lam1_sdss_specobj_2026_11_03", "*.csv")))]); s = s[s.z > .0005]; su, sz = xyz(s.ra.values, s.dec.values), s.z.values; tq = cKDTree(su)
def had(u, z, r=8, w=500): d, i = tq.query(u, distance_upper_bound=r / 206265); o = np.isfinite(d); o[o] &= np.abs(sz[i[o]] - z[o]) * C < w; return o
old = had(u, cz / C)
# area where every bright galaxy has a star mass: within 0.4 degree of an SDSS-list galaxy, or 0.25 degree of a galaxy of the DESI group catalogue
area = np.isfinite(TS.query(u, distance_upper_bound=.4 / 57.3)[0]) | np.isfinite(cKDTree(u[src == 0]).query(u, distance_upper_bound=.25 / 57.3)[0])
# the atlas's ellipses: a galaxy's own ellipse (half-length r26 in arcsec, axis ratio, angle), and whether the object lies inside ANOTHER galaxy's ellipse (a piece of a disc, or a fibre put on a disc)
A = pd.read_csv(os.path.join(X, "dtf1_desi_tf", "sga.csv"), usecols=["ra", "dec", "pa", "ba", "d26"]); A = A[np.isfinite(A.d26) & (A.d26 > 0)].reset_index(drop=True); ua = xyz(A.ra.values, A.dec.values); r26 = A.d26.values * 30; d, i = cKDTree(ua).query(u, distance_upper_bound=8 / 206265); own = np.where(np.isfinite(d), np.minimum(i, len(A) - 1), -1); r_, b_, p_ = (np.where(own >= 0, v[own], np.nan) for v in (r26, A.ba.values, A.pa.values)); TU = cKDTree(u); inside = np.zeros(len(u), bool)
e = np.stack([-ua[:, 1], ua[:, 0], 0 * ua[:, 0]], 1); e /= np.linalg.norm(e, axis=1)[:, None]; n_ = np.cross(ua, e)
for k, l in enumerate(TU.query_ball_point(ua, 1.5 * r26 / 206265, workers=6)):
    if len(l) == 0: continue
    l = np.array(l); w = u[l] - ua[k]; E_, N_ = w @ e[k] * 206265, w @ n_[k] * 206265; t = np.radians(A.pa.values[k]) if np.isfinite(A.pa.values[k]) else 0.; a_, c_ = E_ * np.sin(t) + N_ * np.cos(t), E_ * np.cos(t) - N_ * np.sin(t); ba = max(A.ba.values[k], .2) if np.isfinite(A.ba.values[k]) else 1.; inside[l[(np.hypot(a_, c_ / ba) < r26[k]) & (np.hypot(E_, N_) > 8) & (own[l] != k)]] = True
np.savez(os.path.join(S, "list.npz"), u=u, cz=cz, m=m, src=src, old=old, area=area, inside=inside, atlas=own >= 0, r26=r_, ba=b_, pa=p_)
print("claim A list: galaxies %d | with a star mass %.2f | SDSS had the redshift %.2f | area where bright galaxies all have a mass %.2f | inside another galaxy's ellipse %d, of them with an atlas entry of their own %d" % (len(u), np.isfinite(m).mean(), old.mean(), area.mean(), inside.sum(), (inside & (own >= 0)).sum()))
D = fits.open(os.path.join(X, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; z = np.array(D["Z"], float); q = z < .22; ra, de, lm, Mr, fl = (np.array(D[k], float)[q] for k in ("RA", "DEC", "LOGMSTAR", "ABS_MAG_R", "Z_ASSIGNED_FLAG")); sat = np.array(D["IS_SAT"]).astype(bool)[q]; z = z[q]; o = (fl == 0) | (fl == -1); ub = xyz(ra, de)
np.savez(os.path.join(S, "bgs.npz"), u=ub[o], z=z[o], m=lm[o], Mr=Mr[o], old=had(ub[o], z[o], 3, 600), sat=sat[o], desi=fl[o] == 0, u0=ub[~o], z0=z[~o], m0=lm[~o]); print("claim B list: galaxies with their own redshift %d, without %d" % (o.sum(), (~o).sum()))
