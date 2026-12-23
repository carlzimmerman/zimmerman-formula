"""SAC1 shared functions: the five disc sets of RFS1 on SND2's tested distances, each disc with the star-age marks of its SDSS spectrum (GSP2's file)."""
import glob, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.join(HERE, "..", ".."); EXT = os.path.join(TOP, "_external_data"); PUB = os.path.join(EXT, "sac1")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
C1R = None
def xyz(ra, dec): a, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float)); return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1)
def spectra():
    f = os.path.join(PUB, "spec.npy")
    if os.path.exists(f): return np.load(f)
    F = np.concatenate([np.loadtxt(p, delimiter=",", skiprows=2, ndmin=2) for p in sorted(glob.glob(os.path.join(EXT, "gsp2", "sdss_ra*.csv")))]); np.save(f, F); return F
def fibres(ra, dec, cz, F, sep=3., dv=500.):
    """nearest spectrum within sep arcsec of the optical centre and dv km/s; -1 if none"""
    t = cKDTree(xyz(F[:, 0], F[:, 1])); p = xyz(ra, dec); o = np.full(len(p), -1)
    for i, l in enumerate(t.query_ball_point(p, 2 * np.sin(np.radians(sep / 3600) / 2))):
        if l:
            l = np.array(l); l = l[abs(F[l, 2] * 299792.458 - cz[i]) < dv]
            if len(l): o[i] = l[np.argmax(xyz(F[l, 0], F[l, 1]) @ p[i])]
    return o
def discs(ft="canonical"):
    """RFS1's five sets, each with its star marks: gr, rz, rw (cleaned of our own dust), dn, hd and errors. The sets carry crowding (q.y) and misses (q.e): only the reading uses them."""
    sys.path.insert(0, os.path.join(HERE, "..", "RFS1_speed_through_the_cosmos")); import rfs1_lib as R
    F = spectra(); a = R.B.atlas(); Q = R.sets(ft)
    for q in Q:
        d = q.d; j = fibres(d.ra.values, d.dec.values, d.cz.values, F); g = F[np.maximum(j, 0)]; s = a.iloc[d.k.values.astype(int)]; z = s.z_mag_sb26.values - 1.211 * d.ebv.values; w = d.w1.values * 10 ** (.4 * .184 * d.ebv.values)
        x = pd.DataFrame(dict(gr=d.gr.values, rz=np.where((s.z_mag_sb26.values > 5) & (s.z_mag_sb26.values < 25), d.r0.values - z, np.nan), rw=np.where(w > 0, d.r0.values - 22.5 + 2.5 * np.log10(np.maximum(w, 1e-9)), np.nan), D=d.D.values, inc=d.inc.values, rr=d.rr.values, lr=d.lms.values - .7547362 * (d.gr.values - .6), lms=d.lms.values, cz=d.cz.values, tag=q.tag))
        for n, c in (("sn", 3), ("dn", 4), ("edn", 5), ("hd", 6), ("ehd", 7)): x[n] = np.where(j >= 0, g[:, c], np.nan)
        x["spec"] = (x.dn.between(.8, 2.5) & (x.edn > 0) & (x.edn <= .05) & (x.sn >= 5) & (x.ehd > 0) & (x.ehd < 3)).values; x["phot"] = (x.gr.between(0, 1.1) & x.rz.between(-.5, 1.2)).values; x["wise"] = x.rw.between(-4, 4).values
        P = q.P; tel = "A" if q.tag == "oldA" else "F"; f = lambda h: R.L.forecast(P.d, tel, R.FT[ft], lms=P.d.lms.values + h)[0]; q.gam = (f(.05) - f(-.05)) / .1; q.m = x; q.lone = R.lone(P)
    return Q, R
MARKS = dict(all=("rz", "dn", "hd"), wise=("rz", "dn", "hd", "rw"), colours=("rz",), spectra=("dn", "hd"), age=("dn",))
def base(gr, logD=None): g = np.asarray(gr) - .5; X = [np.ones(len(g)), g, g ** 2, g ** 3]; return np.stack(X + ([] if logD is None else [logD - 1.8, (logD - 1.8) ** 2]), 1)
def left(v, X, w=None, cut=5.):
    """what is left of v once X is fitted out; far outliers pulled in"""
    w = np.ones(len(v)) if w is None else w; s = np.sqrt(w)[:, None]; r = v - X @ np.linalg.lstsq(X * s, v * s[:, 0], rcond=None)[0]; k = w > 0; sp = 1.4826 * np.median(abs(r[k] - np.median(r[k]))); u = np.clip(v, v - r - cut * sp, v - r + cut * sp); b = np.linalg.lstsq(X * s, u * s[:, 0], rcond=None)[0]; return np.clip(v - X @ b, -cut * sp, cut * sp), b
