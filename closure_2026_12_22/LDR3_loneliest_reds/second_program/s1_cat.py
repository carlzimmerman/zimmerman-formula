"""Step 1: the two catalogues on one star mass scale, and the red call for SDSS taught on DESI's clean labels only. No pairs, no companion speeds."""
from lib import *
from astropy.io import fits
from scipy.spatial import cKDTree
from sklearn.ensemble import HistGradientBoostingClassifier
P = Log("s1")
with fits.open(F_DESI, memmap=True) as h:
    d = h[1].data; D = {k: np.array(d[k]).astype(float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "APP_MAG_R", "ABS_MAG_R", "G_R", "WEIGHT")}
fl = D["Z_ASSIGNED_FLAG"]; P("DESI rows", len(fl), "flag 0", (fl == 0).sum(), "flag -1", (fl == -1).sum(), "assigned", (fl > 0).sum(), "other", (fl < -1).sum())
with fits.open(F_WISC) as h:
    w = h[1].data; main = ((w["LEGACY_TARGET1"] & (64 | 128 | 256)) != 0) & (w["SPECPRIMARY"] == 1)
    ok = (w["Z"] > 0) & (w["Z"] < .5) & np.isfinite(w["RA"]) & (w["MSTELLAR_MEDIAN"] > 6)
    W = {k: np.array(w[k][ok]).astype(float) for k in ("RA", "DEC", "Z", "Z_ERR", "MSTELLAR_MEDIAN", "VDISP_MEDIAN", "VDISP_ERR", "WARNING", "SPECPRIMARY")}; W["main"] = main[ok]; W["CA"] = np.array(w["CALPHA"][ok], float)
P("Wisconsin usable", ok.sum(), "of them main sample and primary", W["main"].sum())
ud, uw = unit(D["RA"], D["DEC"]), unit(W["RA"], W["DEC"]); meas = (fl == 0) | (fl == -1)
# match every measured DESI galaxy: within 1.5 arcsec and 0.0015 in z; best row = no warning, then nearest
T = cKDTree(uw); m = np.flatnonzero(meas & (D["Z"] > .003) & (D["Z"] < .35)); dist, idx = T.query(ud[m], k=5, distance_upper_bound=chord(1.5)); best = np.full(len(m), -1)
for k in range(4, -1, -1):
    has = np.isfinite(dist[:, k]); j = np.where(has, idx[:, k], 0); o = has & (np.abs(W["Z"][j] - D["Z"][m]) < .0015); cur = best >= 0
    best = np.where(o & ((W["WARNING"][j] == 0) | ~cur), j, best)
link = np.full(len(fl), -1); link[m] = best; hit = link >= 0; P("matched", hit.sum(), "flag 0", (hit & (fl == 0)).sum(), "flag -1", (hit & (fl == -1)).sum())
mw = np.where(hit, W["MSTELLAR_MEDIAN"][link], np.nan); vd = np.where(hit & (W["WARNING"][link] == 0) & (W["VDISP_MEDIAN"][link] > 0), W["VDISP_MEDIAN"][link], np.nan)
red = D["QUIESCENT"] == 1; z = D["Z"]; lm0 = D["LOGMSTAR"]; co = {}
for nm, col in (("red", red), ("blue", ~red)):
    s = np.flatnonzero((fl == 0) & col & hit & (z > .02) & (z < .16) & (mw > 10) & (lm0 > 8)); A = np.c_[np.ones(len(s)), mw[s] - 11, z[s] - .08]; B, sd, g = clipline(A, (lm0 - mw)[s]); co[nm] = B
    P("scale %s: DESI - Wisconsin = %+.4f %+.4f (m-11) %+.4f (z-0.08), scatter %.3f, n %d" % (nm, *B, sd, g.sum()))
def shift(m, z, r): r = np.asarray(r); f = lambda B: B[0] + B[1]*(m - 11) + B[2]*(np.clip(z, .02, .16) - .08); return m + np.where(r, f(co["red"]), f(co["blue"]))
s = (fl == -1) & hit; P("flag -1 rows: LOGMSTAR equal to Wisconsin's within 0.002: red %.3f blue %.3f" % tuple(np.mean(np.abs(lm0 - mw)[s & c] < .002) for c in (red, ~red)))
# red call from the seven spectral components, taught on flag 0 labels only
X = np.where(np.isfinite(W["CA"]), W["CA"], 0); mid = (z > .02) & (z < .16) & (mw > 9.5); t = np.flatnonzero(hit & (fl == 0) & mid); half = np.random.default_rng(5).random(len(t)) < .5
clf = HistGradientBoostingClassifier(max_iter=150, random_state=1)
q = clf.fit(X[link[t[half]]], red[t[half]]).predict_proba(X[link[t[~half]]])[:, 1]; y = red[t[~half]]; P("red call, unused half of the clean labels: right %.3f, n %d" % (np.mean((q > .5) == y), len(y)))
for a, b in ((10.3, 10.6), (10.6, 10.9), (10.9, 11.2), (11.2, 11.5), (11.5, 11.9)):
    k = (lm0[t[~half]] >= a) & (lm0[t[~half]] < b); P("   DESI mass %.1f-%.1f: purity %.3f, completeness %.3f, true red share %.2f, n %d" % (a, b, y[k & (q > .5)].mean(), (q[k & y] > .5).mean(), y[k].mean(), k.sum()))
pr = clf.fit(X[link[t]], red[t]).predict_proba(X)[:, 1]
k = (fl == -1) & hit & mid; P("flag -1 rows: catalogue label red %.3f, my call red %.3f, agree %.3f" % (red[k].mean(), (pr[link[k]] > .5).mean(), np.mean((pr[link[k]] > .5) == red[k])))
myred = np.where((fl == -1) & hit, pr[link] > .5, red)           # one label scale for the whole DESI catalogue
lm = np.where(fl == -1, shift(lm0, z, myred), lm0); lmcat = np.where(fl == -1, shift(lm0, z, red), lm0)
np.savez(os.path.join(CACHE, "desi.npz"), ra=D["RA"], de=D["DEC"], z=z, lm=lm, lmcat=lmcat, red=myred, redcat=red, f0=fl == 0, meas=meas, ap=D["APP_MAG_R"], ab=D["ABS_MAG_R"], gr=D["G_R"], vd=vd, vde=np.where(hit, W["VDISP_ERR"][link], np.nan), mw=mw)
# SDSS main sample, one row per spot
k = np.flatnonzero(W["main"] & (W["MSTELLAR_MEDIAN"] > 8)); pp = cKDTree(uw[k]).query_pairs(chord(1.), output_type="ndarray"); one = np.ones(len(k), bool); one[pp[:, 1]] = False; k = k[one]
far = ~np.isfinite(cKDTree(ud).query(uw[k], distance_upper_bound=chord(1800.))[0]); P("SDSS main sample", len(k), "outside DESI's sky by half a degree", far.sum(), "(LDR2: 451,727)")
r = pr[k] > .5; np.savez(os.path.join(CACHE, "sdss.npz"), ra=W["RA"][k], de=W["DEC"][k], z=W["Z"][k], ze=W["Z_ERR"][k], mw=W["MSTELLAR_MEDIAN"][k], lm=shift(W["MSTELLAR_MEDIAN"][k], W["Z"][k], r), red=r, pr=pr[k], vd=np.where(W["WARNING"][k] == 0, W["VDISP_MEDIAN"][k], np.nan), vde=W["VDISP_ERR"][k], warn=W["WARNING"][k], fresh=far)
# redshift errors: SDSS against DESI for flag 0 galaxies with both
k = hit & (fl == 0) & (z > .02) & (z < .12); e = C*(W["Z"][link[k]] - z[k])/(1 + z[k]); e = e[np.abs(e) < 200]; P("SDSS less DESI redshift, km/s: median %.1f, robust sd %.1f, sd %.1f, n %d; median formal SDSS error %.1f" % (np.median(e), 1.4826*np.median(np.abs(e - np.median(e))), e.std(), len(e), C*np.median(W["Z_ERR"][link[k]])))
