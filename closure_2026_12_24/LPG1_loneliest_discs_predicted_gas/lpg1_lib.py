"""LPG1 library: gas share of discs predicted from their light (colour, size, stars per area, star mass), and a fresh list of lone hosts without measured hydrogen.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, csv, math; sys.dont_write_bytecode = True
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
ME = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(ME), "CGS1_companions_by_gas_share"))
import numpy as np, cgs1_lib as L; from cgs1_lib import *; from scipy.stats import norm; from scipy.optimize import minimize
ST = os.path.join(E_, "lpg1"); os.makedirs(ST, exist_ok=True); END = "LPG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
REAL = L.hosts; SN = 6.5; CZ = (2100., 28500.)
dist = lambda cz: cz / 70 / (1 + .775 * cz / C) / (1 + cz / C)
def atlas():
    p = os.path.join(ST, "atlas.npz")
    if os.path.exists(p): z = np.load(p); return {k: z[k] for k in z.files}
    H = REAL(); import apf1_light as LI; rows = list(csv.DictReader(open(LI.SGA))); A = [LI.light(x) for x in rows]; a = {k: np.array([q[k] for q in A], float) for k in ("ra", "dec", "d26", "z", "gr", "fr", "fz", "a50", "ba")}
    a["sersic"] = np.array([LI.f(x["sersic"]) for x in rows]); a["type"] = np.array([x["type"] for x in rows]); a["mult"] = np.array([LI.f(x["group_mult"]) for x in rows]); a["r26"] = a["d26"] * 30
    J = json.load(open(os.path.join(D22, "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["fr"]; N = neighbours(); u = xyz(np.nan_to_num(a["ra"]), np.nan_to_num(a["dec"])); s, j = cKDTree(N["u"]).query(u); ok = s < 5 / 206265; a["cz"] = np.where(ok, N["cz"][j], a["z"] * C); a["czsrc"] = np.where(ok, N["src"][j], -1)
    s, i = cKDTree(u).query(xyz(H["ra"], H["dec"])); assert (s < 1e-7).all(); n = len(u)
    for k in ("mg", "snr", "eg", "D", "ms", "cz"): v = np.full(n, np.nan); v[i] = H[k]; a["hi_" + k] = v
    good = (a["fr"] > 0) & (a["gr"] > -.3) & (a["gr"] < 1.6); a["lf"] = np.where(good, np.log10(.5 * np.where(good, a["fr"], 1)) + J["c0"] + J["c1"] * (np.clip(a["gr"], -.3, 1.6) - .6), np.nan); np.savez(p, **a); return a
def feats(ms, gr, a50k, conc, z):
    """columns made of: star mass, colour, stars per area, concentration"""
    m, c, s, q = ms - 10, (gr - .5) / .15, (ms - 2 * np.log10(a50k) - 8.) / .4, conc / .15; return np.stack([np.ones(len(ms)), m, c, s, q, m * m, c * c, s * s, m * c, m * s, c * s], 1)
def disc(a, ms): return (a["sersic"] < 2.5) & (a["gr"] < .62 + .08 * (ms - 10)) & (a["gr"] > .1) & (a["ba"] > .15)
def train(X, y, cut, w=None):
    """y is seen only above cut (a detection limit of its own for every disc): truncated normal, straight in the columns"""
    b = np.linalg.lstsq(X, y, rcond=None)[0]; s = (y - X @ b).std()
    def f(t):
        s = math.exp(t[-1]); m = X @ t[:-1]; r = (y - m) / s; a = (m - cut) / s; h = np.exp(norm.logpdf(a) - norm.logcdf(a)); g = np.r_[-(X.T @ (r / s - h / s)), -(r * r - 1 + a * h).sum()]; return (.5 * r * r + math.log(s) + norm.logcdf(a)).sum(), g
    o = minimize(f, np.r_[b, math.log(s)], jac=True, method="BFGS", options=dict(maxiter=400)); return o.x[:-1], math.exp(o.x[-1])
def made(fresh=True, corr=True, tilt=0., red=False, seen=False):
    """hosts in cgs1_lib's form with gas share PREDICTED. fresh: only galaxies no hydrogen survey has measured. corr: inside the surveys' sky, not being seen lowers the expected gas. tilt: dex added to log stars per 0.15 mag of colour above the middle colour at that mass. seen: only discs with measured hydrogen (true gas kept in mgt)"""
    a = atlas(); J = json.load(open(os.path.join(ME, "lpg1_gas.json"))); D = dist(a["cz"]); ms = a["lf"] + 2 * np.log10(np.where(D > 0, D, np.nan)); hi = np.isfinite(a["hi_mg"]); ok = np.isfinite(ms) & (ms > 8.8) & (ms < 11.6) & (a["cz"] > CZ[0]) & (a["cz"] < CZ[1]) & (a["a50"] > 0) & np.isfinite(a["sersic"]) & (a["mult"] == 1) & np.isfinite(a["r26"]) & disc(a, ms); ok &= (~hi if fresh else hi if seen else True); g = np.flatnonzero(ok)
    ms, D, gr = ms[g], D[g], a["gr"][g]; X = feats(ms, gr, a["a50"][g] * D * 1e3 / 206265, np.log10(a["r26"][g] / a["a50"][g]) - .4, None); m = X @ np.array(J["b"]); s = J["s"]; u = xyz(a["ra"][g], a["dec"][g]); t = cKDTree(xyz(a["ra"][hi], a["dec"][hi])); n = np.array([len(q) for q in t.query_ball_point(u, math.radians(1.5))]); inside = n >= 8; al = (J["lim"] + 2 * np.log10(D) - ms - m) / s
    if corr: m = np.where(inside & ~hi[g], m - s * np.exp(norm.logpdf(al) - norm.logcdf(al)), m)
    mid = np.polyval(np.polyfit(ms, gr, 2), ms); ms = ms + tilt * (gr - mid) / .15; mg = ms + m; H = dict(ra=a["ra"][g], dec=a["dec"][g], cz=a["cz"][g], ms=ms, mg=mg, snr=np.full(len(g), 99.), r26=a["r26"][g], eg=np.zeros(len(g)), D=D, gr=gr, src=inside.astype(float), dgr=gr - mid, mgt=a["hi_mg"][g], czs=a["czsrc"][g]); H["mb"] = L10(10 ** ms + 10 ** mg); H["x"] = share(ms, mg); return H
def desi():
    """star-forming galaxies of the DESI group catalogue with a measured redshift, star mass from its red light and colour on the atlas's scale; colour only, no size is listed"""
    p = os.path.join(ST, "desi.npz")
    if os.path.exists(p): z = np.load(p); return {k: z[k] for k in z.files}
    from astropy.io import fits; d = fits.open(os.path.join(E_, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; z = np.array(d["Z"], float); f = np.array(d["Z_ASSIGNED_FLAG"]); k = (z * C > CZ[0]) & (z * C < CZ[1]) & (f <= 0) & (f >= -1); T = {n: np.array(d[c], float)[k] for n, c in dict(ra="RA", dec="DEC", z="Z", l="ABS_MAG_R", c="G_R", q="QUIESCENT").items()}
    a = atlas(); ma = a["lf"] + 2 * np.log10(np.where(a["cz"] > 0, dist(np.where(a["cz"] > 0, a["cz"], 1)), np.nan)); g = np.isfinite(a["ra"]); ig = np.flatnonzero(g); s, i = cKDTree(xyz(a["ra"][g], a["dec"][g])).query(xyz(T["ra"], T["dec"])); i = ig[i]; T["at"] = np.where(s < 5 / 206265, i, -1); m = (T["at"] >= 0) & np.isfinite(ma[i]) & (abs(a["cz"][i] - T["z"] * C) < 300) & (T["q"] == 0) & (T["l"] < -17)
    X = lambda k: np.stack([np.ones(k.sum()), T["c"][k] - .65, T["z"][k] - .05], 1); y = (ma[i] + .4 * T["l"])[m]; w = np.ones(len(y), bool)
    for _ in range(6): b = np.linalg.lstsq(X(m)[w], y[w], rcond=None)[0]; r = y - X(m) @ b; w = abs(r - np.median(r[w])) < 3 * r[w].std()
    T["ms"] = -.4 * T["l"] + X(np.ones(len(T["l"]), bool)) @ b; T["fit"] = np.r_[b, r[w].std(), w.sum()]; np.savez(p, **T); return T
def dfeats(ms, c): m, c = ms - 10, (c - .65) / .13; return np.stack([np.ones(len(ms)), m, c, m * m, c * c, m * c], 1)
def made_desi(fresh=True, corr=True, tilt=0.):
    """hosts of the DESI catalogue that the atlas list does not have, gas share from colour and star mass alone"""
    T, a = desi(), atlas(); J = json.load(open(os.path.join(ME, "lpg1_gas.json"))); hi = np.isfinite(a["hi_mg"]); at = T["at"].astype(int); k = (T["q"] == 0) & (T["ms"] > 8.8) & (T["ms"] < 11.6) & np.isfinite(T["c"]) & (at < 0); T = {n: v[k] for n, v in T.items() if n != "fit"}; D = dist(T["z"] * C); u = xyz(T["ra"], T["dec"]); th = cKDTree(xyz(a["ra"][hi], a["dec"][hi])); s, _ = th.query(u); far = s > 60 / 206265; T = {n: v[far] for n, v in T.items()}; D, u = D[far], u[far]; n = np.array([len(q) for q in th.query_ball_point(u, math.radians(1.5))]); inside = n >= 8; ms = T["ms"]; m = dfeats(ms, T["c"]) @ np.array(J["db"]); s = J["ds"]; al = (J["lim"] + 2 * np.log10(D) - ms - m) / s
    if corr: m = np.where(inside, m - s * np.exp(norm.logpdf(al) - norm.logcdf(al)), m)
    mid = np.polyval(np.polyfit(ms, T["c"], 2), ms); ms = ms + tilt * (T["c"] - mid) / .13; mg = ms + m; n = len(ms); H = dict(ra=T["ra"], dec=T["dec"], cz=T["z"] * C, ms=ms, mg=mg, snr=np.full(n, 99.), r26=np.full(n, 8.), eg=np.zeros(n), D=D, gr=T["c"], src=inside.astype(float), dgr=T["c"] - mid, mgt=np.full(n, np.nan), czs=np.zeros(n)); H["mb"] = L10(10 ** ms + 10 ** mg); H["x"] = share(ms, mg); return H
def both(tilt=0., which="both", **kw):
    A = made(tilt=tilt, **kw); A["kind"] = np.zeros(len(A["ms"]))
    if which == "atlas": return A
    B = made_desi(tilt=tilt, corr=kw.get("corr", True)); B["kind"] = np.ones(len(B["ms"])); return B if which == "desi" else {k: np.r_[A[k], B[k]] for k in A}
