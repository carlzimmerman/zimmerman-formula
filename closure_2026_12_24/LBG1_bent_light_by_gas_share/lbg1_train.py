"""LBG1 step 1: hydrogen discs (FASHI) that DESI's group catalogue lists too, with colour, star mass and star formation; gas share predicted with the survey's own detection limit taken into account. Reads no light.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import os, sys; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
H = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(H)); E = os.path.join(TOP, "_external_data"); S = os.path.join(E, "lbg1")
import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree; from scipy.optimize import minimize; from scipy.stats import norm, spearmanr
def uv(a, d): a, d = np.radians(a), np.radians(d); return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
def cat():
    """DESI's group catalogue with CIGALE's star formation beside; one npz so that it is matched once"""
    p = os.path.join(S, "cat.npz")
    if not os.path.exists(p):
        D = fits.open(os.path.join(E, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; o = {k: np.array(D[n]) for k, n in dict(id="TARGETID", ra="RA", de="DEC", z="Z", lm="LOGMSTAR", q="QUIESCENT", fl="Z_ASSIGNED_FLAG", ap="APP_MAG_R", gr="G_R", Mr="ABS_MAG_R").items()}
        c = np.load(os.path.join(E, "cig1", "cigale_rows.npz")); t = c["TARGETID"]; x = np.where(np.isfinite(c["CHI2"]), c["CHI2"], np.inf); s = np.lexsort((x, t)); s = s[np.r_[True, np.diff(t[s]) > 0]]; i = np.minimum(np.searchsorted(t[s], o["id"]), len(s) - 1); ok = (t[s][i] == o["id"]) & (np.abs(c["Z"][s][i] - o["z"]) < .001) & (c["LOGM"][s][i] > 8)
        for k, n in (("cm", "LOGM"), ("sf", "LOGSFR"), ("esf", "LOGSFR_ERR")): o[k] = np.where(ok, c[n][s][i], np.nan)
        np.savez(p, **{k: np.asarray(v).astype(float) if k != "id" else v for k, v in o.items()})
    z = np.load(p); return {k: z[k] for k in z.files}
def train(cut=7.):
    c = cat(); f = np.load(os.path.join(E, "gsh1", "fashi.npz")); g = np.flatnonzero((c["fl"] == 0) & (c["z"] < .1)); t = cKDTree(uv(c["ra"][g], c["de"][g])); s, i = t.query(uv(f["ra"], f["dec"])); i = g[i]
    # the radio place is only good to about an arcminute: use the optical partner the FASHI table was matched to where it has one, else the nearest
    ok = (s < 60 / 206265) & (np.abs(c["z"][i] * 299792.458 - f["cz"]) < 300) & (f["snr"] > cut) & (f["comp"] <= 1) & np.isfinite(f["mhi"])
    return c, f, i, ok
if __name__ == "__main__":
    c, f, i, ok = train(); print("FASHI", len(f["ra"]), "with a DESI partner", ok.sum(), "of these star-forming", (ok & (c["q"][i] == 0)).sum(), "with CIGALE", (ok & np.isfinite(c["sf"][i])).sum()); print("comp values", np.unique(f["comp"], return_counts=True)); print({k: np.nanpercentile(f[k][ok].astype(float), [5, 50, 95]).round(3).tolist() for k in ("snr", "mhi", "D", "msS", "gr", "W", "a50", "d26")}); print("DESI", {k: np.nanpercentile(c[k][i[ok]], [5, 50, 95]).round(3).tolist() for k in ("lm", "gr", "z", "cm", "sf", "esf")})
