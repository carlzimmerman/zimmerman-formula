"""CNL1 common parts: catalogue companions of lone galaxies and of simulated lone hosts, counted alike. WFI7's programs are read, not changed. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys; sys.dont_write_bytecode = True; HC = os.path.dirname(os.path.abspath(__file__)); RP_ = os.path.dirname(os.path.dirname(HC)); XC = os.path.join(RP_, "_external_data", "cnl1"); X10 = os.path.join(RP_, "_external_data", "wfi10")
os.environ.setdefault("WFI7_STORE", os.path.join(RP_, "_external_data", "wfi7")); os.environ.setdefault("WFI7_CAT", os.path.join(X10, "ML", "bgs-groups-dr1-v1.0.fits")); sys.path.insert(0, os.path.join(os.path.dirname(HC), "WFI7_equal_mass_by_light"))
from wfi7_lib import *; from wfi7_sim import base, BOX, SA, KP, VH; HERE = HC
R0, R1, W0, GAPC = 30., 300., 1000., .15; BG = (700., 1000.); ZG = np.arange(.035, .305, .01)                       # companions: kpc, km/s, at least this much lighter than the host; ring for the background
def depth(c, q=90):
    """log star mass above which q per cent of galaxies at that redshift are brighter than r 19.5"""
    ms = (c["fl"] == 0) | (c["fl"] == -1); g = ms & (c["ap"] > 19.3) & (c["ap"] < 19.5); return np.array([np.percentile(c["lm"][g & (np.abs(c["z"] - a) < .005)], q) for a in ZG])
def lenses(nm): Z = np.load(os.path.join(STORE, f"lens_{nm}.npz")); return {k: Z[k] for k in Z.files}
def realpairs(c, L, lim, rmax=1000., w=1500.):
    """measured galaxies round each lens: (lens, partner, kpc, km/s), lighter than the host by GAPC and above the depth at its redshift"""
    ms = (c["fl"] == 0) | (c["fl"] == -1); sp = np.flatnonzero(ms & (c["z"] > .03) & (c["z"] < .32) & (c["lm"] > 8.)); T = cKDTree(uv(c["ra"][sp], c["de"][sp])); u = uv(L["ra"], L["de"]); DA = DC(L["z"]) / (1 + L["z"]); I, J, R, V = [], [], [], []; fl = np.interp(L["z"], ZG, lim)
    for a in range(0, len(u), 5000):
        b = slice(a, a + 5000); nb = T.query_ball_point(u[b], rmax / 1e3 / DA[b], workers=3); n = np.array([len(x) for x in nb]); i = np.repeat(np.arange(a, a + len(n)), n); j = sp[np.concatenate([np.array(x, int) for x in nb])]; v = C * (c["z"][j] - L["z"][i]) / (1 + L["z"][i]); k = (j != L["k"][i]) & (np.abs(v) < w) & (c["lm"][j] > fl[i]) & (c["lm"][j] < L["lm"][i] - GAPC); i, j, v = i[k], j[k], v[k]; r = np.sqrt(((u[i] - uv(c["ra"][j], c["de"][j])) ** 2).sum(1)) * DA[i] * 1e3; I.append(i); J.append(j); R.append(r); V.append(v)
    return [np.concatenate(x) for x in (I, J, R, V)]
def count(I, R, V, n, w=None, r0=R0, r1=R1, W=W0):
    """companions per host, and the background the far ring gives for the same area"""
    w = np.ones(len(I)) if w is None else w; k = np.abs(V) < W; a = k & (R > r0) & (R < r1); b = k & (R > BG[0]) & (R < BG[1]); return np.bincount(I[a], w[a], n), np.bincount(I[b], w[b], n) * (r1 ** 2 - r0 ** 2) / (BG[1] ** 2 - BG[0] ** 2)
def match(c, a, area=AREA):
    """simulated star mass -> DESI's, by number per volume, each step of star mass counted out to where it is seen (depth 90)"""
    lim = depth(c); ms = (c["fl"] == 0) | (c["fl"] == -1); t = np.arange(8.9, 11.95, .05); n = []
    for x in t: zm = float(np.clip(np.interp(x, lim, ZG), .05, .20)); V = (DC(zm) ** 3 - DC(.03) ** 3) * area / 41252.96 * 4 * np.pi / 3; m = (c["z"] > .03) & (c["z"] < zm) & (c["lm"] > x); n.append(np.sqrt(m.sum() * (m & ms).sum() / MEAS) / V * (BOX / .7) ** 3)
    n = np.minimum.accumulate(np.array(n)); return np.interp(n, np.arange(1, len(a) + 1), a), t
def tomass(x, sc): p, t = sc; return np.where(x < p[0], t[0] + (x - p[0]), np.where(x > p[-1], t[-1] + (x - p[-1]), np.interp(x, p, t)))
def simpairs(P, V, lm, H, ax, rmax=1000., w=1500.):
    """partners of simulated hosts along axis ax: (host, partner, kpc, km/s)"""
    o = [y for y in range(3) if y != ax]; X = P[:, o] % BOX; s = (P[:, ax] + V[:, ax] / VH) % BOX; S = np.flatnonzero(lm > 8.9); T = cKDTree(X[S], boxsize=BOX); I, J, R, W_ = [], [], [], []
    for a in range(0, len(H), 3000):
        h = H[a:a + 3000]; nb = T.query_ball_point(X[h], rmax / KP, workers=3); n = np.array([len(x) for x in nb]); i = np.repeat(np.arange(len(h)), n); j = S[np.concatenate([np.array(x, int) for x in nb])]; d = s[j] - s[h[i]]; d -= BOX * np.round(d / BOX); k = (np.abs(d * VH) < w) & (j != h[i]) & (lm[j] < lm[h[i]] - GAPC); i, j, d = i[k], j[k], d[k]; x = X[j] - X[h[i]]; x -= BOX * np.round(x / BOX); I.append((i + a).astype("i4")); J.append(j.astype("i4")); R.append((np.sqrt((x ** 2).sum(1)) * KP).astype("f4")); W_.append((d * VH).astype("f4"))
    return [np.concatenate(x) for x in (I, J, R, W_)]
