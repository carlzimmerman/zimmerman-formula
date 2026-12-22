"""WFI6: hosts and companions from the repaired DESI group catalogue (path in WFI6_CAT), stored in WFI6_TMP. argument: shift of the hosts in km/s (0 or 6000).
kappa = 1/2, 5.41 and L* are FITTED; adopts nothing. Reads and prints no speed."""
import os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
C = 299792.458; SAMP = dict(near=(.02, .09, 9.5), far=(.09, .15, 10.), deep=(.15, .20, 10.3)); TMP = os.environ["WFI6_TMP"]
zg = np.linspace(0, .6, 6001); E = 1 / np.sqrt(.3 * (1 + zg) ** 3 + .7); chi = np.r_[0, np.cumsum((E[1:] + E[:-1]) / 2) * (zg[1] - zg[0])] * C / 70
def main(shift):
    t0 = time.time(); D = fits.open(os.environ["WFI6_CAT"], memmap=True)[1].data
    ra, de, z, lm, q, fl, gr, mag = (np.array(D[k]).astype(float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "G_R", "APP_MAG_R")); ms = (fl == 0) | (fl == -1); a, b = np.radians(ra), np.radians(de)
    X = np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]; T = cKDTree(X); s1 = np.radians(1 / 3600.); cr = np.concatenate([T.query_ball_point(X[i:i + 200000], 100 * s1, workers=3, return_length=True) for i in range(0, len(X), 200000)]) - 1
    # share with a redshift: of a neighbour by separation and its own crowding; of a host by its own crowding and magnitude
    te, ce = np.array([0, 10, 20, 30, 45, 60, 90, 120, 180, 300, 600]), np.array([0, 1, 2, 3, 4, 6, 8, 11, 9999]); g = np.random.default_rng(6).choice(np.flatnonzero(ms), 150000, False); N = np.zeros((2, len(te) - 1, len(ce) - 1))
    for i0 in range(0, len(g), 10000):
        nb = T.query_ball_point(X[g[i0:i0 + 10000]], 600 * s1, workers=3); n = np.array([len(x) for x in nb]); i = np.repeat(g[i0:i0 + 10000], n); j = np.concatenate([np.array(x, int) for x in nb]); k = i != j; i, j = i[k], j[k]; th = np.sqrt(((X[i] - X[j]) ** 2).sum(1)) / s1; it, ic = np.clip(np.searchsorted(te, th, "right") - 1, 0, len(te) - 2), np.searchsorted(ce, cr[j], "right") - 1; np.add.at(N[0], (it, ic), 1.); np.add.at(N[1], (it, ic), ms[j].astype(float))
    cs = np.where(N[0] > 100, N[1] / np.maximum(N[0], 1), (N[1].sum(1) / N[0].sum(1))[:, None]); me = np.array([0, 17.5, 18.5, 99]); im, ic = np.searchsorted(me, mag, "right") - 1, np.minimum(cr, 15); H = np.zeros((2, 3, 16)); im = np.clip(im, 0, 2); np.add.at(H[0], (im, ic), 1.); np.add.at(H[1], (im, ic), ms.astype(float)); hs = H[1] / np.maximum(H[0], 1); mean = ms.mean(); print("share with a redshift, all", round(mean, 3), "by crowding of the host (faint)", np.round(hs[2], 2), "of neighbours by separation (few | many)", np.round(cs[:, 0], 2), np.round(cs[:, -2], 2))
    DM = np.interp(z, zg, chi); DA = DM / (1 + z); zh = z + shift / C * (1 + z); un = np.flatnonzero(~ms); TU = cKDTree(X[un]); out = {}
    for s, (z1, z2, cut) in SAMP.items():
        h = np.flatnonzero(ms & (z > z1) & (z < z2) & (lm >= 10.55) & (lm < 11.8)); S = np.flatnonzero(ms & (z > z1 - .03) & (z < z2 + .03) & (lm > 9.4)); TS = cKDTree(X[S]); dmax = np.full(len(h), -9.); bad = np.zeros(len(h), bool); P = []
        for i0 in range(0, len(h), 4000):
            hh = h[i0:i0 + 4000]; nb = TS.query_ball_point(X[hh], 1. / DA[hh], workers=3); n = np.array([len(x) for x in nb]); i = np.repeat(np.arange(i0, i0 + len(hh)), n); j = S[np.concatenate([np.array(x, int) for x in nb])]; dv0 = C * (z[j] - z[h[i]]) / (1 + z[h[i]]); dv = C * (z[j] - zh[h[i]]) / (1 + zh[h[i]]); k = (j != h[i]) & (np.abs(dv0) < 1500); np.maximum.at(dmax, i[k], (lm[j] - lm[h[i]])[k])
            k = (j != h[i]) & (np.abs(dv) < 1500) & (lm[j] > cut); i, j, dv = i[k], j[k], dv[k]; th = np.sqrt(((X[h[i]] - X[j]) ** 2).sum(1)); w = mean / cs[np.clip(np.searchsorted(te, th / s1, "right") - 1, 0, len(te) - 2), np.searchsorted(ce, cr[j], "right") - 1]; P.append(np.c_[i, th * DA[h[i]] * 1e3, dv, w, lm[j], q[j]])
            nb = TU.query_ball_point(X[hh], .3 / DA[hh], workers=3); bad[i0:i0 + len(hh)] = [bool(len(x)) and mag[un[x]].min() < mag[y] for x, y in zip(nb, hh)]
        P = np.concatenate(P); out.update({f"{s}_{k}": v for k, v in dict(lm=lm[h], z=z[h], blue=q[h] == 0, gr=gr[h], dmax=dmax, bad=bad, hw=mean / hs[im[h], ic[h]], ra=ra[h], de=de[h], I=P[:, 0].astype("i4"), R=P[:, 1].astype("f4"), dv=P[:, 2].astype("f4"), w=P[:, 3].astype("f4"), lmj=P[:, 4].astype("f4"), qj=P[:, 5].astype("i1")).items()}); ok = (dmax < -.15) & ~bad
        print(s, "hosts red / blue by class", [(int((ok & (q[h] == 1) & (lm[h] >= x) & (lm[h] < y)).sum()), int((ok & (q[h] == 0) & (lm[h] >= x) & (lm[h] < y)).sum())) for x, y in ((10.6, 10.9), (10.9, 11.2), (11.2, 11.7))], "pairs", len(P), f"{time.time() - t0:.0f} s", flush=True)
    if not shift:      # number of galaxies per star mass and colour, for the scatter term
        e = np.arange(9.8, 12.21, .05); out["mf_e"] = e
        for s, (z1, z2, cut) in SAMP.items(): k = ms & (z > z1) & (z < z2); out[f"{s}_mf"] = np.array([np.histogram(lm[k & (q == c)], e)[0] for c in (1, 0)])
    np.savez(os.path.join(TMP, f"sky_{shift}.npz"), **out)
if __name__ == "__main__": main(int(sys.argv[1]))
