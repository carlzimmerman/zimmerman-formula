"""Lone lenses on KiDS-Legacy north. Prints counts only. -> _external_data/clf5_blind/lens.npz"""
from b_common import *
from astropy.io import fits; from scipy.spatial import cKDTree
D = fits.open(DESI, memmap=True)[1].data
ra, de, z, lm, ap = (np.array(D[k], float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "APP_MAG_R")); fl = np.array(D["Z_ASSIGNED_FLAG"]).astype(int); q = np.array(D["QUIESCENT"]).astype(bool)
ms = (fl == 0) | (fl == -1)
for nd in (1., .5):                            # survey area from the rows themselves, equal-area cells
    s = np.degrees(np.sin(np.radians(de))); j = np.floor((s + 60) / nd).astype(int); i = np.floor(ra / nd).astype(int); c = np.bincount(i + 1000 * j); m = np.median(c[c > 0]); full = np.median(c[c > .5 * m])
    print(f"area: cells of {nd * nd} deg^2 with rows {(c > 0).sum() * nd ** 2:.0f}; rows over median full density {len(ra) / full * nd ** 2:.0f}; cells above half that density {(c > .5 * full).sum() * nd ** 2:.0f}")
print("measured share, all and r < 18.5:", ms.mean().round(4), ms[ap < 18.5].mean().round(4))
S = np.load(os.path.join(EXT, "fsk1", "sky.npz")); H = S["FRESH"] | S["OLD"]; U = np.unpackbits(S["U"])[:np.prod(S["Ushape"])].reshape(S["Ushape"]).astype(bool)
def on(r, d):
    """0 off, 1 on a used cell, 2 on an open pixel of it"""
    i, j = np.floor((r - 120) / .1).astype(int), np.floor((d + 7) / .1).astype(int); k = (i >= 0) & (i < 1250) & (j >= 0) & (j < 140); a = np.zeros(len(r), int); h = H[i[k], j[k]]
    a[k] = h.astype(int) + (h & U[np.floor((r[k] - 120) / .01).astype(int), np.floor((d[k] + 7) / .01).astype(int)]); return a
o = on(ra, de); near = np.abs(de) < 9
base = (o > 0) & ms & (z > .05) & (z < .25) & (ap < 18.5) & (lm >= 10.3) & (lm < 11.5); print(f"candidates {base.sum():,}, of them on open pixels {(base & (o == 2)).sum():,}")
h = np.flatnonzero(base & (o == 2)); x = uv(ra, de); DA = np.interp(z, np.linspace(0, 1.5, 3001), chi(np.linspace(0, 1.5, 3001))) / (1 + z)
sp = np.flatnonzero(ms & near & (z > .03) & (z < .27)); un = np.flatnonzero(~ms & near)
T, TU = cKDTree(x[sp]), cKDTree(x[un]); mx = np.full(len(h), -99.); mu = np.full(len(h), 99.)
for a in range(0, len(h), 4000):
    b = h[a:a + 4000]; nb = T.query_ball_point(x[b], 2 * np.sin(.5 / DA[b])); ub = TU.query_ball_point(x[b], 2 * np.sin(.15 / DA[b]))
    for t, k in enumerate(b):
        n = sp[np.array(nb[t], int)]; n = n[(n != k) & (np.abs(CL * (z[n] - z[k]) / (1 + z[k])) < 1500)]
        if len(n): mx[a + t] = (lm[n] - lm[k]).max()
        if len(ub[t]): mu[a + t] = (ap[un[np.array(ub[t], int)]] - ap[k]).min()
l4 = (mx <= -.4) & (mu > 1); l6 = (mx <= -.6) & (mu > 1.5); l6b = (mx <= -.6) & (mu > 1)
i, j = np.floor((ra[h] - 120) / .1).astype(int), np.floor((de[h] + 7) / .1).astype(int)
k = l4; h = h[k]; np.savez(os.path.join(W, "lens.npz"), row=h, ra=ra[h], de=de[h], z=z[h], lm=lm[h], ap=ap[h], red=q[h], flag=fl[h], l6=l6[k], l6b=l6b[k], fresh=S["FRESH"][i, j][k])
for a, b in zip(BINS[:-1], BINS[1:]):
    s = (lm[h] >= a) & (lm[h] < b); print(f"{a}-{b}: lone {s.sum():,} (0.6 dex and 1.5 mag {(s & l6[k]).sum():,}; 0.6 dex and 1 mag {(s & l6b[k]).sum():,}), red {q[h][s].mean():.2f}, median z {np.median(z[h][s]):.3f}, mean log mass {lm[h][s].mean():.3f}")
print("sky used, deg^2:", (H.sum(0) * .01 * np.cos(np.radians(-7 + .1 * (np.arange(140) + .5)))).sum().round(0))
