"""Step 3: lone red hosts and the galaxies round them. Speeds go to a file of their own (dv_*.npz); no speed is printed. usage: s3_pairs.py desi|sdss|old|desiw|desim|desidr|sdssdr"""
from lib import *
from scipy.spatial import cKDTree
import time
arg = sys.argv[1]; sv = "sdss" if arg == "old" else arg[:4]; P = Log("s3_" + arg); t0 = time.time(); D = dict(np.load(os.path.join(CACHE, sv + ".npz"))); q = np.load(os.path.join(CACHE, "depth.npz"))
if arg == "old": D["fresh"] = ~D["fresh"]
if arg in ("desiw", "desim"):          # star masses of matched galaxies from the SDSS catalogue, moved to DESI's scale, or the mean of the two
    c = {True: (-.1498, .0480, -.4517), False: (-.0866, .0222, -.4891)}; w = D["mw"]; z_ = np.clip(D["z"], .02, .16); f = lambda b: w + b[0] + b[1]*(w - 11) + b[2]*(z_ - .08); y = np.where(D["red"], f(c[True]), f(c[False])); ok = np.isfinite(w) & (w > 8); D["lm"] = np.where(ok, y if arg == "desiw" else (y + D["lm"])/2, D["lm"])
if arg[4:] == "dr": D["lm"] = D["lm"] + 1.1*(D["z"] - .1)          # final look: star masses raised by 0.055 dex per 0.05 in redshift
z, lm, u = D["z"], D["lm"], unit(D["ra"], D["de"]); shift = 0. if sv == "desi" else .08          # SDSS: my limit is 17.75 in DESI's r, but SDSS is only complete to about 17.55
lim = {k: np.interp(z, q["zc"], q[sv][:, i] + shift) for i, k in enumerate(("p50", "p90", "p95"))}
seen = D["meas"] if sv == "desi" else np.ones(len(z), bool)
base = seen & D["red"] & (z > .02) & (z < .16) & (lm >= 10.2) & (lm < 11.9) if sv == "desi" else D["fresh"] & D["red"] & (z > .02) & (z < .16) & (lm >= 10.2) & (lm < 11.9) & (D["warn"] == 0)
near = np.flatnonzero(seen & (z > .005) & (z < .2)); T = cKDTree(u[near]); H = np.flatnonzero(base); da = dang(z[H]); P(sv, "red candidates", len(H))
if arg[4:] == "dr": lim = {k: v + 1.1*(z - .1) for k, v in lim.items()}
if sv == "desi": U = np.flatnonzero(~D["meas"]); TU = cKDTree(u[U])
mx = np.full(len(H), -9.); un = np.full(len(H), 99.); I, J, R, V = [], [], [], []
for a in range(0, len(H), 4000):
    k = np.arange(a, min(a + 4000, len(H))); L = T.query_ball_point(u[H[k]], 2*np.sin(np.minimum(1./da[k], .3)/2)); n = np.array([len(x) for x in L]); i = np.repeat(k, n); j = near[np.concatenate([np.asarray(x, int) for x in L])]
    s = j != H[i]; i, j = i[s], j[s]; v = C*(z[j] - z[H[i]])/(1 + z[H[i]]); s = np.abs(v) < 8500; i, j, v = i[s], j[s], v[s]; r = ang(u[j], u[H[i]])*da[i]*1e3; s = r > 3.; i, j, v, r = i[s], j[s], v[s], r[s]
    s = np.abs(v) < 1500; np.maximum.at(mx, i[s], lm[j[s]] - lm[H[i[s]]]); I.append(i); J.append(j); R.append(r); V.append(v)
    if sv == "desi":
        L = TU.query_ball_point(u[H[k]], .3/da[k]); un[k] = [D["ap"][U[x]].min() if len(x) else 99. for x in L]
I, J, R, V = map(np.concatenate, (I, J, R, V)); P("neighbours within 1 Mpc and 8500 km/s", len(I), "%.0f s" % (time.time() - t0))
keep = mx[I] < -.65; I, J, R, V = I[keep], J[keep], R[keep], V[keep]
np.savez(os.path.join(CACHE, "hosts_%s.npz" % arg), H=H, ra=D["ra"][H], de=D["de"][H], z=z[H], lm=lm[H], da=da, mx=mx, un=un - D["ap"][H] if sv == "desi" else un, f0=D["f0"][H] if sv == "desi" else np.zeros(len(H), bool), vd=D["vd"][H], vde=D["vde"][H], pr=D["pr"][H] if sv == "sdss" else np.ones(len(H)), redcat=D["redcat"][H] if sv == "desi" else np.ones(len(H), bool), **{k: v[H] for k, v in lim.items()})
np.savez(os.path.join(CACHE, "nb_%s.npz" % arg), I=I, J=J, R=R, lmj=lm[J], redj=D["red"][J], f0j=D["f0"][J] if sv == "desi" else np.zeros(len(J), bool), freshj=D["fresh"][J] if sv == "sdss" else np.ones(len(J), bool)); np.savez(os.path.join(CACHE, "dv_%s.npz" % arg), V=V, win=np.abs(V) < 2000)
P("kept", len(I), "%.0f s" % (time.time() - t0))
