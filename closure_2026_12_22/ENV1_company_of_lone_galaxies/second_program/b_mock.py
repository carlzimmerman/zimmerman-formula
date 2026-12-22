#!/usr/bin/env python3
"""ENV1 blind, step 2: the box as a survey. Tiled light cone, DESI's own footprint and flux limit, redshift misses as crowded as DESI's, missed targets given a neighbour's redshift
as in the group catalogue. python3 b_mock.py SEED -> cache/mock_SEED.npz (not committed)"""
from b_lib import *
import time
seed = int(sys.argv[1]); t0 = time.time(); rng = np.random.default_rng(1000 + seed); c = footprint(load_sky()); limits(c); g = load_box()
lm = match(g["ms"], number(c, 10.), HB); ZM = .45; Lb = B0 / HB; org = rng.random(3) * Lb; perm = rng.permutation(3); sg = rng.choice([-1, 1], 3)
X = g["x"][:, perm] / HB; X = np.where(sg > 0, X, Lb - X); V = g["v"][:, perm] * sg
o = np.argsort(-lm); X, V, lm = X[o], V[o], lm[o]
Rm = BOXC.chi(ZM); nt = int(Rm // Lb) + 2
blue = lambda z: np.interp(z, c["limtab"][:, 0], c["limtab"][:, 2]) - 1.1            # nothing lighter gets into the flux limit
t5 = chord(np.radians(5 / 60)); U = []; Z = []; M = []
for i in range(-nt, nt + 1):
    for j in range(-nt, nt + 1):
        for k in range(-nt, nt + 1):
            s = np.array([i, j, k]) * Lb - org; near = np.linalg.norm(np.maximum(np.maximum(s, -(s + Lb)), 0))
            if near > Rm: continue
            n = np.searchsorted(-lm, -max(float(blue(max(float(BOXC.z(near)), .03))), 8.9))
            Y = X[:n] + s; r = np.linalg.norm(Y, axis=1); q = (r < Rm) & (r > 60); Y, r = Y[q], r[q]; u = Y / r[:, None]; zc = BOXC.z(r); m = lm[:n][q]; v = V[:n][q]
            q = m > blue(zc); u, zc, v, m = u[q], zc[q], v[q], m[q]
            a = c["tree"].query_ball_point(u, t5, return_length=True) >= 4
            U.append(u[a]); Z.append(zc[a] + (1 + zc[a]) * np.einsum("ij,ij->i", u[a], v[a]) / C); M.append(m[a])
U, Z, M = map(np.concatenate, (U, Z, M)); print(f"{len(Z):,} in the footprint [{time.time() - t0:.0f} s]", flush=True)
# brightness and colour from a DESI galaxy of like star mass, seen where its kind is complete
d = np.where(c["me"] & (c["z"] > .02) & (c["z"] < np.maximum(c["zlim"](c["lm"]), .035)) & (c["lm"] > 8.7))[0]; d = d[np.argsort(c["lm"][d])]
e = d[np.clip(np.searchsorted(c["lm"][d], M) + rng.integers(-40, 41, len(M)), 0, len(d) - 1)]
mu = lambda z: 5 * np.log10(SKY.chi(z) * (1 + z)) + 1.0 * z                          # distance modulus with a plain K correction
r = c["r"][e] + mu(Z) - mu(c["z"][e]); q = (r < 19.5) & (Z > .01); U, Z, M, r, qu = U[q], Z[q], M[q], r[q], c["qu"][e][q]
# measured or not: chance read off DESI against the number of near targets and the local share
rt = c["tree"]; mt = cKDTree(c["u"][c["me"]]); c1, c4 = chord(np.radians(1 / 60)), chord(np.radians(.4)); E_ = np.array([0, .6, .7, .75, .8, .85, .9, 1.01])
def state(u, own):
    near = np.minimum(own.query_ball_point(u, c1, return_length=True) - 1, 5)
    loc = mt.query_ball_point(u, c4, return_length=True) / np.maximum(rt.query_ball_point(u, c4, return_length=True), 1)
    return near * 7 + np.digitize(loc, E_) - 1
ix = state(c["u"], rt); pm = np.bincount(ix, c["me"], 42) / np.maximum(np.bincount(ix, minlength=42), 1); me = rng.random(len(Z)) < pm[state(U, cKDTree(U))]
fl = np.zeros(len(Z), int); un = np.where(~me)[0]; fv, fc = np.unique(c["fl"][(c["fl"] > 0) | (c["fl"] == -3)], return_counts=True); f = rng.choice(fv, len(un), p=fc / fc.sum()); fl[un] = f
im = np.where(me)[0]; _, nn = cKDTree(U[im]).query(U[un], k=8); s = im[np.where(f > 0, nn[np.arange(len(un)), np.maximum(f, 1) - 1], rng.integers(0, len(im), len(un)))]
zt = Z.copy(); Z[un] = Z[s]; M[un] = M[un] - .4 * (mu(zt[un]) - mu(Z[un]))
np.savez(os.path.join(CACHE, f"mock_{seed}.npz"), ra=np.degrees(np.arctan2(U[:, 1], U[:, 0])) % 360, de=np.degrees(np.arcsin(U[:, 2])), z=Z, zt=zt, lm=M, fl=fl, r=r, qu=qu)
print(f"mock {seed}: {len(Z):,} targets (DESI below z {ZM}: {(c['z'] < ZM).sum():,}), measured {me.mean():.3f}; median z {np.median(Z):.3f} (DESI {np.median(c['z']):.3f}) [{time.time() - t0:.0f} s]")
