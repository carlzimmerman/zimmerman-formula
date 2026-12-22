#!/usr/bin/env python3
"""ENV2 second program, step 1: catalogue, sky patches, random points. Reads no shear signal and no company."""
from lib2 import *
c = catalogue(); q = np.isfinite(c["ls"]) & (c["zs"] > 0.05) & (c["zs"] < 0.5)
for nm, l in (("V8", c["lm"]), ("W", c["lw"])):
    g = (c[nm] == 1) & (bins(l) >= 0); k = g & q; print(nm, "in the four bins", g.sum(), "with a real redshift 0.05-0.5", k.sum(), "per bin", np.bincount(bins(l)[k]))
strip = (c["dec"] > -4) & (c["dec"] < 3) & (c["ra"] > 128.5) & (c["ra"] < 237.5); has = np.isfinite(c["zs"]); print(f"share of KiDS-bright rows in the strip with a real redshift {has[strip].mean():.3f}")
for a in np.arange(17, 20, .5): m = strip & (c["r"] >= a) & (c["r"] < a + .5); print(f"  r {a}-{a + .5}: {has[m].mean():.3f}")
m, s = survey_limit(c); print("90 per cent star mass limit", " ".join(f"{a:.2f}:{b:.2f}" for a, b in zip(m, s)))
row = np.where(q & (((c["V8"] == 1) & (bins(c["lm"]) >= 0)) | ((c["W"] == 1) & (bins(c["lw"]) >= 0))))[0]
cen = patches(c["ra"][row], c["dec"][row]); T = cKDTree(cen); pt = T.query(uv(c["ra"][row], c["dec"][row]))[1]; n = np.bincount(pt); print("lenses to stack", len(row), "patches", len(cen), "lenses per patch", n.min(), "to", n.max())
# random points: every lens gets NR of them in its own patch and at its own redshift, where a source lies within 0.5 arcmin and a galaxy with a real redshift within 5 arcmin
NR = 30; rng = np.random.default_rng(12); S = sources(); kn = (S["dec"] > -10) & (S["dec"] < 10); ST = cKDTree(uv(S["ra"][kn][::2], S["dec"][kn][::2])); ZT = cKDTree(uv(c["ra"][has], c["dec"][has]))
need = n * NR; pool = [[] for _ in cen]; have = np.zeros(len(cen), int); tried = kept = 0
while (have < need).any():
    a = rng.uniform(128, 238.5, 1500000); d = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(-4.5)), np.sin(np.radians(3.5)), len(a)))); u = uv(a, d)
    ok = np.isfinite(ST.query(u, distance_upper_bound=30 * AS)[0]); i = np.where(ok)[0]; i = i[np.isfinite(ZT.query(u[i], distance_upper_bound=300 * AS)[0])]; tried += len(a); kept += len(i); p = T.query(u[i])[1]
    for b in range(len(cen)): m = i[p == b]; pool[b].append(np.c_[a[m], d[m]]); have[b] += len(m)
X = np.zeros((len(row), NR, 2))
for b in range(len(cen)): m = np.where(pt == b)[0]; y = np.concatenate(pool[b]); X[m] = y[rng.permutation(len(y))[:len(m) * NR]].reshape(len(m), NR, 2)
print(f"sky with both surveys {kept / tried * 110.5 * np.degrees(np.sin(np.radians(3.5)) + np.sin(np.radians(4.5))):.0f} square degrees; random points {X.shape}")
np.savez(os.path.join(C, "sel.npz"), row=row, pt=pt, cen=cen, rand=X)
