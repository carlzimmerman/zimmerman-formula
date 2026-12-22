#!/usr/bin/env python3
"""FSK1 step 1 (FROZEN_CRITERIA.md, bb12311cd2): lenses, crowding and group flags on the old and the fresh sky. Positions, redshifts, magnitudes only; no ellipticity is read. nice -n 10 python3 -B fsk1_lenses.py -> _external_data/fsk1/lens.npz (outside git), fsk1_lenses.out"""
import os, sys, time; sys.dont_write_bytecode = True; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree; from scipy.ndimage import maximum_filter
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(REPO, "_external_data"); W = os.path.join(EXT, "fsk1"); RD = os.path.join(REPO, "real_research", "data"); CC = 299792.458; L_ = []; T0 = time.time(); NW = 4
def P(s=""): print(s, flush=True); L_.append(s)
def DC(z, n=4096): zz = np.linspace(0, 1.5, n); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); return np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * CC / 70
def uv(ra, de): r, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
x = np.load(os.path.join(W, "legacy_north.npy"), mmap_mode="r"); sra, sde, sw, zb, mg = (np.array(x[i]) for i in (0, 1, 4, 5, 6)); R0, D0, C = 120., -7., .1; NX, NY = 1250, 140
def cell(ra, de): return np.clip(((ra - R0) / C).astype(int), 0, NX - 1), np.clip(((de - D0) / C).astype(int), 0, NY - 1)
def hist(ra, de): H = np.zeros((NX, NY), "i4"); np.add.at(H, cell(ra, de), 1); return H
k = sw > 0; H = hist(sra[k], sde[k]); o = np.load(os.path.join(EXT, "gap1", "src_north.npy"), mmap_mode="r"); O = hist(np.array(o[0]), np.array(o[1])); FRESH, OLD = (H >= 60) & (O == 0), (H >= 60) & (O >= 60); dc = np.cos(np.radians(D0 + (np.arange(NY) + .5) * C)) * C * C; P(f"fresh sky {(FRESH * dc).sum():.0f} square degrees, old {(OLD * dc).sum():.0f}")
# usable sky: 0.01 degree pixels with a source in or next to them (faint counts); 0.1 degree cells with at least 40 per cent of the mean DESI density within 0.3 degree (bright counts)
c = .01; U = np.zeros((int(125 / c), int(14 / c)), bool); U[np.clip(((sra - R0) / c).astype(int), 0, U.shape[0] - 1), np.clip(((sde - D0) / c).astype(int), 0, U.shape[1] - 1)] = True; U = maximum_filter(U, 3); a, b = np.nonzero(U); TF_ = cKDTree(uv(R0 + (a + .5) * c, D0 + (b + .5) * c))
D = fits.open(os.path.join(EXT, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; ra, de, z, lm, q, fl, M, ap = (np.array(D[n]).astype(float) for n in ("RA", "DEC", "Z", "LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "ABS_MAG_R", "APP_MAG_R"))
s = (de > -9) & (de < 9) & (ra > 118) & (ra < 247) & (z > .005) & (z < .65); ra, de, z, lm, q, fl, M, ap = (v[s] for v in (ra, de, z, lm, q, fl, M, ap)); u = uv(ra, de); T = cKDTree(u); DA = DC(z) / (1 + z)
g = np.stack(np.meshgrid(np.arange(118, 247, .1) + .05, np.arange(-9, 9, .1) + .05, indexing="ij"), -1).reshape(-1, 2); n_ = T.query_ball_point(uv(*g.T), 2 * np.sin(np.radians(.3) / 2), return_length=True, workers=NW); den = np.median(n_[n_ > 50]); g = g[n_ > .4 * den]; TB_ = cKDTree(uv(*g.T)); P(f"DESI rows within 0.3 degree: median {den:.0f}; bright-usable cells {len(g):,} of 232,200")
f = (mg < 22.6) & (zb > .02) & (zb < .75); fz, fm, uf = zb[f], mg[f], uv(sra[f], sde[f]); TF = cKDTree(uf); lim = lambda z: np.minimum(5 * np.log10(DC(z) * (1 + z)) + 25 - 20.3 + 1.2 * z, 22.6)
def share(tree, area, uq, zq):
    da = DC(zq) / (1 + zq); n = [tree.query_ball_point(uq, 2 * np.sin(R / da / 2), return_length=True, workers=NW) for R in (.5, 2., 4.)]; full = lambda R: np.pi * np.degrees(R / da) ** 2 / area; return np.clip(n[0] / full(.5), .3, 1.05), np.clip((n[2] - n[1]) / (full(4.) - full(2.)), .1, 1.05)
def crowd(uq, zq, own=None):
    """returns Lambda (DESI window 0.04), Lambda (0.005), both with the faint galaxies; positions uq, redshifts zq"""
    da = DC(zq) / (1 + zq); lq = lim(zq); n = np.zeros((len(zq), 6))
    for a in range(0, len(zq), 1000):
        sl = slice(a, a + 1000); r = 2 * np.sin(4 / da[sl] / 2)
        for i, (b, v) in enumerate(zip(T.query_ball_point(uq[sl], r, workers=NW), TF.query_ball_point(uq[sl], r, workers=NW)), a):
            b = np.array(b, int); b = b[ap[b] < lq[i]]; b = b if own is None else b[b != own[i]]; d = np.sqrt(((u[b] - uq[i]) ** 2).sum(1)) * da[i]; dz = np.abs(z[b] - zq[i]) / (1 + zq[i]); v = np.array(v, int); v = v[(fm[v] < lq[i]) & (np.abs(fz[v] - zq[i]) < .08 * (1 + zq[i]))]; e = np.sqrt(((uf[v] - uq[i]) ** 2).sum(1)) * da[i]
            n[i] = [np.sum((d < .5) & (dz < .04)), np.sum((d >= 2) & (dz < .04)), np.sum((d < .5) & (dz < .005)), np.sum((d >= 2) & (dz < .005)), np.sum((e < .5) & (e > .01)), np.sum(e >= 2)]
    (_, bo), (fi, fo) = share(TB_, .01, uq, zq), share(TF_, 1e-4, uq, zq); bo = np.minimum(1., bo); bi = bo; A = lambda i, si, so: n[:, i] / si - n[:, i + 1] / so / 48; F = A(4, fi, fo); return A(0, bi, bo) + F, A(2, bi, bo) + F, fi, fo, bo
i, j = cell(ra, de); base = np.flatnonzero((FRESH[i, j] | OLD[i, j]) & (ra > R0) & (ra < 245) & (np.abs(de) < 6.9) & ((fl == 0) | (fl == -1)) & (z > .1) & (z < .5) & (lm >= 10.6) & (lm < 11.3)); cen = np.ones(len(base), bool)
for a in range(0, len(base), 5000):
    for t, (h, n) in enumerate(zip(base[a:a + 5000], T.query_ball_point(u[base[a:a + 5000]], 1 / DA[base[a:a + 5000]], workers=NW)), a): n = np.array(n, int); cen[t] = not np.any((M[n] < M[h]) & (np.abs(z[n] - z[h]) < .005 * (1 + z[h])))
S = base[cen]; lam, lamn, fi, fo, bo = crowd(u[S], z[S], S); fresh = FRESH[i[S], j[S]]; P(f"centrals {len(S):,}; usable share faint circle {fi.mean():.3f}, ring {fo.mean():.3f}, bright ring {bo.mean():.3f}")
# listed X-ray and pressure groups, RGX1's marker M1
h = fits.open(os.path.join(RD, "erass1cl_primary_v3.2.fits"))[1].data; gr = [np.array([np.array(h[k], float) for k in ("RA", "DEC", "BEST_Z")]).T]
for p in ("efeds_bahar2022_table2.tsv", "psz2_union.tsv"): R = [l.rstrip("\n").split("\t") for l in open(os.path.join(RD, p)) if not l.startswith("#") and l.strip()]; ii = [R[0].index(c_) for c_ in ("RAJ2000", "DEJ2000", "z")]; gr.append(np.array([[float(r[k]) for k in ii] for r in R[3:] if all(r[k].strip() for k in ii)]))
gr = np.concatenate(gr); gr = gr[(gr[:, 2] > .05) & (gr[:, 2] < .6)]; m1 = np.zeros(len(S), bool); TS = cKDTree(u[S])
for l, zc in zip(TS.query_ball_point(uv(gr[:, 0], gr[:, 1]), 2 * np.sin((1 + gr[:, 2]) / DC(gr[:, 2]) / 2)), gr[:, 2]): l = np.array(l, int); m1[l[np.abs(z[S[l]] - zc) < .02 * (1 + zc)]] = True
rng = np.random.default_rng(20261222); ok = []
for nm, F_ in (("old", OLD), ("fresh", FRESH)):
    a, b = np.nonzero(F_); t = rng.integers(0, len(a), 9000); rr, dd = R0 + (a[t] + rng.random(9000)) * C, D0 + (b[t] + rng.random(9000)) * C; gd = U[((rr - R0) / c).astype(int), ((dd - D0) / c).astype(int)]; rr, dd = rr[gd], dd[gd]; zq = rng.choice(z[S], len(rr)); v = crowd(uv(rr, dd), zq)
    for k_, lab in ((0, "0.04"), (1, "0.005")): e = v[k_].std() / np.sqrt(len(rr)); y = abs(v[k_].mean()) < 3 * e; ok.append(y) if k_ == 0 else None; P(f"KA3 {nm} sky, DESI window {lab}: Lambda at {len(rr):,} random points {v[k_].mean():+.3f} +- {e:.3f} -> {'PASS' if y else 'FAIL'}; by redshift " + ", ".join(f"{q_:.1f}: {v[k_][(zq >= q_) & (zq < q_ + .1)].mean():+.2f} +- {v[k_][(zq >= q_) & (zq < q_ + .1)].std() / np.sqrt(((zq >= q_) & (zq < q_ + .1)).sum()):.2f}" for q_ in (.1, .2, .3, .4)))
for nm, t in (("old", ~fresh), ("fresh", fresh)):
    for cn, qv in (("red", 1), ("blue", 0)): y = t & (q[S] == qv) & (lm[S] >= 10.9); P(f"{nm} {cn} 10.9 to 11.3: n {y.sum():,}, z quartiles {np.percentile(z[S][y], [25, 50, 75]).round(3)}, log M* median {np.median(lm[S][y]):.3f}, Lambda quartiles {np.percentile(lam[y], [25, 50, 75]).round(2)}, in a listed group {m1[y].mean():.3f}")
np.savez(os.path.join(W, "lens.npz"), ra=ra[S], dec=de[S], z=z[S], mid=lm[S], red=q[S] == 1, lam=lam, lamn=lamn, fresh=fresh, m1=m1, flag=fl[S], M=M[S], ap=ap[S]); np.savez(os.path.join(W, "sky.npz"), FRESH=FRESH, OLD=OLD, U=np.packbits(U), Ushape=U.shape, R0=R0, D0=D0, C=C, c=c); P(f"KA3 {all(ok)}; {time.time() - T0:.0f} s"); open(os.path.join(HERE, "fsk1_lenses.out"), "w").write("\n".join(L_) + "\n"); sys.exit(0 if all(ok) else 1)
