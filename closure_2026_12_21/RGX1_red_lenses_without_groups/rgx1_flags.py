#!/usr/bin/env python3
"""RGX1 step 2 (FROZEN_CRITERIA.md, 2c57798e7b): which lenses sit in groups. Positions, redshifts and counts only; no shear is read. -> _external_data/rgx1/flags.npz (outside git), rgx1_flags.out"""
import os, sys, csv, glob; sys.dont_write_bytecode = True; os.environ["OPENBLAS_NUM_THREADS"] = "2"
import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(REPO, "_external_data"); W = os.path.join(EXT, "rgx1"); RD = os.path.join(REPO, "real_research", "data"); L = []; CC = 299792.458
def P(s): print(s, flush=True); L.append(s)
def DC(z, n=4096): zz = np.linspace(0, 1.5, n); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); return np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * CC / 70          # Mpc, GAP1's ruler
def uv(ra, de): r, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
Q = np.load(os.path.join(W, "lens.npz")); ra, de, z, mid, ur, Mr = (Q[k] for k in ("ra", "dec", "z", "mid", "ur", "Mr")); n = len(ra); u = uv(ra, de); DA = DC(z) / (1 + z); red = ur > 2.2; HM = (mid >= 10.9) & (mid < 11.3); T = cKDTree(u)
def near(uc, zc, R, tol):                                    # for each centre: lenses within R (Mpc, proper, at the centre's redshift) and |dz| < tol (1 + z)
    a = R / (DC(zc) / (1 + zc)); return [np.array([i for i in l if abs(z[i] - q) < tol * (1 + q)], int) for l, q in zip(T.query_ball_point(uc, 2 * np.sin(a / 2)), zc)]
# ---- M1: X-ray and pressure groups
h = fits.open(os.path.join(RD, "erass1cl_primary_v3.2.fits"))[1].data; er = np.array([np.array(h[k], float) for k in ("RA", "DEC", "BEST_Z")]).T
def tsv(p, cols): R = [l.rstrip("\n").split("\t") for l in open(os.path.join(RD, p)) if not l.startswith("#") and l.strip()]; i = [R[0].index(c) for c in cols]; o = []; [o.append([float(r[k]) for k in i]) for r in R[3:] if all(r[k].strip() for k in i)]; return np.array(o)
ef, pz = tsv("efeds_bahar2022_table2.tsv", ("RAJ2000", "DEJ2000", "z")), tsv("psz2_union.tsv", ("RAJ2000", "DEJ2000", "z")); m1 = np.zeros(n, bool); hosts = set(); hx = np.zeros(n, bool)
for nm, C in (("eRASS1", er), ("eFEDS", ef), ("PSZ2", pz)):
    C = C[(C[:, 2] > .05) & (C[:, 2] < .6)]; uc = uv(C[:, 0], C[:, 1]); inside = np.zeros(n, bool); H = near(uc, C[:, 2], 1., .05); [inside.__setitem__(i, True) for i in H if len(i)]; m1 |= inside; k = 0
    if nm != "PSZ2":
        for i in near(uc, C[:, 2], .3, .05):
            if len(i): hx[i[np.argmin(Mr[i])]] = True; k += 1
    P(f"M1 {nm}: {len(C):,} centres at 0.05 < z < 0.6 on the sky, {sum(len(i) > 0 for i in H)} with a lens inside 1 Mpc; lenses flagged {inside.sum():,}; centres with a lens inside 300 kpc {k}")
P(f"X-ray hosts: {hx.sum()}, of which red {np.mean(red[hx]):.2f}, log M* quartiles {np.round(np.quantile(mid[hx], [.25, .5, .75]), 2)}, in 10.9 to 11.3 {int((hx & HM).sum())}")
# ---- M2: groups with measured redshifts
S = [np.loadtxt(f, delimiter=",", skiprows=1, usecols=(1, 2, 3)) for f in sorted(glob.glob(os.path.join(EXT, "sls4_desi_dr1_kidsn_2026_11_20", "desi_dr1_zpix_*.csv")))]; nd = sum(map(len, S))
GAL = os.path.join(REPO, "campaign_fresh_gravity", "_external_data", "cfg471"); num = lambda f, c: np.array([[float(r[k]) for k in c] for r in csv.DictReader(open(f)) if all(r[k] not in ("", None) for k in c)])
G3 = num(os.path.join(GAL, "G3CGalv10.csv"), ("RA", "Dec", "Z")); K9 = num(os.path.join(os.path.dirname(REPO), "_external_data", "gama_dr4_gkv", "gkv_stellarmass_g09.csv"), ("RA", "DEC", "redshift")); K23 = num(os.path.join(EXT, "sls3_gama_g23_2026_11_20", "gkv_stellarmass_g23.csv"), ("RA", "DEC", "redshift"))
X = np.concatenate(S + [G3, K9, K23]); X = X[(X[:, 2] > .02) & (X[:, 2] < .65)]; ux = uv(X[:, 0], X[:, 1]); TX = cKDTree(ux); pr = TX.query_pairs(np.radians(1 / 3600), output_type="ndarray"); kp = np.ones(len(X), bool); kp[pr.max(1)] = False; X, ux = X[kp], ux[kp]; TX = cKDTree(ux)
dd, ii = TX.query(u, distance_upper_bound=np.radians(1 / 3600)); sp = np.isfinite(dd); sp[sp] = np.abs(X[ii[sp], 2] - z[sp]) < .1 * (1 + z[sp]); zs = np.where(sp, X[np.minimum(ii, len(X) - 1), 2], np.nan); nsp = np.full(n, -1); j = np.flatnonzero(sp)
for i, l in zip(j, TX.query_ball_point(u[j], 2 * np.sin((1 + zs[j]) / DC(zs[j]) / 2))): l = np.array(l); nsp[i] = np.sum((np.abs(X[l, 2] - zs[i]) < 1000 / CC * (1 + zs[i])) & (l != ii[i]))
m2 = nsp >= 4; P(f"M2: measured redshifts {len(X):,} after removing repeats (DESI {nd:,}); lenses with one {sp.sum():,} ({sp.mean():.2f}); flagged (4 or more companions) {m2.sum():,}")
# ---- M3: crowding
b, go = np.load(os.path.join(W, "mem_bright.npy")), np.load(os.path.join(W, "mem_gold.npy")); M = np.c_[np.r_[b[0], go[0]], np.r_[b[1], go[1]], np.r_[b[2], go[2]], np.r_[b[3], go[3]]]; nb = b.shape[1]; tol = np.r_[np.full(nb, .04), np.full(go.shape[1], .08)]; um = uv(M[:, 0], M[:, 1]); TM = cKDTree(um); idm = np.r_[b[4].astype(int), np.full(go.shape[1], -1)]
# usable sky (D1): 0.01 degree cells whose centre has a KiDS source within 30 arcsec
SR = [np.array(np.load(os.path.join(EXT, "gap1", f"src_{s}.npy"), mmap_mode="r")[:2]) for s in ("north", "south")]; cells = []
for k_, x in enumerate(SR):
    r0 = (x[0] + 180 * k_) % 360; d = np.arange(x[1].min() - .02, x[1].max() + .02, .01)
    G_ = np.concatenate([np.c_[np.arange(r0.min() - .02, r0.max() + .02, .01 / np.cos(np.radians(v))), np.full(len(np.arange(r0.min() - .02, r0.max() + .02, .01 / np.cos(np.radians(v)))), v)] for v in d]); t = cKDTree(np.c_[r0 * np.cos(np.radians(x[1])), x[1]])
    e, _ = t.query(np.c_[G_[:, 0] * np.cos(np.radians(G_[:, 1])), G_[:, 1]], distance_upper_bound=1 / 120, workers=5); G_ = G_[np.isfinite(e)]; cells.append(uv((G_[:, 0] - 180 * k_) % 360, G_[:, 1]))
cells = np.concatenate(cells); TG_ = cKDTree(cells); P(f"usable sky: {len(cells) * 1e-4:.0f} square degrees")
def usable(uq, zq):                                          # usable share of the 500 kpc circle and of the ring
    da = DC(zq) / (1 + zq); c_ = [TG_.query_ball_point(uq, 2 * np.sin(R / da / 2), return_length=True, workers=5) for R in (.5, 2., 4.)]; full = lambda R: np.pi * np.degrees(R / da) ** 2 / 1e-4; return np.clip(c_[0] / full(.5), .3, 1.05), np.clip((c_[2] - c_[1]) / (full(4.) - full(2.)), .1, 1.05)
def crowd(uq, zq, own=None):
    da = DC(zq) / (1 + zq); lim = np.minimum(5 * np.log10(DC(zq) * (1 + zq)) + 25 - 20.3 + 1.2 * zq, 22.6); o = np.zeros((len(zq), 2))
    for a in range(0, len(zq), 2000):
        sl = slice(a, a + 2000)
        for i, l in enumerate(TM.query_ball_point(uq[sl], 2 * np.sin(4 / da[sl] / 2), workers=5)):
            i += a; l = np.asarray(l, int); l = l[(M[l, 3] < lim[i]) & (np.abs(M[l, 2] - zq[i]) < tol[l] * (1 + zq[i]))]
            if own is not None: l = l[idm[l] != own[i]]
            d = 2 * np.arcsin(np.sqrt(((um[l] - uq[i]) ** 2).sum(1)) / 2) * da[i]; o[i] = np.sum(d < .5), np.sum(d >= 2)
    return o
o = crowd(u, z, Q["idx"]); f_in, f_out = usable(u, z); o = np.c_[o[:, 0] / f_in, o[:, 1] / f_out]; lam = o[:, 0] - o[:, 1] / 48; P(f"usable share, circle {f_in.mean():.3f}, ring {f_out.mean():.3f}"); P(f"M3: counted inside 500 kpc, median {np.median(o[:, 0]):.0f}; background median {np.median(o[:, 1] / 48):.1f}; Lambda quartiles red {np.round(np.quantile(lam[red & HM], [.25, .5, .75, .9]), 1)}, blue {np.round(np.quantile(lam[~red & HM], [.25, .5, .75, .9]), 1)}, X-ray hosts {np.round(np.quantile(lam[hx], [.1, .25, .5, .75]), 1)}")
rng = np.random.default_rng(20261222); far = rng.permutation(n)[:20000]; TS = cKDTree(np.concatenate([uv(x[0], x[1]) for x in SR])); th = rng.uniform(.1, .5, len(far)) * np.pi / 180 * 4; ph = rng.uniform(0, 2 * np.pi, len(far)); rr, dr = ra[far] + np.degrees(th * np.cos(ph)) / np.cos(np.radians(de[far])), de[far] + np.degrees(th * np.sin(ph)); ur_ = uv(rr, dr); good = np.isfinite(TS.query(ur_, distance_upper_bound=np.radians(1 / 120))[0])
zr = z[rng.permutation(n)[:len(far)]]; q = crowd(ur_[good], zr[good]); fa, fb = usable(ur_[good], zr[good]); q = np.c_[q[:, 0] / fa, q[:, 1] / fb]; lr = q[:, 0] - q[:, 1] / 48; se = lr.std() / np.sqrt(len(lr)); P(f"KA3 Lambda at {good.sum():,} random points (0.4 to 2 degrees from a lens, unmasked): mean {lr.mean():+.3f} +- {se:.3f} -> {'PASS' if abs(lr.mean()) < 3 * se else 'FAIL'}; background there {np.mean(q[:, 1] / 48):.2f}"); zq = zr[good]; P('    by redshift ' + '; '.join(f'{a_:.1f}-{a_ + .1:.1f}: {lr[(zq >= a_) & (zq < a_ + .1)].mean():+.2f} +- {lr[(zq >= a_) & (zq < a_ + .1)].std() / np.sqrt(((zq >= a_) & (zq < a_ + .1)).sum()):.2f}' for a_ in (.1, .2, .3, .4)))
# ---- line on Lambda and completeness
gf = [r for r in csv.DictReader(open(os.path.join(GAL, "G3CFoFGroupv10.csv"))) if int(float(r["Nfof"])) >= 5]; ug = uv(np.array([float(r["IterCenRA"]) for r in gf]), np.array([float(r["IterCenDec"]) for r in gf])); d3, i3 = T.query(ug, distance_upper_bound=np.radians(1 / 3600)); hg = np.zeros(n, bool); hg[i3[np.isfinite(d3)]] = True; out = {}
for tag, cap_, mx in (("line", 80, 35), ("line65", 65, 35), ("line90", 90, 50)):
    a, c_ = np.quantile(lam[hx], 1 - cap_ / 100), None; oth = (m1 | m2)[red & HM]; lr_ = lam[red & HM]; g_ = np.sort(lr_)[::-1]; f = lambda t: np.mean(oth | (lr_ >= t)); t = a
    if f(a) > mx / 100: c2 = np.array([f(v) for v in g_[::50]]); t = g_[::50][np.flatnonzero(c2 <= mx / 100)[-1]]
    m3 = lam >= t; cx, cg, cgh = np.mean(m3[hx]), np.mean(m3[hg]), np.mean(m3[hg & HM]); out[tag] = t; out["c_" + tag] = min(cx, cg); P(f"{tag}: Lambda >= {t:.2f} (value for {cap_} per cent of X-ray hosts {a:.2f}{', raised by the cap' if t > a else ''}); caught by M3 alone: X-ray hosts {cx:.2f} (n {hx.sum()}; in 10.9 to 11.3 {np.mean(m3[hx & HM]):.2f}, n {(hx & HM).sum()}), GAMA groups of 5 or more {cg:.2f} (n {hg.sum()}; in 10.9 to 11.3 {cgh:.2f}) -> c {min(cx, cg):.2f}")
m3 = lam >= out["line"]; fl = m1 | m2 | m3
for nm, k in (("red 10.9-11.3", red & HM), ("blue 10.9-11.3", ~red & HM), ("red 10.6-10.9", red & (mid < 10.9)), ("blue 10.6-10.9", ~red & (mid < 10.9)), ("all above 11.3", mid >= 11.3)): P(f"  {nm}: n {k.sum():,}; M1 {m1[k].mean():.3f}, M2 {m2[k].mean():.3f}, M3 {m3[k].mean():.3f}, any {fl[k].mean():.3f}")
np.savez(os.path.join(W, "flags.npz"), m1=m1, m2=m2, lam=lam, nin=o[:, 0], bg=o[:, 1] / 48, nsp=nsp, zs=zs, hx=hx, hg=hg, **out); open(os.path.join(HERE, "rgx1_flags.out"), "w").write("\n".join(L) + "\n")
