#!/usr/bin/env python3
"""ENV2 step 1: real redshifts for the KiDS bright sample (DESI DR1 zpix in KiDS north; BGS group catalogue v1.0 where the first has none), star masses on the lens list's scale, sky patches. No neighbour is looked up, no shear is read.
nice -n 10 python3 -B env2_prep.py -> scratch pool.npz, env2_prep.out. Information only; adopts nothing."""
from env2_lib import *
from astropy.io import fits
from scipy.spatial import cKDTree
P = Out("env2_prep"); n30 = np.load(os.path.join(NW, "NWT30_two_stacks", "cache", "lens.npz")); ra, dec, zp, rm = (n30[k] for k in ("ra", "dec", "z", "rmag")); lm = n30["mbest"] + n30["fs8"] + .056
b = fits.open(os.path.join(LR, "KiDS_DR4_brightsample.fits"))[1].data; masked = np.array(b["masked"]) != 0; L = fits.open(os.path.join(LR, "KiDS_DR4_brightsample_LePhare.fits"))[1].data
ur = np.array(L["MAG_ABS_u"], "f8") - np.array(L["MAG_ABS_r"], "f8"); med = np.array(L["MASS_MED"], "f8"); assert np.allclose(np.array(b["RAJ2000"], "f8"), ra)
R, D, Z = [], [], []
for f in sorted(glob.glob(os.path.join(EXT, "sls4_desi_dr1_kidsn_2026_11_20", "*.csv"))): x = np.loadtxt(f, delimiter=",", skiprows=1, usecols=(1, 2, 3)); R.append(x[:, 0]); D.append(x[:, 1]); Z.append(x[:, 2])
R, D, Z = map(np.concatenate, (R, D, Z)); P(f"DESI zpix in KiDS north: {len(R):,} galaxies with a good redshift")
tol = 2 * np.sin(np.radians(1 / 3600) / 2); U = unit(ra, dec)
def match(r, d): dist, j = cKDTree(unit(r, d)).query(U, distance_upper_bound=tol); return np.isfinite(dist), np.where(np.isfinite(dist), j, 0)
ok, j = match(R, D); zs = np.where(ok, Z[j], np.nan); src = np.where(ok, 1, 0)
g = fits.open(os.path.join(EXT, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"))[1].data; gr, gd, gz, gf, gm = (np.array(g[k]).astype(float) for k in ("RA", "DEC", "Z", "Z_ASSIGNED_FLAG", "LOGMSTAR")); k = (gd < 4) & (gd > -5) & (gr > 120) & (gr < 245)
P(f"group catalogue in the same strip: {k.sum():,}"); ok2, j2 = match(gr[k], gd[k]); gz_, gf_, gm_ = gz[k][j2], gf[k][j2], gm[k][j2]
for f in (-3, -2, -1, 0, 1, 2):
    s = ok2 & (gf_ == f); t = s & ok; dv = np.abs(gz_ - zs)[t] / (1 + zs[t]) if t.any() else np.array([np.nan]); dp = (gz_ - zp)[s] / (1 + zp[s])
    P(f"   flag {f:+d}: matched to the bright sample {s.sum():6,}, of them also in zpix {t.sum():6,}, within 0.001 of zpix {np.mean(dv < .001):.3f}; scatter against the photometric redshift {1.4826 * np.median(np.abs(dp - np.median(dp))) if s.any() else np.nan:.4f}, off by over 0.05(1+z) {np.mean(np.abs(dp) > .05) if s.any() else np.nan:.3f}")
new = ok2 & ~ok & np.isin(gf_, (-1, 0)); zs[new] = gz_[new]; src[new] = 2; P(f"real redshifts in the bright sample: {np.isfinite(zs).sum():,} ({new.sum():,} from the group catalogue only: flags 0 and -1; assigned ones are not real redshifts)")
gmm = np.where(ok2 & (gf_ == 0), gm_, np.nan)                               # DESI star mass of the same galaxies, for the simulation's scale
h = np.isfinite(zs); lms = np.full(len(ra), np.nan); lms[h] = lm[h] + 2 * np.log10(DLUM(np.maximum(zs[h], .003)) / DLUM(np.maximum(zp[h], .003)))       # mass moved to the real distance
V, G = np.zeros(len(ra), bool), np.zeros(len(ra), bool); V[n30["row_V8"]] = 1; G[n30["row_W"]] = 1; lmW = np.full(len(ra), np.nan); lmW[n30["row_W"]] = n30["lm_W"]
for nm, s, l in (("V8", V, lm), ("gate list", G, lmW)): q = s & h & (cb(l) >= 0); P(f"{nm}: {s.sum():,} lenses, {(s & (dec > -15)).sum():,} in the north, with a real redshift in the four mass bins {q.sum():,} ({', '.join(f'{(cb(l)[q] == b).sum():,}' for b in range(4))})")
# patches: KD cuts over the V8 lenses with a real redshift
q = np.flatnonzero(V & h); NP = 60; lab = np.full(len(q), -1); c = [ra[q] * np.cos(np.radians(dec[q])), dec[q]]
def cut(ix, n, base):
    if n == 1: lab[ix] = base; return base + 1
    v = c[0][ix] if np.ptp(c[0][ix]) >= np.ptp(c[1][ix]) else c[1][ix]; o = np.argsort(v, kind="stable"); m = n // 2; t = int(round(len(ix) * m / n)); return cut(ix[o[t:]], n - m, cut(ix[o[:t]], m, base))
cut(np.arange(len(q)), NP, 0); t = cKDTree(U[q]); pat = np.full(len(ra), -1, "i4"); nn = dec > -15; pat[nn] = lab[t.query(U[nn])[1]]; P(f"sky patches: {NP}, lenses per patch {np.bincount(lab).min()} to {np.bincount(lab).max()}")
np.savez(os.path.join(W, "pool.npz"), ra=ra, dec=dec, zp=zp, zs=zs, src=src, lm=lm, lms=lms, r=rm, masked=masked, ur=ur, med=med, V=V, G=G, lmW=lmW, patch=pat, gmm=gmm, ok=np.isfinite(lm) & (zp > 0) & (zp < .5))
P.save()
