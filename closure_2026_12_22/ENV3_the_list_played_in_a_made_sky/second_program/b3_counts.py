#!/usr/bin/env python3
"""Step 1, counts only (no light bending is read): number of galaxies by star mass and redshift on the list's own scale, the share of them brighter than r 20, photometric errors from real
galaxies (KiDS-bright matched to DESI DR1), the real shares that pass the rule, the lensing weight of a lens by redshift. -> scratch counts.npz, b3_counts.out"""
import glob
from b3lib import *; from astropy.io import fits; from scipy.spatial import cKDTree
P = Out("b3_counts"); L = np.load(os.path.join(NWT, "NWT30_two_stacks", "cache", "lens.npz")); z = L["z"]; lm = L["mbest"] + L["fs8"] + .056; r = L["rmag"]; mk = np.array(fits.getdata(os.path.join(LRD, "KiDS_DR4_brightsample.fits"), 1)["masked"]) != 0
ok = np.isfinite(lm) & (z > 0) & (z < .5); AREA = 1006.; fsky = AREA / 41252.96
cand = ok & ~mk & (z > .1) & (lm >= 8.5) & (lm < 11); iso = np.zeros(len(z), bool); iso[L["row_V8"]] = True; b = mbin(lm); share = [iso[cand & (b == k)].mean() for k in range(4)]
P("real galaxies per bin, all", [int((cand & (b == k)).sum()) for k in range(4)], "in the list", [int((cand & iso & (b == k)).sum()) for k in range(4)], "share passing", fm(share, 3))
ME = np.arange(8.5, 12.21, .1); ZE = np.arange(.05, .501, .025); Mc = .5 * (ME[1:] + ME[:-1]); Zc = .5 * (ZE[1:] + ZE[:-1]); V = 4 * np.pi / 3 * np.diff(chi(ZE) ** 3) * fsky; N = np.histogram2d(lm[ok], z[ok], [ME, ZE])[0]; n = N / V / .1
q = r + 2.5 * lm; f95 = np.array([np.percentile(q[ok & (z >= a) & (z < c) & (lm > 11.0)], 90) for a, c in zip(ZE, ZE[1:])]); mlim = (f95 - 20) / 2.5; P("mass above which nine in ten are brighter than r 20, by slice", fm(mlim))
wright = lambda m: np.log(10) * np.exp(-10 ** (m - 10.78)) * (2.93e-3 * 10 ** ((m - 10.78) * .38) + .63e-3 * 10 ** ((m - 10.78) * -.5))     # Wright et al. 2017, from memory: for comparison and for the faint end
phi = np.full(len(Mc), np.nan)
for i, m in enumerate(Mc):
    s = (mlim < m) & (Zc > .1)
    if s.any(): phi[i] = N[i, s].sum() / V[s].sum() / .1
lo = np.where(np.isfinite(phi))[0][:4]; rs = np.mean(phi[lo] / wright(Mc[lo])); phi = np.where(np.isfinite(phi), phi, rs * wright(Mc)); C = np.clip(n / phi[:, None], 0, 1)
P("lg M*     ", fm(Mc[::3])); P("n x 1e3   ", fm(1e3 * phi[::3], 3)); P("Wright x1e3", fm(1e3 * wright(Mc[::3]), 3), " faint end taken from Wright's shape times", f"{rs:.2f}")
for k in (0, 2, 4, 8, 12, 17): P(f"  share brighter than r 20 at z {Zc[k]:.2f}:", fm(C[::3, k]), "| n over the number per volume used:", fm((n / phi[:, None])[21::3, k]))
F = sorted(glob.glob(os.path.join(EXT, "sls4_desi_dr1_kidsn_2026_11_20", "desi_*.csv"))); T = np.concatenate([np.genfromtxt(f, delimiter=",", skip_header=1, usecols=(1, 2, 3)) for f in F]); uv = lambda a, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))], -1)
dd, j = cKDTree(uv(T[:, 0], T[:, 1])).query(uv(L["ra"], L["dec"]), distance_upper_bound=np.radians(1. / 3600)); g = np.isfinite(dd) & np.isfinite(lm) & (z > .005); zs = T[j[g], 2]; zp = z[g]; lt = lm[g] - 2 * np.log10(chi(zp) * (1 + zp) / (chi(zs) * (1 + zs))); dz = (zp - zs) / (1 + zs)
P(f"DESI matches {g.sum()}: middle error {np.median(dz):+.4f}, spread (68) {.5*np.diff(np.percentile(dz,[16,84]))[0]:.4f}, wrong by more than 0.05: {(abs(dz)>.05).mean():.4f}")
S = np.load(os.path.join(NWT, "NWT30_two_stacks", "cache", "src.npz")); zv = S["zv"]; wz = np.bincount(S["zi"], weights=S["w"], minlength=len(zv)); zm, p = sources(); tb = tomo(zv)
GZ = np.linspace(.01, .75, 149); K = kbin(GZ, zm, p); GP = np.linspace(.1, .5, 81); WL = np.zeros(len(GP)); KR = np.zeros((len(GP), len(GZ)))
for i, a in enumerate(GP): u = zv > a + .2; w = np.bincount(tb[u], weights=wz[u], minlength=5); kp = kbin(a, zm, p)[0]; den = (w * kp ** 2).sum(); WL[i] = den / DA(a) ** 2; KR[i] = (w * kp * K).sum(1) / den
P("weight of a lens by redshift .1 .2 .3 .4 .5, relative:", fm(np.interp([.1, .2, .3, .4, .5], GP, WL / WL[20]), 3))
M2 = np.r_[8.5, 9., 9.4, 9.7, 9.9, 10.1, 10.3, 10.4, 10.5, 10.6, 10.7, 10.8, 10.9, 11.]; Z2 = np.arange(.1, .501, .04); HA = np.histogram2d(lm[cand], z[cand], [M2, Z2])[0]; HL = np.histogram2d(lm[cand & iso], z[cand & iso], [M2, Z2])[0]
np.savez(os.path.join(W, "counts.npz"), Mc=Mc, Zc=Zc, phi=phi, C=C, dz=dz, dzs=zs, dlt=lt, share=share, GP=GP, GZ=GZ, WL=WL, KR=KR, M2=M2, Z2=Z2, HA=HA, HL=HL, N=N, ME=ME, ZE=ZE); P.save()
