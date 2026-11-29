"""Pin the median GAaP->AUTO fluxscale of the record's isolated KiDS lenses (CFG922's rebuild: m_GAaP = M_abs + DM + K)."""
import numpy as np, sys
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
from pathlib import Path
D = str(Path(__file__).resolve().parents[2] / "real_research" / "data" / "lensing_rar")
b = fits.open(f"{D}/KiDS_DR4_brightsample.fits", memmap=True)[1].data
l = fits.open(f"{D}/KiDS_DR4_brightsample_LePhare.fits", memmap=True)[1].data
ra_b, dec_b = np.asarray(b["RAJ2000"], "f8"), np.asarray(b["DECJ2000"], "f8")
assert np.nanmax(np.abs(ra_b - np.asarray(l["RAJ2000"], "f8"))) < 1e-9, "rows not aligned"
mag = np.asarray(b["MAG_AUTO_CALIB"], "f8"); zl = np.asarray(l["REDSHIFT"], "f8")
Mr = np.asarray(l["MAG_ABS_r"], "f8"); K = np.asarray(l["K_COR_r"], "f8"); mmed = np.asarray(l["MASS_MED"], "f8")
zz = np.linspace(0.005, 1.5, 3000); dmz = FlatLambdaCDM(H0=70, Om0=0.3).distmod(zz).value
good = (zl > 0.005) & np.isfinite(Mr) & (Mr > -30) & np.isfinite(mag) & (mmed > 5)
fs_dex = np.full(len(mag), np.nan)
fs_dex[good] = -0.4 * (mag[good] - (Mr[good] + np.interp(zl[good], zz, dmz) + K[good]))     # >0: AUTO brighter than GAaP
L = np.load(f"{D}/lr_lenses.npz")
key_b = {(round(r, 7), round(d, 7)): i for i, (r, d) in enumerate(zip(ra_b, dec_b))}
idx = np.array([key_b.get((round(r, 7), round(d, 7)), -1) for r, d in zip(L["ra"], L["dec"])])
print(f"lenses {len(idx)}, matched {np.sum(idx >= 0)}; logM == MASS_MED + 0.15 for matched: {np.allclose(L['logM'][idx >= 0], mmed[idx[idx >= 0]] + 0.15)}")
f = fs_dex[idx[idx >= 0]]; f = f[np.isfinite(f)]; lm = L["logM"][idx >= 0][np.isfinite(fs_dex[idx[idx >= 0]])]
q = lambda a: np.percentile(a, [16, 50, 84])
print(f"isolated lenses: fluxscale dex median {np.median(f):.3f}, 16/50/84 {np.round(q(f), 3)}, mean of 10^fs -> {np.log10(np.mean(10**f)):.3f} dex; N {len(f)}")
w = 10**lm
print(f"  stellar-mass-weighted log mean of 10^fs: {np.log10(np.sum(w * 10**f) / np.sum(w)):.3f} dex")
for lo, hi in [(9.5, 10.3), (10.3, 10.6), (10.6, 10.8), (10.8, 11.0), (11.0, 12.0)]:
    s = (lm >= lo) & (lm < hi)
    if s.sum(): print(f"  logM [{lo}, {hi}): median {np.median(f[s]):.3f} dex, N {s.sum()}")
fa = fs_dex[good]
print(f"whole bright sample (MASS_MED>5): median {np.median(fa):.3f} dex, 16/84 {np.round(np.percentile(fa, [16, 84]), 3)}, N {fa.size}")
