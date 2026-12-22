#!/usr/bin/env python3
"""LSC1 part K (FROZEN_CRITERIA.md, commit a272e0bb4e): factor f(z_l) that puts the record's KiDS cluster stacks on the calibrated source redshifts
and shear bias.   python3 -I lsc1_calib.py  -> lsc1_calib.json, lsc1_calib.out
The record's estimator: D = sum w i e / (1 + m0) / sum w i^2 with i = 1/Sigma_crit at the point redshift Z_B, m0 = -0.01, Z_B > z_l + 0.2, Z_B <= 1.2.
True signal = D x f, f = sum w i^2 (1 + m0) / sum w i <i>_bin (1 + m_bin). kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, os
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); LR = os.path.join(REPO, "real_research", "data", "lensing_rar"); OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
# distances: the record's own table (x7_measure.py's DM, text read only), because the stacks were made with it; only ratios enter
from scipy.interpolate import PchipInterpolator
SRC = open(os.path.join(REPO, "rebuild_2026_10_22", "M3A1_outer_key_audit", "m3a1_audit.py")).read(); _a = SRC.index("PCH = PchipInterpolator"); NAT = dict(np=np, PchipInterpolator=PchipInterpolator); exec(SRC[_a:SRC.index("NZ = {}", _a)], NAT); chi = lambda z: NAT["DM"](z, "h0672")
def isc(zl, zs): c = chi(zs); return np.clip((c - chi(zl)) / np.maximum(c, 1e-9), 0, None)      # the lens factor cancels in the ratio
def sample(path, n=80, m=20000):
    d = fits.open(path, memmap=True)[1].data; N = len(d); z, w = [], []
    for s in np.linspace(0, N - m, n).astype(int): r = d[s:s + m]; z.append(np.array(r["Z_B"], float)); w.append(np.array(r["weight"], float))
    z, w = np.concatenate(z), np.concatenate(w); k = np.isfinite(z) & (w > 0) & (z > 0.1); return z[k], w[k]
h = fits.open(os.path.join(REPO, "..", "_external_data", "kl1_kids_legacy_2026_11_10", "KiDS_Legacy_cosmic_shear_data_release", "data", "KiDS_Legacy_xipm.fits"))["NZ_SOURCE"].data
NZL = [np.array(h[f"BIN{b}"], float) for b in range(1, 7)]; ZM = np.array(h["Z_MID"], float); TBL = np.array([0.1, 0.42, 0.58, 0.71, 0.90, 1.14, 2.0]); ML = np.array([-.023, -.016, -.011, .020, .030, .045])
TBK = np.array([0.1, 0.3, 0.5, 0.7, 0.9, 1.2]); MK = np.array([-.01, -.01, -.011, .008, .012]); GR = np.array([0.05, 0.1, 0.2, 0.3, 0.4, 0.5]); FK = np.array([1.021, 1.038, 1.089, 1.114, 1.149, 1.139])   # M3A1's stored F, h 0.672
R = dict(zl=GR.tolist()); P("LSC1 part K: calibration of the record's KiDS cluster stacks; kappa = 1/2, 5.41 and L* FITTED; adopts nothing")
zL, wL = sample(os.path.join(LR, "klg1_kids_legacy", "KiDS_Legacy_NS_unblind_final.fits")); zK, wK = sample(os.path.join(LR, "KiDS_DR4.1_SOM_gold_WL_cat.fits"))
P(f"sources sampled: Legacy {len(zL)}, KiDS-1000 {len(zK)}"); bL = np.digitize(zL, TBL, right=True) - 1; mz = [float((zL * wL)[bL == b].sum() / wL[bL == b].sum()) for b in range(6)]; tz = [float(np.trapz(ZM * n, ZM) / np.trapz(n, ZM)) for n in NZL]
P("Legacy bin means, point Z_B  " + " ".join(f"{x:.3f}" for x in mz)); P("Legacy bin means, calibrated " + " ".join(f"{x:.3f}" for x in tz))
def f_leg(zl, mode, m=True):
    s = (zL > zl + 0.2) & (zL <= 1.2); z, w, b = zL[s], wL[s], bL[s]; i = isc(zl, z); it = np.zeros_like(i)
    for k in range(6):
        q = b == k
        if not q.any(): continue
        if mode == "bin": it[q] = np.trapz(NZL[k] * isc(zl, ZM), ZM) / np.trapz(NZL[k], ZM)                       # M3A1's C4c route
        elif mode == "shift": it[q] = isc(zl, np.maximum(z[q] + tz[k] - mz[k], 0))                                 # mean shift only
        else:                                                                                                     # the bin's n(z) carried along with Z_B
            g = np.linspace(z[q].min(), z[q].max(), 25); v = [np.trapz(NZL[k] * isc(zl, np.maximum(ZM + x - mz[k], 0)), ZM) / np.trapz(NZL[k], ZM) for x in g]; it[q] = np.interp(z[q], g, v)
    return float((w * i * i).sum() * (0.99 if m else 1) / (w * i * it * (1 + ML[b] if m else 1)).sum())
def mfac(zl): s = (zK > zl + 0.2) & (zK <= 1.2); i = isc(zl, zK[s]); b = np.digitize(zK[s], TBK, right=True) - 1; w = wK[s] * i * i; return float(0.99 * w.sum() / (w * (1 + MK[np.minimum(b, 4)])).sum())
R["LEGACY"] = {k: [f_leg(z, k) for z in GR] for k in ("bin", "carried", "shift")}; R["LEGACY_nz_only"] = {k: [f_leg(z, k, False) for z in GR] for k in ("bin", "carried", "shift")}; R["K1000"] = {"bin": [float(a * mfac(z)) for a, z in zip(FK, GR)]}; R["K1000_nz_only"] = {"bin": FK.tolist()}
P("\nz_l                                      " + " ".join(f"{x:6.2f}" for x in GR))
for lab, v in (("Legacy, whole-bin n(z) (primary)", R["LEGACY"]["bin"]), ("Legacy, n(z) carried with Z_B", R["LEGACY"]["carried"]), ("Legacy, mean shift only", R["LEGACY"]["shift"]), ("Legacy, whole-bin n(z), no m change", R["LEGACY_nz_only"]["bin"]), ("KiDS-1000, M3A1's F with m", R["K1000"]["bin"])): P(f"f {lab:38s} " + " ".join(f"{x:6.3f}" for x in v))
P("in dex at z_l 0.3: " + ", ".join(f"{k} {np.log10(np.interp(.3, GR, v)):+.4f}" for k, v in (("Legacy bin", R["LEGACY"]["bin"]), ("Legacy carried", R["LEGACY"]["carried"]), ("Legacy shift", R["LEGACY"]["shift"]), ("K1000", R["K1000"]["bin"]))))
# KA3 as frozen needs KiDS-1000's n(z) files, which are no longer on disk. Stand-in: M3A1's own code (text read only, its own distances) on the Legacy inputs
c = SRC.index("def isc(zl, zs, h)"); body = SRC[c:SRC.index("GR = np.array([0.05", c)]; assert body.count("range(1, 6)") == 1 and body.count("np.digitize(zb[s_], TB)") == 1; P("KA3 as frozen NOT RUN: KiDS-1000's n(z) files are gone from disk; M3A1's stored F is used for the KiDS-1000 rows only"); R["KA3b"] = {}
for lab, txt in (("as written (a Z_B on a bin edge goes to the upper bin)", body), ("with KiDS's own rule (edge belongs to the lower bin)", body.replace("np.digitize(zb[s_], TB)", "np.digitize(zb[s_], TB, right=True)"))):
    ns = dict(NAT, zb=zL, w=wL, TB=list(TBL), NZ={k + 1: (ZM, NZL[k]) for k in range(6)}, SDZ=np.zeros(6)); exec(txt.replace("range(1, 6)", "range(1, 7)"), ns); g = [ns["F"](z, "h0672") for z in GR]; dm = max(abs(x - y) for x, y in zip(g, R["LEGACY_nz_only"]["bin"])); R["KA3b"][lab] = [g, dm]; P(f"KA3b M3A1's code on the Legacy inputs, {lab}: " + " ".join(f"{x:.3f}" for x in g) + f"; largest difference from this script {dm:.4f}: {'PASS' if dm <= .01 else 'FAIL'}")
json.dump(R, open(os.path.join(HERE, "lsc1_calib.json"), "w"), indent=1); open(os.path.join(HERE, "lsc1_calib.out"), "w").write("\n".join(OUT) + "\n")
