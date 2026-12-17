"""GQS1 diagnostic #2 (member-based sample, fast): does the residual r track the Newtonian
acceleration y = G M_b/(r_rms^2 a0) or other structural quantities, and does that absorb s_q?
"""
import numpy as np, time
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM

from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]  # repository root
CAT = str(ROOT / "_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits")
C_KMS = 299792.458; G_SI = 6.674e-11; MSUN = 1.98892e30; KPC = 3.085678e19
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3); a0 = 9.3603e-11

def gapper(v):
    v = np.sort(v); n = len(v); i = np.arange(1, n)
    return np.sqrt(np.pi) / (n * (n - 1)) * np.sum(i * (n - i) * np.diff(v))

cols = ["LOGMSTAR", "WEIGHT", "QUIESCENT", "IS_SAT", "Z", "RA", "DEC", "Z_ASSIGNED_FLAG", "IGRP"]
with fits.open(CAT, memmap=True) as h:
    d = h[1].data
    COL = {c: np.asarray(d[c]).astype(np.asarray(d[c]).dtype.newbyteorder("="), copy=True) for c in cols}
order = np.argsort(COL["IGRP"], kind="stable")
for c in COL: COL[c] = COL[c][order]
gid, start, cnt = np.unique(COL["IGRP"], return_index=True, return_counts=True)
spec = COL["Z_ASSIGNED_FLAG"] == 0
nspec_all = np.add.reduceat(spec.astype(int), start)
mstar = np.where(np.isfinite(COL["LOGMSTAR"]) & (COL["LOGMSTAR"] > 0), 10.0 ** np.clip(COL["LOGMSTAR"], 0, 15), 0.0)

rows = []
for gi in np.where(nspec_all >= 5)[0]:
    s, n = start[gi], cnt[gi]; sl = slice(s, s + n); sp = spec[sl]
    zv = COL["Z"][sl][sp]; zg = np.median(zv)
    if not (0.02 <= zg <= 0.25): continue
    v = C_KMS * (zv - zg) / (1 + zg)
    keep = np.ones(len(v), bool)
    for _ in range(3):
        if keep.sum() < 2: break
        keep = np.abs(v) <= 3 * gapper(v[keep])
    if keep.sum() < 5: continue
    sig = gapper(v[keep])
    if not (50 <= sig <= 1500): continue
    ra_v = COL["RA"][sl][sp][keep]; dec_v = COL["DEC"][sl][sp][keep]
    m_v = mstar[sl][sp][keep]; w_v = COL["WEIGHT"][sl][sp][keep]
    qu_v = COL["QUIESCENT"][sl][sp][keep].astype(float); sat_v = COL["IS_SAT"][sl][sp][keep].astype(bool)
    ww = m_v if m_v.sum() > 0 else np.ones_like(m_v)
    ra0 = (np.average((ra_v - ra_v[0] + 180) % 360 - 180, weights=ww) + ra_v[0]) % 360
    dec0 = np.average(dec_v, weights=ww)
    DA = COSMO.angular_diameter_distance(zg).value * 1e3
    dx = np.radians((ra_v - ra0 + 180) % 360 - 180) * np.cos(np.radians(dec0)) * DA
    dy = np.radians(dec_v - dec0) * DA
    rrms = np.sqrt(np.mean(dx * dx + dy * dy))
    if rrms <= 0: continue
    Mb = float(np.sum(w_v * m_v))
    s_q = float(np.sum(w_v[sat_v] * qu_v[sat_v]) / np.sum(w_v[sat_v])) if sat_v.any() else np.nan
    f4 = float(np.sum(w_v * qu_v) / np.sum(w_v))
    rows.append(dict(sig=sig, Mb=Mb, rrms=rrms, N=int(keep.sum()), s_q=s_q, f4=f4))
R = {k: np.array([r[k] for r in rows]) for k in rows[0]}
M = R["Mb"]; lM = np.log10(M); lrr = np.log10(R["rrms"])
y = G_SI * M * MSUN / (R["rrms"] * KPC) ** 2 / a0
r = np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * M * MSUN * a0) ** 0.25 / 1e3)
m = np.isfinite(r) & np.isfinite(R["s_q"]) & (y < 0.5)
print("groups", len(rows), "in cut y<0.5:", int(m.sum()), "mean r %.4f sd %.4f" % (r[m].mean(), r[m].std()))
print("y percentiles in cut:", np.round(np.percentile(y[m], [1, 10, 25, 50, 75, 90, 99]), 4))
print("corr(r,y) %.3f corr(r,logM) %.3f corr(r,lrr) %.3f corr(r,sq) %.3f corr(sq,y) %.3f corr(sq,lM) %.3f corr(sq,lrr) %.3f" % (
    np.corrcoef(r[m], y[m])[0, 1], np.corrcoef(r[m], lM[m])[0, 1], np.corrcoef(r[m], lrr[m])[0, 1], np.corrcoef(r[m], R["s_q"][m])[0, 1],
    np.corrcoef(R["s_q"][m], y[m])[0, 1], np.corrcoef(R["s_q"][m], lM[m])[0, 1], np.corrcoef(R["s_q"][m], lrr[m])[0, 1]))
qs = np.quantile(y[m], [0, .2, .4, .6, .8, 1.0])
for i in range(5):
    sel = m & (y >= qs[i]) & (y <= qs[i + 1])
    print("y bin %d [%.3f,%.3f] n %d mean r %.3f mean s_q %.2f mean lM %.2f mean lrr %.2f" % (i, qs[i], qs[i + 1], sel.sum(), r[sel].mean(), R["s_q"][sel].mean(), lM[sel].mean(), lrr[sel].mean()))

def ols(yv, X):
    b, *_ = np.linalg.lstsq(X, yv, rcond=None); e = yv - X @ b
    cv = np.linalg.inv(X.T @ X) * (e @ e) / (len(yv) - X.shape[1]); return b, np.sqrt(np.diag(cv))
def fit(yv, cols, tag):
    X = np.column_stack([np.ones(len(yv))] + cols)
    b, se = ols(yv, X)
    print("%-34s coefs %s z %s  resid sd %.3f" % (tag, np.round(b[1:], 4), np.round(b[1:] / se[1:], 2), (yv - X @ b).std()))
zs = (R["s_q"] - np.nanmean(R["s_q"])) / np.nanstd(R["s_q"])
sel = m
N = R["N"]
base = [lM[sel], lM[sel] ** 2, N[sel], np.log10(N[sel])]
fit(r[sel], base + [zs[sel]], "base + z(s_q)")
fit(r[sel], base + [zs[sel], y[sel]], "base + z(s_q) + y")
fit(r[sel], base + [zs[sel], y[sel], y[sel] ** 2], "base + z(s_q) + y + y^2")
fit(r[sel], base + [zs[sel], lrr[sel], lrr[sel] ** 2], "base + z(s_q) + lrr + lrr^2")
# how well does s_q covary with y etc.
Xs = np.column_stack([np.ones(sel.sum()), lM[sel], lM[sel] ** 2, N[sel], np.log10(N[sel]), lrr[sel], lrr[sel] ** 2, y[sel]])
b, se = ols(zs[sel], Xs); e = zs[sel] - Xs @ b
print("z(s_q) ~ covars R2 %.3f; z %s" % (1 - e.var() / zs[sel].var(), np.round((b / se)[1:], 2)))
