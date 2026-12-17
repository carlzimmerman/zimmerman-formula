"""WEIGHT-dependence of the GQS1 residual: member-based re-measurement (QW18 recipe)
with and without the catalogue's WEIGHT column, and with unweighted s_q.
Read-only; scratch script."""
import numpy as np, time, math
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM

from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]  # repository root
CAT = str(ROOT / "_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits")
C_KMS = 299792.458; G_SI = 6.674e-11; MSUN = 1.98892e30; KPC = 3.085678e19
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3)
a0 = 9.3603e-11

def gapper(v):
    v = np.sort(v); n = len(v); i = np.arange(1, n)
    return np.sqrt(np.pi) / (n * (n - 1)) * np.sum(i * (n - i) * np.diff(v))

cols = ["LOGMSTAR", "WEIGHT", "QUIESCENT", "G_R", "IS_SAT", "ABS_MAG_R", "Z", "RA", "DEC", "Z_ASSIGNED_FLAG", "L_TOT", "IGRP"]
t0 = time.time()
with fits.open(CAT, memmap=True) as h:
    d = h[1].data
    COL = {c: np.asarray(d[c]).astype(np.asarray(d[c]).dtype.newbyteorder("="), copy=True) for c in cols}
order = np.argsort(COL["IGRP"], kind="stable")
for c in COL: COL[c] = COL[c][order]
gid, start, cnt = np.unique(COL["IGRP"], return_index=True, return_counts=True)
spec = COL["Z_ASSIGNED_FLAG"] == 0
nspec_all = np.add.reduceat(spec.astype(int), start)
mstar = np.where(np.isfinite(COL["LOGMSTAR"]) & (COL["LOGMSTAR"] > 0), 10.0 ** np.clip(COL["LOGMSTAR"], 0, 15), 0.0)
print("rows", len(order), "groups>=5", int(np.sum(nspec_all >= 5)), "load s", round(time.time() - t0))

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
    Mbw = float(np.sum(w_v * m_v)); Mbu = float(np.sum(m_v))
    # satellite quiescent fractions: weighted and unweighted (IS_SAT members)
    if sat_v.any():
        sqw = float(np.sum(w_v[sat_v] * qu_v[sat_v]) / np.sum(w_v[sat_v]))
        squ = float(np.mean(qu_v[sat_v]))
    else:
        sqw = squ = np.nan
    rows.append(dict(sig=sig, Mbw=Mbw, Mbu=Mbu, rrms=rrms, N=int(keep.sum()),
                     f4w=float(np.sum(w_v * qu_v) / np.sum(w_v)), f4u=float(np.mean(qu_v)),
                     sqw=sqw, squ=squ))
R = {k: np.array([r[k] for r in rows]) for k in rows[0]}
print("measured", len(rows), "s", round(time.time() - t0))

def ols(yv, X):
    b, *_ = np.linalg.lstsq(X, yv, rcond=None); e = yv - X @ b
    cv = np.linalg.inv(X.T @ X) * (e @ e) / (len(yv) - X.shape[1]); return b, np.sqrt(np.diag(cv))

def reg(yv, feat, mass, tag):
    m = np.isfinite(yv) & np.isfinite(feat)
    z = (feat - np.nanmean(feat)) / np.nanstd(feat)
    lM = np.log10(mass)
    X = np.column_stack([np.ones(m.sum()), lM[m], lM[m] ** 2, R["N"][m], np.log10(R["N"][m]), z[m]])
    b, se = ols(yv[m], X)
    print("%-40s n %d coef %+.4f SE %.4f z %+.2f" % (tag, m.sum(), b[5], se[5], b[5] / se[5]))

for tag, M, featkey in (("weighted M, weighted s_q (as record)", "Mbw", "sqw"),
                        ("weighted M, unweighted s_q", "Mbw", "squ"),
                        ("unweighted M, weighted s_q", "Mbu", "sqw"),
                        ("unweighted M, unweighted s_q", "Mbu", "squ")):
    Mv = R[M]; y = np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * Mv * MSUN * a0) ** 0.25 / 1e3)
    reg(y, R[featkey], Mv, tag)
# also: with f4 (all tracers)
for tag, M, featkey in (("weighted M, weighted f4", "Mbw", "f4w"), ("unweighted M, unweighted f4", "Mbu", "f4u")):
    Mv = R[M]; y = np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * Mv * MSUN * a0) ** 0.25 / 1e3)
    reg(y, R[featkey], Mv, tag)
print("mean log sig/Mw etc:", np.mean(np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * R["Mbw"] * MSUN * a0) ** 0.25 / 1e3)),
      "unw:", np.mean(np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * R["Mbu"] * MSUN * a0) ** 0.25 / 1e3)))
print("mean WEIGHT: quiescent %.3f sf %.3f ; med ratio %.3f" % (
    float(COL["WEIGHT"][COL["QUIESCENT"].astype(bool)].mean()), float(COL["WEIGHT"][~COL["QUIESCENT"].astype(bool)].mean()), 0))
