"""GQS1 gas–quiescence link test (empirical narrowing of the s_q anomaly):
1. match the 13,226-group sample to eRASS1 clusters (MGAS500), as QW20 did;
2. is the gas-to-stars ratio M_gas/M_* a function of the satellite quiescent fraction s_q?
3. does adding the measured gas change the s_q coefficient (with errors)?
Read-only; scratch."""
import numpy as np, time, hashlib
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
from scipy.spatial import cKDTree

from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]  # repository root
CAT = str(ROOT / "_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits")
ECAT = str(ROOT / "_external_data/erass1_clusters_bulbul2024/erass1cl_primary_v3.2.fits")
C_KMS = 299792.458; G_SI = 6.674e-11; MSUN = 1.98892e30; KPC = 3.085678e19
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3); a0 = 9.3603e-11

def gapper(v):
    v = np.sort(v); n = len(v); i = np.arange(1, n)
    return np.sqrt(np.pi) / (n * (n - 1)) * np.sum(i * (n - i) * np.diff(v))

def unitvec(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])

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
    DA = COSMO.angular_diameter_distance(zg).value * 1e3   # kpc
    dx = np.radians((ra_v - ra0 + 180) % 360 - 180) * np.cos(np.radians(dec0)) * DA
    dy = np.radians(dec_v - dec0) * DA
    rrms = np.sqrt(np.mean(dx * dx + dy * dy))
    if rrms <= 0: continue
    Mb = float(np.sum(w_v * m_v))
    Mb_all = float(np.sum(COL["WEIGHT"][sl] * mstar[sl]))
    f4 = float(np.sum(w_v * qu_v) / np.sum(w_v))
    f4_all = float(np.sum(COL["WEIGHT"][sl] * COL["QUIESCENT"][sl].astype(float)) / np.sum(COL["WEIGHT"][sl]))
    s_q = float(np.sum(w_v[sat_v] * qu_v[sat_v]) / np.sum(w_v[sat_v])) if sat_v.any() else np.nan
    rows.append(dict(sig=sig, Mb=Mb, Mb_all=Mb_all, rrms=rrms, N=int(keep.sum()), N_all=int(n), s_q=s_q, f4=f4, f4_all=f4_all, zg=zg, ra=ra0, dec=float(dec0), DA=DA))
R = {k: np.array([r[k] for r in rows]) for k in rows[0]}
print("measured", len(rows))

# --- eRASS1 match (QW20 rule: 0.5 Mpc, |dz|<=0.01, one-to-one nearest)
e = fits.open(ECAT)[1].data
ue = unitvec(np.asarray(e["RA"], float), np.asarray(e["DEC"], float))
ze = np.asarray(e["BEST_Z"], float)
mg = np.asarray(e["MGAS500"], float); mg = np.where(mg > 0, mg * 1e11, np.nan)
T = cKDTree(ue); Ug = unitvec(R["ra"], R["dec"])
best = {}
for i in range(len(R["sig"])):
    DAm = R["DA"][i] / 1e3
    idx = np.array(T.query_ball_point(Ug[i], 2 * np.sin((0.5 / DAm) / 2)), int)
    if len(idx) == 0: continue
    idx = idx[np.abs(ze[idx] - R["zg"][i]) <= 0.01]
    if len(idx) == 0: continue
    dd = 2 * np.arcsin(np.clip(np.linalg.norm(ue[idx] - Ug[i], axis=1) / 2, 0, 1)) * DAm * 1e3
    k = idx[np.argmin(dd)]; dk = dd.min()
    if k not in best or dk < best[k][1]: best[k] = (i, dk)
gi_m = np.array(sorted(v[0] for v in best.values())); ek = {v[0]: k for k, v in best.items()}
Mgas = np.full(len(R["sig"]), np.nan); Mgas[gi_m] = [mg[ek[i]] for i in gi_m]
matched = np.zeros(len(R["sig"]), bool); matched[gi_m] = True
print("matched", int(matched.sum()), "finite MGAS", int(np.isfinite(Mgas[matched]).sum()),
      "median Mgas/Mb", round(float(np.nanmedian(Mgas[matched] / R["Mb"][matched])), 3))

# regime cut with stars+gas as QW20
y = G_SI * (R["Mb"] + np.nan_to_num(Mgas)) * MSUN / (R["rrms"] * KPC) ** 2 / a0
use = matched & np.isfinite(Mgas) & (y < 0.5) & np.isfinite(R["s_q"])
gasratio = Mgas / R["Mb"]
print("n use", int(use.sum()))

def ols(yv, X):
    b, *_ = np.linalg.lstsq(X, yv, rcond=None); e_ = yv - X @ b
    cv = np.linalg.inv(X.T @ X) * (e_ @ e_) / (len(yv) - X.shape[1]); return b, np.sqrt(np.diag(cv))

def fit(yv, m, tag, extra=None):
    zsq = (R["s_q"] - np.nanmean(R["s_q"])) / np.nanstd(R["s_q"])
    lM = np.log10(R["Mb"][m]); N = R["N"][m]
    cols = [np.ones(m.sum()), lM, lM ** 2, N, np.log10(N), zsq[m]]
    if extra is not None: cols = cols + extra
    X = np.column_stack(cols)
    b, se = ols(yv, X)
    print("%-46s n %d coef z(s_q) %+.4f (z %+.2f) %s" % (tag, m.sum(), b[5], b[5] / se[5],
          "" if extra is None else "extra " + str(np.round(b[6:], 3)) + " z " + str(np.round(b[6:] / se[6:], 2))))

r_star = np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * R["Mb"] * MSUN * a0) ** 0.25 / 1e3)
r_gas = np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * (R["Mb"] + np.nan_to_num(Mgas)) * MSUN * a0) ** 0.25 / 1e3)
print("mean r: stars %.3f | stars+gas %.3f" % (r_star[use].mean(), r_gas[use].mean()))
fit(r_star[use], use, "r (stars) ~ base + z(s_q)")
fit(r_gas[use], use, "r (stars+gas) ~ base + z(s_q)")
# gas ratio vs s_q
ok = use & np.isfinite(gasratio)
lr = np.log10(gasratio[ok]); zsq = (R["s_q"] - np.nanmean(R["s_q"])) / np.nanstd(R["s_q"])
X = np.column_stack([np.ones(ok.sum()), np.log10(R["Mb"][ok]), zsq[ok]])
b, se = ols(lr, X)
print("log10(Mgas/Mb) ~ logMb + z(s_q): coef z(s_q) %+.3f (z %+.2f); median ratio %.2f" % (b[2], b[2] / se[2], np.median(gasratio[ok])))
print("corr(log Mgas/Mb, s_q) %.3f" % np.corrcoef(np.log10(gasratio[ok]), R["s_q"][ok])[0, 1])

# ---- QW18-style baryon mass: Mb_all (all group members, not only velocity-kept)
Mb2 = R["Mb_all"]
print("median Mgas/Mb_all (matched)", round(float(np.nanmedian(Mgas[matched] / Mb2[matched])), 3))
use2 = matched & np.isfinite(Mgas) & (G_SI * (Mb2 + np.nan_to_num(Mgas)) * MSUN / (R["rrms"] * KPC) ** 2 / a0 < 0.5) & np.isfinite(R["s_q"])
print("n use2", int(use2.sum()))
r2s = np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * Mb2 * MSUN * a0) ** 0.25 / 1e3)
r2g = np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * (Mb2 + np.nan_to_num(Mgas)) * MSUN * a0) ** 0.25 / 1e3)
print("mean r (Mb_all): stars %.3f | stars+gas %.3f" % (r2s[use2].mean(), r2g[use2].mean()))
def fit2(yv, m, feat, tag):
    zf = (feat - np.nanmean(feat)) / np.nanstd(feat)
    lM = np.log10(Mb2[m]); N = R["N"][m]; Na = R["N_all"][m]
    X = np.column_stack([np.ones(m.sum()), lM, lM ** 2, N, np.log10(N), Na, np.log10(Na), zf[m]])
    b, se = ols(yv, X)
    print("%-44s n %d coef %+.4f (z %+.2f)" % (tag, m.sum(), b[7], b[7] / se[7]))
for feat, nm in ((R["s_q"], "s_q"), (R["f4"], "f4_keep"), (R["f4_all"], "f4_allrows")):
    fit2(r2s[use2], use2, feat, f"r(Mb_all stars) ~ {nm}")
    fit2(r2g[use2], use2, feat, f"r(Mb_all stars+gas) ~ {nm}")
lr2 = np.log10((Mgas / Mb2)[use2]); zq = (R["s_q"] - np.nanmean(R["s_q"])) / np.nanstd(R["s_q"])
X = np.column_stack([np.ones(use2.sum()), np.log10(Mb2[use2]), zq[use2]]); b, se = ols(lr2, X)
print("log10(Mgas/Mb_all) ~ logMb + z(s_q): coef %+.3f (z %+.2f); corr %.3f" % (b[2], b[2] / se[2], np.corrcoef(lr2, R["s_q"][use2])[0, 1]))

# ---- control mass matched to the mass inside r (QW20's spec): r_gas controlled by log(Mb+Mgas)
Mg2 = Mb2 + np.nan_to_num(Mgas)
def fit3(yv, m, feat, Mc, tag):
    zf = (feat - np.nanmean(feat)) / np.nanstd(feat)
    lM = np.log10(Mc[m]); N = R["N"][m]; Na = R["N_all"][m]
    X = np.column_stack([np.ones(m.sum()), lM, lM ** 2, N, np.log10(N), Na, np.log10(Na), zf[m]])
    b, se = ols(yv, X)
    print("%-48s n %d coef %+.4f (z %+.2f)" % (tag, m.sum(), b[7], b[7] / se[7]))
for feat, nm in ((R["s_q"], "s_q"), (R["f4_all"], "f4_allrows")):
    fit3(r2s[use2], use2, feat, Mb2, f"r stars, ctrl Mb   ~ {nm}")
    fit3(r2g[use2], use2, feat, Mg2, f"r gas,   ctrl Mgas ~ {nm}")
    fit3(r2g[use2], use2, feat, Mb2, f"r gas,   ctrl Mb   ~ {nm}")
