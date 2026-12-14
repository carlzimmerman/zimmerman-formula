#!/usr/bin/env python3
"""QW18_RESIDUAL_FEATURES: interpretability-style search for an environment feature that explains
form B's per-group velocity-dispersion residual on DESI DR1 BGS groups. Implements FROZEN_CRITERIA.md
literally; every reading the criteria leave open is listed in DEPARTURES.md.

  nice -n 17 python3 -I -B qw18.py            -> qw18_{canonical,alt}.json/.out, qw18_k1_null.json
  nice -n 17 python3 -I -B qw18.py --inject   -> qw18_k2_injection.json/.out (K2 twin, power check)

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import hashlib, json, os, sys, time
import numpy as np
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
import healpy as hp
from scipy.spatial import cKDTree
from sklearn.linear_model import Lasso, lasso_path
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.inspection import permutation_importance

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
CAT = os.path.join(ROOT, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
SHA = "fa209a94993c9500ef04960b367ec55dcc799e9a3d0ac00bf2af762add39368b"
INJECT = "--inject" in sys.argv
FOOTINGS = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FORBIDDEN = {"M_HALO", "P_SAT", "VMAX"}
# catalogue columns that enter the feature matrix (the checker refuses any FORBIDDEN one here)
FEATURE_COLUMNS = ["LOGMSTAR", "WEIGHT", "QUIESCENT", "G_R", "IS_SAT", "ABS_MAG_R", "Z", "RA", "DEC",
                   "Z_ASSIGNED_FLAG", "L_TOT", "IGRP"]
FNAMES = ["F2_Nspec", "F3_logNall", "F4_quiescent_frac", "F5_mean_gr", "F6_central_dominance",
          "F7_mag_gap", "F8_z", "F9_logRrms", "F10_local_density", "F11_log_dist_larger",
          "F12_vcen_over_sigma", "F13_assigned_frac"]
C_KMS = 299792.458; G_SI = 6.674e-11; MSUN = 1.98892e30; KPC = 3.085678e19
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3)
SEED = 18
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()


def gapper(v):
    v = np.sort(v); n = len(v)
    i = np.arange(1, n)
    return np.sqrt(np.pi) / (n * (n - 1)) * np.sum(i * (n - i) * np.diff(v))


def circ_median(ra):
    ref = ra[0]
    return (np.median((ra - ref + 180.0) % 360.0 - 180.0) + ref) % 360.0


def unitvec(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


# ------------------------------------------------------------------ load
t0 = time.time()
assert sha256(CAT) == SHA, "catalogue hash mismatch: stop"
P(f"QW18_RESIDUAL_FEATURES{' [K2 INJECTION TWIN]' if INJECT else ''}. Catalogue sha256 verified.")
with fits.open(CAT, memmap=True) as h:
    d = h[1].data
    COL = {c: np.asarray(d[c]).astype(np.asarray(d[c]).dtype.newbyteorder("="), copy=True)
           for c in FEATURE_COLUMNS}
assert not (FORBIDDEN & set(COL)), "forbidden column loaded"
order = np.argsort(COL["IGRP"], kind="stable")
for c in COL: COL[c] = COL[c][order]
gid, start, cnt = np.unique(COL["IGRP"], return_index=True, return_counts=True)
spec = COL["Z_ASSIGNED_FLAG"] == 0
nspec_all = np.add.reduceat(spec.astype(int), start)
mstar = np.where(np.isfinite(COL["LOGMSTAR"]) & (COL["LOGMSTAR"] > 0), 10.0 ** np.clip(COL["LOGMSTAR"], 0, 15), 0.0)
n_bad_mstar = int(np.sum(mstar == 0))
wm = COL["WEIGHT"] * mstar
P(f"rows {len(order)}, groups {len(gid)}, groups with >= 5 velocity members {int(np.sum(nspec_all >= 5))}; "
  f"rows with unusable LOGMSTAR {n_bad_mstar}")

# neighbour pools: groups with N_all >= 3 (F10), all groups (F11)
zmed_all = np.array([np.median(COL["Z"][s:s + n]) for s, n in zip(start, cnt)])
ra_all = np.array([circ_median(COL["RA"][s:s + n]) if n > 1 else COL["RA"][s] for s, n in zip(start, cnt)])
dec_all = np.array([np.median(COL["DEC"][s:s + n]) for s, n in zip(start, cnt)])
ltot_all = np.maximum.reduceat(COL["L_TOT"], start)
U_all = unitvec(ra_all, dec_all)
P(f"group centres built ({time.time()-t0:.0f} s)")

# ------------------------------------------------------------------ per-group measurement
rows = []
for gi in np.where(nspec_all >= 5)[0]:
    s, n = start[gi], cnt[gi]; sl = slice(s, s + n)
    sp = spec[sl]
    zv = COL["Z"][sl][sp]
    zg = np.median(zv)
    if not (0.02 <= zg <= 0.25): continue
    v = C_KMS * (zv - zg) / (1 + zg)
    keep = np.ones(len(v), bool)
    for _ in range(3):
        if keep.sum() < 2: break
        sg = gapper(v[keep]); keep = np.abs(v) <= 3 * sg
    if keep.sum() < 5: continue
    sig = gapper(v[keep])
    if not (50 <= sig <= 1500): continue
    ra_v = COL["RA"][sl][sp][keep]; dec_v = COL["DEC"][sl][sp][keep]; m_v = mstar[sl][sp][keep]
    w = m_v if m_v.sum() > 0 else np.ones_like(m_v)
    ra0 = (np.average((ra_v - ra_v[0] + 180) % 360 - 180, weights=w) + ra_v[0]) % 360
    dec0 = np.average(dec_v, weights=w)
    DA = COSMO.angular_diameter_distance(zg).value * 1e3  # kpc
    dx = np.radians((ra_v - ra0 + 180) % 360 - 180) * np.cos(np.radians(dec0)) * DA
    dy = np.radians(dec_v - dec0) * DA
    rrms = np.sqrt(np.mean(dx * dx + dy * dy))
    Mb = wm[sl].sum()
    if Mb <= 0 or rrms <= 0: continue
    # features
    issat = COL["IS_SAT"][sl]; mm = wm[sl]
    cands = np.where(issat == 0)[0]
    ci = cands[np.argmax(mm[cands])] if len(cands) else int(np.argmax(mm))
    mag = np.sort(COL["ABS_MAG_R"][sl])
    gap = mag[1] - mag[0] if n >= 2 else np.nan
    # F12: central's velocity; if the central has no spectroscopic z, use the most massive velocity member (D3)
    if sp[ci]:
        vc = C_KMS * (COL["Z"][sl][ci] - zg) / (1 + zg); f12_sub = 0
    else:
        k = np.argmax(m_v); vc = v[keep][k]; f12_sub = 1
    rows.append(dict(gi=int(gi), zg=zg, sig=sig, Mb=Mb, rrms=rrms, DA=DA,
                     ra=circ_median(ra_v), dec=float(np.median(dec_v)),
                     F2=int(keep.sum()), F3=np.log10(n),
                     F4=np.sum(COL["WEIGHT"][sl] * COL["QUIESCENT"][sl]) / np.sum(COL["WEIGHT"][sl]),
                     F5=float(np.mean(COL["G_R"][sl])), F6=mm[ci] / Mb, F7=gap, F8=zg, F9=np.log10(rrms),
                     F12=abs(vc) / sig, F13=float(np.mean(~sp)), f12_sub=f12_sub, ltot=ltot_all[gi]))
P(f"groups measured (N_spec >= 5 after clipping, 0.02 <= z <= 0.25, 50 <= sigma <= 1500): {len(rows)} "
  f"({time.time()-t0:.0f} s)")
R = {k: np.array([r[k] for r in rows]) for k in rows[0]}

# F10 local density and F11 distance to nearest larger group
pool10 = np.where(cnt >= 3)[0]; T10 = cKDTree(U_all[pool10])
lmin = R["ltot"].min(); pool11 = np.where(ltot_all > lmin)[0]; T11 = cKDTree(U_all[pool11])
F10 = np.zeros(len(rows)); F11 = np.zeros(len(rows))
Ut = unitvec(R["ra"], R["dec"])
for i in range(len(rows)):
    DAm = R["DA"][i] / 1e3; zt = R["zg"][i]
    a2 = 2.0 / DAm; idx = pool10[T10.query_ball_point(Ut[i], 2 * np.sin(a2 / 2))]
    idx = idx[idx != R["gi"][i]]
    ang = 2 * np.arcsin(np.clip(np.linalg.norm(U_all[idx] - Ut[i], axis=1) / 2, 0, 1))
    dv = C_KMS * (zmed_all[idx] - zt) / (1 + zt)
    F10[i] = np.sum((ang * DAm <= 2.0) & (np.abs(dv) < 1000))
    a20 = 20.0 / DAm; idx = pool11[T11.query_ball_point(Ut[i], 2 * np.sin(min(a20, np.pi) / 2))]
    idx = idx[(idx != R["gi"][i]) & (ltot_all[idx] > R["ltot"][i])]
    ang = 2 * np.arcsin(np.clip(np.linalg.norm(U_all[idx] - Ut[i], axis=1) / 2, 0, 1))
    dv = C_KMS * (zmed_all[idx] - zt) / (1 + zt)
    dd = ang[np.abs(dv) < 2000] * DAm
    F11[i] = np.log10(min(dd.min(), 20.0)) if len(dd) else np.log10(20.0)
R["F10"] = F10; R["F11"] = F11
P(f"environment features built ({time.time()-t0:.0f} s); F12 substituted (central without spec z) in "
  f"{int(R['f12_sub'].sum())} groups")
pix = hp.ang2pix(8, R["ra"], R["dec"], lonlat=True)  # RING
half = np.where(pix % 2 == 0, "A", "B")
X_all = np.column_stack([R[k] for k in ["F2", "F3", "F4", "F5", "F6", "F7", "F8", "F9", "F10", "F11", "F12", "F13"]])
finite = np.all(np.isfinite(X_all), axis=1)
P(f"rows with a non-finite feature (dropped, D4): {int((~finite).sum())}")


# ------------------------------------------------------------------ statistics helpers
def ols(y, X):
    Xd = np.column_stack([np.ones(len(y)), X]); b, *_ = np.linalg.lstsq(Xd, y, rcond=None); return b, Xd


def hc3_se(y, Xd, b, j):
    e = y - Xd @ b; XtXi = np.linalg.inv(Xd.T @ Xd)
    hdiag = np.einsum("ij,jk,ik->i", Xd, XtXi, Xd)
    u = e / (1 - hdiag); meat = (Xd * (u ** 2)[:, None]).T @ Xd
    return float(np.sqrt((XtXi @ meat @ XtXi)[j, j]))


def jk_se(y, X, groups, j):
    ug = np.unique(groups); th = []
    for g in ug:
        k = groups != g; b, _ = ols(y[k], X[k]); th.append(b[j])
    th = np.array(th); G = len(ug)
    return float(np.sqrt((G - 1) / G * np.sum((th - th.mean()) ** 2)))


def slope_test(y, X, groups, j=1):
    b, Xd = ols(y, X)
    se = max(hc3_se(y, Xd, b, j), jk_se(y, X, groups, j))
    yhat = Xd @ b
    r2 = 1 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2)
    return float(b[j]), se, float(r2)


def word_of(sign_ok, z, dr2):
    if sign_ok and z >= 5 and dr2 >= 0.05: return "FEATURE-FOUND"
    if sign_ok and (3 <= z < 5 or (z >= 5 and dr2 < 0.05)): return "WEAK-HINT"
    return "NO-FEATURE"


# ------------------------------------------------------------------ per footing
results = {}
for foot, a0 in FOOTINGS.items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e} m/s^2) ===")
    Mkg = R["Mb"] * MSUN; rr = R["rrms"] * KPC
    regime = G_SI * Mkg / rr ** 2 < 0.5 * a0
    sig_law = (4.0 / 81.0 * G_SI * Mkg * a0) ** 0.25 / 1e3
    r = np.log10(R["sig"]) - np.log10(sig_law)
    F1 = np.log10(R["Mb"])
    sel = regime & finite
    if INJECT:
        a = sel & (half == "A")
        f4z = (R["F4"] - R["F4"][a].mean()) / R["F4"][a].std()
        r = r + 0.10 * f4z
    A = sel & (half == "A"); B = sel & (half == "B")
    nA, nB = int(A.sum()), int(B.sum())
    P(f"regime cut keeps {int(regime.sum())}; half A {nA}, half B {nB}")
    out = dict(footing=foot, a0=a0, n_measured=len(rows), n_regime=int(regime.sum()), nA=nA, nB=nB,
               feature_columns=FEATURE_COLUMNS, features=FNAMES, inject=INJECT)
    out["K3"] = dict(mean_r_B=float(r[B].mean()), slope_r_vs_F1_B=float(ols(r[B], F1[B][:, None])[0][1]),
                     mean_r_A=float(r[A].mean()))
    P(f"K3 (printed, not graded): mean r on B {out['K3']['mean_r_B']:+.4f} dex, slope vs log M_b "
      f"{out['K3']['slope_r_vs_F1_B']:+.4f}; mean r on A {out['K3']['mean_r_A']:+.4f}")
    if nA < 1000 or nB < 1000:
        out["word"] = "NO-DATA"; results[foot] = out; P("word NO-DATA"); continue
    # step 1 baseline on A
    bb, _ = ols(r[A], np.column_stack([F1[A], F1[A] ** 2]))
    base = lambda f1: bb[0] + bb[1] * f1 + bb[2] * f1 ** 2
    rpA = r[A] - base(F1[A]); rpB = r[B] - base(F1[B])
    out["baseline"] = bb.tolist()
    mu, sd = X_all[A].mean(0), X_all[A].std(0)
    XA = (X_all[A] - mu) / sd; XB = (X_all[B] - mu) / sd
    gA, gB = pix[A], pix[B]
    # step 2 (i) Lasso, grouped 5-fold CV, 1-SE rule
    alphas, _, _ = lasso_path(XA, rpA - rpA.mean(), n_alphas=100, eps=1e-3)
    folds = list(GroupKFold(5).split(XA, rpA, gA))
    mse = np.zeros((len(folds), len(alphas)))
    for fi, (tr, te) in enumerate(folds):
        for ai, al in enumerate(alphas):
            m = Lasso(alpha=al, max_iter=20000).fit(XA[tr], rpA[tr])
            mse[fi, ai] = np.mean((rpA[te] - m.predict(XA[te])) ** 2)
    mm_, se_ = mse.mean(0), mse.std(0, ddof=1) / np.sqrt(len(folds))
    imin = int(np.argmin(mm_)); thr = mm_[imin] + se_[imin]
    a1se = float(alphas[np.where(mm_ <= thr)[0]].max())
    las = Lasso(alpha=a1se, max_iter=20000).fit(XA, rpA)
    coef = las.coef_
    out["lasso"] = dict(alpha_1se=a1se, alpha_min=float(alphas[imin]), coef=dict(zip(FNAMES, coef.tolist())))
    P("Lasso (1-SE alpha %.3e): " % a1se + ", ".join(f"{n} {c:+.4f}" for n, c in zip(FNAMES, coef) if c != 0)
      or "Lasso selects none")
    # step 2 (ii) gradient boosting + permutation importance on held-out folds
    imp = np.zeros(len(FNAMES))
    for tr, te in folds:
        hgb = HistGradientBoostingRegressor(max_depth=3, max_iter=300, learning_rate=0.05, random_state=SEED)
        hgb.fit(XA[tr], rpA[tr])
        pi = permutation_importance(hgb, XA[te], rpA[te], n_repeats=10, random_state=SEED)
        imp += pi.importances_mean / len(folds)
    out["perm_importance"] = dict(zip(FNAMES, imp.tolist()))
    P("permutation importance: " + ", ".join(f"{n} {v:.2e}" for n, v in sorted(zip(FNAMES, imp), key=lambda t: -t[1])))
    nz = np.where(coef != 0)[0]
    if len(nz) == 0:
        out["word"] = "NO-FEATURE"; out["candidate"] = None
        P("word NO-FEATURE (Lasso selects none; half B never opened)"); results[foot] = out; continue
    j = nz[np.argmax(imp[nz])]; cand = FNAMES[j]; sgnA = float(np.sign(coef[j]))
    out["candidate"] = cand; out["sign_A"] = sgnA
    P(f"CANDIDATE (chosen on A only): {cand}, sign {sgnA:+.0f}")
    # step 4 on B
    sl, se, r2 = slope_test(rpB, XB[:, j][:, None], gB)
    zB = sgnA * sl / se
    out["B"] = dict(slope=sl, se=se, z_signed=zB, dR2=r2)
    # SYSTEMATIC check: add F13 as covariate
    j13 = FNAMES.index("F13_assigned_frac")
    if j != j13:
        sl2, se2, _ = slope_test(rpB, np.column_stack([XB[:, j], XB[:, j13]]), gB, j=1)
        z13 = sgnA * sl2 / se2
    else:
        z13 = float("nan")
    out["B"]["z_with_F13"] = z13
    w = word_of(np.sign(sl) == sgnA, zB, r2)
    if cand == "F13_assigned_frac" or (np.isfinite(z13) and z13 < 3 and w != "NO-FEATURE"):
        w = "SYSTEMATIC"
    tag = " [RICHNESS]" if cand in ("F2_Nspec", "F3_logNall") else ""
    out["word"] = w + tag
    P(f"B: slope {sl:+.4f} dex per SD, SE {se:.4f} (max of HC3 and pixel jackknife), signed z {zB:+.2f}, "
      f"dR2 {r2:.4f}; with F13 covariate z {z13:+.2f}  ->  word {w}{tag}")
    # K1 null (real run only)
    if not INJECT:
        rng = np.random.default_rng(SEED); ff = wh = 0
        for _ in range(200):
            yp = rng.permutation(rpB)
            s_, e_, r2_ = slope_test(yp, XB[:, j][:, None], gB)
            wk = word_of(np.sign(s_) == sgnA, sgnA * s_ / e_, r2_)
            ff += wk == "FEATURE-FOUND"; wh += wk == "WEAK-HINT"
        out["K1"] = dict(feature_found=int(ff), weak_hint=int(wh), n=200, pass_=bool(ff == 0 and wh <= 10))
        P(f"K1 null: FEATURE-FOUND {ff}/200, WEAK-HINT {wh}/200 -> {'PASS' if out['K1']['pass_'] else 'FAIL'}")
    results[foot] = out

# ------------------------------------------------------------------ lane word
words = {f: results[f]["word"] for f in FOOTINGS}
cands = {f: results[f].get("candidate") for f in FOOTINGS}
if INJECT:
    k2 = all(cands[f] == "F4_quiescent_frac" and words[f].startswith("FEATURE-FOUND") for f in FOOTINGS)
    lane = "K2 PASS" if k2 else "K2 FAIL"
else:
    k1 = all(results[f].get("K1", {"pass_": True})["pass_"] for f in FOOTINGS)
    same = len(set(cands.values())) == 1
    lane = ("FEATURE-FOUND" if all(w.startswith("FEATURE-FOUND") for w in words.values()) and same
            else " / ".join(f"{words[f]}" for f in FOOTINGS))
    if not k1: lane = "NO VERDICT (K1 null fired)"
P(f"\nLANE: {lane}   (canonical {words['canonical']} on {cands['canonical']}; alt {words['alt']} on {cands['alt']})")
P(f"runtime {time.time()-t0:.0f} s")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
tag = "qw18_k2_injection" if INJECT else "qw18_results"
json.dump(dict(lane=lane, footings=results, sha256=SHA), open(os.path.join(HERE, tag + ".json"), "w"), indent=1,
          default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(LOG) + "\n")
