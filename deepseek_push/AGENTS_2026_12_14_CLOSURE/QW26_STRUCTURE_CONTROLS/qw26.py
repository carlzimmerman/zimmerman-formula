#!/usr/bin/env python3
"""QW26_STRUCTURE_CONTROLS (criteria 26b433bbfc); sample block copied verbatim from QW25_PHASE_SPACE.
Question: does the QW24 satellite-quiescence lead (s_q) survive the structural covariates the reduced QW21
Part A specification omits (group size, centre redshift; then central dominance, magnitude gap, mean colour)?
Implements FROZEN_CRITERIA.md literally.
  nice -n 17 python3 -I -B -W ignore qw26.py -> qw26_results.json/.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word."""
import json, os, sys, time, io, contextlib

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
QW19 = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW19_COMBINED_RESIDUAL", "qw19.py")
src = open(QW19).read(); src = src[:src.index("results = {}")]
S = {"__file__": os.path.abspath(QW19), "__name__": "qw19_defs"}
argv = sys.argv; sys.argv = [QW19]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, "qw19.py[defs]", "exec"), S)
sys.argv = argv
Q = S["NS"]; np = S["np"]; R = S["R"]
COL = Q["COL"]; spec = Q["spec"]; gapper = Q["gapper"]
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
t0 = time.time()
P(f"QW26_STRUCTURE_CONTROLS; sample from qw18 defs (via qw19): {len(R['sig'])} groups.")
C, G_SI, MSUN, KPC = Q["C_KMS"], Q["G_SI"], Q["MSUN"], Q["KPC"]
Rap = 500.0
si = np.where(spec)[0]
Us = Q["unitvec"](COL["RA"][si], COL["DEC"][si]); zs_ = COL["Z"][si]
ms = np.where(np.isfinite(COL["LOGMSTAR"][si]) & (COL["LOGMSTAR"][si] > 0), 10 ** np.clip(COL["LOGMSTAR"][si], 0, 15), 0.0)
wt = COL["WEIGHT"][si]; qu = COL["QUIESCENT"][si].astype(float); sat = COL["IS_SAT"][si].astype(bool)
gr_all = COL["G_R"][si].astype(float)
T = cKDTree(Us); Ug = Q["unitvec"](R["ra"], R["dec"])

rng = np.random.default_rng(21)
rows = []
for i in range(len(R["sig"])):
    DAk = R["DA"][i]; a = Rap / DAk
    idx = np.array(T.query_ball_point(Ug[i], 2 * np.sin(a / 2)), int)
    if len(idx) < 5: continue
    ang = 2 * np.arcsin(np.clip(np.linalg.norm(Us[idx] - Ug[i], axis=1) / 2, 0, 1))
    idx = idx[ang * DAk <= Rap]
    zc = R["zg"][i]
    for _ in range(3):
        w = np.abs(C * (zs_[idx] - zc) / (1 + zc)) < 1000
        if w.sum() == 0: break
        zc = np.median(zs_[idx][w])
    v = C * (zs_[idx] - zc) / (1 + zc); w = np.abs(v) < 1000
    idw, vw = idx[w], v[w]; N0 = len(vw)
    if N0 < 5: continue
    keep = np.ones(N0, bool)
    for _ in range(3):
        if keep.sum() < 2: break
        keep = np.abs(vw) <= 3 * gapper(vw[keep])
    if keep.sum() < 5: continue
    sg = gapper(vw[keep])
    if not (50 <= sg <= 1500): continue
    k = idw[keep]
    Map = np.sum(wt[k] * ms[k])
    if Map <= 0: continue
    ang_k = 2 * np.arcsin(np.clip(np.linalg.norm(Us[k] - Ug[i], axis=1) / 2, 0, 1)) * DAk
    rr = np.sqrt(np.mean(ang_k ** 2))
    f4 = np.sum(wt[k] * qu[k]) / np.sum(wt[k])
    # central: largest-LOGMSTAR IS_SAT==False tracer; fallback largest-LOGMSTAR tracer
    ns = np.where(~sat[k])[0]
    jc = ns[np.argmax(ms[k][ns])] if len(ns) else int(np.argmax(ms[k]))
    c_q = float(qu[k][jc])
    ss = np.where(sat[k])[0]
    has_sat = len(ss) > 0
    s_q = float(np.sum(wt[k][ss] * qu[k][ss]) / np.sum(wt[k][ss])) if has_sat else float("nan")
    # QW26 covariates (criteria: from the same survivors k)
    wm = wt[k] * ms[k]
    cd = float(np.max(wm) / np.sum(wm))
    mm = np.sort(ms[k]); m1, m2 = float(mm[-1]), float(mm[-2]) if len(mm) > 1 else 0.0
    gap = float(np.log10(m1 / m2)) if m2 > 0 else float("nan")
    gk = gr_all[k]
    gr = float(np.sum(wt[k] * gk) / np.sum(wt[k])) if np.all(np.isfinite(gk)) else float("nan")
    lgr = float(np.log10(rr))
    vals = []; skip = 0
    for _ in range(50):
        d = rng.normal(0, sg, 4 * N0 + 20); d = d[np.abs(d) < 1000]
        while len(d) < N0:
            e = rng.normal(0, sg, 4 * N0 + 20); d = np.concatenate([d, e[np.abs(e) < 1000]])
        d = d[:N0]; kp = np.ones(N0, bool)
        for _ in range(3):
            if kp.sum() < 2: break
            kp = np.abs(d) <= 3 * gapper(d[kp])
        if kp.sum() < 5: skip += 1; continue
        vals.append(np.log10(gapper(d[kp])))
    if skip > 10: continue
    rows.append(dict(i=i, sig_fw=sg, N=int(keep.sum()), Map=Map, rr=rr, f4=f4, c_q=c_q, s_q=s_q,
                     has_sat=bool(has_sat), bias=np.mean(vals) - np.log10(sg),
                     zc=float(zc), cd=cd, gap=gap, gr=gr, lgr=lgr))
A = {k: np.array([r[k] for r in rows]) for k in rows[0]}
P(f"kept {len(rows)} ({time.time()-t0:.0f} s); non-finite: s_q {int((~np.isfinite(A['s_q'])).sum())}, "
  f"gap {int((~np.isfinite(A['gap'])).sum())}, gr {int((~np.isfinite(A['gr'])).sum())}, "
  f"cd {int((~np.isfinite(A['cd'])).sum())}, zc {int((~np.isfinite(A['zc'])).sum())}, lgr {int((~np.isfinite(A['lgr'])).sum())}")
P("Spearman(s_q, covariate): " + ", ".join(
    f"{name} {spearmanr(A['s_q'], A[name], nan_policy='omit')[0]:+.3f}"
    for name in ("lgr", "zc", "cd", "gap", "gr", "f4")))


def zs(x): return (x - np.nanmean(x)) / np.nanstd(x)


def jk_all(y, X, groups):
    ug = np.unique(groups); th = []
    for g in ug:
        k = groups != g; b, _ = Q["ols"](y[k], X[k]); th.append(b)
    th = np.array(th); G = len(ug)
    return np.sqrt((G - 1) / G * np.sum((th - th.mean(axis=0)) ** 2, axis=0))


def fitall(y, X, g):
    b, _ = Q["ols"](y, X); se = jk_all(y, X, g); return b, se


res = {}
zo = {"lgr": zs(A["lgr"]), "zc": zs(A["zc"]), "cd": zs(A["cd"]), "gap": zs(A["gap"]),
      "gr": zs(A["gr"]), "sq": zs(A["s_q"]), "f4": zs(A["f4"])}
for foot, a0 in Q["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    pixA = Q["pix"][A["i"]]
    reg = G_SI * A["Map"] * MSUN / (A["rr"] * KPC) ** 2 < 0.5 * a0
    r = np.log10(A["sig_fw"]) - np.log10((4 / 81 * G_SI * A["Map"] * MSUN * a0) ** 0.25 / 1e3) - A["bias"]
    lM = np.log10(A["Map"]); CTL = [lM, lM ** 2, A["N"], np.log10(A["N"])]
    o = {}
    # K0 (QW21 F4 reproduction)
    m = reg & np.isfinite(A["f4"])
    XK = np.column_stack(CTL + [zo["f4"]])[m]
    bb, _ = Q["ols"](r[m], XK)
    se0 = jk_all(r[m], XK, pixA[m])[-1]
    o["K0"] = dict(s=float(bb[-1]), se=float(se0), z=float(bb[-1] / se0), n=int(m.sum()))
    o["K0"]["pass_"] = bool(abs(bb[-1] - 0.0655) <= 1e-3 and abs(se0 - 0.0023) <= 1e-3
                            and abs(bb[-1] / se0 - 28.42) <= 0.05 and m.sum() == 9854)
    P(f"  K0 F4 {bb[-1]:+.4f} / {se0:.4f} / z {bb[-1]/se0:+.2f} / n {int(m.sum())} -> {'PASS' if o['K0']['pass_'] else 'FAIL'}")
    # Model S
    mS = reg & np.isfinite(A["s_q"]) & np.isfinite(A["lgr"]) & np.isfinite(A["zc"])
    XS = np.column_stack(CTL + [zo["lgr"], zo["lgr"] ** 2, zo["zc"], zo["sq"]])
    bS, seS = fitall(r[mS], XS[mS], pixA[mS])
    namesS = ["lM", "lM2", "N", "logN", "lgR", "lgR2", "zc", "sq"]
    P(f"  Model S n {int(mS.sum())}: s_S {bS[-1]:+.4f} / {seS[-1]:.4f} / z {bS[-1]/seS[-1]:+.2f}")
    P("    S coefs: " + ", ".join(f"{n} {bS[j+1]:+.4f} (z {bS[j+1]/seS[j+1]:+.1f})" for j, n in enumerate(namesS)))
    o["S"] = dict(s=float(bS[-1]), se=float(seS[-1]), z=float(bS[-1] / seS[-1]), n=int(mS.sum()),
                  coefs={n: float(bS[j + 1]) for j, n in enumerate(namesS)},
                  zs={n: float(bS[j + 1] / seS[j + 1]) for j, n in enumerate(namesS)})
    # Model A
    mA = mS & np.isfinite(A["cd"]) & np.isfinite(A["gap"]) & np.isfinite(A["gr"])
    XA = np.column_stack(CTL + [zo["lgr"], zo["lgr"] ** 2, zo["zc"], zo["cd"], zo["gap"], zo["gr"], zo["sq"]])
    bA, seA = fitall(r[mA], XA[mA], pixA[mA])
    namesA = ["lM", "lM2", "N", "logN", "lgR", "lgR2", "zc", "cd", "gap", "gr", "sq"]
    P(f"  Model A n {int(mA.sum())}: s_A {bA[-1]:+.4f} / {seA[-1]:.4f} / z {bA[-1]/seA[-1]:+.2f}")
    P("    A coefs: " + ", ".join(f"{n} {bA[j+1]:+.4f} (z {bA[j+1]/seA[j+1]:+.1f})" for j, n in enumerate(namesA)))
    o["A"] = dict(s=float(bA[-1]), se=float(seA[-1]), z=float(bA[-1] / seA[-1]), n=int(mA.sum()),
                  coefs={n: float(bA[j + 1]) for j, n in enumerate(namesA)},
                  zs={n: float(bA[j + 1] / seA[j + 1]) for j, n in enumerate(namesA)})
    # one at a time (printed)
    for nm in ("lgr", "zc", "cd", "gap", "gr"):
        mo = reg & np.isfinite(A["s_q"]) & np.isfinite(A[nm])
        X1 = np.column_stack(CTL + [zo["sq"], zo[nm]])
        b1, se1 = fitall(r[mo], X1[mo], pixA[mo])
        P(f"    printed: s_q + {nm}: s_q {b1[-2]:+.4f} z {b1[-2]/se1[-2]:+.2f}; {nm} z {b1[-1]/se1[-1]:+.2f}")
        o.setdefault("one", {})[nm] = dict(sq_s=float(b1[-2]), sq_z=float(b1[-2] / se1[-2]),
                                           cov_z=float(b1[-1] / se1[-1]), n=int(mo.sum()))
    # F4 version of Models S and A (printed only)
    m4S = reg & np.isfinite(A["f4"]) & np.isfinite(A["lgr"]) & np.isfinite(A["zc"])
    X4S = np.column_stack(CTL + [zo["lgr"], zo["lgr"] ** 2, zo["zc"], zo["f4"]])
    b4, se4 = fitall(r[m4S], X4S[m4S], pixA[m4S])
    m4A = m4S & np.isfinite(A["cd"]) & np.isfinite(A["gap"]) & np.isfinite(A["gr"])
    X4A = np.column_stack(CTL + [zo["lgr"], zo["lgr"] ** 2, zo["zc"], zo["cd"], zo["gap"], zo["gr"], zo["f4"]])
    b4A, se4A = fitall(r[m4A], X4A[m4A], pixA[m4A])
    P(f"    printed: F4 in Model S {b4[-1]:+.4f} z {b4[-1]/se4[-1]:+.2f} n {int(m4S.sum())}; "
      f"F4 in Model A {b4A[-1]:+.4f} z {b4A[-1]/se4A[-1]:+.2f} n {int(m4A.sum())}")
    o["F4"] = dict(S_s=float(b4[-1]), S_z=float(b4[-1] / se4[-1]), A_s=float(b4A[-1]), A_z=float(b4A[-1] / se4A[-1]))
    # dose-response (printed, canonical only)
    if foot == "canonical":
        okq = mS.copy()
        qs = A["s_q"][okq]; rr_ = r[okq]
        qq = np.quantile(qs, np.linspace(0, 1, 11)); dec = []
        for j in range(10):
            lo, hi = qq[j], qq[j + 1] + (1e-12 if j == 9 else 0)
            sel = (qs >= lo) & (qs <= hi)
            dec.append(round(float(np.mean(rr_[sel])), 4))
        P("    printed dose-response (deciles of s_q, mean r): " + " ".join(f"{d:+.4f}" for d in dec))
        o["dose"] = dec
    # K1 (canonical only) and T1
    if foot == "canonical":
        rk = np.random.default_rng(26); n5 = n3 = 0; zq = zo["sq"]
        base_X = XA.copy()
        for _ in range(200):
            zp = zq.copy(); zp[mA] = rk.permutation(zq[mA])
            Xp = base_X.copy(); Xp[:, -1] = zp
            bp, _ = Q["ols"](r[mA], Xp[mA]); sep_ = Q["jk_se"](r[mA], Xp[mA], pixA[mA], Xp.shape[1])
            t = bp[-1] / sep_; n5 += t >= 5; n3 += t >= 3
        o["K1"] = dict(z_ge5=int(n5), z_ge3=int(n3), pass_=bool(n5 == 0 and n3 <= 10))
        P(f"  K1 permutation of s_q in Model A: z>=5 {n5}/200, z>=3 {n3}/200 -> {'PASS' if o['K1']['pass_'] else 'FAIL'}")
        # T1 twin: w_R = unit-SD residual of z(lgR) after OLS on [1, CTL, z(s_q)] on the Model S rows
        yv = zo["lgr"][mS]
        Xfull = np.column_stack([np.ones(len(yv)), CTL[0][mS], CTL[1][mS], CTL[2][mS], CTL[3][mS], zo["sq"][mS]])
        res_w = yv - Xfull @ np.linalg.lstsq(Xfull, yv, rcond=None)[0]
        w_R = res_w / np.std(res_w)
        rt = r.copy(); rt[mS] = r[mS] - bS[-1] * zo["sq"][mS] + 0.0730 * w_R
        Xt = XS.copy()
        Xt[mS, 4] = w_R
        bt, _ = Q["ols"](rt[mS], Xt[mS]); st = jk_all(rt[mS], Xt[mS], pixA[mS])
        tz, gz = bt[-1] / st[-1], bt[5] / st[5]
        o["T1"] = dict(sq_z=float(tz), lgr_z=float(gz), pass_=bool(abs(tz) < 2 and gz >= 5))
        P(f"  T1 twin (signal in orthogonalised lgR): s_q z {tz:+.2f}, lgR z {gz:+.2f} -> {'BITES' if o['T1']['pass_'] else 'FAILS'}")
    res[foot] = o
ctl = res["canonical"]
void = not (ctl["K0"]["pass_"] and ctl.get("K1", {"pass_": True})["pass_"] and ctl["T1"]["pass_"])
for foot in Q["FOOTINGS"]:
    o = res[foot]; zS = o["S"]["z"]; zA = o["A"]["z"]
    if void: w = "VOID"
    elif zS >= 5 and zA >= 5 and o["S"]["s"] > 0 and o["A"]["s"] > 0: w = "SURVIVES-STRUCTURE"
    elif zS < 2: w = "ABSORBED-BY-STRUCTURE"
    elif zA < 2: w = "ABSORBED-BY-ALL"
    else: w = "PARTIAL"
    res[f"word_{foot}"] = w; P(f"WORD ({foot}): {w}")
json.dump(res, open(os.path.join(HERE, "qw26_results.json"), "w"), indent=1)
open(os.path.join(HERE, "qw26_results.out"), "w").write("\n".join(LOG) + "\n")
P(f"\nruntime {time.time()-t0:.0f} s")
P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; information only; adopts nothing; changes no gate word.")
