#!/usr/bin/env python3
"""QW29_FORM_HALVES (criteria 259cc46ea3); sample block copied verbatim from QW26_STRUCTURE_CONTROLS.
Question: does the one-parameter second-argument form sigma_law^4 = (4/81) G M_ap a0 x 10^(4 beta z(s_q)),
fitted on half A (HEALPix parity), validate on the untouched half B? Implements FROZEN_CRITERIA.md.
  nice -n 17 python3 -I -B -W ignore qw29.py -> qw29_results.json/.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word."""
import json, os, sys, time, io, contextlib

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
QW19 = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW19_COMBINED_RESIDUAL", "qw19.py")
src = open(QW19).read(); src = src[:src.index("results = {")]
S = {"__file__": os.path.abspath(QW19), "__name__": "qw19_defs"}
argv = sys.argv; sys.argv = [QW19]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, "qw19.py[defs]", "exec"), S)
sys.argv = argv
Q = S["NS"]; np = S["np"]; R = S["R"]
COL = Q["COL"]; spec = Q["spec"]; gapper = Q["gapper"]
from scipy.spatial import cKDTree
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
t0 = time.time()
P(f"QW29_FORM_HALVES; sample from qw18 defs (via qw19): {len(R['sig'])} groups.")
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
    ns = np.where(~sat[k])[0]
    jc = ns[np.argmax(ms[k][ns])] if len(ns) else int(np.argmax(ms[k]))
    c_q = float(qu[k][jc])
    ss = np.where(sat[k])[0]
    has_sat = len(ss) > 0
    s_q = float(np.sum(wt[k][ss] * qu[k][ss]) / np.sum(wt[k][ss])) if has_sat else float("nan")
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
A["F10"] = np.asarray(R["F10"], float)[A["i"]]
A["F11"] = np.asarray(R["F11"], float)[A["i"]]
P(f"kept {len(rows)} ({time.time()-t0:.0f} s)")
half = np.where(Q["pix"][A["i"]] % 2 == 0, "A", "B")
P(f"halves (pixel parity): A {int((half=='A').sum())}, B {int((half=='B').sum())}")


def jk_all(y, X, groups):
    ug = np.unique(groups); th = []
    for g in ug:
        k = groups != g; b, _ = Q["ols"](y[k], X[k]); th.append(b)
    th = np.array(th); G = len(ug)
    return np.sqrt((G - 1) / G * np.sum((th - th.mean(axis=0)) ** 2, axis=0))


def fit(y, X, g):
    b, _ = Q["ols"](y, X); se = jk_all(y, X, g); return b, se


NAMES = ["lM", "lM2", "N", "logN", "lgR", "lgR2", "zc", "cd", "gap", "gr", "sq", "F10", "F11"]
NAMES4 = ["lM", "lM2", "N", "logN", "lgR", "lgR2", "zc", "cd", "gap", "gr", "f4", "F10", "F11"]

res = {}
for foot, a0 in Q["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    pixA = Q["pix"][A["i"]]
    reg = G_SI * A["Map"] * MSUN / (A["rr"] * KPC) ** 2 < 0.5 * a0
    r = np.log10(A["sig_fw"]) - np.log10((4 / 81 * G_SI * A["Map"] * MSUN * a0) ** 0.25 / 1e3) - A["bias"]
    lM = np.log10(A["Map"]); CTL = [lM, lM ** 2, A["N"], np.log10(A["N"])]
    o = {}
    mS = reg & np.isfinite(A["s_q"]) & np.isfinite(A["lgr"]) & np.isfinite(A["zc"])
    mA = mS & np.isfinite(A["cd"]) & np.isfinite(A["gap"]) & np.isfinite(A["gr"])
    mE = mA & np.isfinite(A["F10"]) & np.isfinite(A["F11"])
    mEA = mE & (half == "A"); mEB = mE & (half == "B")
    # ---- K0: full-sample QW27 Model E reprint (sample-wide z, as QW27)
    zo = {"lgr": (A["lgr"] - np.nanmean(A["lgr"])) / np.nanstd(A["lgr"]),
          "zc": (A["zc"] - np.nanmean(A["zc"])) / np.nanstd(A["zc"]),
          "cd": (A["cd"] - np.nanmean(A["cd"])) / np.nanstd(A["cd"]),
          "gap": (A["gap"] - np.nanmean(A["gap"])) / np.nanstd(A["gap"]),
          "gr": (A["gr"] - np.nanmean(A["gr"])) / np.nanstd(A["gr"]),
          "sq": (A["s_q"] - np.nanmean(A["s_q"])) / np.nanstd(A["s_q"]),
          "f10": (A["F10"] - np.nanmean(A["F10"])) / np.nanstd(A["F10"]),
          "f11": (A["F11"] - np.nanmean(A["F11"])) / np.nanstd(A["F11"])}
    XE = np.column_stack(CTL + [zo["lgr"], zo["lgr"] ** 2, zo["zc"], zo["cd"], zo["gap"], zo["gr"],
                                zo["sq"], zo["f10"], zo["f11"]])
    bE, seE = fit(r[mE], XE[mE], pixA[mE])
    sE, se_sE, zE = bE[11], seE[11], bE[11] / seE[11]
    o["K0"] = dict(s=float(sE), se=float(se_sE), z=float(zE), n=int(mE.sum()))
    o["K0"]["pass_"] = bool(abs(sE - 0.0543) <= 2e-3 and abs(se_sE - 0.0037) <= 1e-3
                            and abs(zE - 14.63) <= 0.05 and mE.sum() == 9854)
    P(f"  K0 full-sample Model E: s_E {sE:+.4f} / {se_sE:.4f} / z {zE:+.2f} / n {int(mE.sum())} -> {'PASS' if o['K0']['pass_'] else 'FAIL'}")
    # ---- A-standardised z (mean/SD over the half-A Model E rows only)
    def zsA(x):
        mu = x[mEA].mean(); sd = x[mEA].std(); return (x - mu) / sd
    zA = {"lgr": zsA(A["lgr"]), "zc": zsA(A["zc"]), "cd": zsA(A["cd"]), "gap": zsA(A["gap"]),
          "gr": zsA(A["gr"]), "sq": zsA(A["s_q"]), "f4": zsA(A["f4"]), "f10": zsA(A["F10"]), "f11": zsA(A["F11"])}
    XA_d = np.column_stack(CTL + [zA["lgr"], zA["lgr"] ** 2, zA["zc"], zA["cd"], zA["gap"], zA["gr"],
                                  zA["sq"], zA["f10"], zA["f11"]])
    bA, seA = fit(r[mEA], XA_d[mEA], pixA[mEA])
    bB, seB = fit(r[mEB], XA_d[mEB], pixA[mEB])
    beta_A, se_bA, z_bA = bA[11], seA[11], bA[11] / seA[11]
    beta_B, se_bB, z_bB = bB[11], seB[11], bB[11] / seB[11]
    z_diff = (beta_A - beta_B) / np.sqrt(se_bA ** 2 + se_bB ** 2)
    P(f"  half A n {int(mEA.sum())}: beta_A {beta_A:+.4f} / SE {se_bA:.4f} / z {z_bA:+.2f}")
    P(f"  half B n {int(mEB.sum())}: beta_B {beta_B:+.4f} / SE {se_bB:.4f} / z {z_bB:+.2f}")
    P(f"  difference z_diff: {z_diff:+.2f}")
    P("    A coefs: " + ", ".join(f"{nm} {bA[j+1]:+.4f} (z {bA[j+1]/seA[j+1]:+.1f})" for j, nm in enumerate(NAMES)))
    P("    B coefs: " + ", ".join(f"{nm} {bB[j+1]:+.4f} (z {bB[j+1]/seB[j+1]:+.1f})" for j, nm in enumerate(NAMES)))
    # held-out check: prediction of E_A on B rows
    XfullB = np.column_stack([np.ones(int(mEB.sum())), XA_d[mEB]])
    pB = XfullB @ bA
    eB = r[mEB] - pB
    bh, _ = Q["ols"](eB, zA["sq"][mEB][:, None]); seh = jk_all(eB, zA["sq"][mEB][:, None], pixA[mEB])
    s_hold, z_hold = bh[1], bh[1] / seh[1]
    R2_A = 1 - np.var(eB) / np.var(r[mEB])
    pBfit = XfullB @ bB
    R2_Bfit = 1 - np.var(r[mEB] - pBfit) / np.var(r[mEB])
    P(f"  held-out: e_B slope on z(s_q) {s_hold:+.4f} (z {z_hold:+.2f}); R2_B(E_A) {R2_A:.4f}; R2_B(E_B refit) {R2_Bfit:.4f}; form B 0")
    o.update(beta_A=float(beta_A), se_A=float(se_bA), z_A=float(z_bA), beta_B=float(beta_B), se_B=float(se_bB),
             z_B=float(z_bB), z_diff=float(z_diff), s_hold=float(s_hold), z_hold=float(z_hold),
             R2_A=float(R2_A), R2_B=float(R2_Bfit), nA=int(mEA.sum()), nB=int(mEB.sum()),
             coefA={nm: float(bA[j + 1]) for j, nm in enumerate(NAMES)},
             coefB={nm: float(bB[j + 1]) for j, nm in enumerate(NAMES)})
    # F4 version (printed)
    X4 = np.column_stack(CTL + [zA["lgr"], zA["lgr"] ** 2, zA["zc"], zA["cd"], zA["gap"], zA["gr"],
                                zA["f4"], zA["f10"], zA["f11"]])
    b4A, se4A = fit(r[mEA], X4[mEA], pixA[mEA]); b4B, se4B = fit(r[mEB], X4[mEB], pixA[mEB])
    zd4 = (b4A[11] - b4B[11]) / np.sqrt(se4A[11] ** 2 + se4B[11] ** 2)
    P(f"  F4 version: half A {b4A[11]:+.4f} (z {b4A[11]/se4A[11]:+.2f}); half B {b4B[11]:+.4f} (z {b4B[11]/se4B[11]:+.2f}); diff {zd4:+.2f}")
    o["F4"] = dict(A=float(b4A[11]), zA=float(b4A[11] / se4A[11]), B=float(b4B[11]), zB=float(b4B[11] / se4B[11]), diff=float(zd4))
    # K1 and T1 (canonical only)
    if foot == "canonical":
        rk = np.random.default_rng(29); n5 = n3 = 0
        Xp0 = np.column_stack(CTL + [zA["lgr"], zA["lgr"] ** 2, zA["zc"], zA["cd"], zA["gap"], zA["gr"],
                                     zA["f10"], zA["f11"], zA["sq"]])      # sq last
        zq = zA["sq"]
        for _ in range(200):
            zp = zq.copy(); zp[mEA] = rk.permutation(zq[mEA])
            Xp = Xp0.copy(); Xp[:, -1] = zp
            bp, _ = Q["ols"](r[mEA], Xp[mEA]); sep_ = Q["jk_se"](r[mEA], Xp[mEA], pixA[mEA], Xp.shape[1])
            t = bp[-1] / sep_; n5 += t >= 5; n3 += t >= 3
        o["K1"] = dict(z_ge5=int(n5), z_ge3=int(n3), pass_=bool(n5 == 0 and n3 <= 10))
        P(f"  K1 permutation of s_q in Model E_A: z>=5 {n5}/200, z>=3 {n3}/200 -> {'PASS' if o['K1']['pass_'] else 'FAIL'}")
        # T1 twin on half A (signal in orthogonalised z(lgR))
        yv = zA["lgr"][mEA]
        Xf = np.column_stack([np.ones(int(mEA.sum()))] + [c[mEA] for c in CTL] + [zA["sq"][mEA]])
        res_w = yv - Xf @ np.linalg.lstsq(Xf, yv, rcond=None)[0]
        w = res_w / np.std(res_w)
        rt = r.copy(); rt[mEA] = r[mEA] - beta_A * zA["sq"][mEA] + 0.0730 * w
        Xt = XA_d.copy(); Xt[mEA, 4] = w                                   # lgR column (4) replaced by w
        bt, _ = Q["ols"](rt[mEA], Xt[mEA]); st = jk_all(rt[mEA], Xt[mEA], pixA[mEA])
        tz, gz = bt[11] / st[11], bt[5] / st[5]
        o["T1"] = dict(sq_z=float(tz), w_z=float(gz), pass_=bool(abs(tz) < 2 and gz >= 5))
        P(f"  T1 twin (signal in orthogonalised z(lgR)) on half A: s_q z {tz:+.2f}, w z {gz:+.2f} -> {'BITES' if o['T1']['pass_'] else 'FAILS'}")
    res[foot] = o

ctl = res["canonical"]
void = not (ctl["K0"]["pass_"] and ctl.get("K1", {"pass_": True})["pass_"] and ctl["T1"]["pass_"])
for foot in Q["FOOTINGS"]:
    o = res[foot]
    if void: w = "VOID"
    elif (o["z_A"] >= 5 and o["z_B"] >= 5 and o["beta_A"] > 0 and o["beta_B"] > 0
          and abs(o["z_diff"]) < 2 and abs(o["z_hold"]) < 2): w = "FORM-REPLICATES"
    elif abs(o["z_diff"]) >= 2 or abs(o["z_hold"]) >= 2: w = "FORM-SHIFTS"
    else: w = "FORM-LANDING"
    res[f"word_{foot}"] = w; P(f"WORD ({foot}): {w}")
json.dump(res, open(os.path.join(HERE, "qw29_results.json"), "w"), indent=1)
open(os.path.join(HERE, "qw29_results.out"), "w").write("\n".join(LOG) + "\n")
P(f"\nruntime {time.time()-t0:.0f} s")
P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; information only; adopts nothing; changes no gate word.")
