#!/usr/bin/env python3
"""QW28_VELOCITY_BIAS (criteria bf18041dc2); sample block copied verbatim from QW26_STRUCTURE_CONTROLS.
Question: is the QW24 satellite-quiescence lead carried by the quiescent satellites being kinematically
hotter than the star-forming ones inside the same group (a tracer velocity bias)? Implements
FROZEN_CRITERIA.md literally.
  nice -n 17 python3 -I -B -W ignore qw28.py -> qw28_results.json/.out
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
from scipy.stats import spearmanr
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
t0 = time.time()
P(f"QW28_VELOCITY_BIAS; sample from qw18 defs (via qw19): {len(R['sig'])} groups.")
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
    # QW28: velocity split of the same survivors k, same clipped velocities
    vv = vw[keep]; qm = qu[k] > 0.5
    n_q = int(qm.sum()); n_sf = int((~qm).sum())
    D = float("nan")
    if n_q >= 3 and n_sf >= 3:
        rq = float(np.sqrt(np.mean(vv[qm] ** 2))); rs = float(np.sqrt(np.mean(vv[~qm] ** 2)))
        if rq > 0 and rs > 0: D = float(np.log10(rq / rs))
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
                     zc=float(zc), cd=cd, gap=gap, gr=gr, lgr=lgr, n_q=n_q, n_sf=n_sf, D=D))
A = {k: np.array([r[k] for r in rows]) for k in rows[0]}
A["F10"] = np.asarray(R["F10"], float)[A["i"]]
A["F11"] = np.asarray(R["F11"], float)[A["i"]]
P(f"kept {len(rows)} ({time.time()-t0:.0f} s); non-finite: s_q {int((~np.isfinite(A['s_q'])).sum())}, "
  f"gap {int((~np.isfinite(A['gap'])).sum())}, gr {int((~np.isfinite(A['gr'])).sum())}, "
  f"cd {int((~np.isfinite(A['cd'])).sum())}, zc {int((~np.isfinite(A['zc'])).sum())}, lgr {int((~np.isfinite(A['lgr'])).sum())}, "
  f"D {int((~np.isfinite(A['D'])).sum())}")
mD = np.isfinite(A["D"])
P(f"both groups (n_q>=3 and n_sf>=3): {int(mD.sum())} of {len(A['D'])} ({100*mD.mean():.1f}%); "
  f"D mean {np.nanmean(A['D']):+.4f}, median {np.nanmedian(A['D']):+.4f}; percentiles 5/25/50/75/95: "
  + " ".join(f"{np.nanpercentile(A['D'], p):+.4f}" for p in (5, 25, 50, 75, 95)))
P(f"Spearman(s_q, D) {spearmanr(A['s_q'][mD], A['D'][mD])[0]:+.4f} (n {int(mD.sum())})")


def zs(x): return (x - np.nanmean(x)) / np.nanstd(x)


def jk_all(y, X, groups):
    ug = np.unique(groups); th = []
    for g in ug:
        k = groups != g; b, _ = Q["ols"](y[k], X[k]); th.append(b)
    th = np.array(th); G = len(ug)
    return np.sqrt((G - 1) / G * np.sum((th - th.mean(axis=0)) ** 2, axis=0))


def fitall(y, X, g):
    b, _ = Q["ols"](y, X); se = jk_all(y, X, g); return b, se


def coefs(b, se, names):
    return {nm: (float(b[j + 1]), float(se[j + 1]), float(b[j + 1] / se[j + 1])) for j, nm in enumerate(names)}


# ---------------------------------------------------------------- G-A (footing-free)
pixA_all = Q["pix"][A["i"]]
pixD = pixA_all[mD]; dD = A["D"][mD]
meanD = float(dD.mean())
ug = np.unique(pixD); th = []
for g in ug:
    k = pixD != g
    th.append(dD[k].mean())
th = np.array(th); G = len(ug)
seD = float(np.sqrt((G - 1) / G * np.sum((th - th.mean()) ** 2)))
zA = meanD / seD
if meanD > 0 and zA >= 5: wA = "QUIESCENT-HOTTER"
elif meanD < 0 and zA <= -5: wA = "QUIESCENT-COLDER"
elif abs(zA) < 2: wA = "NO-WITHIN-GROUP-DIFFERENCE"
else: wA = "PARTIAL"
P(f"\nG-A: mean D {meanD:+.4f}, jackknife SE {seD:.4f}, z {zA:+.2f}, pixels {G} -> {wA}")

res = {"GA": dict(mean=meanD, se=seD, z=zA, n=int(mD.sum()), word=wA)}
zo = {"lgr": zs(A["lgr"]), "zc": zs(A["zc"]), "cd": zs(A["cd"]), "gap": zs(A["gap"]),
      "gr": zs(A["gr"]), "sq": zs(A["s_q"]), "f4": zs(A["f4"]),
      "f10": zs(A["F10"]), "f11": zs(A["F11"]), "d": zs(A["D"])}
for foot, a0 in Q["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    pixA = pixA_all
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
    # Model E on the same full rows (QW27 reprint) and on the "both" rows (like-for-like baseline)
    mS = reg & np.isfinite(A["s_q"]) & np.isfinite(A["lgr"]) & np.isfinite(A["zc"])
    mA = mS & np.isfinite(A["cd"]) & np.isfinite(A["gap"]) & np.isfinite(A["gr"])
    mE = mA & np.isfinite(A["F10"]) & np.isfinite(A["F11"])
    namesE = ["lM", "lM2", "N", "logN", "lgR", "lgR2", "zc", "cd", "gap", "gr", "sq", "F10", "F11"]
    XE = np.column_stack(CTL + [zo["lgr"], zo["lgr"] ** 2, zo["zc"], zo["cd"], zo["gap"], zo["gr"],
                                zo["sq"], zo["f10"], zo["f11"]])
    bE, seE = fitall(r[mE], XE[mE], pixA[mE])
    cE = coefs(bE, seE, namesE)
    P(f"  reprint Model E n {int(mE.sum())}: s_E {cE['sq'][0]:+.4f} / {cE['sq'][1]:.4f} / z {cE['sq'][2]:+.2f}")
    mB = mE & np.isfinite(A["D"])
    bE0, seE0 = fitall(r[mB], XE[mB], pixA[mB])
    cE0 = coefs(bE0, seE0, namesE)
    P(f"  Model E on the both rows n {int(mB.sum())}: s_q {cE0['sq'][0]:+.4f} z {cE0['sq'][2]:+.2f}  (like-for-like baseline)")
    # Model B = Model E + z(D) on the both rows
    namesB = namesE + ["D"]
    XB = np.column_stack(CTL + [zo["lgr"], zo["lgr"] ** 2, zo["zc"], zo["cd"], zo["gap"], zo["gr"],
                                zo["sq"], zo["f10"], zo["f11"], zo["d"]])
    bB, seB = fitall(r[mB], XB[mB], pixA[mB])
    cB = coefs(bB, seB, namesB)
    sB, se_sB, zB = cB["sq"]
    P(f"  Model B n {int(mB.sum())}: s_q {sB:+.4f} / {se_sB:.4f} / z {zB:+.2f}; z(D) {cB['D'][0]:+.4f} z {cB['D'][2]:+.2f}")
    P("    B coefs: " + ", ".join(f"{n} {cB[n][0]:+.4f} (z {cB[n][2]:+.1f})" for n in namesB))
    o["E_full"] = dict(s=cE["sq"][0], se=cE["sq"][1], z=cE["sq"][2], n=int(mE.sum()))
    o["E_both"] = dict(s=cE0["sq"][0], se=cE0["sq"][1], z=cE0["sq"][2], n=int(mB.sum()))
    o["B"] = dict(s=float(sB), se=float(se_sB), z=float(zB), d=float(cB["D"][0]), d_z=float(cB["D"][2]),
                  n=int(mB.sum()), coefs={n: cB[n][0] for n in namesB}, zs={n: cB[n][2] for n in namesB})
    if zB < 2: wB = "ABSORBED-BY-BIAS"
    elif zB >= 5 and sB > 0: wB = "SURVIVES-BIAS"
    else: wB = "PARTIAL"
    o["wordGB"] = wB
    P(f"  G-B word: {wB}")
    # F4 version of G-B (printed)
    names4 = namesE[:-3] + ["f4", "F10", "F11", "D"]
    X4 = np.column_stack(CTL + [zo["lgr"], zo["lgr"] ** 2, zo["zc"], zo["cd"], zo["gap"], zo["gr"],
                                zo["f4"], zo["f10"], zo["f11"], zo["d"]])
    m4 = mB & np.isfinite(A["f4"])
    b4, se4 = fitall(r[m4], X4[m4], pixA[m4])
    c4 = coefs(b4, se4, names4)
    P(f"    printed: F4 in Model B {c4['f4'][0]:+.4f} z {c4['f4'][2]:+.2f} n {int(m4.sum())}; z(D) {c4['D'][0]:+.4f} z {c4['D'][2]:+.2f}")
    o["F4"] = dict(s=c4["f4"][0], z=c4["f4"][2], n=int(m4.sum()))
    # K1 and T1 (canonical only)
    if foot == "canonical":
        rk = np.random.default_rng(28); n5 = n3 = 0
        Xp0 = np.column_stack(CTL + [zo["lgr"], zo["lgr"] ** 2, zo["zc"], zo["cd"], zo["gap"], zo["gr"],
                                     zo["f10"], zo["f11"], zo["d"], zo["sq"]])      # sq last
        zq = zo["sq"]
        for _ in range(200):
            zp = zq.copy(); zp[mB] = rk.permutation(zq[mB])
            Xp = Xp0.copy(); Xp[:, -1] = zp
            bp, _ = Q["ols"](r[mB], Xp[mB]); sep_ = Q["jk_se"](r[mB], Xp[mB], pixA[mB], Xp.shape[1])
            t = bp[-1] / sep_; n5 += t >= 5; n3 += t >= 3
        o["K1"] = dict(z_ge5=int(n5), z_ge3=int(n3), pass_=bool(n5 == 0 and n3 <= 10))
        P(f"  K1 permutation of s_q in Model B: z>=5 {n5}/200, z>=3 {n3}/200 -> {'PASS' if o['K1']['pass_'] else 'FAIL'}")
        # T1 twin: w = unit-SD residual of z(D) after OLS on [1, CTL, lgR, lgR^2, zc, cd, gap, gr, s_q]
        yv = zo["d"][mB]
        Xf = np.column_stack([np.ones(int(mB.sum()))] + [c[mB] for c in CTL] +
                             [zo["lgr"][mB], zo["lgr"][mB] ** 2, zo["zc"][mB], zo["cd"][mB],
                              zo["gap"][mB], zo["gr"][mB], zo["sq"][mB]])
        res_w = yv - Xf @ np.linalg.lstsq(Xf, yv, rcond=None)[0]
        w = res_w / np.std(res_w)
        rt = r.copy(); rt[mB] = r[mB] - sB * zo["sq"][mB] + 0.0543 * w
        Xt = XB.copy(); Xt[mB, 13] = w                                     # D column (13) replaced by w
        bt, _ = Q["ols"](rt[mB], Xt[mB]); st = jk_all(rt[mB], Xt[mB], pixA[mB])
        tz, gz = bt[11] / st[11], bt[14] / st[14]                          # sq col 10 -> b[11]; w col 13 -> b[14]
        o["T1"] = dict(sq_z=float(tz), w_z=float(gz), pass_=bool(abs(tz) < 2 and gz >= 5))
        P(f"  T1 twin (signal in orthogonalised z(D)): s_q z {tz:+.2f}, w z {gz:+.2f} -> {'BITES' if o['T1']['pass_'] else 'FAILS'}")
    res[foot] = o

ctl = res["canonical"]
void = not (ctl["K0"]["pass_"] and ctl.get("K1", {"pass_": True})["pass_"] and ctl["T1"]["pass_"])
for foot in Q["FOOTINGS"]:
    o = res[foot]; wB = o["wordGB"]
    if void: w = "VOID"
    elif wA == "QUIESCENT-HOTTER" and wB == "ABSORBED-BY-BIAS": w = "TRACER-BIAS-EXPLAINS"
    elif wA == "QUIESCENT-COLDER" and wB == "SURVIVES-BIAS": w = "BIAS-WRONG-SIGN"
    else: w = "NO-VERDICT"
    res[f"word_{foot}"] = w; P(f"WORD ({foot}): {w}")
json.dump(res, open(os.path.join(HERE, "qw28_results.json"), "w"), indent=1)
open(os.path.join(HERE, "qw28_results.out"), "w").write("\n".join(LOG) + "\n")
P(f"\nruntime {time.time()-t0:.0f} s")
P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; information only; adopts nothing; changes no gate word.")
