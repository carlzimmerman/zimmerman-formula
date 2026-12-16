#!/usr/bin/env python3
"""QW31_FORMSHAPE (criteria 13b879e891); sample block copied verbatim from QW26/QW29.
Question: is the s_q dependence of the form-B residual linear in z(s_q) (QW29's one-parameter form),
or does a nonlinear transform of s_q predict the untouched half better? Implements FROZEN_CRITERIA.md.
  nice -n 17 python3 -I -B -W ignore qw31.py -> qw31_results.json/.out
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
P(f"QW31_FORMSHAPE; sample from qw18 defs (via qw19): {len(R['sig'])} groups.")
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


def jk_all(y, X, groups):
    ug = np.unique(groups); th = []
    for g in ug:
        k = groups != g; b, _ = Q["ols"](y[k], X[k]); th.append(b)
    th = np.array(th); G = len(ug)
    return np.sqrt((G - 1) / G * np.sum((th - th.mean(axis=0)) ** 2, axis=0))


def R2(y, p):
    return float(1 - np.var(y - p) / np.var(y))


res = {}
for foot, a0 in Q["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    pixA = Q["pix"][A["i"]]
    reg = G_SI * A["Map"] * MSUN / (A["rr"] * KPC) ** 2 < 0.5 * a0
    r = np.log10(A["sig_fw"]) - np.log10((4 / 81 * G_SI * A["Map"] * MSUN * a0) ** 0.25 / 1e3) - A["bias"]
    lM = np.log10(A["Map"]); CTL = [lM, lM ** 2, A["N"], np.log10(A["N"])]
    mS = reg & np.isfinite(A["s_q"]) & np.isfinite(A["lgr"]) & np.isfinite(A["zc"])
    mA = mS & np.isfinite(A["cd"]) & np.isfinite(A["gap"]) & np.isfinite(A["gr"])
    mE = mA & np.isfinite(A["F10"]) & np.isfinite(A["F11"])
    mEA = mE & (half == "A"); mEB = mE & (half == "B")

    def zA(x):
        mu = x[mEA].mean(); sd = x[mEA].std(); return (x - mu) / sd
    zlgr, zzc, zcd, zgap, zgr = zA(A["lgr"]), zA(A["zc"]), zA(A["cd"]), zA(A["gap"]), zA(A["gr"])
    zf10, zf11 = zA(A["F10"]), zA(A["F11"])
    Xbase = np.column_stack(CTL + [zlgr, zlgr ** 2, zzc, zcd, zgap, zgr, zf10, zf11])
    s = A["s_q"]; med = np.median(s[mEA])
    shapes = {
        "linear": [zA(s)],
        "logit": [zA(np.log((s + 0.01) / (1 - s + 0.01)))],
        "sqrt": [zA(np.sqrt(s))],
        "square": [zA(s ** 2)],
        "step": [zA((s > med).astype(float))],
        "hinge": [zA(s), zA(np.maximum(0.0, s - med))],
    }
    qs = np.quantile(s[mEA], np.linspace(0.1, 0.9, 9))
    dcols = []
    for q in qs:
        c = (s > q).astype(float)
        if c[mEA].std() > 0:
            dcols.append(zA(c))
    shapes["deciles"] = dcols
    P(f"  deciles design: {len(dcols)} non-degenerate indicator columns of the 9 cut points (DEPARTURES D1)")
    o = {"nA": int(mEA.sum()), "nB": int(mEB.sum())}
    if not np.isfinite(Xbase[mEA]).all() or not np.isfinite(r[mEA]).all():
        P("  DIAG: non-finite in Xbase or r on mEA: " + str([(j, int((~np.isfinite(Xbase[mEA][:, j])).sum())) for j in range(Xbase.shape[1])]) + f" r {int((~np.isfinite(r[mEA])).sum())} n {int(mEA.sum())}")
    for nm, cols in shapes.items():
        for j, c in enumerate(cols):
            if not np.all(np.isfinite(c[mEA])):
                P(f"  DIAG: shape {nm} col {j} non-finite {int((~np.isfinite(c[mEA])).sum())}")
    P(f"  mEA {int(mEA.sum())} mEB {int(mEB.sum())} mE {int(mE.sum())}")
    rows_out = {}
    for nm, cols in shapes.items():
        X = np.column_stack([Xbase] + cols)
        XA_ = np.column_stack([np.ones(int(mEA.sum())), X[mEA]])
        XB_ = np.column_stack([np.ones(int(mEB.sum())), X[mEB]])
        b, *_ = np.linalg.lstsq(XA_, r[mEA], rcond=None)
        pA = XA_ @ b; pB = XB_ @ b
        r2a, r2b = R2(r[mEA], pA), R2(r[mEB], pB)
        rows_out[nm] = dict(k=len(cols), R2A=r2a, R2B=r2b)
    # base-only (no s_q)
    XA_ = np.column_stack([np.ones(int(mEA.sum())), Xbase[mEA]])
    XB_ = np.column_stack([np.ones(int(mEB.sum())), Xbase[mEB]])
    b, *_ = np.linalg.lstsq(XA_, r[mEA], rcond=None)
    r2b_base = R2(r[mEB], XB_ @ b)
    o["base_only_R2B"] = r2b_base
    lin = rows_out["linear"]["R2B"]
    P(f"  base-only R^2_B {r2b_base:.4f}; linear R^2_B {lin:.4f}")
    for nm, d in rows_out.items():
        P(f"    {nm:<8} k {d['k']:2d}  R2_A {d['R2A']:.4f}  R2_B {d['R2B']:.4f}  dR2_B {d['R2B']-lin:+.4f}")
    o["shapes"] = rows_out
    # K0: QW29 reproduction from the linear fit
    Xl = np.column_stack([Xbase, shapes["linear"][0]])
    bA_, _ = Q["ols"](r[mEA], Xl[mEA]); seA_ = jk_all(r[mEA], Xl[mEA], pixA[mEA])
    bB_, _ = Q["ols"](r[mEB], Xl[mEB]); seB_ = jk_all(r[mEB], Xl[mEB], pixA[mEB])
    beta_A, se_A = bA_[-1], seA_[-1]; beta_B, se_B = bB_[-1], seB_[-1]
    o["K0"] = dict(beta_A=float(beta_A), se_A=float(se_A), z_A=float(beta_A / se_A),
                   beta_B=float(beta_B), se_B=float(se_B), z_B=float(beta_B / se_B), R2B=float(lin))
    o["K0"]["pass_"] = bool(abs(beta_A - 0.0494) <= 2e-3 and abs(se_A - 0.0050) <= 1e-3
                            and abs(beta_A / se_A - 9.81) <= 0.05
                            and abs(beta_B - 0.0607) <= 2e-3 and abs(se_B - 0.0055) <= 1e-3
                            and abs(beta_B / se_B - 11.10) <= 0.05 and abs(lin - 0.2304) <= 2e-3)
    P(f"  K0 half A beta {beta_A:+.4f} / {se_A:.4f} / z {beta_A/se_A:+.2f}; half B {beta_B:+.4f} / {se_B:.4f} / z {beta_B/se_B:+.2f}; R2_B {lin:.4f} -> {'PASS' if o['K0']['pass_'] else 'FAIL'}")
    # words
    alts = {nm: d for nm, d in rows_out.items() if nm != "linear"}
    best = max(alts, key=lambda nm: alts[nm]["R2B"])
    dmax = alts[best]["R2B"] - lin
    o["best_alt"] = best; o["dmax"] = float(dmax)
    if not o["K0"]["pass_"]:
        w = "VOID"
    elif dmax > 0.003:
        w = f"FORM-NONLINEAR-BETTER: {best}"
    else:
        w = "FORM-LINEAR-ADEQUATE"
    o["word"] = w
    P(f"  best alternative: {best} (dR2_B {dmax:+.4f}) -> {w}")
    if foot == "canonical":
        # T1 planted step twin
        yt = r - 0.0543 * shapes["linear"][0] + 0.0543 * shapes["step"][0]
        r2t = {}
        for nm in ("linear", "step"):
            cols = shapes[nm]
            X = np.column_stack([Xbase] + cols)
            XA_ = np.column_stack([np.ones(int(mEA.sum())), X[mEA]])
            XB_ = np.column_stack([np.ones(int(mEB.sum())), X[mEB]])
            b, *_ = np.linalg.lstsq(XA_, yt[mEA], rcond=None)
            r2t[nm] = R2(yt[mEB], XB_ @ b)
        o["T1"] = dict(lin=r2t["linear"], step=r2t["step"], d=float(r2t["step"] - r2t["linear"]),
                       pass_=bool(r2t["step"] > r2t["linear"] + 0.003))
        P(f"  T1 planted step twin: R2_B linear {r2t['linear']:.4f}, step {r2t['step']:.4f}, d {r2t['step']-r2t['linear']:+.4f} -> {'BITES' if o['T1']['pass_'] else 'FAILS'}")
        if not o["T1"]["pass_"]:
            o["word"] = "VOID"; P("  word -> VOID (T1)")
    res[foot] = o

P("\ncanonical word: " + res["canonical"]["word"])
P("alt word: " + res["alt"]["word"])
json.dump(res, open(os.path.join(HERE, "qw31_results.json"), "w"), indent=1)
open(os.path.join(HERE, "qw31_results.out"), "w").write("\n".join(LOG) + "\n")
P(f"\nruntime {time.time()-t0:.0f} s")
P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; information only; adopts nothing; changes no gate word.")
