#!/usr/bin/env python3
"""QW30_CARRIER_SCAN (criteria committed alone first); sample block copied verbatim from QW26/QW29.
Question: is the satellite quiescent fraction s_q the carrier of the form-B residual's second
argument, or a stand-in for another computable group property? Screens 18 candidates (and 18
alone-fits) on the full sample, confirms the top 3 with pixel-jackknife z. Implements
FROZEN_CRITERIA.md literally; open readings in DEPARTURES.md.
  nice -n 17 python3 -I -B -W ignore qw30.py -> qw30_results.json/.out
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
P(f"QW30_CARRIER_SCAN; sample from qw18 defs (via qw19): {len(R['sig'])} groups.")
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
    vv = vw[keep]
    f12 = float(abs(vv[jc]) / sg)
    # QW30 candidates (from the same survivors k, same weights)
    wq = wt[k] * ms[k]
    if has_sat:
        sqw = float(np.sum(wq[ss] * qu[k][ss]) / np.sum(wq[ss]))
        msatfrac = float(np.sum(wq[ss]) / Map)
        maxsatm = float(np.log10(np.max(ms[k][ss]))) if np.max(ms[k][ss]) > 0 else float("nan")
        meansatm = float(np.log10(np.sum(wq[ss]) / np.sum(wt[k][ss])))
        nsatq = int(np.sum(qu[k][ss] > 0.5))
        gs = gr_all[k][ss]; ws_ = wt[k][ss]
        grsat = float(np.sum(ws_ * gs) / np.sum(ws_)) if np.all(np.isfinite(gs)) else float("nan")
    else:
        sqw = msatfrac = maxsatm = meansatm = grsat = float("nan"); nsatq = 0
    fsat = float(len(ss) / len(k))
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
                     zc=float(zc), cd=cd, gap=gap, gr=gr, lgr=lgr, f12=f12, sqw=sqw,
                     msatfrac=msatfrac, maxsatm=maxsatm, meansatm=meansatm, nsatq=nsatq,
                     grsat=grsat, fsat=fsat))
A = {k: np.array([r[k] for r in rows]) for k in rows[0]}
A["F10"] = np.asarray(R["F10"], float)[A["i"]]
A["F11"] = np.asarray(R["F11"], float)[A["i"]]
P(f"kept {len(rows)} ({time.time()-t0:.0f} s)")


def zs(x, mask):
    mu = x[mask].mean(); sd = x[mask].std(); return (x - mu) / sd


def jk_all(y, X, groups):
    ug = np.unique(groups); th = []
    for g in ug:
        k = groups != g; b, _ = Q["ols"](y[k], X[k]); th.append(b)
    th = np.array(th); G = len(ug)
    return np.sqrt((G - 1) / G * np.sum((th - th.mean(axis=0)) ** 2, axis=0))


def ols_t(y, X):
    Xd = np.column_stack([np.ones(len(y)), X])
    b, *_ = np.linalg.lstsq(Xd, y, rcond=None)
    res = y - Xd @ b; n, kk = Xd.shape
    s2 = res @ res / (n - kk)
    se = np.sqrt(np.diag(np.linalg.pinv(Xd.T @ Xd)) * s2)
    return b, se


CAND = ["c_q", "f4", "sqw", "fsat", "msatfrac", "maxsatm", "meansatm", "nsatq", "grsat", "f12", "sq2",
        "sq_x_f10", "sq_x_f11", "sq_x_zc", "sq_x_lgr", "sq_x_cd", "sq_x_gap", "sq_x_gr"]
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
    # candidate standardisation: over the candidate's finite rows within mE (DEPARTURES D1)
    def zcand(x):
        mm = mE & np.isfinite(x)
        return (x - x[mm].mean()) / x[mm].std()
    z = {k: zcand(A[k]) for k in ["s_q", "lgr", "zc", "cd", "gap", "gr", "F10", "F11", "f4", "c_q", "sqw",
                                    "fsat", "msatfrac", "maxsatm", "meansatm", "nsatq", "grsat", "f12"]}
    z["sq2"] = z["s_q"] ** 2
    for x in ["f10", "f11", "zc", "lgr", "cd", "gap", "gr"]:
        key = {"f10": "F10", "f11": "F11", "zc": "zc", "lgr": "lgr", "cd": "cd", "gap": "gap", "gr": "gr"}[x]
        z["sq_x_" + x] = z["s_q"] * z[key]
    Xbase = np.column_stack(CTL + [z["lgr"], z["lgr"] ** 2, z["zc"], z["cd"], z["gap"], z["gr"], z["F10"], z["F11"]])
    o = {}
    # baseline + K0
    m = mE
    bb, sb = ols_t(r[m], np.column_stack([Xbase[m], z["s_q"][m]]))
    se_sq = jk_all(r[m], np.column_stack([Xbase[m], z["s_q"][m]]), pixA[m])[-1]
    s0, z0 = bb[-1], bb[-1] / se_sq
    o["K0"] = dict(s=float(s0), se=float(se_sq), z=float(z0), n=int(m.sum()))
    o["K0"]["pass_"] = bool(abs(s0 - 0.0543) <= 2e-3 and abs(se_sq - 0.0037) <= 1e-3
                            and abs(z0 - 14.63) <= 0.05 and m.sum() == 9854)
    P(f"  K0 baseline s_q: {s0:+.4f} / {se_sq:.4f} / z {z0:+.2f} / n {int(m.sum())} -> {'PASS' if o['K0']['pass_'] else 'FAIL'}")
    # screen table
    scr = []
    for g in CAND:
        m = mE & np.isfinite(z[g])
        X = np.column_stack([Xbase[m], z["s_q"][m], z[g][m]])
        b, se = ols_t(r[m], X)
        scr.append(dict(g=g, n=int(m.sum()), b_sq=float(b[-2]), t_sq=float(b[-2] / se[-2]),
                        b_g=float(b[-1]), t_g=float(b[-1] / se[-1])))
    scr.sort(key=lambda d: abs(d["t_sq"]))
    P("  SCREEN (sorted by |t(s_q)|):")
    for d in scr:
        P(f"    {d['g']:<11} n {d['n']:5d}  t(s_q) {d['t_sq']:+7.2f}  t(g) {d['t_g']:+7.2f}")
    # confirm top 3
    conf = []
    for d in scr[:3]:
        g = d["g"]; m = mE & np.isfinite(z[g])
        X = np.column_stack([Xbase[m], z["s_q"][m], z[g][m]])
        b, _ = Q["ols"](r[m], X); se_ = jk_all(r[m], X, pixA[m])
        zsq_, zg_ = float(b[-2] / se_[-2]), float(b[-1] / se_[-1])
        conf.append(dict(g=g, z_sq=zsq_, z_g=zg_, b_sq=float(b[-2]), b_g=float(b[-1]), n=int(m.sum())))
        P(f"  CONFIRM {g:<11} jackknife: z(s_q) {zsq_:+7.2f}; z(g) {zg_:+7.2f}; b(s_q) {b[-2]:+.5f}; b(g) {b[-1]:+.5f} (n {int(m.sum())})")
    o["screen"] = scr; o["confirm"] = conf
    # alone table
    al = []
    for g in CAND:
        m = mE & np.isfinite(z[g])
        X = np.column_stack([Xbase[m], z[g][m]])
        b, se = ols_t(r[m], X)
        al.append(dict(g=g, n=int(m.sum()), t_g=float(b[-1] / se[-1]), b_g=float(b[-1])))
    al.sort(key=lambda d: -abs(d["t_g"]))
    P("  ALONE (sorted by |t(g)|):")
    for d in al:
        P(f"    {d['g']:<11} n {d['n']:5d}  t(g) {d['t_g']:+7.2f}")
    confa = []
    for d in al[:3]:
        g = d["g"]; m = mE & np.isfinite(z[g])
        X = np.column_stack([Xbase[m], z[g][m]])
        b, _ = Q["ols"](r[m], X); se_ = jk_all(r[m], X, pixA[m])
        confa.append(dict(g=g, z_g=float(b[-1] / se_[-1]), b_g=float(b[-1]), n=int(m.sum())))
        P(f"  ALONE CONFIRM {g:<11} jackknife z(g) {b[-1]/se_[-1]:+7.2f}")
    o["alone"] = al; o["alone_confirm"] = confa
    # words
    if not o["K0"]["pass_"]:
        w = "VOID"
    elif any(abs(c["z_sq"]) < 2 and c["z_g"] >= 5 for c in conf):
        w = "ABSORBER-FOUND: " + ", ".join(c["g"] for c in conf if abs(c["z_sq"]) < 2 and c["z_g"] >= 5)
    elif any(2 <= abs(c["z_sq"]) < 5 and c["z_g"] >= 5 for c in conf):
        w = "PARTIAL-ABSORBER: " + ", ".join(c["g"] for c in conf if 2 <= abs(c["z_sq"]) < 5 and c["z_g"] >= 5)
    else:
        w = "NO-ABSORBER"
    o["word"] = w
    P(f"  word: {w}")
    # T1 (canonical)
    if foot == "canonical":
        s = 0.0543
        yt = r + s * (z["fsat"] - z["s_q"]) * mE
        m = mE & np.isfinite(z["fsat"])
        X = np.column_stack([Xbase[m], z["s_q"][m], z["fsat"][m]])
        b, _ = Q["ols"](yt[m], X); se_ = jk_all(yt[m], X, pixA[m])
        tz, gz = float(b[-2] / se_[-2]), float(b[-1] / se_[-1])
        o["T1"] = dict(sq_z=tz, g_z=gz, pass_=bool(abs(tz) < 2 and gz >= 5))
        P(f"  T1 planted-absorber twin (f_sat): z(s_q) {tz:+.2f}; z(f_sat) {gz:+.2f} -> {'BITES' if o['T1']['pass_'] else 'FAILS'}")
        if not o["T1"]["pass_"]:
            o["word"] = "VOID"; P("  word -> VOID (T1)")
    res[foot] = o

P("\ncanonical word: " + res["canonical"]["word"])
P("alt word: " + res["alt"]["word"])
json.dump(res, open(os.path.join(HERE, "qw30_results.json"), "w"), indent=1)
open(os.path.join(HERE, "qw30_results.out"), "w").write("\n".join(LOG) + "\n")
P(f"\nruntime {time.time()-t0:.0f} s")
P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; information only; adopts nothing; changes no gate word.")
