#!/usr/bin/env python3
"""QW24_CENTRAL_SPLIT: is the QW19-23 quiescent-fraction lead carried by the central galaxy's
quiescence, by the satellite population's, or both? Implements FROZEN_CRITERIA.md literally.
  nice -n 17 python3 -I -B -W ignore qw24.py   -> qw24_results.json/.out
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
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
t0 = time.time()
P(f"QW24_CENTRAL_SPLIT; sample from qw18 defs (via qw19): {len(R['sig'])} groups.")
C, G_SI, MSUN, KPC = Q["C_KMS"], Q["G_SI"], Q["MSUN"], Q["KPC"]
Rap = 500.0
si = np.where(spec)[0]
Us = Q["unitvec"](COL["RA"][si], COL["DEC"][si]); zs = COL["Z"][si]
ms = np.where(np.isfinite(COL["LOGMSTAR"][si]) & (COL["LOGMSTAR"][si] > 0), 10 ** np.clip(COL["LOGMSTAR"][si], 0, 15), 0.0)
wt = COL["WEIGHT"][si]; qu = COL["QUIESCENT"][si].astype(float); sat = COL["IS_SAT"][si].astype(bool)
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
        w = np.abs(C * (zs[idx] - zc) / (1 + zc)) < 1000
        if w.sum() == 0: break
        zc = np.median(zs[idx][w])
    v = C * (zs[idx] - zc) / (1 + zc); w = np.abs(v) < 1000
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
                     has_sat=bool(has_sat), n_sat=int(has_sat and len(ss)), bias=np.mean(vals) - np.log10(sg)))
A = {k: np.array([r[k] for r in rows]) for k in rows[0]}
P(f"kept (N_ap >= 5, 50-1500 km/s, mock rule): {len(rows)} ({time.time()-t0:.0f} s); "
  f"rows with >=1 satellite tracer {int(A['has_sat'].sum())}; median central flag {np.median(A['c_q']):.2f}; "
  f"median satellite frac {np.nanmedian(A['s_q']):.2f}")


def fit_z(y, X, groups):
    b, _ = Q["ols"](y, X); j = X.shape[1]
    return float(b[j]), Q["jk_se"](y, X, groups, j)


res = {}
for foot, a0 in Q["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    pixA = Q["pix"][A["i"]]
    reg = G_SI * A["Map"] * MSUN / (A["rr"] * KPC) ** 2 < 0.5 * a0
    r = np.log10(A["sig_fw"]) - np.log10((4 / 81 * G_SI * A["Map"] * MSUN * a0) ** 0.25 / 1e3) - A["bias"]
    lM = np.log10(A["Map"])
    out = {}
    for name, feat in (("F4", A["f4"]), ("c_q", A["c_q"]), ("s_q", A["s_q"])):
        m = reg & np.isfinite(feat)
        zf = (feat - np.nanmean(feat)) / np.nanstd(feat)   # QW21 convention: over all kept rows
        XA = np.column_stack([lM, lM ** 2, A["N"], np.log10(A["N"]), zf])
        s_, se_ = fit_z(r[m], XA[m], pixA[m]); z_ = s_ / se_
        out[name] = dict(s=float(s_), se=float(se_), z=float(z_), n=int(m.sum()))
        P(f"  {name:3s}: n {int(m.sum())}; coefficient {s_:+.4f} dex per SD, jackknife SE {se_:.4f}, z {z_:+.2f}")
    res[foot] = out
    if foot == "canonical":
        k0 = out["F4"]
        res["K0"] = dict(s=k0["s"], se=k0["se"], z=k0["z"], n=k0["n"],
                         pass_=bool(abs(k0["s"] - 0.0655) <= 1e-3 and abs(k0["se"] - 0.0023) <= 1e-3
                                    and abs(k0["z"] - 28.42) <= 0.05 and k0["n"] == 9854))
        P(f"  K0 (F4 must reproduce QW21 +0.0655 / 0.0023 / +28.42 / 9854): {'PASS' if res['K0']['pass_'] else 'FAIL'}")
        # K1 permutation on c_q
        m = reg & np.isfinite(A["c_q"])
        zf = (A["c_q"] - np.nanmean(A["c_q"])) / np.nanstd(A["c_q"])
        rk = np.random.default_rng(24); n5 = n3 = 0
        for _ in range(200):
            Xp = np.column_stack([lM, lM ** 2, A["N"], np.log10(A["N"]), rk.permutation(zf)])
            s_, e_ = fit_z(r[m], Xp[m], pixA[m]); n5 += s_ / e_ >= 5; n3 += s_ / e_ >= 3
        res["K1"] = dict(z_ge5=int(n5), z_ge3=int(n3), n=200, pass_=bool(n5 == 0 and n3 <= 10))
        P(f"  K1 permutation of c_q: z >= 5 in {n5}/200, z >= 3 in {n3}/200 -> {'PASS' if res['K1']['pass_'] else 'FAIL'}")

for foot in Q["FOOTINGS"]:
    o = res[foot]; zc, zs = o["c_q"]["z"], o["s_q"]["z"]; sc, ss_ = o["c_q"]["s"], o["s_q"]["s"]
    if zc >= 5 and zs < 2: w = "CENTRAL-DRIVES"
    elif zs >= 5 and zc < 2: w = "SATELLITES-DRIVE"
    elif zc >= 5 and zs >= 5: w = "BOTH"
    elif zc < 2 and zs < 2: w = "NEITHER"
    else: w = "MIXED"
    res[f"word_{foot}"] = w
    P(f"G-A word ({foot}): {w}  [c_q s {sc:+.4f} z {zc:+.2f}; s_q s {ss_:+.4f} z {zs:+.2f}]")
json.dump(res, open(os.path.join(HERE, "qw24_results.json"), "w"), indent=1)
open(os.path.join(HERE, "qw24_results.out"), "w").write("\n".join(LOG) + "\n")
P(f"\nruntime {time.time()-t0:.0f} s")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
