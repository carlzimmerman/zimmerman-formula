#!/usr/bin/env python3
"""QW25_PHASE_SPACE (criteria 14b26f4ec3); sample block copied verbatim from QW24_CENTRAL_SPLIT. QW24 question: is the QW19-23 quiescent-fraction lead carried by the central galaxy's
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
P(f"QW25_PHASE_SPACE; sample from qw18 defs (via qw19): {len(R['sig'])} groups.")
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
    Pi = (ang_k[ss] / Rap) * (np.abs(vw[keep][ss]) / sg)              # QW25: Noble+13 proxy per satellite
    ws_, qs_ = wt[k][ss], qu[k][ss]
    pibar = float(np.sum(ws_ * Pi) / np.sum(ws_)) if has_sat else float("nan")
    an, rc = Pi <= 0.4, Pi > 1.0
    s_q_anc = float(np.sum(ws_[an] * qs_[an]) / np.sum(ws_[an])) if an.sum() and np.sum(ws_[an]) > 0 else float("nan")
    s_q_rec = float(np.sum(ws_[rc] * qs_[rc]) / np.sum(ws_[rc])) if rc.sum() and np.sum(ws_[rc]) > 0 else float("nan")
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
                     has_sat=bool(has_sat), n_sat=int(has_sat and len(ss)), bias=np.mean(vals) - np.log10(sg), pibar=pibar, s_q_anc=s_q_anc, s_q_rec=s_q_rec,
                     n_anc=int(an.sum()), n_rec=int(rc.sum())))
A = {k: np.array([r[k] for r in rows]) for k in rows[0]}
from scipy.stats import spearmanr
P(f"kept {len(rows)} ({time.time()-t0:.0f} s); groups with >=1 ancient sat {int((A['n_anc']>0).sum())}, >=1 recent sat {int((A['n_rec']>0).sum())}; "
  f"median Pibar {np.nanmedian(A['pibar']):.3f}; Spearman(s_q, Pibar) {spearmanr(A['s_q'], A['pibar'], nan_policy='omit')[0]:+.3f}")
def fit(y, X, g):
    b, _ = Q["ols"](y, X); j = X.shape[1]; return b, Q["jk_se"](y, X, g, j)
def zs(x): return (x - np.nanmean(x)) / np.nanstd(x)
res = {}
for foot, a0 in Q["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    pixA = Q["pix"][A["i"]]
    reg = G_SI * A["Map"] * MSUN / (A["rr"] * KPC) ** 2 < 0.5 * a0
    r = np.log10(A["sig_fw"]) - np.log10((4 / 81 * G_SI * A["Map"] * MSUN * a0) ** 0.25 / 1e3) - A["bias"]
    lM = np.log10(A["Map"]); CTL = [lM, lM ** 2, A["N"], np.log10(A["N"])]
    o = {}
    m = reg & np.isfinite(A["f4"]); b, se = fit(r[m], np.column_stack(CTL + [zs(A["f4"])])[m], pixA[m])
    o["K0"] = dict(s=float(b[-1]), se=float(se), z=float(b[-1] / se), n=int(m.sum()))
    o["K0"]["pass_"] = bool(abs(b[-1] - 0.0655) <= 1e-3 and abs(se - 0.0023) <= 1e-3 and abs(b[-1] / se - 28.42) <= 0.05 and m.sum() == 9854)
    P(f"  K0 F4 {b[-1]:+.4f} / {se:.4f} / z {b[-1]/se:+.2f} / n {int(m.sum())} -> {'PASS' if o['K0']['pass_'] else 'FAIL'}")
    m = reg & np.isfinite(A["s_q"]) & np.isfinite(A["pibar"])
    Xs = np.column_stack(CTL + [zs(A["s_q"])]); bq, seq = fit(r[m], Xs[m], pixA[m])
    P(f"  baseline s_q (QW24 form): {bq[-1]:+.4f} / {seq:.4f} / z {bq[-1]/seq:+.2f}  n {int(m.sum())}")
    Xa = np.column_stack(CTL + [zs(A["pibar"]), zs(A["s_q"])]); ba, sea = fit(r[m], Xa[m], pixA[m])
    _, sep = fit(r[m], np.column_stack(CTL + [zs(A["s_q"]), zs(A["pibar"])])[m], pixA[m])
    o["a"] = dict(s=float(ba[-1]), se=float(sea), z=float(ba[-1] / sea), pibar_s=float(ba[-2]), pibar_z=float(ba[-2] / sep), n=int(m.sum()))
    P(f"  (a) s_q with Pibar: {ba[-1]:+.4f} / {sea:.4f} / z {ba[-1]/sea:+.2f};  Pibar {ba[-2]:+.4f} z {ba[-2]/sep:+.2f} (printed)")
    mb = reg & np.isfinite(A["s_q_anc"]); nb = int(mb.sum())
    if nb < 2000: o["b"] = dict(n=nb, nodata=True); P(f"  (b) ancient-zone groups {nb} < 2000 -> NO-DATA")
    else:
        Xb = np.column_stack(CTL + [zs(A["s_q_anc"])]); bb, seb = fit(r[mb], Xb[mb], pixA[mb])
        o["b"] = dict(s=float(bb[-1]), se=float(seb), z=float(bb[-1] / seb), n=nb, nodata=False)
        P(f"  (b) s_q_anc (ancient zone, Pi <= 0.4): {bb[-1]:+.4f} / {seb:.4f} / z {bb[-1]/seb:+.2f}  n {nb}")
        if foot == "canonical":
            rk = np.random.default_rng(25); n5 = n3 = 0; zb = zs(A["s_q_anc"])
            for _ in range(200):

                zp = zb.copy(); zp[mb] = rk.permutation(zb[mb])
                bp, sp_ = fit(r[mb], np.column_stack(CTL + [zp])[mb], pixA[mb]); t = bp[-1] / sp_; n5 += t >= 5; n3 += t >= 3
            o["K1"] = dict(z_ge5=int(n5), z_ge3=int(n3), pass_=bool(n5 == 0 and n3 <= 10))
            P(f"  K1 permutation of s_q_anc: z>=5 {n5}/200, z>=3 {n3}/200 -> {'PASS' if o['K1']['pass_'] else 'FAIL'}")
    mr = reg & np.isfinite(A["s_q_rec"])
    if mr.sum() > 50:
        br, ser = fit(r[mr], np.column_stack(CTL + [zs(A["s_q_rec"])])[mr], pixA[mr])
        P(f"  printed: s_q_rec (recent zone, Pi > 1): {br[-1]:+.4f} z {br[-1]/ser:+.2f}  n {int(mr.sum())}")
    if foot == "canonical":
        rt = r.copy(); rt[m] = r[m] - bq[-1] * zs(A["s_q"])[m] + 0.0730 * zs(A["pibar"])[m]
        bt, set_ = fit(rt[m], Xa[m], pixA[m]); _, sept = fit(rt[m], np.column_stack(CTL + [zs(A["s_q"]), zs(A["pibar"])])[m], pixA[m])
        tz, pz = bt[-1] / set_, bt[-2] / sept
        o["T1"] = dict(sq_z=float(tz), pibar_z=float(pz), pass_=bool(abs(tz) < 2 and pz >= 5))
        P(f"  T1 twin (signal in Pibar only): s_q z {tz:+.2f}, Pibar z {pz:+.2f} -> {'BITES' if o['T1']['pass_'] else 'FAILS'}")
    res[foot] = o
ctl = res["canonical"]
void = not (ctl["K0"]["pass_"] and ctl.get("K1", {"pass_": True})["pass_"] and ctl["T1"]["pass_"])
for foot in Q["FOOTINGS"]:
    o = res[foot]; za = o["a"]["z"]; nod = o["b"].get("nodata"); zb = None if nod else o["b"]["z"]
    if void: w = "VOID"
    elif nod: w = ("SURVIVES-PHASE-SPACE" if za >= 5 else "ABSORBED" if za < 2 else "MIXED") + " (a only)"
    elif za >= 5 and zb >= 5: w = "SURVIVES-PHASE-SPACE"
    elif za < 2 and zb < 2: w = "ABSORBED"
    else: w = "MIXED"
    res[f"word_{foot}"] = w; P(f"WORD ({foot}): {w}")
json.dump(res, open(os.path.join(HERE, "qw25_results.json"), "w"), indent=1)
open(os.path.join(HERE, "qw25_results.out"), "w").write("\n".join(LOG) + "\n")
P(f"\nruntime {time.time()-t0:.0f} s")
P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; information only; adopts nothing; changes no gate word.")
