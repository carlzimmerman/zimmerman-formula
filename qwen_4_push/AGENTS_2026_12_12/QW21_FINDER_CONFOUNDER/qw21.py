#!/usr/bin/env python3
"""QW21_FINDER_CONFOUNDER: is QW20's quiescent-fraction lead an artefact of the halo-based group finder?
Part A: finder-independent dispersion in a fixed 500 kpc / +-1000 km/s window. Part B: QW19's residual at
fixed assigned M_HALO (control covariate only). Implements FROZEN_CRITERIA.md; readings in DEPARTURES.md.
  nice -n 17 python3 -I -B -W ignore qw21.py          -> qw21_results.json/.out
  nice -n 17 python3 -I -B -W ignore qw21.py --k2     -> qw21_k2_twin.json/.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, os, sys, time, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__))
K2 = "--k2" in sys.argv
QW19 = os.path.join(HERE, "..", "QW19_COMBINED_RESIDUAL", "qw19.py")
src = open(QW19).read(); src = src[:src.index("results = {}")]
S = {"__file__": os.path.abspath(QW19), "__name__": "qw19_defs"}
argv = sys.argv; sys.argv = [QW19]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, "qw19.py[defs]", "exec"), S)
sys.argv = argv
Q = S["NS"]; np = S["np"]; R = S["R"]; X_all = S["X_all"]; FN = S["FN"]; half = S["half"]; pix = S["pix"]
from astropy.io import fits
from scipy.spatial import cKDTree
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
t0 = time.time()
P(f"QW21_FINDER_CONFOUNDER{' [K2 TWIN]' if K2 else ''}. Catalogue sha256 verified by qw18 defs; {len(R['sig'])} QW18 groups.")
C, G_SI, MSUN, KPC = Q["C_KMS"], Q["G_SI"], Q["MSUN"], Q["KPC"]
COL = Q["COL"]; spec = Q["spec"]; gapper = Q["gapper"]

# ---------------------------------------------------------------- Part A measurement
si = np.where(spec)[0]
Us = Q["unitvec"](COL["RA"][si], COL["DEC"][si]); zs = COL["Z"][si]
ms = np.where(np.isfinite(COL["LOGMSTAR"][si]) & (COL["LOGMSTAR"][si] > 0), 10 ** np.clip(COL["LOGMSTAR"][si], 0, 15), 0.0)
wt = COL["WEIGHT"][si]; qu = COL["QUIESCENT"][si].astype(float); ig = COL["IGRP"][si]
T = cKDTree(Us); Ug = Q["unitvec"](R["ra"], R["dec"])
gid = Q["gid"]
rng = np.random.default_rng(21)
rows = []
for i in range(len(R["sig"])):
    DAk = R["DA"][i]; a = 500.0 / DAk
    idx = np.array(T.query_ball_point(Ug[i], 2 * np.sin(a / 2)), int)
    if len(idx) < 5: continue
    ang = 2 * np.arcsin(np.clip(np.linalg.norm(Us[idx] - Ug[i], axis=1) / 2, 0, 1))
    idx = idx[ang * DAk <= 500.0]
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
    # mock bias (truncated Gaussian, same clipping)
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
    rows.append(dict(i=i, sig_fw=sg, N=int(keep.sum()), Map=Map, rr=rr, f4=f4, bias=np.mean(vals) - np.log10(sg),
                     overlap=float(np.mean(ig[k] == gid[R["gi"][i]])), ratio=sg / R["sig"][i]))
A = {k: np.array([r[k] for r in rows]) for k in rows[0]}
P(f"Part A kept (N_ap >= 5, 50-1500 km/s, mock rule): {len(rows)} ({time.time()-t0:.0f} s)")
P(f"K3 (printed): median sigma_fw / sigma_finder {np.median(A['ratio']):.3f}; median overlap with finder members "
  f"{np.median(A['overlap']):.3f} (mean {A['overlap'].mean():.3f}); median bias_fw {np.median(A['bias']):+.4f}")
pixA = pix[A["i"]]
F4zA = (A["f4"] - A["f4"].mean()) / A["f4"].std()


def fit_z(y, X, groups):
    b, _ = Q["ols"](y, X); j = X.shape[1]
    return float(b[j]), Q["jk_se"](y, X, groups, j)

# ---------------------------------------------------------------- Part B inputs
with fits.open(Q["CAT"], memmap=True) as h:
    mh = np.asarray(h[1].data["M_HALO"]).astype(float)
mh = mh[Q["order"]]
MH = np.maximum.reduceat(mh, Q["start"])[R["gi"]]
useB = S["mok"] & Q["finite"] & (MH > 0)
Ah = (half == "A") & S["mok"] & Q["finite"]
j4 = FN.index("F4_quiescent_frac")
F4zB = (X_all[:, j4] - X_all[Ah, j4].mean()) / X_all[Ah, j4].std()

results = {}
for foot, a0 in Q["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    out = dict(footing=foot, a0=a0)
    # Part A
    reg = G_SI * A["Map"] * MSUN / (A["rr"] * KPC) ** 2 < 0.5 * a0
    m = reg
    r = np.log10(A["sig_fw"]) - np.log10((4 / 81 * G_SI * A["Map"] * MSUN * a0) ** 0.25 / 1e3) - A["bias"]
    if K2: r = r + 0.05 * F4zA
    lM = np.log10(A["Map"])
    XA = np.column_stack([lM, lM ** 2, A["N"], np.log10(A["N"]), F4zA])
    out["nA"] = int(m.sum())
    if m.sum() < 2000:
        out["partA"] = "NO-DATA"; P(f"Part A: kept after regime cut {m.sum()} -> NO-DATA")
    else:
        sA, seA = fit_z(r[m], XA[m], pixA[m]); zA = sA / seA
        wA = "FINDER-CONFOUND" if zA < 2 else ("SURVIVES-WINDOW" if zA >= 5 and sA > 0 else "WEAKENED")
        out["partA"] = wA; out["A"] = dict(s=sA, se=seA, z=zA)
        P(f"Part A: kept after regime cut {m.sum()}; F4 coefficient {sA:+.4f} dex per SD, jackknife SE {seA:.4f}, "
          f"z {zA:+.2f}  ->  {wA}")
        if not K2:
            rk = np.random.default_rng(21); n5 = n3 = 0
            for _ in range(200):
                Xp = XA[m].copy(); Xp[:, -1] = rk.permutation(Xp[:, -1])
                s_, e_ = fit_z(r[m], Xp, pixA[m]); n5 += s_ / e_ >= 5; n3 += s_ / e_ >= 3
            out["K1"] = dict(z_ge5=int(n5), z_ge3=int(n3), n=200, pass_=bool(n5 == 0 and n3 <= 10))
            P(f"   K1 permutation: z >= 5 in {n5}/200, z >= 3 in {n3}/200 -> {'PASS' if out['K1']['pass_'] else 'FAIL'}")
    # Part B
    if not K2:
        Mb = R["Mb"]; rc = np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * Mb * MSUN * a0) ** 0.25 / 1e3) - S["bias"]
        F1 = np.log10(Mb); lH = np.log10(MH)
        XB = np.column_stack([F1, F1 ** 2, X_all[:, S["iN"]], lH, lH ** 2, F4zB])
        sB0, seB0 = fit_z(rc[useB], np.column_stack([F1, F1 ** 2, X_all[:, S["iN"]], F4zB])[useB], pix[useB])
        sB, seB = fit_z(rc[useB], XB[useB], pix[useB]); zB = sB / seB
        wB = ("HALO-CONTROL-SURVIVES" if zB >= 5 and sB > 0 else "HALO-CONTROL-ABSORBS" if abs(zB) < 2 else "HALO-CONTROL-PARTIAL")
        out["partB"] = wB; out["B"] = dict(s=sB, se=seB, z=zB, s_without_halo=sB0, z_without_halo=sB0 / seB0, n=int(useB.sum()))
        P(f"Part B: {useB.sum()} groups; F4 coefficient without M_HALO {sB0:+.4f} (z {sB0/seB0:+.2f}); "
          f"with log M_HALO + square {sB:+.4f}, SE {seB:.4f}, z {zB:+.2f}  ->  {wB}")
        wa = out["partA"]
        lane = ("CONFOUNDER-FOUND" if wa == "FINDER-CONFOUND" else
                "CONFOUNDER-CLEARED" if wa == "SURVIVES-WINDOW" and wB == "HALO-CONTROL-SURVIVES" else "OPEN")
        if out.get("K1") and not out["K1"]["pass_"]: lane = "NO VERDICT (K1)"
        out["word"] = lane; P(f"word ({foot}): {lane}   [Part A {wa}; Part B {wB}]")
    results[foot] = out

if K2:
    lane = "K2 PASS" if all(results[f]["partA"] == "SURVIVES-WINDOW" for f in results) else "K2 FAIL"
else:
    lane = " / ".join(results[f]["word"] for f in ("canonical", "alt"))
P(f"\nLANE: {lane}")
P(f"runtime {time.time()-t0:.0f} s")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
tag = "qw21_k2_twin" if K2 else "qw21_results"
json.dump(dict(lane=lane, footings=results, qw19_commit="daae532928", n_partA=len(rows)),
          open(os.path.join(HERE, tag + ".json"), "w"), indent=1,
          default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(LOG) + "\n")
