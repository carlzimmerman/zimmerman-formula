#!/usr/bin/env python3
"""QW23_APERTURE_SCAN: does QW21 Part A's finder-independent quiescent-fraction coefficient survive a
change of the fixed sky-plane aperture radius? Implements FROZEN_CRITERIA.md literally.
  nice -n 17 python3 -I -B -W ignore qw23.py   -> qw23_results.json/.out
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
P(f"QW23_APERTURE_SCAN; sample from qw18 defs (via qw19): {len(R['sig'])} groups.")
C, G_SI, MSUN, KPC = Q["C_KMS"], Q["G_SI"], Q["MSUN"], Q["KPC"]

RAPS = [250.0, 350.0, 500.0, 700.0, 1000.0]
si = np.where(spec)[0]
Us = Q["unitvec"](COL["RA"][si], COL["DEC"][si]); zs = COL["Z"][si]
ms = np.where(np.isfinite(COL["LOGMSTAR"][si]) & (COL["LOGMSTAR"][si] > 0), 10 ** np.clip(COL["LOGMSTAR"][si], 0, 15), 0.0)
wt = COL["WEIGHT"][si]; qu = COL["QUIESCENT"][si].astype(float); ig = COL["IGRP"][si]
T = cKDTree(Us); Ug = Q["unitvec"](R["ra"], R["dec"]); gid = Q["gid"]


def partA(Rap):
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
        rows.append(dict(i=i, sig_fw=sg, N=int(keep.sum()), Map=Map, rr=rr, f4=f4,
                         bias=np.mean(vals) - np.log10(sg)))
    A = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    return A, len(rows)


def fit_z(y, X, groups):
    b, _ = Q["ols"](y, X); j = X.shape[1]
    return float(b[j]), Q["jk_se"](y, X, groups, j)


results = {}
AS = {}
for Rap in RAPS:
    t1 = time.time()
    A, nkept = partA(Rap)
    AS[Rap] = A
    P(f"R_ap {Rap:.0f} kpc: kept (N_ap >= 5, 50-1500 km/s, mock rule) {nkept} ({time.time()-t1:.0f} s)")
    results[f"R{Rap:.0f}"] = dict(Rap=Rap, kept=nkept,
                                  median_N=float(np.median(A["N"])),
                                  median_sig=float(np.median(A["sig_fw"])),
                                  median_rrms_kpc=float(np.median(A["rr"])),
                                  median_bias=float(np.median(A["bias"])))

for foot, a0 in Q["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    for Rap in RAPS:
        A = AS[Rap]
        pixA = Q["pix"][A["i"]]
        F4zA = (A["f4"] - A["f4"].mean()) / A["f4"].std()
        reg = G_SI * A["Map"] * MSUN / (A["rr"] * KPC) ** 2 < 0.5 * a0
        r = np.log10(A["sig_fw"]) - np.log10((4 / 81 * G_SI * A["Map"] * MSUN * a0) ** 0.25 / 1e3) - A["bias"]
        lM = np.log10(A["Map"])
        XA = np.column_stack([lM, lM ** 2, A["N"], np.log10(A["N"]), F4zA])
        if reg.sum() < 2000:
            P(f"  R_ap {Rap:.0f}: kept after regime cut {int(reg.sum())} -> NO-DATA"); continue
        sA, seA = fit_z(r[reg], XA[reg], pixA[reg]); zA = sA / seA
        results[f"R{Rap:.0f}"][f"s_{foot}"] = sA; results[f"R{Rap:.0f}"][f"se_{foot}"] = seA
        results[f"R{Rap:.0f}"][f"z_{foot}"] = zA; results[f"R{Rap:.0f}"][f"nreg_{foot}"] = int(reg.sum())
        P(f"  R_ap {Rap:.0f}: kept after regime cut {int(reg.sum())}; F4 coefficient {sA:+.4f} dex per SD, "
          f"jackknife SE {seA:.4f}, z {zA:+.2f}")
        if Rap == 500.0 and foot == "canonical":
            results["K0"] = dict(s=sA, se=seA, z=zA, n=int(reg.sum()),
                                 pass_=bool(abs(sA - 0.0655) <= 1e-3 and abs(seA - 0.0023) <= 1e-3 and abs(zA - 28.42) <= 0.05))
            P(f"  K0 (R 500 must reproduce QW21 +0.0655 / 0.0023 / +28.42 / 9854): {'PASS' if results['K0']['pass_'] else 'FAIL'}")
        if Rap == 1000.0 and foot == "canonical":
            rk = np.random.default_rng(21); n5 = n3 = 0
            for _ in range(200):
                Xp = XA[reg].copy(); Xp[:, -1] = rk.permutation(Xp[:, -1])
                s_, e_ = fit_z(r[reg], Xp, pixA[reg]); n5 += s_ / e_ >= 5; n3 += s_ / e_ >= 3
            results["K1"] = dict(z_ge5=int(n5), z_ge3=int(n3), n=200, pass_=bool(n5 == 0 and n3 <= 10))
            P(f"  K1 permutation at 1000 kpc: z >= 5 in {n5}/200, z >= 3 in {n3}/200 -> {'PASS' if results['K1']['pass_'] else 'FAIL'}")

# G-A word per footing
for foot in Q["FOOTINGS"]:
    zs_ = [results[f"R{R:.0f}"].get(f"z_{foot}") for R in (350.0, 700.0, 1000.0)]
    ss_ = [results[f"R{R:.0f}"].get(f"s_{foot}") for R in (350.0, 700.0, 1000.0)]
    if any(v is None for v in zs_):
        w = "NO-DATA"
    elif all(s > 0 and z >= 5 for s, z in zip(ss_, zs_)):
        w = "APERTURE-ROBUST"
    elif any(s <= 0 or z < 2 for s, z in zip(ss_, zs_)):
        w = "APERTURE-SENSITIVE"
    else:
        w = "APERTURE-MIXED"
    results[f"word_{foot}"] = w
    P(f"G-A word ({foot}): {w}")

P("\nG-B (printed): s_R / s_500 and median sigma vs R_ap")
for foot in Q["FOOTINGS"]:
    s500 = results["R500"][f"s_{foot}"]
    for Rap in RAPS:
        d = results[f"R{Rap:.0f}"]
        if f"s_{foot}" in d:
            P(f"  {foot} R {Rap:.0f}: s/s500 {d[f's_{foot}']/s500:+.3f}; median sigma {d['median_sig']:.1f} km/s; "
              f"median N {d['median_N']:.0f}; median rrms {d['median_rrms_kpc']:.0f} kpc")
json.dump(results, open(os.path.join(HERE, "qw23_results.json"), "w"), indent=1)
open(os.path.join(HERE, "qw23_results.out"), "w").write("\n".join(LOG) + "\n")
P(f"\nruntime {time.time()-t0:.0f} s")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
