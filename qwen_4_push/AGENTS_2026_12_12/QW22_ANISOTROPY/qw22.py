#!/usr/bin/env python3
"""QW22_ANISOTROPY: does orbit anisotropy carry QW21's quiescent-fraction (F4) term? Inner vs outer tracers.
Implements FROZEN_CRITERIA.md; readings in DEPARTURES.md.
  nice -n 17 python3 -I -B -W ignore qw22.py           -> qw22_results.json/.out
  nice -n 17 python3 -I -B -W ignore qw22.py --k2a     -> qw22_k2a_twin.*   (anisotropy-shaped injection)
  nice -n 17 python3 -I -B -W ignore qw22.py --k2b     -> qw22_k2b_twin.*   (mass-shaped injection)
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, os, sys, time, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__))
MODE = "k2a" if "--k2a" in sys.argv else "k2b" if "--k2b" in sys.argv else "real"
QW21 = os.path.join(HERE, "..", "QW21_FINDER_CONFOUNDER", "qw21.py")
src = open(QW21).read(); src = src[:src.index("rows = []")]          # QW21 set-up only, read-only
S = {"__file__": os.path.abspath(QW21), "__name__": "qw21_defs"}
argv = sys.argv; sys.argv = [QW21]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, "qw21.py[setup]", "exec"), S)
sys.argv = argv
np = S["np"]; Q = S["Q"]; R = S["R"]; pix = S["pix"]
T, Us, Ug, zs, ms, wt, qu = S["T"], S["Us"], S["Ug"], S["zs"], S["ms"], S["wt"], S["qu"]
C, G_SI, MSUN, KPC, gapper = S["C"], S["G_SI"], S["MSUN"], S["KPC"], S["gapper"]
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
t0 = time.time()
P(f"QW22_ANISOTROPY [{MODE}]; QW21 window rules re-run read-only on {len(R['sig'])} groups.")
rng = np.random.default_rng(22)
rows = []; kurt = []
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
    k = idw[keep]; vk = vw[keep]
    Map = np.sum(wt[k] * ms[k])
    if Map <= 0 or len(k) < 10: continue
    Rk = 2 * np.arcsin(np.clip(np.linalg.norm(Us[k] - Ug[i], axis=1) / 2, 0, 1)) * DAk
    rr = np.sqrt(np.mean(Rk ** 2)); f4 = np.sum(wt[k] * qu[k]) / np.sum(wt[k])
    o = np.argsort(Rk, kind="stable"); nin = (len(k) + 1) // 2
    vin, vout = vk[o[:nin]], vk[o[nin:]]
    sin_, sout = gapper(vin), gapper(vout)
    if sin_ <= 0 or sout <= 0: continue
    def mbias(n, s):
        return np.mean([np.log10(gapper(rng.normal(0, s, n))) for _ in range(50)]) - np.log10(s)
    rows.append(dict(i=i, N=len(k), Map=Map, rr=rr, f4=f4, sin=sin_, sout=sout,
                     bin=mbias(len(vin), sin_), bout=mbias(len(vout), sout)))
    kurt.append((f4, (vk - vk.mean()) / sg))
A = {k: np.array([r[k] for r in rows]) for k in rows[0]}
P(f"kept groups with N_ap >= 10: {len(rows)} ({time.time()-t0:.0f} s); median N {np.median(A['N']):.0f}")
F4z = (A["f4"] - A["f4"].mean()) / A["f4"].std()
gp = pix[A["i"]]
# K3 printed: stacked kurtosis, F4 tertiles
f4v = np.array([x[0] for x in kurt]); t1, t2 = np.percentile(f4v, [33.3, 66.7])
def kstack(sel):
    u = np.concatenate([x[1] for x, s in zip(kurt, sel) if s]); return float(np.mean(u ** 4) / np.mean(u ** 2) ** 2 - 3)
P(f"K3 (printed): stacked excess kurtosis of v/sigma, lowest F4 tertile {kstack(f4v <= t1):+.3f}, highest {kstack(f4v > t2):+.3f}")


def fit(y, X, g):
    b, _ = Q["ols"](y, X); j = X.shape[1]; return float(b[j]), Q["jk_se"](y, X, g, j)


def jk_diff(yi, yo, X, g):
    j = X.shape[1]; ug = np.unique(g); th = []
    for gg in ug:
        k = g != gg; th.append(Q["ols"](yi[k], X[k])[0][j] - Q["ols"](yo[k], X[k])[0][j])
    th = np.array(th); G = len(ug); return float(np.sqrt((G - 1) / G * np.sum((th - th.mean()) ** 2)))


def word(si, so, se_o, zd):
    if so < 0.5 * si and zd >= 3: return "ANISOTROPY-LIKE"
    if so >= 0.5 * si and so / se_o >= 5 and si > 0: return "MASS-LIKE"
    return "UNDECIDED"


results = {}
for foot, a0 in Q["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    m = G_SI * A["Map"] * MSUN / (A["rr"] * KPC) ** 2 < 0.5 * a0
    law = np.log10((4 / 81 * G_SI * A["Map"] * MSUN * a0) ** 0.25 / 1e3)
    ri = np.log10(A["sin"]) - law - A["bin"]; ro = np.log10(A["sout"]) - law - A["bout"]
    if MODE == "k2a": ri, ro = ri + 0.05 * F4z, ro - 0.02 * F4z
    if MODE == "k2b": ri, ro = ri + 0.05 * F4z, ro + 0.05 * F4z
    lM = np.log10(A["Map"]); X = np.column_stack([lM, lM ** 2, A["N"], np.log10(A["N"]), F4z])
    out = dict(footing=foot, a0=a0, n=int(m.sum()))
    if m.sum() < 2000:
        out["word"] = "NO-DATA"; results[foot] = out; P("NO-DATA"); continue
    si, sei = fit(ri[m], X[m], gp[m]); so, seo = fit(ro[m], X[m], gp[m])
    sed = jk_diff(ri[m], ro[m], X[m], gp[m]); zd = (si - so) / sed
    w = word(si, so, seo, zd)
    out.update(s_in=si, se_in=sei, s_out=so, se_out=seo, diff=si - so, se_diff=sed, z_diff=zd, word=w)
    P(f"groups {m.sum()}: s_in {si:+.4f} +- {sei:.4f} (z {si/sei:+.2f}); s_out {so:+.4f} +- {seo:.4f} (z {so/seo:+.2f}); "
      f"s_in - s_out {si-so:+.4f} +- {sed:.4f} (z {zd:+.2f}); s_out/s_in {so/si:.2f}  ->  {w}")
    if MODE == "real":
        rk = np.random.default_rng(22); n5 = 0
        for _ in range(200):
            Xp = X[m].copy(); Xp[:, -1] = rk.permutation(Xp[:, -1]); s_, e_ = fit(ro[m], Xp, gp[m]); n5 += s_ / e_ >= 5
        out["K1"] = dict(z_out_ge5=int(n5), n=200, pass_=bool(n5 == 0))
        P(f"   K1 permutation: z_out >= 5 in {n5}/200 -> {'PASS' if n5 == 0 else 'FAIL'}")
        if n5: out["word"] = "NO VERDICT (K1)"
    results[foot] = out

if MODE == "k2a": lane = "K2a PASS" if all(results[f]["word"] == "ANISOTROPY-LIKE" for f in results) else "K2a FAIL"
elif MODE == "k2b": lane = "K2b PASS" if all(results[f]["word"] == "MASS-LIKE" for f in results) else "K2b FAIL"
else: lane = " / ".join(results[f]["word"] for f in ("canonical", "alt"))
P(f"\nLANE: {lane}")
P(f"runtime {time.time()-t0:.0f} s")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
tag = {"real": "qw22_results", "k2a": "qw22_k2a_twin", "k2b": "qw22_k2b_twin"}[MODE]
json.dump(dict(lane=lane, footings=results, qw21_commit="02911971b1"), open(os.path.join(HERE, tag + ".json"), "w"), indent=1,
          default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(LOG) + "\n")
