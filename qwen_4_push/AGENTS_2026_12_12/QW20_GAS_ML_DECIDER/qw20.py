#!/usr/bin/env python3
"""QW20_GAS_ML_DECIDER: does hot gas (eRASS1 MGAS500) or an old-population M/L factor absorb QW19's
quiescent-fraction (F4) residual? Implements FROZEN_CRITERIA.md; open readings in DEPARTURES.md.
  nice -n 17 python3 -I -B -W ignore qw20.py          -> qw20_results.json/.out
  nice -n 17 python3 -I -B -W ignore qw20.py --k2     -> qw20_k2_twin.json/.out (Part-2 root sanity twin)
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import hashlib, json, os, sys, time, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
K2 = "--k2" in sys.argv
QW19 = os.path.join(HERE, "..", "QW19_COMBINED_RESIDUAL", "qw19.py")
src = open(QW19).read(); src = src[:src.index("results = {}")]
NS = {"__file__": os.path.abspath(QW19), "__name__": "qw19_defs"}
argv = sys.argv; sys.argv = [QW19]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, "qw19.py[defs]", "exec"), NS)
sys.argv = argv
Q = NS["NS"]; np = NS["np"]; R = NS["R"]; X_all = NS["X_all"]; FN = NS["FN"]; half = NS["half"]
bias = NS["bias"]; mok = NS["mok"]; iN = NS["iN"]
from astropy.io import fits
from scipy.spatial import cKDTree
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
t0 = time.time()
ECAT = os.path.join(ROOT, "_external_data", "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits")
ESHA = "e79c392e2d7b9e26105ead7d56787713465aa853feb040a227891fb9571b9a54"
h = hashlib.sha256(open(ECAT, "rb").read()).hexdigest(); assert h == ESHA, "eRASS1 hash mismatch: stop"
P(f"QW20_GAS_ML_DECIDER{' [K2 TWIN]' if K2 else ''}. eRASS1 sha256 verified; QW19 sample {len(R['sig'])} groups.")
MSUN, G_SI, KPC = Q["MSUN"], Q["G_SI"], Q["KPC"]
j4 = FN.index("F4_quiescent_frac")
Ahalf = (half == "A") & mok & Q["finite"]
F4z = (X_all[:, j4] - X_all[Ahalf, j4].mean()) / X_all[Ahalf, j4].std()
NUIS = X_all[:, iN]                       # F2, F3, F13
use = mok & Q["finite"]


def resid(M, a0):
    return np.log10(R["sig"]) - np.log10((4 / 81 * G_SI * M * MSUN * a0) ** 0.25 / 1e3) - bias


def f4coef(y, M, m):
    X = np.column_stack([np.ones(m.sum()), np.log10(M[m]), np.log10(M[m]) ** 2, NUIS[m], F4z[m]])
    b, *_ = np.linalg.lstsq(X, y[m], rcond=None); return b[-1], b, X

# ---------------------------------------------------------------- match
e = fits.open(ECAT)[1].data
ue = Q["unitvec"](np.asarray(e["RA"], float), np.asarray(e["DEC"], float)); ze = np.asarray(e["BEST_Z"], float)
mg = np.asarray(e["MGAS500"], float)
mg = np.where(mg > 0, mg * 1e11, np.nan)   # D1: MGAS500 = -1 is the catalogue's "not measured" sentinel
T = cKDTree(ue); Ug = Q["unitvec"](R["ra"], R["dec"])
best = {}
for i in np.where(use)[0]:
    DAm = R["DA"][i] / 1e3
    idx = np.array(T.query_ball_point(Ug[i], 2 * np.sin((0.5 / DAm) / 2)), int)
    if len(idx) == 0: continue
    idx = idx[np.abs(ze[idx] - R["zg"][i]) <= 0.01]
    if len(idx) == 0: continue
    d = 2 * np.arcsin(np.clip(np.linalg.norm(ue[idx] - Ug[i], axis=1) / 2, 0, 1)) * DAm * 1e3
    k = idx[np.argmin(d)]; dk = d.min()
    if k not in best or dk < best[k][1]: best[k] = (i, dk)
gi_m = np.array(sorted(v[0] for v in best.values())); ek = {v[0]: k for k, v in best.items()}
Mgas = np.full(len(R["sig"]), np.nan); Mgas[gi_m] = [mg[ek[i]] for i in gi_m]
matched = np.zeros(len(R["sig"]), bool); matched[gi_m] = True
P(f"matched groups (500 kpc, |dz| <= 0.01, one-to-one): {matched.sum()}; finite MGAS500: {int(np.isfinite(Mgas[matched]).sum())}; "
  f"median M_gas/M_* {np.nanmedian(Mgas[matched] / R['Mb'][matched]):.2f}")

results = {}
rng0 = 20
for foot, a0 in Q["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    out = dict(footing=foot, a0=a0)
    Ms, Mg = R["Mb"].copy(), R["Mb"] + np.nan_to_num(Mgas)
    rs, rg = resid(Ms, a0), resid(Mg, a0)
    if K2:
        c1, _, _ = f4coef(rs, Ms, use); rs = rs - c1 * F4z; rg = rg - c1 * F4z
    # ---------- Part 1
    reg = G_SI * Mg * MSUN / (R["rrms"] * KPC) ** 2 < 0.5 * a0
    m1 = matched & reg & np.isfinite(Mgas)
    out["n_matched"] = int(m1.sum()); out["n_matched_before_regime"] = int(matched.sum())
    P(f"Part 1: matched after the regime cut with gas {m1.sum()} (of {matched.sum()})")
    if m1.sum() < 100:
        out["part1"] = "NO-DATA"
    else:
        ss, _, _ = f4coef(rs, Ms, m1); sg, _, _ = f4coef(rg, Mg, m1)
        rng = np.random.default_rng(rng0); idx = np.where(m1)[0]; bs = []
        for _ in range(2000):
            b = rng.choice(idx, len(idx), replace=True); mm = np.zeros(len(m1), int); np.add.at(mm, b, 1)
            w = mm > 0
            # paired bootstrap with multiplicities via row repetition
            rep = np.repeat(np.arange(len(m1)), mm)
            def coef(y, M):
                X = np.column_stack([np.ones(len(rep)), np.log10(M[rep]), np.log10(M[rep]) ** 2, NUIS[rep], F4z[rep]])
                return np.linalg.lstsq(X, y[rep], rcond=None)[0][-1]
            a_, b_ = coef(rs, Ms), coef(rg, Mg); bs.append((a_, b_, a_ - b_))
        bs = np.array(bs); se_s, se_g, se_d = bs.std(0, ddof=1)
        zs, zg, zd = ss / se_s, sg / se_g, (ss - sg) / se_d
        if abs(zg) < 2 and zd >= 2: w1 = "GAS-ABSORBS"
        elif zg >= 3: w1 = "GAS-DOES-NOT-ABSORB"
        else: w1 = "GAS-UNDECIDED"
        out["part1"] = w1
        out["p1"] = dict(s_star=ss, se_star=se_s, z_star=zs, s_gas=sg, se_gas=se_g, z_gas=zg, diff=ss - sg, se_diff=se_d, z_diff=zd)
        P(f"   s_* (stars only) {ss:+.4f} +- {se_s:.4f} (z {zs:+.2f}); s_g (stars + gas) {sg:+.4f} +- {se_g:.4f} (z {zg:+.2f}); "
          f"s_* - s_g {ss-sg:+.4f} +- {se_d:.4f} (z {zd:+.2f})  ->  {w1}")
        if not K2:
            rk = np.random.default_rng(rng0); nab = 0; idxm = np.where(m1)[0]
            for _ in range(200):
                Mg2 = R["Mb"].copy(); Mg2[idxm] = R["Mb"][idxm] + rk.permutation(Mgas[idxm])
                sg2, _, _ = f4coef(resid(Mg2, a0), Mg2, m1)
                nab += (abs(sg2 / se_g) < 2) and ((ss - sg2) / se_d >= 2)
            out["K1"] = dict(gas_absorbs=int(nab), n=200, pass_=bool(nab <= 10))
            P(f"   K1 gas shuffle: GAS-ABSORBS in {nab}/200 -> {'PASS' if nab <= 10 else 'FAIL'}")
    # ---------- Part 2
    def c_of(f):
        M = R["Mb"] * (1 + (f - 1) * X_all[:, j4]); y = resid(M, a0)
        if K2: y = y - c1 * F4z
        return f4coef(y, M, use)[0]
    c1f = c_of(1.0)
    grid = np.arange(1.0, 10.0001, 0.01); fstar = None
    if c1f <= 0: fstar = 1.0
    else:
        prev = c1f
        for f in grid[1:]:
            cf = c_of(f)
            if cf <= 0:
                lo, hi = f - 0.01, f
                while hi - lo > 1e-4:
                    mid = 0.5 * (lo + hi)
                    (hi := mid) if c_of(mid) <= 0 else (lo := mid)
                fstar = hi; break
    w2 = ("ML-CAN-ABSORB" if fstar is not None and fstar <= 1.8 else
          "ML-MARGINAL" if fstar is not None and fstar <= 2.5 else "ML-CANNOT")
    out["part2"] = w2; out["p2"] = dict(c_at_f1=c1f, fstar=fstar if fstar is not None else ">10", c_at_f2=c_of(2.0), c_at_f3=c_of(3.0))
    P(f"Part 2: F4z coefficient at f=1 {c1f:+.4f}, f=2 {out['p2']['c_at_f2']:+.4f}, f=3 {out['p2']['c_at_f3']:+.4f}; "
      f"f* = {fstar if fstar is not None else '> 10'}  ->  {w2}")
    p1 = out["part1"]
    lane = ("SECOND-ARGUMENT-LEAD" if p1 == "GAS-DOES-NOT-ABSORB" and w2 == "ML-CANNOT" else
            "ACCOUNTING" if p1 == "GAS-ABSORBS" or w2 == "ML-CAN-ABSORB" else "OPEN")
    if out.get("K1") and not out["K1"]["pass_"]: lane = "NO VERDICT (K1)"
    out["word"] = lane
    P(f"word ({foot}): {lane}   [part 1 {p1}; part 2 {w2}]")
    results[foot] = out

words = {f: results[f]["word"] for f in results}
if K2:
    lane = "K2 PASS" if all(results[f]["p2"]["fstar"] != ">10" and results[f]["p2"]["fstar"] <= 1.05 for f in results) else "K2 FAIL"
else:
    lane = " / ".join(words[f] for f in ("canonical", "alt"))
P(f"\nLANE: {lane}")
P(f"runtime {time.time()-t0:.0f} s")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
tag = "qw20_k2_twin" if K2 else "qw20_results"
json.dump(dict(lane=lane, footings=results, qw19_commit="daae532928", erass1_sha256=ESHA),
          open(os.path.join(HERE, tag + ".json"), "w"), indent=1,
          default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(LOG) + "\n")
