#!/usr/bin/env python3
"""SLQ1, raw KiDS-Legacy cosmic shear (357 points) for every amount, reach and place: OVL1's fit, functions executed unchanged.
    nice -n 10 python3 -W ignore -B slq1_shear.py known|main|kind|MUTATE [half=2]   -> slq1_shear_<step>.json, .out       (slq1_count.py first; kind needs slq1_rows.json)
d = chi2 beyond the best with Newton's web. Every case gets d; the six robust tests only where d is under 9 (d of 4 or more misses the line whatever they say); with the amplitude free also where d is under 60. kind: the kinder readings of criteria section 7.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OV = os.path.join(HERE, "..", "OVL1_count_once"); EXT = os.path.join(HERE, "..", "..", "_external_data", "slq1"); STEP = sys.argv[1]; HALF = 2 if "half=2" in sys.argv else 1; sys.argv = [sys.argv[0]]; s = open(os.path.join(OV, "ovl1_light.py")).read(); G = {"__file__": os.path.join(OV, "ovl1_light.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('P("\\n== 1. Known answers")')], "ovl1_light.py", "exec"), G)
fit, klass, KEEP, KK, Z, on, IS, ROW = (G[k] for k in ("fit", "klass", "KEEP", "KK", "Z", "on", "IS", "ROW")); ONE = np.ones_like(KK); KL_ = KEEP & np.array([r[4] >= 10 if r[0] == 0 else r[4] >= 60 for r in ROW]); C = json.load(open(os.path.join(HERE, "slq1_count_MUTATE.json" if STEP == "MUTATE" else "slq1_count.json")))
OUT, BAD = [], []
def P(q=""): print(q, flush=True); OUT.append(str(q))
def check(n, ok, m): P(f"{'PASS' if ok else 'FAIL'} {n}: {m}"); BAD.extend([] if ok else [n])
def grid(T, k, zs): T = np.vstack([np.array(T), np.zeros((2, len(k)))]); zs = np.r_[zs, 2.2, 5.0]; i = np.clip(np.interp(np.log(KK), np.log(k), np.arange(len(k))), 0, len(k) - 1.001); j = np.clip(np.interp(Z, zs, np.arange(len(zs))), 0, len(zs) - 1.001); return np.exp(on(T, i, j))
def R_of(key):
    if key == "one": return ONE
    if key.startswith("v4|"):                                                                               # OVL1's fourth version in its galaxies, from its stored webs, joined as ovl1_placed.py joins them
        f = key[3:]; q = json.load(open(os.path.join(OV, "ovl1_placed_solves.json"))); kk = np.geomspace(0.004, 200, 160); zz = (0.0, 0.15, 0.3, 0.5, 0.75, 1.1); at = lambda t, cap: np.interp(np.log(np.minimum(kk, cap)), np.log(t["k"]), np.log(np.maximum(t["R"], 1e-3))); g = lambda b, sd, z: q[f"{f}_{b}_{sd}_{z:g}_rms_128_long"]; return grid([np.mean([np.where(kk >= 0.3, at(g(40, sd, z), 6.0), at(g(120, sd, z), 3.0)) for sd in (11, 12)], 0) for z in zz], kk, zz)
    if key.endswith("|web"): w = C["web"][key]; k = np.array(w["k"]); kk = np.geomspace(0.004, 200, 160); return grid([np.where(kk < k[0], l[0] * (kk / k[0]) ** 2, np.interp(np.log(np.minimum(kk, 2.0)), np.log(k), l)) for l in map(np.array, w["lnR"])], kk, w["z"])
    return grid(C["T"][key], np.array(C["k"]), np.array(C["z"]))
KW = dict(free=dict(free=True), wide=dict(wide=2.0), noIA=dict(ia=False), large=dict(keep=KL_)); BF = os.path.join(EXT, "shear_base.json")
if not os.path.exists(BF): json.dump(dict(tied=fit(ONE)["chi2"], **{k: fit(ONE, **v)["chi2"] for k, v in KW.items()}), open(BF, "w"))
B = json.load(open(BF)); M0 = fit(ONE, full=True)["model"]
def grade(key):
    R = R_of(key); q = fit(R, full=True); d = q["chi2"] - B["tied"]; o = dict(d=d, sigma8=q["sigma8"], logT=q["logT"], A=q["A"]); med = float(np.median((q["model"] / M0)[KEEP & (IS == 0)])); o["median"] = med
    if STEP in ("known", "MUTATE"): o["word"] = "-"; return o
    if d >= 9:
        o["word"] = "MISSED"
        if d < 60: o["free"] = fit(R, free=True)["chi2"] - B["free"]
        return o
    sc = max(med, 1.0) ** 2; o["robust"] = dict({k: fit(R, **v)["chi2"] - B[k] for k, v in KW.items()}, half=fit(1 + (R - 1) / 2)["chi2"] - B["tied"], cov=fit(R, scale=sc)["chi2"] - fit(ONE, scale=sc)["chi2"]); o["word"] = klass(d, list(o["robust"].values())); return o
def run(keys):
    """one case after the other (a forked pool hangs here); every answer is kept in scratch at once, so a second process may take the other half (half=2 starts from the end)"""
    cf = os.path.join(EXT, f"shear_{STEP}.jsonl"); have = lambda: {k: v for k, v in map(json.loads, open(cf))} if os.path.exists(cf) else {}
    for k in keys[::-1] if HALF == 2 else keys:
        if k in have(): continue
        v = grade(k); open(cf, "a").write(json.dumps([k, v]) + "\n"); print("   ", k, f"d {v['d']:+.1f}", v["word"], flush=True)
    A = have(); return {k: A[k] for k in keys}
line = lambda k, v: f"{k:28s} d {v['d']:+7.1f} {v['word']:10s} sigma8 {v['sigma8']:.3f}, log T {v['logT']:.2f}, alignment {v['A']:+.2f}, xi+ {v['median']:.2f} of Newton's; " + (f"amplitude free {v['free']:+.1f}" if "free" in v else "robust " + ", ".join(f"{a} {b:+.1f}" for a, b in v["robust"].items()) if "robust" in v else "")
if __name__ == "__main__":
    P(f"SLQ1 cosmic shear, step {STEP}. d = chi2 beyond Newton's web with full lumps ({B['tied']:.1f}). Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); F = ("canonical", "alt")
    if STEP in ("known", "MUTATE"):
        K = ["one"] + [f"v4|{f}" for f in F] * (STEP == "known") + [f"{f}|OVL1|{r}" for f in F for r in (500, 1000)]; A = run(K); [P(line(k, v)) for k, v in A.items()]; check("KA1 Newton", abs(B["tied"] - 416.5) < 1 and abs(A["one"]["d"]) < 0.01, f"{B['tied']:.2f} (416.5)"); ref = {"v4|canonical": 1.1, "v4|alt": 2.8, "canonical|OVL1|500": 2.0, "canonical|OVL1|1000": 9.4, "alt|OVL1|500": 2.6, "alt|OVL1|1000": 12.2}
        for k in K[1:]: check(f"KA {k}", abs(A[k]["d"] - ref[k]) < (0.3 if k[:2] == "v4" else 0.5), f"d {A[k]['d']:+.2f} (record {ref[k]:+.1f})")
        P(f"known answers failed: {BAD}")
    elif STEP == "main": A = run([k for k in C["T"] if k.count("|") == 3 and "OVL1" not in k] + list(C["web"])); [P(line(k, v)) for k, v in A.items()]
    else:
        Q = json.load(open(os.path.join(HERE, "slq1_rows.json"))); K = []
        for f in F:
            c = [(k, v) for k, v in Q.items() if k.startswith(f + "|") and k.count("|") == 3 and not k.endswith("None")]; good = [k for k, v in c if v["G11a"] <= 73.68 and v["G10a"] <= 0.066 and v["MW"]["with"] != "FAILS"]; pick = good or [k for k, v in sorted(c, key=lambda t: t[1]["G11a"])[:3]]; P(f"[{f}] pairs that meet G11a, rotation and the Milky Way: {good or 'none; the three with the lowest G11a are taken: ' + ', '.join(pick)}"); K += [k + t for k in pick for t in ("|hot", "|narrow", "|diff")]
        A = run(K); [P(line(k, v)) for k, v in A.items()]
    json.dump(dict(A, bad=BAD), open(os.path.join(HERE, f"slq1_shear_{STEP}.json"), "w"), indent=0); open(os.path.join(HERE, f"slq1_shear_{STEP}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
