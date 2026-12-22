#!/usr/bin/env python3
"""TTG1, beside every gate (DEPARTURES.md D5): raw KiDS-Legacy cosmic shear on this theory's own web, with OVL1's reviewed program (its functions are read, never run in place; nothing is written in its folder).
    python3 -B ttg1_shear.py [jobs=4]  -> ttg1_shear.out, .json ; exit 1 if the record's own number does not come back.
R(k, z) = power of the pull on light over power of Newton's pull, from ttg1_web.json (boxes of ttg1_box.py). Beyond z 1.5 the extra dies out by z 2.2 (kind to the theory). Information only; no gate of the seventeen reads it; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REC = os.path.join(HERE, "../OVL1_count_once/ovl1_light.py"); src = open(REC).read(); g = {"__name__": "rec", "__file__": os.path.abspath(REC)}; jobs = int(next((q[5:] for q in sys.argv if q.startswith("jobs=")), 4)); sys.argv = ["x"]; so = sys.stdout; sys.stdout = open(os.devnull, "w")
try: exec(compile(src[:src.index('P("\\n== 1. Known answers")')], REC, "exec"), g)
finally: sys.stdout = so
fit, Rgrid, on, KK, Z, KEEP, ROW, IS, klass, planck, FEET = [g[k] for k in ("fit", "Rgrid", "on", "KK", "Z", "KEEP", "ROW", "IS", "klass", "planck", "FEET")]
OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
WB = json.load(open(os.path.join(HERE, "ttg1_web.json"))); kb = np.log(np.array(WB["k"])); o_ = np.argsort(WB["z"]); zb = np.array(WB["z"])[o_]; keepL = KEEP & np.array([r[4] >= 10 if r[0] == 0 else r[4] >= 60 for r in ROW])
def mine(foot, K=KK, Zg=Z):
    T = np.vstack([np.array(WB[foot])[o_], np.zeros((2, len(kb)))]); zs = np.r_[zb, 2.2, 5.0]; lk = np.log(K); i = np.clip(np.interp(lk, kb, np.arange(len(kb))), 0, len(kb) - 1.001); j = np.clip(np.interp(Zg, zs, np.arange(len(zs))), 0, len(zs) - 1.001); return np.exp(on(T, i, j) * np.where(lk < kb[0], np.exp(2 * (lk - kb[0])), 1.0))
if __name__ == "__main__":
    import multiprocessing as mp
    ONE = np.ones_like(KK); R = {"one": ONE, "first canonical": Rgrid("first", "canonical"), **{f: mine(f) for f in FEET}}
    J = [(n, k) for n in ("one", "first canonical") for k in ("tied",)] + [("one", k) for k in ("free", "wide", "noIA", "large")] + [(f, k) for f in FEET for k in ("tied", "free", "wide", "noIA", "large", "half")]; KW = dict(tied={}, free=dict(free=True), wide=dict(wide=2.0), noIA=dict(ia=False), large=dict(keep=keepL), half={})
    def job(q): n, k = q; return fit(1 + (R[n] - 1) / 2 if k == "half" else R[n], full=k == "tied", **KW[k])
    with mp.get_context("fork").Pool(jobs) as pool: A = dict(zip(J, pool.map(job, J, chunksize=1)))
    P("TTG1 beside every gate: raw cosmic shear (KiDS-Legacy xi+-, 357 points) on this theory's own web. Information only; no gate reads it; footings never pooled; kappa = 1/2 FITTED")
    b = A["one", "tied"]["chi2"]; known = A["first canonical", "tied"]["chi2"] - b; rec = json.load(open(os.path.join(HERE, "../OVL1_count_once/ovl1_light.json")))["first|canonical"]["d"]; check("known_answer", abs(known - rec) < 1.0 and abs(b - 416.5) < 1.0, f"the record's own case comes back: OVL1's first equation, canonical, {known:+.1f} (record {rec:+.1f}); Newton's web chi^2 {b:.1f} (record 416.5)"); RES = {}
    for f in FEET:
        q = A[f, "tied"]; d = q["chi2"] - b; rob = {k: A[f, k]["chi2"] - (A["one", k]["chi2"] if k != "half" else b) for k in ("free", "wide", "noIA", "large", "half")}; med = float(np.median((q["model"] / A["one", "tied"]["model"])[KEEP & (IS == 0)])); w = klass(d, list(rob.values())); RES[f] = dict(d=d, robust=rob, word=w, sigma8=q["sigma8"], free_sigma8=A[f, "free"]["sigma8"], median=med)
        P(f"[{f}] light's power over Newton's at z 0.25: " + ", ".join(f"k {k}: {math.exp(np.interp(math.log(k), kb, np.array(WB[f])[o_][1])):.2f}" for k in (0.1, 0.3, 1, 3)) + f". chi^2 beyond the best with Newton's web {d:+.1f}; " + ", ".join(f"{k} {v:+.1f}" for k, v in rob.items()) + f" -> {w}. Best fit: sigma8 {q['sigma8']:.3f}, log T {q['logT']:.2f}, alignment {q['A']:.2f}; amplitude free: sigma8 {A[f, 'free']['sigma8']:.3f} (the primary CMB wants about 0.81)")
    P(f"checks failed: {BAD}"); json.dump(RES, open(os.path.join(HERE, "ttg1_shear.json"), "w"), indent=1); open(os.path.join(HERE, "ttg1_shear.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
