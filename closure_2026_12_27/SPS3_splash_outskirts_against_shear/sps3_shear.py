#!/usr/bin/env python3
"""SPS3: raw KiDS-Legacy cosmic shear (357 points) against SPS1's action with the law on the host's whole mass outside its splashback radius (FROZEN_CRITERIA.md).
    python3 -B sps3_shear.py [jobs=4] [--zero-extra | --calm-inside] [only=head]  -> sps3_shear.out/.json, sps3_shear_zero_extra.*, sps3_shear_calm_inside.*
The likelihood is TTG1's route: ttg1_shear.py (and through it OVL1's ovl1_light.py) exec'd read-only; nothing is written in their folders. R(k, z) from sps3_lib.R_table.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.interpolate import RegularGridInterpolator
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
ZERO, CALM = "--zero-extra" in sys.argv, "--calm-inside" in sys.argv; jobs = int(next((q[5:] for q in sys.argv if q.startswith("jobs=")), 4)); ONLYHEAD = "only=head" in sys.argv
TAG = "_zero_extra" if ZERO else "_calm_inside" if CALM else ""
TT = os.path.join(HERE, "../../closure_2026_12_22/TTG1_three_theory_gates/ttg1_shear.py"); src = open(TT).read(); g = {"__name__": "ttg1_rec", "__file__": os.path.abspath(TT)}
argv = sys.argv; sys.argv = ["x"]; so = sys.stdout; sys.stdout = open(os.devnull, "w")
try: exec(compile(src, TT, "exec"), g)
finally: sys.stdout = so; sys.argv = argv
fit, KK, Z, KEEP, ROW, IS, klass, mine, FEET = [g[k] for k in ("fit", "KK", "Z", "KEEP", "ROW", "IS", "klass", "mine", "FEET")]
import sps3_lib as L
OUT, BAD, T0 = [], [], time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
WORD = {"EXCLUDED": "EXCLUDED", "TENSION": "STRAINED", "CONSISTENT": "ALLOWED", "NOT DIAGNOSTIC": "CANNOT TELL"}
kk = np.geomspace(1e-3, 100, 70); zz = np.r_[0.01, 0.05, np.arange(0.1, 1.51, 0.1), 1.75, 2.0, 2.5, 3.0, 3.5]
def to_grid(T):
    f = RegularGridInterpolator((zz, np.log(kk)), T, bounds_error=False, fill_value=None)
    lk = np.clip(np.log(KK), np.log(kk[0]), np.log(kk[-1])); zg = np.broadcast_to(np.clip(Z, zz[0], zz[-1]), KK.shape)
    return np.exp(f(np.stack([zg.ravel(), lk.ravel()], 1)).reshape(KK.shape))
keepL = KEEP & np.array([r[4] >= 10 if r[0] == 0 else r[4] >= 60 for r in ROW])
KW = dict(tied={}, free=dict(free=True), wide=dict(wide=2.0), noIA=dict(ia=False), large=dict(keep=keepL), half={})
def job(q):
    name, k, R = q; return name, k, fit(1 + (R - 1) / 2 if k == "half" else R, **KW[k])
if __name__ == "__main__":
    import multiprocessing as mp
    P(f"SPS3{TAG}: raw KiDS-Legacy xi+- ({int(KEEP.sum())} points) against SPS1's action, the law on the host's whole mass outside r_sp. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
    sets = [("head", {})] if (ONLYHEAD or ZERO or CALM) else [("head", {})] + list(L.VARIANTS.items())
    extra = dict(zero=True) if ZERO else dict(calm_inside=True) if CALM else {}
    RT, INFO = {}, {}
    for name, opt in sets:
        for f in FEET:
            T, info = L.R_table(f, kk, zz, **opt, **extra); RT[name, f] = T; INFO[name, f] = info
            P(f"[{f}] {name} {opt or 'headline'}: R at z 0.3: " + ", ".join(f"k {k} {math.exp(np.interp(math.log(k), np.log(kk), T[np.argmin(abs(zz - 0.3))])):.2f}" for k in (0.01, 0.1, 0.3, 1, 3)) + f"; at z 1.0, k 0.3: {math.exp(np.interp(math.log(0.3), np.log(kk), T[np.argmin(abs(zz - 1.0))])):.2f}; diemer20 fall-backs {sum(i['fallback'] for i in info)}")
    ONE = np.ones_like(KK); J = [("one", k, ONE) for k in KW if k != "half"]
    if not (ZERO or CALM): J += [(f"ttg1|{f}", "tied", mine(f)) for f in FEET]
    for (name, f), T in RT.items():
        R = to_grid(T); J += [(f"{name}|{f}", k, R) for k in (KW if name == "head" or not (ZERO or CALM) else ("tied",))]
    if ZERO: check("K5_zero", all(float(np.max(abs(to_grid(T) - 1))) < 1e-10 for T in RT.values()), "extra set to zero: R = 1 everywhere to 1e-10")
    with mp.get_context("fork").Pool(jobs) as pool: A = {(n, k): v for n, k, v in pool.map(job, J, chunksize=1)}
    b = A["one", "tied"]["chi2"]; check("K1", abs(b - 416.5) < 1.0, f"R = 1: Newton's web chi2 {b:.1f} (record 416.5)")
    RES = {"newton_chi2": b}
    if not (ZERO or CALM):
        for f, rec in (("canonical", 458.3), ("alt", 501.5)): d = A[f"ttg1|{f}", "tied"]["chi2"] - b; RES[f"ttg1|{f}"] = d; check(f"K2_{f}", abs(d - rec) < 1.0, f"TTG1's own R gives back {d:+.1f} (record {rec:+.1f})")
    for (name, f) in RT:
        q = A[f"{name}|{f}", "tied"]; d = q["chi2"] - b
        if (f"{name}|{f}", "free") in A:
            rob = {k: A[f"{name}|{f}", k]["chi2"] - (A["one", k]["chi2"] if k != "half" else b) for k in ("free", "wide", "noIA", "large", "half")}; w = WORD[klass(d, list(rob.values()))]
        else: rob, w = {}, ("EXCLUDED" if d >= 9 else "STRAINED" if d >= 4 else "ALLOWED")
        RES[f"{name}|{f}"] = dict(d=d, robust=rob, word=w, sigma8=q["sigma8"], logT=q["logT"], A=q["A"], vs_ttg1=d - (458.3 if f == "canonical" else 501.5), free_sigma8=A.get((f"{name}|{f}", "free"), {}).get("sigma8"))
        P(f"[{f}] {name}: d {d:+.1f} (vs TTG1 full-everywhere {d - (458.3 if f == 'canonical' else 501.5):+.1f}); " + ", ".join(f"{k} {v:+.1f}" for k, v in rob.items()) + f" -> {w}. Best fit sigma8 {q['sigma8']:.3f}, log T {q['logT']:.2f}, alignment {q['A']:.2f}" + (f"; amplitude free sigma8 {RES[f'{name}|{f}']['free_sigma8']:.3f}" if rob else ""))
    if ZERO: check("MUT_zero", all(abs(RES[f"head|{f}"]["d"]) < 0.05 for f in FEET), "zero extra: d back to 0 on both footings")
    if not (ZERO or CALM):
        for f in FEET:
            ws = {n: RES[f"{n}|{f}"]["word"] for n, _ in sets}; RES[f"fragile|{f}"] = sorted({n for n, w in ws.items() if w != ws["head"]}); P(f"[{f}] headline word {ws['head']}; variants with another word: {RES[f'fragile|{f}'] or 'none'}; smallest d over variants {min(RES[f'{n}|{f}']['d'] for n, _ in sets):+.1f}")
    P(f"checks failed: {BAD}; {time.time() - T0:.0f} s")
    json.dump(RES, open(os.path.join(HERE, f"sps3_shear{TAG}.json"), "w"), indent=1, default=float); open(os.path.join(HERE, f"sps3_shear{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
