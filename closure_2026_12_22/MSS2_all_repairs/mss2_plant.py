#!/usr/bin/env python3
"""MSS2 check MB4 (FROZEN_CRITERIA.md): mock companion speeds with the law's own spread for a planted N, on the real hosts, distances and background shares, through LVM1's motion side as repaired (R5) and with the old average. Also: the edited sample() with the old rule gives the old hosts and pairs back. Real speeds enter only through the background share per ring; no width is printed. python3 -W ignore -B mss2_plant.py -> mss2_plant.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json; sys.dont_write_bytecode = True
from mss2_build import REPO, SR, X, C22, LANES, HERE
REAL, HOME = REPO, HERE      # lvm1_motion's own REPO is the copy (DEPARTURES D2)
sys.path.insert(0, os.path.join(SR, C22, LANES[1])); from lvm1_motion import *; assert REPO_ == SR; from multiprocessing import Pool; O = []
def P(s): print(s, flush=True); O.append(s)
MG = np.linspace(10.9, 11.3, 9)
def job(a): return one(a)[0]
if __name__ == "__main__":
    c, p = load(), table(); S = sample(c, p, R=(30., 450.)); w0 = cellw(S, draws(S, 0, None)[0]); nh = np.bincount(S["i"], minlength=len(S["ok"])); rk = np.clip(np.searchsorted(ED, S["R"], side="right") - 1, 0, 9); rng = np.random.default_rng(77); pool = Pool(3); ok = True
    P("MSS2 MB4, the law's average. kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    for q, sel, N in (("red", S["red"][S["i"]], 2.9), ("blue", ~S["red"][S["i"]], 1.2)):
        i, R, dv, r = S["i"][sel], S["R"][sel], S["dv"][sel], rk[sel]; lm = S["lm"][i]; V = Vh(lm, "canonical"); w = (w0[i] / nh[i])[None]; w = w * (len(i) / w.sum()); k = R < 300; g4 = np.clip(np.searchsorted(RG, R[k], side="right") - 1, 0, 3)
        fl = lambda d: np.array([fit(d[r == t] / V[r == t], V[r == t], 2000., w[:, r == t], np.zeros((r == t).sum(), int), 1)[1][0, 0] for t in range(10)]); n_ = np.array([w[0, r == t].sum() for t in range(10)]); F = fl(dv); npf = nprof(n_ * (1 - F), ED); T = np.array([np.interp(np.log(R), np.log(SX), slos(a_law(N * 10 ** m, 0., A0["canonical"]), npf, 0.)) for m in MG]); j = np.clip(((lm - MG[0]) / (MG[1] - MG[0])).astype(int), 0, len(MG) - 2); t_ = (lm - MG[j]) / (MG[1] - MG[0]); sg = T[j, np.arange(len(R))] * (1 - t_) + T[j + 1, np.arange(len(R))] * t_; jobs = []
        for _ in range(60):
            v = rng.normal(0, 1, len(R)) * sg; bad = np.abs(v) > 2000
            while bad.any(): v[bad] = rng.normal(0, 1, bad.sum()) * sg[bad]; bad = np.abs(v) > 2000
            v = np.where(rng.random(len(R)) < F[r], rng.uniform(-2000, 2000, len(R)), v); s, _f = fit(v[k] / V[k], V[k], 2000., w[:, k], g4, 4); G_ = fl(v); jobs += [(s[0], n_ * (1 - G_), R[k], lm[k], w[0, k] * np.maximum(1 - G_[r[k]], .02), False, 0.), (s[0], n_ * (1 - G_), R[k], lm[k], w[0, k], False, 0.)]
        a = np.array(pool.map(job, jobs, chunksize=4)).reshape(60, 2) / N; m, e = a.mean(0), a.std(0) / 60 ** .5; g = abs(m[0] - 1) < .05; ok &= g; P(f"MB4 {q}: planted N {N}; back over planted {m[0]:.3f} +- {e[0]:.3f} (scatter {a[:, 0].std():.2f}) repaired, {m[1]:.3f} +- {e[1]:.3f} with the old average: {'PASS' if g else 'FAIL'}")
    z = lambda n: {k: v for k, v in np.load(os.path.join(X, "rbs1", n)).items()}; c0, p0 = z("cat.npz"), z("pairs.npz"); A = sample(c0, p0, by="mag"); import importlib.util as il; sp = il.spec_from_file_location("old_lib", os.path.join(REAL, C22, LANES[0], "rbs1_lib.py")); m = il.module_from_spec(sp); sp.loader.exec_module(m); assert m.HERE.startswith(os.path.join(REAL, C22)); B = m.sample(c0, p0); same = all(np.array_equal(A[k], B[k]) for k in ("ok", "red", "i", "j", "R", "dv", "dl")); B2 = m.sample(c0, p0, by="mass"); A2 = sample(c0, p0); same2 = all(np.array_equal(A2[k], B2[k]) for k in ("ok", "red", "i", "j", "R", "dv", "dl")); ok &= same and same2; P(f"edited sample() on the published tables: old rule gives the published hosts and pairs {'back' if same else 'NOT back'}, the rule by star mass gives RBS1's own such row {'back' if same2 else 'NOT back'}: {'PASS' if same and same2 else 'FAIL'}")
    P(f"MB4 {'PASS' if ok else 'FAIL'}"); open(os.path.join(HOME, "mss2_plant.out"), "w").write("\n".join(O) + "\n")
