#!/usr/bin/env python3
"""SWP1 addendum A, one run: stellar halo with given star counts, mass and anisotropy, 2.2 Gyr with the Magellanic Cloud falling in; dispersions in the bins of arXiv:2612.27403.
  python3 -B swp1a_run.py P10|P15|P20|C  M200/1e11  beta  [stars] [seed]     writes runs/<name>.json
  python3 -B swp1a_run.py merge                                             all of runs/ into runs_all.json, which swp1a_fit.py reads
Runs used: P10, P20 at 4.40, 5.41, 6.60 and C at 5.41, 7.00, 9.00, each at beta 0.25, 0.40, 0.55, 0.70, seeds 11, 22, 33.
Library files beside this one were written by the blind check of 22 December 2026 (known-answer tests there). Each file: dispersions without errors, with 10 % distance errors, with 0.06 mas/yr."""
import glob, json, os, sys, time
import numpy as np
from lmcsim import MW, Force, evolve, initial, observe, datavector, SUN
from mwlib import Formula, BPL
from orblib import place
DENS = {"P10": lambda: Formula(10.), "P15": lambda: Formula(15.), "P20": lambda: Formula(20.), "C": lambda: BPL()}
VSUN = np.array([12.9, 245.6, 7.8]); EPS, MU, V0, MLMC = .10, .06, 237.64, 2.44e11
def with_errors(X, V, eps, mu, rng):
    r, d, l, b, vg, vl, vb = observe(X, V); n = rng.standard_normal((3, len(r))); D2 = d * np.maximum(1 + eps * n[0], .2)
    el = np.array([-np.sin(l), np.cos(l), 0 * l]); eb = np.array([-np.sin(b) * np.cos(l), -np.sin(b) * np.sin(l), np.cos(b)]); ul, ub = VSUN @ el, VSUN @ eb
    q = D2 / d; vl2 = (vl - ul) * q + ul + 4.74 * mu * D2 * n[1]; vb2 = (vb - ub) * q + ub + 4.74 * mu * D2 * n[2]
    los = (X - SUN[:, None]) / d; r2 = np.sqrt(((SUN[:, None] + los * D2) ** 2).sum(0)); return r2, D2, l, b, vg, vl2, vb2
def vec(o, w): return {"|".join(map(str, k)): float(v) for k, v in datavector(o, w)[0].items()}
def mean_var(L): return {k: float(np.sqrt(np.mean([x[k] ** 2 for x in L]))) for k in L[0]}
HERE = os.path.dirname(os.path.abspath(__file__))
def merge():
    R = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(HERE, "runs", "*.json")))]
    for a in R:
        for q in ("plain", "dist", "pm"): a[q] = {k: round(v, 3) for k, v in a[q].items()}
        a.update(M50=round(a["M50"]), V50=round(a["V50"], 3), c=round(a["c"], 4))
    open(os.path.join(HERE, "runs_all.json"), "w").write("[\n" + ",\n".join(json.dumps(a, separators=(",", ":")) for a in R) + "\n]\n"); print(len(R), "runs")
if __name__ == "__main__" and sys.argv[1:] == ["merge"]: merge()
elif __name__ == "__main__":
    name, M, beta = sys.argv[1], float(sys.argv[2]) * 1e11, float(sys.argv[3]); N = int(sys.argv[4]) if len(sys.argv) > 4 else 40000; seed = int(sys.argv[5]) if len(sys.argv) > 5 else 11
    t0 = time.time(); rng = np.random.default_rng([seed, int(M / 1e9), int(1000 * beta), sorted(DENS).index(name)]); mw = MW(M, v0=V0)
    r, vr, v1, v2, w = initial(DENS[name](), mw, beta, N, rng); X, V = place(r, vr, v1, v2, rng); t1 = time.time(); x, v, it = evolve(X, V, Force(mw, MLMC)); q = observe(x, v)
    out = dict(counts=name, M200=M, beta=beta, stars=N, seed=seed, M50=float(mw.M(50.)), V50=float(mw.vc(50.)), c=float(mw.c), plain=vec(q, w), dist=mean_var([vec(with_errors(x, v, EPS, 0., rng), w) for _ in range(3)]), pm=mean_var([vec(with_errors(x, v, 0., MU, rng), w) for _ in range(3)]))
    os.makedirs(os.path.join(HERE, "runs"), exist_ok=True); p = os.path.join(HERE, "runs", f"{name}_{M/1e11:.2f}_{beta:.2f}" + ("" if seed == 11 else f"_s{seed}") + ".json"); json.dump(out, open(p, "w")); print(os.path.basename(p), f"M50 {out['M50']/1e11:.3f}e11  V50 {out['V50']:.1f}  draw {t1-t0:.0f} s, all {time.time()-t0:.0f} s", flush=True)
