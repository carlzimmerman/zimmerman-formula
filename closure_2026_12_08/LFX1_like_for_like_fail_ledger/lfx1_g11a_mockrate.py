#!/usr/bin/env python3
"""LFX1 departure D1 (POST HOC, information only): the planted-mock control of lfx1_g11a.py read 13 of 20 PASS against
its frozen line of 15. This measures the grader's pass rate on a TRUE model (L0 CENTRAL + B21 covariance noise) over
1000 seeds, and the same for form B's ISO1 CENTRAL model, with KRR1's grade function exec'd read-only.
  nice -n 15 python3 -I -B lfx1_g11a_mockrate.py -> lfx1_g11a_mockrate.out / .json
Changes no word. kappa = 1/2 and 5.41 FITTED."""
import json, os, sys, contextlib, io
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
KRR = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py")
src = open(KRR).read(); cut = src.index("# ---------------- SLS1 neighbour counts")       # data, covariance, groups, grade only
NS = {"__file__": KRR, "__name__": "krr1_lib"}; _a = sys.argv; sys.argv = [KRR]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], KRR, "exec"), NS)
sys.argv = _a
J = json.load(open(os.path.join(HERE, "lfx1_g11a.json"))); OUT = []; RES = {}
L = np.linalg.cholesky(NS["COV"])
for f in ("canonical", "alt"):
    m = np.asarray(J["L0_central_model"][f]); rng = np.random.default_rng(20261208)
    n = sum(bool(NS["grade"](m, data=m + L @ rng.standard_normal(60))["pass_"]) for _ in range(1000))
    rng2 = np.random.default_rng(20261208); n20 = sum(bool(NS["grade"](m, data=m + L @ rng2.standard_normal(60))["pass_"]) for _ in range(20))
    RES[f] = dict(pass_rate_1000=n / 1000, first20=n20)
    s = f"[{f}] true-model pass rate of KRR1's grade (every group within 2 sigma and chi2 p >= 0.01): {n} / 1000 = {n / 1000:.3f}; first 20 seeds {n20} (lfx1_g11a.out: 13)"
    print(s); OUT.append(s)
open(os.path.join(HERE, "lfx1_g11a_mockrate.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RES, open(os.path.join(HERE, "lfx1_g11a_mockrate.json"), "w"), indent=1)
