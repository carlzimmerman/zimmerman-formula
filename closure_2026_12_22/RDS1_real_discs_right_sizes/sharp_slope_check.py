"""RDS1, addendum A2: exact slopes of the likelihood against finite steps, and the one made-up sky made with the committed first version (sent on the command line) against this version. python3 -B sharp_slope_check.py <old npz>"""
import sys, runpy, numpy as np, os, time; from scipy.optimize import approx_fprime; old = np.load(sys.argv[1])["R"][0]; t = time.time(); sys.argv = ["rds1_sharp.py", "mock", "canonical", "table", "live2", "0", "60"]
try: runpy.run_path("rds1_sharp.py", run_name="x")
except SystemExit: pass
new = np.load("../../_external_data/rds1/sharp_mock_canonical_table_live2_0.2_0.5_1.0_0.npz")["R"][0]; print("T of the first version", old[1:].round(3)); print("T of this version     ", new[1:].round(3)); print("largest difference", np.abs(old - new).max().round(3), "PASS" if np.abs(old - new).max() < 0.1 else "FAIL", f"[{time.time()-t:.0f} s]")
rng = np.random.default_rng(1); n = 300; LG = lambda r, v: -0.5 * (r * r / v + np.log(2 * np.pi * v))
src = open("rds1_sharp.py").read(); g = {}; exec("import numpy as np, math\nfrom scipy.optimize import minimize\nLG = lambda r, v: -0.5 * (r * r / v + np.log(2 * np.pi * v))\n" + src[src.index("class Sky:"):src.index("if mode == \"mock\":\n    c0")], g)
S = g["Sky"](rng.normal(size=n) * 1e-3, np.full(n, 3e-4), rng.normal(size=(n, 120)) * 5e-4, np.ones(n, bool)); S.G = S.G.astype(np.float64)
for A in (0, 1.0): p = np.array([0.7, -2.0, -5.4, -7.0, -6.8, -6.9, -7.1]); f = [(S.nll(p + h, A)[0] - S.nll(p - h, A)[0]) / 0.02 for h in 0.01 * np.eye(7)]; x = S.nll(p, A)[1]; print(f"A {A}: slopes over finite steps {np.round(x / np.array(f), 3)}", "PASS" if np.allclose(x, f, rtol=0.02, atol=0.02) else "FAIL")
