#!/usr/bin/env python3
"""ARA5 K2 diagnostic, written AFTER K2 failed on the alt footing (post-result, not a check): is the gap between this chain's
alt PQ gamma_inf (1.1762, 4 realisations) and CW1's 1.208 +- 0.007 realisation noise? Runs CW1's alt PQ configuration through
the same pipeline route with 16 fresh N = 30,000 realisations (seed 777) and reports their mean, SD and the SE of the mean.
Reuses ara5.py's definitions (the file is exec'd up to its K0 block; nothing in it is changed)."""
import contextlib, io, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "ara5.py")).read(); src = src[:src.index("# ================================================================ K0")]
ns = {"__file__": os.path.join(HERE, "ara5.py"), "__name__": "ara5_defs"}; exec(compile(src, "ara5.py", "exec"), ns)
wbp = ns["wbp"]; out = []
rng = np.random.default_rng(20261216); pop_m = wbp.make_population(1_000_000, rng, dr4=True)
for foot, a0c, cw in (("alt", 1.1312e-10, (1.208, 0.007)), ("canonical", 9.3603e-11, (1.149, 0.027))):
    with contextlib.redirect_stdout(io.StringIO()): MOD = wbp.model_medians(pop_m, ns["A0"][foot], wbp.GRID, rng)
    eta = ns["eta_newton"](1.9e-10, a0c, ns["nu_cw1"]); sv = ns["Solver"](eta, ns["nu_cw1"]); r2 = np.random.default_rng(777); gs = []
    for k in range(16):
        pp = ns["make_population_x"](81000, r2, dr4=True); keep = r2.permutation(len(pp["s_obs"]))[:30000]; pop = {q: v[keep] for q, v in pp.items()}
        vb = np.sqrt(np.maximum(sv.gamma_avg((pop["g_true"] / a0c) ** -0.5), 0))
        with contextlib.redirect_stdout(io.StringIO()):
            g = wbp.run_fit(np.log10(pop["g_proj"] / ns["A0"][foot]), ns["vt_custom"](pop, vb), MOD, np.random.default_rng(900 + k), "k2")[0]
        gs.append(g)
    gs = np.array(gs); se = gs.std(ddof=1) / 4
    out.append(f"[{foot}] CW1 PQ config, 16 realisations: mean {gs.mean():.4f}, SD {gs.std(ddof=1):.4f}, SE of mean {se:.4f}; "
               f"CW1 {cw[0]} +- {cw[1]} (SD of 4): difference {(gs.mean() - cw[0]):+.4f} = {(gs.mean() - cw[0]) / np.hypot(se, gs.std(ddof=1) / 2):+.2f} "
               f"x the SE of the difference (16 vs 4 realisations); values " + " ".join(f"{v:.4f}" for v in gs))
    print(out[-1], flush=True)
open(os.path.join(HERE, "ara5_k2_diag.out"), "w").write("\n".join(out) + "\nPost-result diagnostic, not a check. kappa = 1/2 FITTED. Footings never pooled.\n")
