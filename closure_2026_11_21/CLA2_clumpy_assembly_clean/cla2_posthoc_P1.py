#!/usr/bin/env python3
"""CLA2 post hoc P1 (AMENDMENTS.md P1; POST HOC, reported only, no word): every production run (first run of each
draw, lambda 0 except 9.4 draw 1's graded lambda -0.005 run; N(<r_ta) >= 1000) at its own mass, canonical and alt.
Per group: log10 D_k vs log M_b(run) straight-line fit; D at the target mass from the fit; residual scatter
(16-84 half-width and rms) vs the law's 0.054 dex. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, io, contextlib, math, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]
G = {"__file__": os.path.join(HERE, "cla2_grade.py"), "__name__": "lib"}
src = open(os.path.join(HERE, "cla2_grade.py")).read(); cut = src.index("# ---------------- KA4")
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], G["__file__"], "exec"), G)
DRAWS, load, analyse = G["DRAWS"], G["load"], G["analyse"]
out = []; R = {}
for lM in (9.4, 10.45):
    runs = []
    for s, v in sorted(DRAWS[f"{lM:g}"].items(), key=lambda t: int(t[0])):
        its = v.get("prod_iters", [])
        if not its: continue
        it = next((i for i in its if i["pass"]), its[0])
        if it["N_rta"] < 1000: continue
        runs.append((int(s), load("H", lM, int(s), 44, 1, it["lam"])))
    for z in (0.0, 0.3):
        A = [(s, analyse(r, z)) for s, r in runs]
        for ft in ("canonical", "alt"):
            for k in (2, 3):
                x = np.array([a["lMb"] for _, a in A]); y = np.log10([a["cells"][(ft, k)]["D"] for _, a in A])
                f = np.array([a["cells"][(ft, k)]["f"] for _, a in A])
                b, c = np.polyfit(x, y, 1); res = y - (b * x + c)
                sg = (np.percentile(res, 84) - np.percentile(res, 16)) / 2; rms = np.std(res, ddof=2)
                Dt = 10 ** (b * lM + c)
                R[f"{ft}|{lM}|z{z}|k{k}"] = dict(n=len(x), slope=b, D_at_target=Dt, sigma_1684=sg, rms=rms, logMb_range=[x.min(), x.max()], f_median=float(np.median(f)))
                out.append(f"{ft:9s} logMb {lM:5.2f} z {z} k {k}: n {len(x)} (own logMb {x.min():.2f}-{x.max():.2f}); d log D / d log M_b {b:+.2f}; "
                           f"D at {lM} (fit) {Dt:.3f}; residual sigma(16-84) {sg:.3f} dex, rms {rms:.3f} dex; median f_k {np.median(f):.3f}")
out.append("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
print("\n".join(out)); open(os.path.join(HERE, "cla2_posthoc_P1.out"), "w").write("\n".join(out) + "\n")
json.dump(R, open(os.path.join(HERE, "cla2_posthoc_P1.json"), "w"), indent=1, default=float)
