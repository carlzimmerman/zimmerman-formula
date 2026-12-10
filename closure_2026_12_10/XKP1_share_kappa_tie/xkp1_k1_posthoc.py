#!/usr/bin/env python3
"""XKP1 K1 POST HOC (DEPARTURES.md D3): the frozen K1 (100 planted worlds, line 95/100) read 91/100. This diagnostic re-runs the
same planted world 1000 times (seed 20261211) to measure the estimator's coverage and bias; it changes no frozen word."""
import os, sys, math, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "xkp1_core.py")).read(); cut = src.index("# ---------------- K1")
ns = {"__file__": os.path.join(HERE, "xkp1_core.py")}
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], "xkp1_core_prefix", "exec"), ns)
rng = np.random.default_rng(20261211); S0 = ns["S0"]; a0t = ns["c"] * ns["Hsi"](ns["H0P"]) / math.sqrt(2 * math.pi * ns["XPL"])
Mb = np.array([(0.5 * r["L"] + 1.33 * r["MHI"]) * 1e9 for r in S0]); ok = 0; d = []
for it in range(1000):
    lv = (np.log10(ns["G"] * Mb * ns["MSUN"] * a0t) + rng.normal(0, ns["F0"]["sint"], len(Mb)) + rng.normal(0, ns["s0"])) / 4
    yy, ss = ns["loga0"](S0, V=10 ** lv / 1e3); F = ns["mlfit"](yy, ss); X = ns["xpred"](10 ** F["mean"], ns["H0P"])
    sk = X * math.sqrt((2 * F["se"] * math.log(10)) ** 2 + (2 * ns["sH0P"] / ns["H0P"]) ** 2); ok += abs(X - ns["XPL"]) <= 2 * math.hypot(sk, ns["sXPL"])
    d.append(F["mean"] - math.log10(a0t))
L = [f"K1 post hoc, 1000 planted worlds: {ok}/1000 within 2 sigma (coverage {ok / 10:.1f} %); log a0 bias {np.mean(d):+.4f} dex, spread {np.std(d):.4f} dex"
     f" (quoted stat {ns['F0']['se']:.4f})"]
print(L[0]); open(os.path.join(HERE, "xkp1_k1_posthoc.out"), "w").write(L[0] + "\nexit 0\n")
json.dump(dict(within=int(ok), n=1000, bias=float(np.mean(d)), spread=float(np.std(d))), open(os.path.join(HERE, "xkp1_k1_posthoc.json"), "w"), indent=1)
