#!/usr/bin/env python3
"""O6C1 departure D1 (POST RESULT; DEPARTURE_D1.md committed alone first). Extends the inner 200 kpc cube ladder to
N0 = 1024, 1280, 1536, 2048 with o6c1.py's integrand and rule unchanged (executed from o6c1.py's source); shells k >= 1 at
N = 768 and the surface tail at 12.8 Mpc from the frozen run. Writes o6c1_d1.json; checkpoint o6c1_d1_parts.json.
Changes no frozen word. Adopts nothing."""
import json, os, signal, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "o6c1.py")).read()
G, MSUN, KPC = 6.674e-11, 1.98847e30, 3.0856775814913673e19
ns = dict(np=np, G=G, KPC=KPC, MSUN=MSUN, A0={"canonical": 9.3603e-11, "alt": 1.1312e-10},
          nu=lambda y: 0.5 + np.sqrt(0.25 + 1.0 / y), MA=5e10 * MSUN, MB=5e9 * MSUN, EPS=2 * KPC, LINE=0.01)
ns["xA"] = -40 * KPC * ns["MB"] / (ns["MA"] + ns["MB"]); ns["xB"] = 40 * KPC * ns["MA"] / (ns["MA"] + ns["MB"])
exec(src[src.index("def body"):src.index("OUT = {")], ns)
exec(src[src.index("def rule"):src.index('say("=== words")')], ns)
A0 = ns["A0"]
main = json.load(open(os.path.join(HERE, "o6c1.json")))
P = json.load(open(os.path.join(HERE, "o6c1_parts.json")))
FA = main["FA_frozen"]
PF = os.path.join(HERE, "o6c1_d1_parts.json")
D = json.load(open(PF)) if os.path.exists(PF) else {}
def save():
    json.dump(D, open(PF + ".tmp", "w")); os.replace(PF + ".tmp", PF)
signal.signal(signal.SIGTERM, lambda s, f: (save(), sys.exit(143)))
t0 = time.time()
NEW = [1024, 1280, 1536, 2048]
for N in NEW:
    if str(N) not in D:
        o, _, _ = ns["cube_sum"](200 * KPC, N, None, False)
        D[str(N)] = o; save()
    print("inner cube N0 =", N, {fo: f"{D[str(N)][fo] / FA[fo]:+.4e}" for fo in A0}, f"[{time.time() - t0:.0f} s]", flush=True)
OUT = {}
for fo in A0:
    shells = sum(P[f"prim|768|{k}"]["o6a"][fo] for k in range(1, 7))
    tail = -main["surface"][fo][6]["FS_over_FA"] * FA[fo]
    inner = {N: P[f"prim|{N}|0"]["o6a"][fo] for N in (128, 192, 256, 384, 512, 768)}
    inner.update({N: D[str(N)][fo] for N in NEW})
    Ns = sorted(inner)
    R = {N: (inner[N] + shells + tail) / FA[fo] for N in Ns}
    r = ns["rule"](R, Ns)
    S200 = main["surface"][fo][0]["FS_over_FA"]
    k6 = abs(inner[Ns[-1]] / FA[fo] - S200) < 0.1 * r["dist_to_line"]
    w = ns["word"](r, main["words"][fo]["box_ok"] and k6, main["controls_ok"])
    # information (Neon via the sending session): fits of the box-only continuum value F_S(L)/|F_A|
    L = np.array([row["L_kpc"] for row in main["surface"][fo]], float); F = np.array([abs(row["FS_over_FA"]) for row in main["surface"][fo]])
    c1 = float(np.sum(F / L) / np.sum(1 / L**2)); res1 = float(np.max(np.abs(c1 / L - F) / F))
    p = float(np.polyfit(np.log(L), np.log(F), 1)[0])
    OUT[fo] = {"R_ladder": {str(n): R[n] for n in Ns}, "rule": r, "K6_inner_vs_surface": [inner[Ns[-1]] / FA[fo], S200],
               "K6_pass": bool(k6), "D1_word": w, "info_boxonly_1_over_R_coef_kpc": c1, "info_1_over_R_max_rel_resid": res1,
               "info_boxonly_logslope": p}
    print(fo, "R6 ladder:", {n: f"{R[n]:+.3e}" for n in Ns})
    print(fo, f"  D1: R_inf {r['R_inf']:+.3e} +- {r['sigma']:.1e} fit {r['fit']} steps {r['steps']} -> {w}")
    print(fo, f"  info: box-only |F_S(L)|/|F_A| log-slope {p:.3f}; best 1/R fit max rel resid {res1:.2f}")
json.dump(OUT, open(os.path.join(HERE, "o6c1_d1.json"), "w"), indent=1, default=str)
