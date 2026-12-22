#!/usr/bin/env python3
"""CFF1 second pass: KA2 (solutions through the real graders), many starts, sweeps, chi-square, per-sample asks and data-only conflicts.
    python3 -I cff1_final.py PART      PART = starts | sweeps | rest        -> cff1_<part>.out, tmp/<part>.json      adopts nothing."""
import json, math, os, sys, importlib.util
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__)); s_ = importlib.util.spec_from_file_location("s", os.path.join(HERE, "cff1_solve.py")); S = importlib.util.module_from_spec(s_); s_.loader.exec_module(S)
PART = sys.argv[1]; OUT = []; J = S.J; NODES, NK, HS, HH = S.NODES, S.NK, S.HS, S.HH; R = {}
def P(s=""): print(s, flush=True); OUT.append(s)
SOL = J("cff1.json")["sol"]; M = S.Model()
if PART == "starts":
    best = []
    for sd in range(4): best.append(S.minimax(M, "A", starts=10, seed=50 + sd)[0])
    P(f"class A, 40 starts in four batches: t* {' '.join(f'{x:.3f}' for x in best)}"); R["A40"] = best
    n2 = np.arange(12.2, 14.61, 0.4); P(f"nodes every 0.4 dex: A {S.minimax(M, 'A', nodes=n2, starts=6)[0]:.3f}, C {S.minimax(M, 'C', nodes=n2, starts=6)[0]:.3f}")
elif PART == "sweeps":
    for lab, k, h in (("KiDS-1000 for Legacy", "K", "G0"), ("GDC1 calibrated gas (KiDS and HSC)", "C", "Gcal"), ("HSC gas -0.092 dex (deep eFEDS)", "L", "Gdeep")):
        m = S.Model(k, h); a, l = S.minimax(m, "A", starts=6); c = S.minimax(m, "C", starts=4)[0]; P(f"{lab}: class A t* {a:.2f} -> {'A FUNCTION EXISTS' if a <= 2 else 'NO FUNCTION OF THE BARYONS PASSES'}; class C {c:.2f}; record {np.abs(m.score(np.ones(NK))).max():.2f}"); R[lab] = [a, c]
else:
    for c in ("A", "C"):
        d = J("cache", f"L_sol{c}.json"); lam = np.array(SOL[c][1]); s = M.score(lam); i = 0; dz = []
        for h in HS:
            for k in M.keys: dz.append(d["cells"]["canonical"][HH[h]][k]["Z"] - s[i]); i += 1
        x = d["xcop"]["canonical"]["mean"] / 0.025 - s[-1]; full = s.copy(); full[: len(dz)] += dz; full[-1] += x; j = int(np.argmax(np.abs(full)))
        P(f"KA2 class {c}: real KiDS grader minus fast evaluator, largest {max(map(abs, dz)):.3f} in Z; X-COP {x:+.3f}; largest score with the real values {np.abs(full).max():.2f} ({M.lab[j][0]} {M.lab[j][1]}); X-COP rms {d['xcop']['canonical']['rms']:.3f} (line 0.10): {'PASS' if max(max(map(abs, dz)), abs(x)) <= .1 else 'OUTSIDE 0.10'}"); R[f"KA2{c}"] = [max(map(abs, dz)), x, float(np.abs(full).max())]
    # one number per independent sample, h 0.672
    pick = [i for i, (n, q) in enumerate(M.lab) if (n == "KiDS" and q in ("G-OUT-M1 h0.672", "G-OUT-M2 h0.672", "G-OUT-M3 h0.672")) or (n == "HSC" and q == "outer h0.672") or (n not in ("KiDS", "HSC") and ("h0.672" in q or n == "X-COP"))]; P("\nchi-square over one number per independent sample: " + ", ".join(f"{M.lab[i][0]} {M.lab[i][1].split(' h')[0]}" for i in pick)); f = lambda l: float((M.score(l)[pick] ** 2).sum())
    P(f"  record (lambda = 1): {f(np.ones(NK)):.1f} for {len(pick)} numbers, p {chi2.sf(f(np.ones(NK)), len(pick)):.1e}")
    g = lambda a: f(np.full(NK, a[0])); q = minimize(g, [1.2], method="Nelder-Mead"); P(f"  one constant lambda {q.x[0]:.2f}: {q.fun:.1f}, p {chi2.sf(q.fun, len(pick) - 1):.1e}"); R["const"] = [float(q.x[0]), q.fun]
    g = lambda a: f(np.maximum(1 + a[0] * np.maximum(a[1] - NODES, 0), 1)); q = min((minimize(g, [a, b], method="Nelder-Mead") for a in (.2, .6) for b in (13.8, 14.4)), key=lambda r: r.fun); P(f"  falling line, 1 + {q.x[0]:.2f} (x0 - x) below x0 = {q.x[1]:.2f}: {q.fun:.1f}, p {chi2.sf(q.fun, len(pick) - 2):.1e}"); R["line"] = [list(q.x), q.fun]
    b = min((minimize(f, np.random.default_rng(s).uniform(.5, 2, NK), method="L-BFGS-B", bounds=[(0, 5)] * NK) for s in range(8)), key=lambda r: r.fun); P(f"  any function (13 free numbers): {b.fun:.1f}, lam " + " ".join(f"{x:.2f}" for x in b.x)); R["free"] = b.fun
    P("\nWhat each sample alone asks for (constant lambda, canonical, h 0.672) and the baryon mass where it sits"); from_ = {}
    def ask(i):
        g = lambda t: M.score(np.full(NK, t))[i]; L = np.linspace(0.02, 4.9, 245); v = np.array([g(t) for t in L]); inv = lambda y: float(np.interp(-y, -v, L)); return inv(0), inv(1), inv(-1)
    sys.path.insert(0, HERE); import mic_x as mx
    XM = mx.medians(HERE)
    for i in pick:
        a, lo, hi = ask(i); n = M.lab[i][0] + ((" " + M.lab[i][1].split(" h")[0]) if M.lab[i][0] == "KiDS" else ""); from_[n] = (XM[n], a, a - lo, hi - a); P(f"  {n:16s} x {XM[n]:.2f}   lambda {a:.2f}  (-{a - lo:.2f} / +{hi - a:.2f})")
    R["ask"] = from_; P("\nPairs within 0.2 dex in x that differ by more than 2 sigma"); ks = list(from_); any_ = False
    for i in range(len(ks)):
        for j in range(i):
            a, b_ = from_[ks[i]], from_[ks[j]]; lo, hi = (a, b_) if a[1] < b_[1] else (b_, a); z = (hi[1] - lo[1]) / math.hypot(lo[3], hi[2])
            if abs(a[0] - b_[0]) <= .2 and z > 2: any_ = True; P(f"  {ks[i]} ({a[1]:.2f}) against {ks[j]} ({b_[1]:.2f}): {z:.1f} sigma")
    if not any_: P("  none")
json.dump(R, open(os.path.join(HERE, "tmp", f"{PART}.json"), "w"), default=float, indent=1); open(os.path.join(HERE, f"cff1_{PART}.out"), "w").write("\n".join(OUT) + "\n")
