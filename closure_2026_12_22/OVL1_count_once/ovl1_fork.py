#!/usr/bin/env python3
"""OVL1: the second equation's exact statements and the fork, checked by numbers (the proofs are in OVL1.lean).   python3 -W ignore -B ovl1_fork.py [MUTATE] -> ovl1_fork.out
1 the rule with its threshold, found by minimising the energy with no zones put in; 2 the least threshold; 3 convexity; 4 the floor in the lapse equation; 5 the fork, tried on random field energies that are NOT convex, by brute force on a grid;
6 the pulls where the fork bites: the outskirts of galaxies with counted halos against the cosmic web's own pulls (ovl1_growth.out).
MUTATE: the fork stated the wrong way round (more ordinary matter than the mix instead of less); it must be broken, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, re
import numpy as np, sympy as sp
from scipy.optimize import minimize
np.seterr(all="ignore"); HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; from ovl1_s import S0, FB; MUT = "MUTATE" in sys.argv[1:]; OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
P(f"OVL1 second equation and the fork, by numbers{' MUTATE (fork stated the wrong way round)' if MUT else ''}. Units a0 = 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); rng = np.random.default_rng(5); s = S0
F, Fc = lambda q: q * q / 2 - q + np.log1p(q), lambda q: q - np.log1p(q); law = lambda b: b / 2 + np.sqrt(b * b / 4 + b); lawt = lambda b: law(np.maximum(b - s, 0))
er, ec = [], []
for b, c in zip(10 ** rng.uniform(-3, 1.2, 80), 10 ** rng.uniform(-3, 1, 80)):
    f = lambda v: Fc(abs(v[0])) + F(abs(v[0]) + abs(v[1])) + s * abs(v[1]) - (b + c) * v[0] - b * v[1]; r = min((minimize(f, q, method="Nelder-Mead", options=dict(xatol=1e-11, fatol=1e-16, maxiter=6000)) for q in ((b + c, 0.0), (0.1 * (b + c), law(b)), (0.0, law(b)))), key=lambda q: q.fun).x
    lock = b + c >= lawt(b); er.append(abs((r[0] + r[1]) / max(lawt(b), b + c) - 1)); ec.append(abs(r[0] / ((b + c) if lock else (c + s) / (1 - c - s)) - 1))
check("A1_rule", max(er) < 1e-4 and max(ec) < 2e-3, f"80 random cases: ordinary matter feels max(law(b - s), b + c) within {max(er):.0e}; the cold part b + c when locked, (c + s)/(1 - c - s) in the law zone, within {max(ec):.0e}")
T, f_ = sp.symbols("T f", positive=True); g = f_ * T - T ** 2 / (1 + T); t0 = 1 / sp.sqrt(1 - f_) - 1; top = sp.simplify(g.subs(T, t0) - (1 - sp.sqrt(1 - f_)) ** 2); d1 = sp.simplify(sp.diff(g, T).subs(T, t0)); d2 = sp.simplify(sp.diff(g, T, 2)); check("A2_least_threshold", top == 0 and d1 == 0 and sp.simplify(d2 + 2 / (1 + T) ** 3) == 0, f"b - F'(T) for the mix, b = f T, is largest at T = 1/sqrt(1 - f) - 1 = {float(t0.subs(f_, FB)):.4f} (second derivative -2/(1 + T)^3 < 0) and is (1 - sqrt(1 - f))^2 = {s:.7f} there")
k = 400000; q = [rng.normal(size=(k, 3)) * 10 ** rng.uniform(-3, 1.5, (k, 1)) for _ in range(4)]; n = lambda v: np.linalg.norm(v, axis=-1); V = lambda a, b: Fc(n(a)) + F(n(a) + n(b)) + s * n(b); gap = 0.5 * (V(q[0], q[1]) + V(q[2], q[3])) - V((q[0] + q[2]) / 2, (q[1] + q[3]) / 2); sc = V(q[0], q[1]) + V(q[2], q[3]); check("A3_convex", (gap > -1e-13 * (1 + sc)).all(), f"midpoint test on {k} random pairs in three dimensions: smallest gap over the energy {float((gap / sc).min()):.1e}")
h = lambda x: -x * x / (2 * (1 + x)) + x - np.log1p(x); y, u = np.meshgrid(np.linspace(0, 2, 801), np.linspace(0, 2, 8001), indexing="ij"); Z = 4 * (h(y + u) - h(y)) - 2 * s * u; i = np.unravel_index(Z.argmin(), Z.shape); r = math.sqrt(s); us = r / (1 - r); check("A4_lapse_floor", Z.min() >= -4 * 2 * r ** 3 / (1 - r) / 4 and abs(Z.min() - (4 * h(us) - 2 * s * us)) < 1e-8, f"new term in the lapse equation: least {Z.min():.2e} at y = {y[i]:.2f}, |u| = {u[i]:.4f} (exact place {us:.4f}); floor proved in Lean {-2 * r ** 3 / (1 - r):.2e}")

P("\n== The fork: any local field energy H(y, u), convex or not, whose state is the one of least energy")
gy, gu = np.linspace(-1.5, 1.5, 121), np.linspace(-1.5, 1.5, 121); Yg, Ug = np.meshgrid(gy, gu, indexing="ij"); tried = met = broken = nonconv = 0; worst = 0.0
for _ in range(6000):
    a = rng.normal(size=8); c = rng.uniform(-1, 1, 8); w = 10 ** rng.uniform(-0.7, 0.3, 8); H = rng.uniform(0.3, 1.5) * Yg ** 2 + rng.uniform(0.2, 1.5) * (Yg + Ug) ** 2 + rng.uniform(0, 0.6) * abs(Ug) + rng.uniform(0, 0.4) * sum(p * np.exp(-((Yg - q1) ** 2 + (Ug - q2) ** 2) / w1) for p, q1, q2, w1 in zip(a[:4], c[:4], c[4:], w[:4])); D = H[2:] + H[:-2] - 2 * H[1:-1]; nonconv += D.min() < 0
    N = rng.uniform(0.05, 1.5); f1 = rng.uniform(0.05, 0.5); pick = lambda P_: np.unravel_index((H - N * Yg - P_ * Ug).argmin(), H.shape); m = pick(f1 * N); tried += 1
    if abs(gu[m[1]]) > 1e-9: continue                      # the mix is not left to Newton: the premise fails
    met += 1
    for p in ((f1 + rng.uniform(0, 0.5, 4)) if MUT else f1 * rng.uniform(0, 1, 4)): v = gu[pick(p * N)[1]]; broken += v > 1e-9; worst = max(worst, v)
check("fork", broken == 0, f"{tried} random energies, {nonconv} of them not convex; in {met} the mix feels no extra pull at some total pull N; at the same N matter with {'more' if MUT else 'less'} ordinary matter feels an extra pull along N in {broken} of {4 * met} tries (largest {worst:.2f})")

P("\n== Where it bites: total Newton pull (a0) round galaxies with counted halos, and the web's own")
J = json.load(open(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json"))); LB, LR = np.array(J["lgMb"]), np.array(J["lgM200"]["a"]) - np.array(J["lgMb"]); kpc, G = 3.0856775814913673e19, 6.6743e-11 * 1.98847e30; mn = lambda x: np.log1p(x) - x / (1 + x); rho = 3 * (70e3 / (1e3 * kpc)) ** 2 / (8 * math.pi * G) * kpc ** 3
gr = open(os.path.join(HERE, "ovl1_growth.out")).read()
for ft, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    for Mb in (1e10, 6e10):
        M = Mb * 10 ** float(np.interp(math.log10(Mb), LB, LR)); c = 5.71 * (M / (2e12 / 0.7)) ** -0.084; R = (3 * M / (800 * math.pi * rho)) ** (1 / 3); R_ = np.array([50, 100, 200, 300, 500, 750.0]); cold = 5.41 / 6.41 * M * mn(np.minimum(R_, R) * c / R) / mn(c); N = G * (Mb + cold) / (R_ * kpc) ** 2 / a0; b = G * Mb / (R_ * kpc) ** 2 / a0; P(f"[{ft}] {Mb:.0e} Msun, halo {M:.2g} (R200 {R:.0f} kpc): at {R_.astype(int).tolist()} kpc total pull {N.round(4).tolist()}, share of ordinary matter {(b / N).round(3).tolist()} (cosmic {FB:.3f}); law alone over Newton there {(law(b) / N).round(2).tolist()}")
    row = []
    for Mb in (1e9, 1e10, 6e10, 1e11):
        M = Mb * 10 ** float(np.interp(math.log10(Mb), LB, LR)); c = 5.71 * (M / (2e12 / 0.7)) ** -0.084; R = (3 * M / (800 * math.pi * rho)) ** (1 / 3); r_ = np.geomspace(5, 3000, 4000); N = G * (Mb + 5.41 / 6.41 * M * mn(np.minimum(r_, R) * c / R) / mn(c)) / (r_ * kpc) ** 2 / a0; b = G * Mb / (r_ * kpc) ** 2 / a0; zone = lambda L: r_[L > N * (1 + 1e-9)]; e1, e2 = zone(law(b)), zone(lawt(b)); far = lambda e: "nowhere" if len(e) == 0 else ("everywhere tried" if len(e) == len(r_) else " and ".join(f"{q[0]:.0f} to {q[-1]:.0f}" for q in np.split(e, np.where(np.diff(np.searchsorted(r_, e)) > 1)[0] + 1))); row.append(f"{Mb:.0e} Msun: first {far(e1)}, second {far(e2)}")
    P(f"[{ft}] where the law is the stronger pull, 5 to 3000 kpc, all ordinary matter taken as a point: " + "; ".join(row))
    web = [(float(z), float(v)) for z, v in re.findall(rf"\[{ft}\] n  8 (?:long|short)\s+z ([\d.]+):.*?rms cold pull ([\d.]+)", gr)]; web = [q for q in web if q[0] <= 3]; P(f"[{ft}] cosmic web, root mean square cold pull in the growth boxes, z 0 to 3: {min(q[1] for q in web):.3f} to {max(q[1] for q in web):.3f}; without a threshold the mix opens below {FB / (1 - FB):.3f}")
P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, f"ovl1_fork{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
