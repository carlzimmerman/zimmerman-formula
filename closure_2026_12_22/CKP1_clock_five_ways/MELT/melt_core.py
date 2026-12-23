"""MELT step 2: where does the calm core end, and does stirred charge ever have the energy to switch its push off? Round halos, static estimates.
python3 -B melt_core.py [mutate] -> melt_core.out, melt_core.json, melt_push.npz (mutate: stirring energy times 30; the word of part C must turn, exit 1)
Units kpc, km/s, Msun. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); RP = os.path.dirname(os.path.dirname(os.path.dirname(H))); MUT = "mutate" in sys.argv; LG = []; BAD = 0
G = 6.6743e-11 * 1.98892e30 / 3.0856776e19 / 1e6; A = {f: a * 3.0856776e19 / 1e6 for f, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}; FT = tuple(A); J = {}
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
rM = lambda M, f: np.sqrt(G * M / A[f]); V4 = lambda M, f: (G * M * A[f]) ** .25; law = lambda n, a: n / 2 + np.sqrt(n * n / 4 + n * a)
P(f"units: rM(1e11, canonical) = {rM(1e11, 'canonical'):.2f} kpc; in SI {np.sqrt(6.6743e-11 * 1e11 * 1.98892e30 / 9.3603e-11) / 3.0856776e19:.2f}; flat speed {V4(1e11, 'canonical'):.0f} km/s")
# ---- A. the push's own speed in a held halo: omega^2 = 4 pi G rho [(1 + g/a0)^2 - 1], ripples across the halo
P("\nA. Edge of the calm core if flow must stay below the push's own speed c = omega r (omega^2 = 4 pi G rho ((1 + g/a0)^2 - 1), deep in the law c = V sqrt(2 r_M/r)). kpc")
MS = (1e9, 1e10, 1e11, 1e14); NMS = ("1e9", "1e10", "1e11", "cluster 1e14")
def edge(M, f, rule):
    r = np.geomspace(.02, 300, 60001) * rM(M, f); a = A[f]; g = law(G * M / r ** 2, a); m = g * r * r / G - M; rho = np.gradient(m, r) / 4 / np.pi / r ** 2; c = np.sqrt(4 * np.pi * G * rho * ((1 + g / a) ** 2 - 1)) * r; V = V4(M, f); y = np.array([np.trapz(g[i:], r[i:]) for i in range(0, len(r), 200)]); y = np.interp(r, r[::200], y)
    v = {"spread": np.full(len(r), V / 2 ** .5), "virial": np.full(len(r), V * 1.5 ** .5), "infall": np.sqrt(2 * V ** 2 * np.maximum(np.log(20 * rM(M, f) / r), 1e-9))}[rule]; j = np.flatnonzero(c < v); j = j[r[j] > .3 * rM(M, f)]; return r[j[0]] if len(j) else r[0]
P("   rule                                     | " + " | ".join(NMS))
for f in FT:
    for ru, t in (("spread", "spread per direction V/sqrt 2 (kindest)"), ("virial", "whole random speed V sqrt 1.5"), ("infall", "fall from 20 r_M")): e = [edge(M, f, ru) for M in MS]; J[f"edge|{f}|{ru}"] = e; P(f"   {f:9s} {t:40s} " + " | ".join(f"{x:6.1f}" for x in e) + f"  = {e[2] / rM(1e11, f):.2f} r_M")
# ---- SPARC
D_ = RP + "/real_research/data"; SP = {}; GA = []
for line in open(D_ + "/SPARC_Lelli2016c.mrt"):
    t = line.split()
    if len(t) != 19: continue
    try: v = [float(q) for q in t[1:18]]; SP[t[0]] = (v[4], v[6], v[12], v[16])
    except ValueError: pass
for n, (inc, L, HI, Q) in SP.items():
    p = f"{D_}/sparc_data/{n}_rotmod.dat"
    if Q > 2 or inc < 30 or not os.path.exists(p): continue
    a = np.loadtxt(p, comments="#", ndmin=2); a = a[a[:, 1] > 0]; GA.append(((.5 * L + 1.33 * HI) * 1e9, a[-1, 0]))
GA = np.array(GA); P(f"   {len(GA)} SPARC galaxies (CLF3's sample): last point beyond the core, per cent")
for f in FT: k = [J[f"edge|{f}|{u}"][2] / rM(1e11, f) for u in ("spread", "virial", "infall")]; J[f"sparc|{f}"] = [float((GA[:, 1] > x * rM(GA[:, 0], f)).mean()) for x in k]; P(f"   {f}: spread {100 * J[f'sparc|{f}'][0]:.0f}, virial {100 * J[f'sparc|{f}'][1]:.0f}, infall {100 * J[f'sparc|{f}'][2]:.0f}; middle last point {np.median(GA[:, 1] / rM(GA[:, 0], f)):.1f} r_M")
# ---- B. stirred charge dives through the core
P("\nB. Ordinary outskirts beyond a core that ends at e, orbits of every direction: they dive through the core and pull there. Extra pull over the law's, per cent, at 0.25, 0.5, 0.75, 1 of e; and how far the law holds to 5 per cent, in e")
from math import erfc
def dive(M, f, e, share):
    """density of the outskirts at e = share times the law's own there; inside by Liouville for a Maxwell spread sigma^2 = V^2/2 cut at the energy of e"""
    r = np.linspace(.02, 1, 400) * e; g = law(G * M / r ** 2, A[f]); m = g * r * r / G - M; rho = np.gradient(m, r) / 4 / np.pi / r ** 2; s2 = g[-1] * e / 2; dp = np.array([np.trapz(g[i:], r[i:]) for i in range(len(r))]) / s2; b = np.array([np.exp(x) * erfc(x ** .5) + 2 * (x / np.pi) ** .5 for x in dp]); q = share * rho[-1] * b; mq = np.r_[0, np.cumsum(.5 * (q[1:] * r[1:] ** 2 + q[:-1] * r[:-1] ** 2) * np.diff(r))] * 4 * np.pi + q[0] * 4 / 3 * np.pi * r[0] ** 3; x = G * mq / r ** 2 / g; return np.interp([.25, .5, .75, 1.], r / e, x), (r[np.flatnonzero(x > .05)[0]] / e if (x > .05).any() else 1.)
for f in FT:
    for M in (1e9, 1e10, 1e11):
        o = []
        for e in (50, 100, 300): x, w = dive(M, f, e, 1.); J[f"dive|{f}|{M:g}|{e}"] = float(w * e); o.append(f"e {e}: " + " ".join(f"{100 * v:.0f}" for v in x) + f", law to {w * e:.0f} kpc")
        P(f"   {f} {M:g}: " + "; ".join(o))
P("   (outskirts as dense at e as the law's own halo there; with half that density:) " + "; ".join(f"{f} 1e11, e 100: law to {dive(1e11, f, 100, .5)[1] * 100:.0f} kpc" for f in FT))
# ---- C. healthy fade: does the stirring ever pay?
P("\nC. The healthy fade (melt_waves.py C). Ordinary halo, all of it stirred, isotropic spread from Jeans' equation. Share of the charge inside d that still pushes. The front starts from the innermost 20 kpc and spreads")
z = np.load(H + "/melt_waves.npz"); fac = 30. if MUT else 1.; nf = lambda x: np.log(1 + x) - x / (1 + x); r = np.geomspace(1, 6000, 900); D = (50, 100, 200, 350, 500); push = {}; MH = (5e11, 1e12, 2e12, 5e12, 1e15); MU = (0., .5, 2., 3.5, 5., 6.3)
def halo(M):
    c = 9. if M < 1e14 else 5.; R = 206. * (M / 1e12) ** (1 / 3); m = M * nf(np.minimum(r / R, 6) * c) / nf(c); rho = np.maximum(np.gradient(m, r) / 4 / np.pi / r ** 2, 1e-30); g = G * m * 1.0 / r ** 2 + G * M * .02 / r ** 2; t = rho * g; I = np.r_[np.cumsum((.5 * (t[1:] + t[:-1]) * np.diff(r))[::-1])[::-1], 0]; return m, np.maximum(I / rho, 1e-6), g
def depth(dQ, mu):
    """push potential of charge shells dQ: Yukawa, a0's own strengthening left out (it would only deepen the push)"""
    if mu == 0: return G * (np.cumsum(dQ) / r + np.r_[np.cumsum((dQ / r)[::-1])[::-1][1:], 0])
    k = mu / 1e3; x = np.minimum(k * r, 300); return G / (k * r) * (np.exp(-x) * np.cumsum(dQ * np.sinh(x) / r) + np.sinh(x) * np.r_[np.cumsum((dQ * np.exp(-x) / r)[::-1])[::-1][1:], 0])
for n, w in zip(z["n"], z["w"]):
    for M in MH:
        m, s2, g = halo(M); dQ = np.diff(np.r_[0, m]); o = []
        for mu in MU:
            W = (r < (20 if M < 1e14 else 200)).astype(float); W0 = W.copy()
            for it in range(400): y = depth(W * dQ, mu); Wn = np.interp(np.log(y / (s2 * fac)), np.log(z["y"]), w, left=0, right=1); Wn = np.maximum(Wn, W0); W, d_ = .5 * (W + Wn), abs(Wn - W).max(); 
            s = np.interp(np.array(D) * (1 if M < 1e14 else 3), r, np.cumsum(W * dQ) / m); push[int(n), M, mu] = s; o.append(f"mu {mu:g}: " + " ".join(f"{v:.2f}" for v in s))
        if n == 4: P(f"   n = {n}, {M:g} Msun, d = " + "/".join(str(d * (1 if M < 1e14 else 3)) for d in D) + " kpc: " + "; ".join(o))
np.savez(H + ("/melt_push_MUTATE.npz" if MUT else "/melt_push.npz"), d=D, M=MH[:4], mu=MU, n=[2, 4, 8], s=np.array([[[push[n, M, u] for u in MU] for M in MH[:4]] for n in (2, 4, 8)]))
lo = min(push[n, M, 0.][:4].min() for n in (2, 4, 8) for M in MH[:4]); P(f"   least share, no stiffness, d to 350 kpc, all n and weights: {lo:.2f}"); ck(lo > .8, "in a bound halo the stirring never pays for the push while the push reaches: over 0.8 of the charge goes on pushing")
P("   Why: random speed is bounded by the pull that holds it (3 sigma^2 about V^2), the push of the same charge is as deep as that pull (y at least V^2 X/(1 + X)), and half the push goes only at y = 0.2 to 0.35 sigma^2")
# ---- D. calming down, and E. the early field
P("\nD. Time for crossing waves to calm by gravity, Levkov et al. 2018: about 1e6 yr (m/1e-22 eV)^3 (v/30 km/s)^6 (0.1 Msun pc^-3/rho)^2; age 1.4e10 yr")
for f in FT:
    o = []
    for M, d in ((1e9, 5), (1e10, 10), (1e11, 10), (1e11, 100)): V = V4(M, f); rho = V ** 2 / (4 * np.pi * G * d ** 2) / 1e9; o.append(f"{M:g} at {d} kpc {1e6 * 200 ** 3 * (V / 30) ** 6 * (.1 / rho) ** 2:.0e} yr")
    P(f"   {f}, 2e-20 eV: " + "; ".join(o)); P(f"   {f}, energy to lose: the law to 5 per cent far out allows random motion of at most 0.1 g_b (CLF6's cold rule), sigma^2 <= 0.05 V^2 r_M/r, while infall gives about 0.5 V^2: at 10 r_M a hundredfold cut")
P("\nE. The early field, calm everywhere. Growth rate squared = 4 pi G rho mu^2/(mu^2 + k^2): soft clocks stop growth for k > mu (proper).")
for zz in (1000, 100, 10, 3):
    Hz = 70 * np.sqrt(.3 * (1 + zz) ** 3 + .7 + 9e-5 * (1 + zz) ** 4); w = np.sqrt(1.5 * .3 * .84 * (1 + zz) ** 3) * 70; kp = 1. * (1 + zz)
    for mu in (5.,): P(f"   z {zz}: k = 1 per Mpc today is {kp:g} per Mpc then; mu {mu:g}: growth rate cut to {mu / np.hypot(mu, kp):.2g} of the usual; push speed 4 pi G rho/mu^2: {w / mu:.2g} km/s, streams at most about 100 km/s")
P("   Growth on forest scales at z = 1000 needs mu far above k, the record's floor is 8.9e6 per Mpc. Crossing needs growth first, growth needs the push off first: nothing melts the calm field.")
# ---- F. clusters
P("\nF. Clusters. Core edge as in A for 1e14 Msun of ordinary matter; push speed at the edge against the Bullet's 2,700 km/s")
for f in FT:
    r0 = rM(1e14, f); V = V4(1e14, f)
    for ru in ("spread", "virial"): e = J[f"edge|{f}|{ru}"][3]; x = law(G * 1e14 / e ** 2, A[f]) * e * e / G / 1e14 - 1; P(f"   {f} {ru}: core to {e:.0f} kpc holding {x:.1f} times the ordinary matter, {100 * x / 5.41:.0f} per cent of 5.41; push speed there {V * np.sqrt(2 * r0 / e):.0f} km/s")
P("ALL PASS" if not BAD else f"{BAD} FAIL"); P("Termination line: CKP1 MELT; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); t = "_MUTATE" if MUT else ""; json.dump(J, open(f"{H}/melt_core{t}.json", "w"), indent=0); open(f"{H}/melt_core{t}.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
