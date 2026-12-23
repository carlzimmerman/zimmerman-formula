"""KWH1, after the words, no vote: a second pair of eyes on OPR10 (does loose charge push?). OPR10 says: 4 pi G rho_tau = div F(Xi, grad Xi) - V, so charge that feels no push (grad Xi = 0) has one density. Two ways that could fail for CLF3's term, looked for here:
(a) the charge read off wrongly: F and V must be the derivatives of the term's own energy w(u) + eta(u, S), also in the soft branch; (b) a flux that does not vanish when the pull vanishes (then grad Xi = 0 would leave F free, and the charge could be uneven).
Own derivation: energy (a0^2/4 pi G)[u - ln(1+u) + eta], eta = int_u^u1 s du with s of CLF3; derivatives by finite differences of the integral. python3 -B kwh1_charge.py -> kwh1_charge.out"""
import os, sys, numpy as np; HD = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HD + "/../CLF3_soft_where_held"); import clf3_term as T; LG = []; bad = 0
def P(s): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global bad; bad += not ok; P(("PASS " if ok else "FAIL ") + s)
def u1(S, th):
    """own root of theta Th(u1) = S^2/2, Th = int_0^u1 u J'' du = u1 - ln(1+u1) - u1^2/(2 (1+u1)^2)"""
    a, b = 1e-9, 1e6
    for _ in range(200):
        c = np.sqrt(a * b); f = th * (c - np.log1p(c) - .5 * (c / (1 + c)) ** 2 if c > 1e-3 else c ** 3 * (2 / 3 - 5 * c / 4 + 9 * c * c / 5)) - S * S / 2; a, b = (c, b) if f < 0 else (a, c)
    return np.sqrt(a * b)
J = lambda u: u * u / (1 + u); GX, GW = np.polynomial.legendre.leggauss(60)
def eta(u, S, th):
    q = u1(S, th)
    if u >= q: return 0.
    k = sorted([u, min(max(J(q), u), q), q]); return sum(.5 * (b - a) * (GW * th * np.minimum((x := .5 * (a + b) + .5 * (b - a) * GX) / (1 + x), J(q) - J(x))).sum() for a, b in zip(k[:-1], k[1:]))
w = lambda u, S, th: u - np.log1p(u) + eta(u, S, th)
rng = np.random.default_rng(3); e1 = e2 = 0.; lo = np.inf; f0 = 0.; nb = [0, 0, 0]
for th in (.5, .8, .95):
    for S in 10 ** rng.uniform(-2, 1, 60):
        q = u1(S, th); X = J(q)
        for u in np.r_[q * rng.uniform(.02, .98, 6), q * rng.uniform(1.05, 3, 2)]:
            if min(abs(u / q - 1), abs(u / X - 1)) < .01: continue
            h = 1e-4 * u; k = 1e-4 * S; nb[0 if u < X else 1 if u < q else 2] += 1
            F = (w(u + h, S, th) - w(u - h, S, th)) / (2 * h); V = (w(u, S + k, th) - w(u, S - k, th)) / (2 * k); e1 = max(e1, abs(F / float(T.flux(u, S, th)) - 1)); W = min(max((q - max(u, X)) / (q - X), 0), 1); e2 = max(e2, abs(V - S * W) / S)
        g = np.geomspace(1e-8, 5 * q, 4000); f = T.flux(g, S, th); lo = min(lo, (np.diff(f) / np.diff(g) * (1 + g[1:]) ** 2).min()); f0 = max(f0, f[0])
ck(e1 < 1e-3, f"flux F = d(energy)/du in all three branches ({nb[0]} soft, {nb[1]} between, {nb[2]} plain points): largest difference {e1:.1e} of F")
ck(e2 < 1e-3, f"restoring part V = mu a0 d(energy)/dS = mu a0 S W: largest difference {e2:.1e} of S")
ck(f0 < 1e-7, f"the flux vanishes with the pull: F at u = 1e-8 is {f0:.1e} at most, so there is no threshold behind which uneven charge could hide")
ck(lo > 0, f"the flux grows with the pull everywhere: least slope over the plain clock's {lo:.3f} (1 - theta = 0.05 at theta 0.95); no pull has two fluxes, no sheet of charge appears by itself")
P("So for this term too: grad Xi = 0 over a region means F = 0 there and V depends on Xi alone, which is constant: one density. OPR10's reading holds. What is left open is charge in several streams at one place, for which the equation has no single clock.")
P("Termination line: KWH1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HD + "/kwh1_charge.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
