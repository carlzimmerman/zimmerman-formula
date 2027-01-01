#!/usr/bin/env python3
"""OWH17, claims A1, B (the step that matters, in the full static action), D (even universe) and G (momentum), by computer algebra.   python3 -B owh17_algebra.py   -> owh17_algebra.out
W is a function symbol without any property unless it is said.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
import sympy as sp, owh17_law as L
HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
def el(Lg, q, t): return sp.diff(Lg, q) - sp.diff(sp.diff(Lg, sp.diff(q, t)), t) + sp.diff(sp.diff(Lg, sp.diff(q, t, 2)), t, 2)
F = sp.Function


def static():
    """ds^2 = - N^2 dt^2 + B^2 dr^2 + r^2 dOmega^2, loose charge (0) and two halos (1, 2), ordinary matter; n_i = bits per dr (4 pi left out). nothing is taken as small"""
    r, G = sp.symbols("r G", positive=True); N, B, nb = F("N")(r), F("B")(r), F("n_b")(r); R = range(3); ch, y, n, nu = [[F("%s_%d" % (c, i))(r) for i in R] for c in ("chi", "y", "n", "nu")]; W = F("W"); p = [sp.diff(c, r) / B for c in ch]; a = sp.diff(N, r) / N
    R3 = 2 / r ** 2 * (1 - 1 / B ** 2) + 4 * sp.diff(B, r) / (r * B ** 3); vol = N * B * r ** 2; push = sum(sp.diff(ch[i], r) * (sp.diff(y[i], r) + y[i] * a) / B ** 2 + nu[i] * y[i] for i in R)
    Lg = vol * (R3 / (16 * sp.pi * G) + push - W(*p)) - N * (nb + sum(n[i] * (1 + y[i]) for i in R))
    e = [sp.simplify(el(Lg, y[i], r) / N + sp.diff(r ** 2 * sp.diff(ch[i], r) / B, r) - B * r ** 2 * nu[i] + n[i]) for i in R]; ok("B, y_i's equation", e == [0, 0, 0], "(r^2 chi_i'/B)' = B r^2 nu_i - n_i: neither the clock's rate N nor W stands in it, at any strength")
    Y = [F("Y_%d" % i)(r) for i in R]; L2 = sp.expand(sp.powsimp(Lg.subs({y[i]: Y[i] / N for i in R}).doit())); ok("B, what is left", sp.simplify(sp.diff(L2, N, 2)) == 0 and sp.simplify(sp.diff(L2, sp.diff(N, r))) == 0, "with Y_i = N y_i the whole static action is linear in N, for a W with no property at all"); ok("B, Y stands alone", all(sp.simplify(sp.diff(L2, Y[i], N)) == 0 and sp.simplify(sp.diff(L2, sp.diff(Y[i], r), N)) == 0 for i in R), "no term holds both N and a Y_i")
    # this equation reads W's slopes up to the second order at one point, so a cubic with free coefficients stands for every W (sympy does not match its own two ways of writing an unnamed W's mixed slopes)
    q = sp.symbols("q0:3"); mono = [q[0] ** i * q[1] ** j * q[2] ** k for i in range(4) for j in range(4 - i) for k in range(4 - i - j)]; co = sp.symbols("w0:%d" % len(mono)); Wq = sum(c * m for c, m in zip(co, mono)); L3 = r ** 2 / B * sum(sp.diff(ch[i], r) * sp.diff(Y[i], r) for i in R) - N * B * r ** 2 * Wq.subs(dict(zip(q, p)), simultaneous=True); e = []
    ok("check, the part that holds chi_i", sp.simplify(sp.expand((L2 - r ** 2 / B * sum(sp.diff(ch[i], r) * sp.diff(Y[i], r) for i in R) + N * B * r ** 2 * W(*p))).subs({sp.diff(c, r): 0 for c in ch}).doit() - sp.expand(L2 - r ** 2 / B * sum(sp.diff(ch[i], r) * sp.diff(Y[i], r) for i in R) + N * B * r ** 2 * W(*p))) == 0, "chi_i stands in the action nowhere else")
    for i in R: want = -sp.diff(r ** 2 * sp.diff(Y[i], r) / B - N * r ** 2 * sp.diff(Wq, q[i]).subs(dict(zip(q, p)), simultaneous=True), r); e.append(sp.expand(sp.expand((el(L3, ch[i], r) - want).doit())))
    ok("A1, chi_i's equation", [sp.simplify(x) for x in e] == [0, 0, 0], "(r^2 Y_i'/B)' = (r^2 N dW/dp_i)', for a W with %d free coefficients: the push of kind i is W's slope with that kind's pull; for the loose kind it holds every halo" % len(mono))


def law():
    g, a0, eps, d0, d1, d2, b, G = sp.symbols("g a0 eps d0 d1 d2 b G", positive=True); U, S = F("U"), F("S"); W = lambda D0, Dk: U(D0) + sum(U(D0 + d) - U(D0) - b * S(d) for d in Dk)
    ok("A1, a kind without charge", sp.simplify((W(d0, [d1, d2]) - W(d0, [d1])).subs(d2, 0).doit() + b * S(0)) == 0 and all(sp.simplify(sp.diff(W(d0, [d1, d2]) - W(d0, [d1]), q).subs(d2, 0).doit()) == 0 for q in (d0, d1)), "W and its slopes are those without it (S(0) = 0): exactly invisible")
    w0, w1 = sp.diff(W(d0, [d1]), d0), sp.diff(W(d0, [d1]), d1); T = sp.Symbol("T"); E = lambda x: sp.Subs(sp.diff(U(T), T), T, x); s0 = sp.simplify((w0 - E(d0 + d1)).doit()); s1 = sp.simplify((w1 - E(d0 + d1) + b * sp.Subs(sp.diff(S(T), T), T, d1)).doit()); ok("A1, a lone round halo", s0 == 0 and s1 == 0, "loose bit: a0 E(d_0 + d_1). Settled bit: a0 [E(d_0 + d_1) - b S'(d_1)], the wall only for D0/2 < d_1 < D0. So the push reads the sum, whatever the share that is loose")
    D = g / (a0 + g) + eps * g / a0; ok("A1, the law", sp.simplify(g - a0 * D - (g ** 2 / (a0 + g) - eps * g)) == 0, "calm charge at rest: pull g = a0 E(D), and g = g_N + a0 D; so g_N = g^2/(a0 + g) - eps g, loose share anything")
    import numpy as np; x = np.concatenate([np.geomspace(L.D0 * 1.01, 3, 2001)]); e = L.E(x); ok("check, E in the programs", np.abs(e / (1 + e) + L.EPS * e - x).max() < 1e-12, "turns D back to %.0e" % np.abs(e / (1 + e) + L.EPS * e - x).max()); h = 1e-6; ok("check, U' = E, S'", max(np.abs((L.U(x + h) - L.U(x - h)) / 2 / h - e).max() / e.max(), np.abs((L.S(x * .8 / 1.01 + h) - L.S(x * .8 / 1.01 - h)) / 2 / h - L.dS(x * .8 / 1.01)).max() / 20) < 1e-6, "by differences")


def even():
    t, G, Lam = sp.symbols("t G Lambda", positive=True); N, a = F("N")(t), F("a")(t); rho = F("M")(t); M = sp.Symbol("M", positive=True); k = sp.diff(a, t) / (a * N); R = range(3); y, nu, m = sp.symbols("y0:3"), sp.symbols("nu0:3"), sp.symbols("m0:3", positive=True); W0 = F("W")(0, 0, 0)
    Lg = N * a ** 3 * ((3 * k ** 2 - 9 * k ** 2 - 2 * Lam) / (16 * sp.pi * G) + sum(nu[i] * y[i] for i in R) - W0) - N * (M + sum(m[i] * (1 + y[i]) for i in R)); con = {nu[i]: m[i] / a ** 3 for i in R}; e = sp.simplify(el(Lg, N, t).subs(con)); H2 = sp.solve(e, sp.diff(a, t))[0] ** 2 / a ** 2 / N ** 2
    ok("D, H^2", sp.simplify(H2 - (8 * sp.pi * G * ((M + sum(m)) / a ** 3 + W0) + Lam) / 3) == 0 and L.U(0.) == 0 and L.S(0.) == 0, "even universe, all pulls nil: H^2 = (8 pi G rho + Lambda)/3, rho all matter with the calm charge at its plain weight, W(0) = 0; no factor"); ok("D, y_i's equation there", all(sp.simplify(sp.diff(Lg, y[i]).subs(con)) == 0 for i in R), "the means cancel the charge: nothing pushes")


def momentum():
    """slow limit, N = 1: force on all bits is the flow of a stress, for any W that only knows the pulls' lengths and angles"""
    X = sp.symbols("x y z"); R = range(3); ch = [F("c%d" % i)(*X) for i in (0, 1)]; Y = [F("Y%d" % i)(*X) for i in (0, 1)]; P = [[sp.diff(c, x) for x in X] for c in ch]; g = sp.symbols("g00 g01 g11"); W = F("W")(*g); gr = {g[0]: sum(a * a for a in P[0]), g[1]: sum(a * b for a, b in zip(*P)), g[2]: sum(a * a for a in P[1])}
    w = [F("w%s" % s)(*X) for s in ("00", "01", "11")]; V = [[2 * w[0] * P[0][a] + w[1] * P[1][a] for a in R], [w[1] * P[0][a] + 2 * w[2] * P[1][a] for a in R]]; gv = list(gr.values()); dW = [sum(w[q] * sp.diff(gv[q], X[b]) for q in R) for b in R]                            # dW/dx_b by the chain rule, w = slopes of W with the three numbers
    o = []
    for b in R:
        t = 0
        for a in R:
            s = sum(P[i][a] * sp.diff(Y[i], X[b]) + P[i][b] * sp.diff(Y[i], X[a]) - (sum(P[i][c] * sp.diff(Y[i], X[c]) for c in R) if a == b else 0) - P[i][b] * V[i][a] for i in (0, 1)); t += sp.diff(s, X[a])
        t += dW[b]; f = sum(sum(sp.diff(P[i][a], X[a]) for a in R) * sp.diff(Y[i], X[b]) for i in (0, 1)); eq = sum(P[i][b] * sum(sp.diff(Y[i], X[a], 2) - sp.diff(V[i][a], X[a]) for a in R) for i in (0, 1)); o.append(sp.simplify(sp.expand(t - f - eq)))
    ok("G, momentum", o == [0, 0, 0], "- Sum rho_i grad Y_i = div of t_ab = Sum_i [P_ia d_b Y_i + P_ib d_a Y_i - delta_ab P_i.dY_i - P_ib W_ia] + delta_ab W, once D^2 Y_i = div W_i holds: what loose charge gets, the halos lose, for any such W")


if __name__ == "__main__":
    say("OWH17, computer algebra. " + L.END); static(); law(); even(); momentum(); say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say(L.END); open(os.path.join(HERE, "owh17_algebra.out"), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
