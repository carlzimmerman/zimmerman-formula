"""KNP1, the attempts on paper, D to J (FROZEN_CRITERIA.md section 5).  python3 -W ignore -B knp1_paper.py -> knp1_paper.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import math, os, numpy as np, sympy as sp; from scipy.integrate import quad; from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); LG = []
def P(s=""): print(s, flush=True); LG.append(s)
G, c, MSUN, GYR = 6.6743e-11, 2.99792458e8, 1.98892e30, 3.15576e16; H0 = .674 * 1e5 / 3.0856776e22; OM, OC = .315, .265; OL = 1 - OM; RC = 3 * H0 ** 2 / (8 * math.pi * G); rc0 = OC * RC; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); KAP = lambda a, f: .5 * a / A0[f]
E = lambda z: math.sqrt(OM * (1 + z) ** 3 + OL); N_ = {f: 3 * H0 * c / a for f, a in A0.items()}; D0 = .08 / 1.08; both = lambda t: " / ".join(t(f) for f in A0); C_ = {}
P("KNP1 on paper. H0 %.4e 1/s, c H0 %.3e m/s^2, matter %.3f, cold charge %.3f. Footings canonical / alt." % (H0, c * H0, OM, OC)); P("N = c Theta/a0 today, Theta = 3 H0: %s;  4 pi G/a0: %s cm^2/g;  c/a0: %s Gyr" % (both(lambda f: "%.2f" % N_[f]), both(lambda f: "%.1f" % (40 * math.pi * G / A0[f])), both(lambda f: "%.0f" % (c / A0[f] / GYR))))

P("\nD. a0 reads the expansion of its own place")
th, a_, Pf, Nn, lam, g8 = sp.symbols("theta a P N lam G", positive=True); D_ = 4 * sp.pi * g8 * Pf * Nn / th; w = -sp.log(1 - D_) - D_; W = (th / Nn) ** 2 / (4 * sp.pi * g8) * w; Es = D_ / (1 - D_)
P("  computer algebra: dW/dP = a0 E(D): %s; W has degree two in (P, theta): %s; dW/dtheta = -theta (D E - 2 w)/(4 pi G N^2): %s" % tuple(sp.simplify(x) == 0 for x in (sp.diff(W, Pf) - th / Nn * Es, Pf * sp.diff(W, Pf) + th * sp.diff(W, th) - 2 * W, sp.diff(W, th) + th * (D_ * Es - 2 * w) / (4 * sp.pi * g8 * Nn ** 2))))
P("  the clock alone, varied: lam theta/(8 pi G) + dW/dtheta is even in space, so theta (1 - 2 f/(lam N^2)) = theta outside, f = D E - 2 w, threshold kept in w")
wt = lambda D: 0. if D <= D0 else -math.log((1 - D) / (1 - D0)) - (D - D0); ff = lambda D: 0. if D <= D0 else D * D / (1 - D) - 2 * wt(D)
def uneven(y, l, N):
    """a0 here over a0 outside where ordinary matter alone pulls with y a0(outside); calm charge in balance: D^2/(1 - D) = y/x"""
    def d(x): q = y / x; return (-q + math.sqrt(q * q + 4 * q)) / 2
    h = lambda x: x * (1 - 2 * ff(d(x)) / (l * N * N)) - 1; return brentq(h, 1, 1e9) if h(1) < 0 else 1.
grow = lambda l: 1101 ** (.9 * l) - 1
for l in (.0015, .003, .005, .01, .02, .04): P("  lam %.4f (ripples %.1f per cent larger): a0 at y = 0.1, 1, 10 over a0 outside: %s" % (l, 100 * grow(l), both(lambda f: ", ".join("%.2f" % uneven(y, l, N_[f]) for y in (.1, 1, 10)))))
x1 = {f: uneven(1, .0015, N_[f]) for f in A0}; need = {f: brentq(lambda l: uneven(1, l, N_[f]) - 1.26, 1e-3, 1) for f in A0}; C_["D"] = all(v > 1.26 for v in x1.values())
P("  at lam 0.0015 a0 is %s times larger where ordinary matter alone pulls with a0 (1.26 allowed); 1.26 needs lam %s, ripples %s per cent larger: %s" % (both(lambda f: "%.2f" % x1[f]), both(lambda f: "%.4f" % need[f]), both(lambda f: "%.1f" % (100 * grow(need[f]))), "CLOSED" if C_["D"] else "OPEN"))

P("\nE. The sum over the sky")
I = lambda z, p=1: quad(lambda x: (1 + x) ** -(p + 1) / E(x) / H0, z, np.inf, limit=400)[0]; sky = lambda z: 4 * math.pi * G * rc0 * c * (1 + z) ** 4 * I(z); s0 = sky(0); r1, r2 = sky(1) / s0, sky(2) / s0
P("  a0 = 4 pi G rho_c c Int a dt = %.3e m/s^2, kappa %s (nothing chosen); with the light not thinned by the expansion %.2e, thinned twice %.2e: which of these it is hangs on what the charge feels" % (s0, both(lambda f: "%.3f" % KAP(s0, f)), 4 * math.pi * G * rc0 * c * I(0, 0), 4 * math.pi * G * rc0 * c * I(0, 2)))
C_["E"] = r2 > 3 ** 1.5 or c / A0["canonical"] / GYR < 246; P("  a0 at z = 1 and 2 over today's: %.2f and %.2f; (1 + z)^1.5 at 2 = %.2f, excluded by Milgrom 2017; charge used up in c/a0 = %s Gyr, limit above 246: %s" % (r1, r2, 3 ** 1.5, both(lambda f: "%.0f" % (c / A0[f] / GYR)), "CLOSED" if C_["E"] else "OPEN"))

P("\nF. The expansion itself")
t, x, y, z = X = sp.symbols("t x y z", real=True); H = sp.symbols("H", positive=True); a = sp.Function("a")(t); phi = 2 + x * y / 3 + (x ** 2 - z ** 2) / 5 + x * y * z / 7 + (x ** 3 - 3 * x * y ** 2) / 11; assert sp.expand(sum(sp.diff(phi, q, 2) for q in X[1:])) == 0
U = 1 + phi / a; g = sp.diag(-U ** -2, *[a ** 2 * U ** 2] * 3); gi = g.inv(); A = [1 / U, 0, 0, 0]; pt = {x: sp.Rational(1, 3), y: sp.Rational(2, 5), z: sp.Rational(-1, 7)}
ch = [[[sum(gi[i, m] * (sp.diff(g[m, j], X[k]) + sp.diff(g[m, k], X[j]) - sp.diff(g[j, k], X[m])) for m in range(4)) / 2 for k in range(4)] for j in range(4)] for i in range(4)]
ric = lambda j, k: sum(sp.diff(ch[i][j][k], X[i]) - sp.diff(ch[i][j][i], X[k]) + sum(ch[i][i][m] * ch[m][j][k] - ch[i][k][m] * ch[m][j][i] for m in range(4)) for i in range(4))
F = sp.Matrix(4, 4, lambda i, j: sp.diff(A[j], X[i]) - sp.diff(A[i], X[j])); FF = sum(F[i, j] ** 2 * gi[i, i] * gi[j, j] for i in range(4) for j in range(4)); aa = sp.symbols("aa", positive=True)
def at(e): e = e.subs(sp.diff(a, t, 2), H ** 2 * a).subs(sp.diff(a, t), H * a).subs(a, aa).subs(pt); return sp.simplify(e)
bad = [(i, j) for i in range(4) for j in range(i, 4) if at(ric(i, j) - 3 * H ** 2 * g[i, j] - 2 * (sum(F[i, m] * F[j, m] * gi[m, m] for m in range(4)) - g[i, j] * FF / 4)) != 0]
mx = [j for j in range(4) if at(sum(sp.diff(sp.sqrt(U ** 4 * a ** 6) * gi[i, i] * gi[j, j] * F[i, j], X[i]) for i in range(4))) != 0]; C_["F"] = not bad and not mx
P("  metric -dt^2/U^2 + a^2 U^2 dx^2, U = 1 + phi/a, a = exp(H t), potential 1/U, phi any harmonic function (a cubic one here): Einstein's equations with Lambda = 3 H^2 and Maxwell's hold in all components at a general place: %s" % C_["F"])
P("  so any number of extremal charges stays at rest while space grows, with no force between them at any order in H (Kastor and Traschen 1993): the extra push must be the push's own: %s" % ("CLOSED" if C_["F"] else "OPEN"))

P("\nG. The meetings as the push's own short-range part")
def Jint(n=160):
    """Int (|P1 + P2|^3 - |P1|^3 - |P2|^3) d^3x for unit sources at distance 1, P = r/r^3; half-space round one of them, angles first"""
    mu, wm = np.polynomial.legendre.leggauss(400); s = 0.; lr, wl = np.polynomial.legendre.leggauss(n); l0, l1 = math.log(1e-4), math.log(1e4)
    for u, wu in zip(lr, wl):
        r = math.exp(.5 * (l1 - l0) * u + .5 * (l1 + l0)); top = min(1., .5 / r); m = -1 + (mu + 1) * (top + 1) / 2; j = (top + 1) / 2; zz, R = r * m, r * np.sqrt(1 - m * m); d = np.sqrt(R * R + (zz - 1) ** 2); p1z, p1r = zz / r ** 3, R / r ** 3; p2z, p2r = (zz - 1) / d ** 3, R / d ** 3
        s += wu * .5 * (l1 - l0) * r ** 3 * 2 * math.pi * j * (wm * (((p1z + p2z) ** 2 + (p1r + p2r) ** 2) ** 1.5 - r ** -6 - d ** -6)).sum()
    return 2 * s
J = Jint(); J2 = Jint(300); P("  energy of two lumps m at distance b from the first correction: G^2 m^3 J/(12 pi a0 b^3), J = %.3f (finer grid %.3f)" % (J, J2))
def lump(s, f, w=2e5): return (s / math.pi) ** 3 * (3 * math.pi * A0[f] * w * w / (G * G * J2)) ** 2 / MSUN
m75 = {f: lump(7.5, f) for f in A0}; C_["G"] = min(m75.values()) > 1e11; P("  lumps that turn each other back at 200 km/s with an area of 75 / 500 cm^2/g weigh %s / %s Msun (canonical, alt); line 1e11: %s" % (", ".join("%.1e" % m75[f] for f in A0), ", ".join("%.1e" % lump(50., f) for f in A0), both(lambda f: "crossed" if m75[f] > 1e11 else "missed by %.0f per cent with the smaller area, crossed with the larger" % (100 * (1 - m75[f] / 1e11)))))
P("  after the page: the whole calm halo of a galaxy of 1e9 Msun is M/D0 = %.1e Msun, less than one such lump: CLOSED by that" % (1e9 / D0)); C_["G"] = min(m75.values()) > 1e9 / D0

P("\nH. The cold part feeds the vacuum at a0/c from an event on (K880)")
kz = lambda z, f: 2 * math.sqrt(OL * RC / G) / quad(lambda q: rc0 * (1 + q) ** 2 / E(q) / H0, 0, z)[0] if f == "canonical" else OL * RC / quad(lambda q: math.sqrt(G * RC) * rc0 * (1 + q) ** 2 / H0, 0, z)[0]; zhalf = {f: brentq(lambda z: kz(z, f) - .5, .1, 200) for f in A0}  # a0/c = kappa root(G rho), rho the vacuum's (canonical) or all of it (alt); the charge used up not taken off
z1 = brentq(lambda z: D0 * E(z) - 1, 1, 50); B0 = 50 * 2e5; z2 = brentq(lambda z: rc0 * (1 + z) ** 3 * B0 / (H0 * E(z)) - 1, 1, 100); P("  kappa = 1/2 needs a start at z = %s (K880's page, with the charge used up taken off: 9.7 / 3.0)" % both(lambda f: "%.1f" % zhalf[f])); hit = False
for nm, ze in (("the threshold falls below the full push", z1), ("last cosmic meetings, once per 1/H", z2)): off = {f: (1 + ze) / (1 + zhalf[f]) - 1 for f in A0}; hit |= any(abs(v) < .05 for v in off.values()); P("  %s: z = %.1f, 1 + z off by %s, kappa %s" % (nm, ze, both(lambda f: "%+.0f per cent" % (100 * off[f])), both(lambda f: "%.2f" % kz(ze, f))))
C_["H"] = not hit; P("  %s" % ("CLOSED" if C_["H"] else "OPEN"))

P("\nI. The breaking speed as the speed at which a full column is one meeting deep: %s km/s against the 900 chosen; read the other way, 900 +- 100 km/s and 333 to 750 cm^2/g ask for a0 = %.2e (%.2e to %.2e), kappa %s" % (both(lambda f: "%.0f" % (B0 * A0[f] / (4 * math.pi * G) / 1e3)), 4 * math.pi * G * 9e5 / B0, 4 * math.pi * G * 8e5 / (B0 * 1.5), 4 * math.pi * G * 1e6 / (B0 / 1.5), both(lambda f: "%.2f" % KAP(4 * math.pi * G * 9e5 / B0, f))))
P("\nJ. Old ideas whose killer is gone. K861 (0.482 to 0.548): the Sun's motion and lensing no longer count, the memory still needs far more than the age of the universe. K867 (0.461): nothing but the calm charge would show it, the 55 / 46 Gyr stay. K913: its collisions, 16 H0/(rho_c c) = %.0f cm^2/g, are what the law of meetings has (500), but kappa was never fixed by it and a fifth to a quarter of the clumped charge would be gone. All three stay CLOSED, each by its second reason" % (160 * H0 / (rc0 * c)))

P("\nCounting. Pure numbers tried by hand while looking (kappa, canonical / alt):")
H_ = [("c H/(2 pi)", c * H0 / (2 * math.pi)), ("c H/6", c * H0 / 6), ("c H/4", c * H0 / 4), ("c H/(3 root 3)", c * H0 / 3 ** 1.5), ("c H/2", c * H0 / 2), ("all matter inside c/H", 4 * math.pi * G * OM * RC * c / H0 / 3), ("cold charge inside c/H", 4 * math.pi * G * rc0 * c / H0 / 3), ("sky sum", s0), ("sky sum, light not thinned", 4 * math.pi * G * rc0 * c * I(0, 0)), ("sky sum, thinned twice", 4 * math.pi * G * rc0 * c * I(0, 2)), ("area 75 cm^2/g", 40 * math.pi * G / 75), ("area 90 per cent of 500 x 0.15 at w_b", 4 * math.pi * G * 9e5 / B0)]
P("  " + "; ".join("%s %s" % (n, both(lambda f: "%.2f" % KAP(v, f))) for n, v in H_)); n1 = {f: sum(.42 <= KAP(v, f) <= .60 for _, v in H_) for f in A0}; P("  in 0.42 to 0.60: %s of %d. Spread evenly in the logarithm over the factor of 30 that such guesses cover, %.1f would fall there by luck. No number near 1/2 counts." % (both(lambda f: "%d" % n1[f]), len(H_), len(H_) * math.log(.6 / .42) / math.log(30)))
P("\nCLOSED by their own lines: " + ", ".join(k for k in "DEFGH" if C_[k]) + "; open: " + (", ".join(k for k in "DEFGH" if not C_[k]) or "none")); P("\nKNP1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/knp1_paper.out", "w").write("\n".join(LG) + "\n")
