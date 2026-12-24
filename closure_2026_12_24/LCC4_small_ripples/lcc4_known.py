"""LCC4: do the frozen equations give what is known, by routes other than the one the proof takes? Computer algebra and direct integration; no data.
  python3 -B lcc4_known.py          -> lcc4_known.out, exit 0
  python3 -B lcc4_known.py MUTATE   -> lcc4_known_MUTATE.out, exit 1: 3 in place of 2 + 3 lam's 2 in the shift equation, and 9 lam/10 cut to lam/2 in the growth bound
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
MUT = "MUTATE" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], 0
def ok(c, s):
    global bad; c = bool(c); bad += not c; LG.append(("PASS  " if c else "FAIL  ") + s); print(LG[-1], flush=True)
t, x, e = sp.symbols("t x e"); lam, Lam, G, M, M1, M2, m1, f1, q = sp.symbols("lam Lam G M M1 M2 m1 f1 q", positive=True); a = sp.Function("a", positive=True)(t); H = a.diff(t) / a; pi = sp.pi; TWO = 3 if MUT else 2
A, B, C, V, Y, K, N1, U1, P, Q, Zt, X = (sp.Function(n)(t, x) for n in ("A", "B", "C", "V", "Y", "K", "N1", "U1", "P", "Q", "Zt", "X")); F1 = 1 + 3 * lam / 2
rho = M / a ** 3; acc = sp.solve(sp.Eq(F1 * (sp.Symbol("w") / a - H ** 2), -4 * pi * G * rho), sp.Symbol("w"))[0]; LAM = 3 * F1 * H ** 2 - 8 * pi * G * rho          # the universe of LCC3
def bg(z):
    z = sp.expand(z.subs(Lam, LAM).doit())
    for n in (4, 3, 2):
        z = z.subs(a.diff(t, n), sp.diff(acc, t, n - 2).doit()).doit()
    return sp.simplify(sp.expand(z))
def eqs(A, B, C, V, Y=0, K=0, nu=0, mu=0, lam=lam, V_only=False):
    """the frozen equations for ripples that depend on t and x alone; matter moved by V along x: clock, shift, shear (11 less 22), size, bits: left less right"""
    L = lambda z: sp.diff(z, x, 2); w = (TWO + 3 * lam) * (sp.diff(C, t) - H * A) - lam * L(B) / a ** 2; X = A + C + sp.diff(B, t) + H * B
    return [(1 + 3 * lam / 2) * H * (3 * (sp.diff(C, t) - H * A) - L(B) / a ** 2) - L(C) / a ** 2 + 4 * pi * G * M * (sp.diff(V, x) + 3 * C) / a ** 3, sp.diff(w, x) - 8 * pi * G * M * (sp.diff(B, x) + a ** 2 * sp.diff(V, t)) / a ** 3, L(X),
            sp.diff(w, t) + 3 * H * w + 8 * pi * G * (rho * A + nu * Y + mu * K) - sp.Rational(2, 3) * L(X) / a ** 2, sp.diff(sp.diff(B, x) + a ** 2 * sp.diff(V, t), t) + sp.diff(A, x)]
# 1. the action itself, written with the slices' own curvature and bending (not by first slopes), expanded to second order for ripples along x
nn, hx, hy, sh = 1 + e * A, a ** 2 * (1 + 2 * e * C) , a ** 2 * (1 + 2 * e * (C + X)), e * B.diff(x)          # X: a test change of the two directions across the wave
Kx = (hx.diff(t) - 2 * sh.diff(x) + sh * hx.diff(x) / hx) / (2 * nn * hx); Ky = (hy.diff(t) - sh * hy.diff(x) / hx) / (2 * nn * hy); s = sp.log(hy) / 2; dl = lambda z: z.diff(x) / sp.sqrt(hx)
R3 = -(4 * dl(dl(s)) + 6 * dl(s) ** 2); vol = nn * sp.sqrt(hx) * hy; grav = vol * (Kx ** 2 + 2 * Ky ** 2 - (1 + lam) * (Kx + 2 * Ky) ** 2 + R3 - 2 * Lam) / (16 * pi * G)
def at(fn): return fn + e * V * fn.diff(x) + e ** 2 * V ** 2 * fn.diff(x, 2) / 2
def dust(M, m, f, V): 
    v = e * V.diff(t); g00 = -(1 + e * at(A)) ** 2 + (e * B.diff(x)) ** 2 / a ** 2; return -M * sp.sqrt(-(g00 + 2 * e * at(B.diff(x)) * v + a ** 2 * v ** 2)) - m * (f * e * at(Y) + e * at(K)) * (1 + e * at(A))
nu0, mu0 = m1 * f1 / a ** 3, m1 / a ** 3; push = vol * (e * P * e * Y.diff(x) + e * Y * (nu0 + e * N1) + e * K * (mu0 + e * U1) + e * Q * e * K.diff(x) + e * Zt * e * N1.diff(x))
S2 = sum(sp.expand(sp.series(z, e, 0, 3).removeO().coeff(e, 2).doit()) for z in (grav, push, dust(M, m1, f1, V)))
def EL(L, u):
    r = sp.diff(L, u); L = sp.expand(L)
    for d in sorted({D for D in L.atoms(sp.Derivative) if D.expr == u}, key=str):
        c = L.coeff(d, 1) + 2 * d * L.coeff(d, 2); z = c
        for v_, n in d.variable_count: z = sp.diff(z, v_, n)
        r += (-1) ** sum(n for _, n in d.variable_count) * z
    return r
S0 = S2.subs(X, 0).doit(); E = eqs(A, B, C, V, Y, K, nu0, mu0); even = {Y.diff(x): 0, K.diff(x): 0, Y.diff(x, 2): 0, K.diff(x, 2): 0}; ev = lambda z: sp.expand(z).subs({Y.diff(x, 2): 0, K.diff(x, 2): 0}).subs({Y.diff(x): 0, K.diff(x): 0})
r = bg(ev(EL(S0, A)) - a ** 3 / (4 * pi * G) * E[0]); ok(r == 0, "the clock rate varied in the action written with the slices' curvature gives the clock equation")
r = bg(ev(EL(S0, B)) - sp.diff(E[1] * a / (8 * pi * G), x)); ok(r == 0, "the shift varied gives the shift equation (its slope along the wave)")
eC = bg(ev(EL(S0, C))); eX = bg(ev(EL(S2, X)).subs(X, 0).doit()); r1 = bg(eC - 3 * a ** 3 / (8 * pi * G) * E[3]); r2 = bg(eX - sp.Rational(2, 3) * eC + a / (12 * pi * G) * E[2])
ok(r1 == 0 and r2 == 0, "the size varied along and across the wave gives the size equation, push's y and kap included, and the shear equation")
r = bg(ev(EL(S0, V)) + M * E[4]); ok(r == 0, "the place of matter varied gives the bits' equation")
r = [bg(EL(S0, Y) - a ** 3 * (N1 + 3 * nu0 * C + m1 * f1 * V.diff(x) / a ** 3 - P.diff(x))), bg(EL(S0, K) - a ** 3 * (U1 + 3 * mu0 * C + m1 * V.diff(x) / a ** 3 - Q.diff(x))), bg(EL(S0, P) - a ** 3 * Y.diff(x)), bg(EL(S0, N1) - a ** 3 * (Y - Zt.diff(x)))]; ok(all(z == 0 for z in r), "y, kap, the flux and nu varied give flux, charge, no push and holds")
# 2. a universe seen in other coordinates is no ripple when lam = 0 (no clock is singled out), and is one that the clock forbids when lam is not 0
Ti = sp.Function("T")(t, x); g = eqs(Ti.diff(t), -Ti, H * Ti, 0 * x); ok(all(sp.simplify(bg(z).subs(lam, 0)) == 0 for z in g), "other time slices of the uniform universe solve the equations at lam = 0")
g = eqs(Ti.diff(t), -Ti, H * Ti, 0 * x); ok(any(bg(z) != 0 for z in g), "and not at lam above 0: the clock is seen")
# 3. Einstein's equations from curvature, for one wave of the matter age: A = -C = p cos qx, B = 0
p = sp.Symbol("p"); at_ = t ** sp.Rational(2, 3); Gm = 1 / (6 * pi); hw = lambda t: 0          # 6 pi G M = 1
g4 = sp.diag(-(1 + 2 * e * p * sp.cos(q * x)), *[at_ ** 2 * (1 - 2 * e * p * sp.cos(q * x))] * 3); co = [t, x, sp.Symbol("y_"), sp.Symbol("z_")]; gi = g4.inv(); Ga = [[[sum(gi[i, l] * (g4[l, j].diff(co[k]) + g4[l, k].diff(co[j]) - g4[j, k].diff(co[l])) for l in range(4)) / 2 for k in range(4)] for j in range(4)] for i in range(4)]
Ri = sp.Matrix(4, 4, lambda i, j: sum(Ga[l][i][j].diff(co[l]) - Ga[l][i][l].diff(co[j]) + sum(Ga[l][l][k] * Ga[k][i][j] - Ga[l][j][k] * Ga[k][i][l] for k in range(4)) for l in range(4))); Rs = sum(gi[i, j] * Ri[i, j] for i in range(4) for j in range(4)); Ei = lambda i, j: sp.simplify(sp.diff(Ri[i, j] - g4[i, j] * Rs / 2, e).subs(e, 0))
hN = sp.Function("h")(t); dr = (-Ei(0, 0) / 1, ); d0 = sp.simplify(sp.diff(((Ri[0, 0] - g4[0, 0] * Rs / 2) * -gi[0, 0]), e).subs(e, 0)); dens = d0 / (sp.Rational(4, 3) / t ** 2)          # density ripple from Einstein's 00 equation, on slices at rest
hh = sp.simplify(dens / sp.cos(q * x)) - 3 * p; u = sp.simplify(-Ei(0, 1) / (sp.Rational(4, 3) / t ** 2)); vv = u / at_ ** 2          # matter count h = density ripple + 3C; rho u_1 = -G_01/(8 pi G)
sb = lambda z: sp.simplify(z.subs(a, at_).doit().subs({lam: 0, M: Gm / G}).doit()); hc = hh; ok(sp.simplify(sp.diff(-hc * sp.sin(q * x) / q, t) - vv) == 0, "Einstein's equations from curvature, a wave of the matter age: matter moves as its count says, height h = %s" % sp.factor(hc))
g = eqs(p * sp.cos(q * x), 0 * x, -p * sp.cos(q * x), -hc * sp.sin(q * x) / q, lam=sp.Integer(0)); ok(all(sb(z) == 0 for z in g), "that wave solves the frozen equations")
def hub(z): return sp.diff(z, t) / z
def pull(h, a, rho): return (h - 3 * hub(a) * a ** 2 * sp.diff(h, t) / q ** 2) / (1 + 12 * pi * G * rho * a ** 2 / q ** 2)
rm = 1 / (6 * pi * G * t ** 2); d = sp.simplify(pull(hc, at_, rm)); ok(sp.simplify(sp.diff(hc, t, 2) + 2 * hub(at_) * sp.diff(hc, t) - 4 * pi * G * rm * d) == 0 and sp.simplify(d / t ** sp.Rational(2, 3)).has(t) is False, "the law of growth holds for it, and the ripple that pulls grows as the size")
ok(sp.simplify((q ** 2 * p + 4 * pi * G * rm * at_ ** 2 * d)) == 0, "and Poisson's equation with the full G")
# 4. direct integration of the law of growth through the matter age and Lambda's, from a 1091st of the size to today
def run(lam, k0, over, OM=.315, ai=1 / 1091.):
    Oi = OM / ai ** 3 / (OM / ai ** 3 + 1 - OM); f = 1 + 1.5 * lam; g0 = 1 / (1 + 5 * k0 / 3)
    def F(l, y, f): c = math.exp(l); O = OM / c ** 3 / (OM / c ** 3 + 1 - OM); k = k0 * ai / c; g = y[0]; return [-g * g - (2 - 1.5 * O) * g + 1.5 * O * (f - 3 * g * k / (4.5 * O)) / (1 + k), g]
    L = np.linspace(math.log(ai), 0, 400); r = [solve_ivp(F, (L[0], 0), [g, 0.], args=(ff,), t_eval=L, rtol=1e-10, atol=1e-13).y[1] for ff, g in ((1., g0), (f, g0 + over * lam))]; return L - L[0], r[1] - r[0]
worst = 1.; lo = 1.; CUT = .5 if MUT else .9
for l_ in (.001, .01, .1, 1.):
    for k0 in (0., .01, 1., 100.):
        for ov in (0., .9): n, dlt = run(l_, k0, ov); worst = min(worst, float((CUT * l_ * n[1:] - dlt[1:]).min())); lo = min(lo, float(dlt[1:].min()))
ok(lo > -1e-9 and worst > -1e-9, "R5 in 32 runs, lam 0.001 to 1, waves far inside to far outside the horizon: never below ordinary cold matter, never above size^(9 lam/10) (closest %.1e, %.1e in ln)" % (lo, worst))
pw = (math.sqrt(25.036) - 1) / 4 - 1; n, dlt = run(.001, 0., pw / .001); ok(abs(100 * (math.exp(dlt[-1]) - 1) - .61) < .006, "RFM3's number, short waves at lam 0.001 with its starts: %+.3f per cent (RFM3: +0.61); the bound allows %+.3f" % (100 * (math.exp(dlt[-1]) - 1), 100 * (1091 ** .0009 - 1)))
LG.append("%d checks, %d failed" % (len(LG), bad)); LG.append("LCC4; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); print("\n".join(LG[-2:]))
open(os.path.join(HERE, "lcc4_known%s.out" % ("_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
