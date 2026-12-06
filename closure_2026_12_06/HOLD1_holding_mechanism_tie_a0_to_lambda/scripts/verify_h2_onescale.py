"""HOLD1 H2: can the law's FORM and scale emerge from a one-scale clock sector? (FROZEN_CRITERIA.md section 3, H2)

Static spherical AQUAL normalisation (c = 1): L_eff(g) with L_eff'(g) = g_N / K, K = 4 pi G; Newton is L = g^2/(2K).
(a) analytic one-scale sectors: L_eff = g^2/(2K) - (S/K) j(g^2/S), quadratic cancelled (j'(0) = 1/2).
(b) non-analytic: L_eff = (S/K) f(g/sqrt(S)); emergent a0 = sqrt(S)/(3 c3), c3 the s^3 coefficient.
Units S: Lambda, Lambda/3 (H^2), Lambda/2 (K rho_DE), Lambda/(8 pi) (G rho_DE); kappa = N sqrt(8 pi S/Lambda).
--mutate plants an extra s^3/6 in f1 (the adopted shape): the simple-law known answer must fail.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sympy as sp
from hold1_common import Checker, decoys_hit, reaches

ck = Checker("verify_h2_onescale")
g, S, K, y, s, gN, a0 = sp.symbols("g S K y s g_N a0", positive=True)

# (a) analytic sectors: deep power n of L_eff ~ g^n; spherical flux g^(n-1) ~ 1/r^2 -> g ~ r^(-2/(n-1)); flat needs n = 3
for name, j in (("DBI sqrt(1+y)-1", sp.sqrt(1 + y) - 1), ("log ln(1+y)/2", sp.log(1 + y) / 2),
                ("exp (e^y-1)/2", (sp.exp(y) - 1) / 2)):
    ck.check(f"(a) {name}: j'(0) = 1/2 (quadratic cancels)", sp.diff(j, y).subs(y, 0) == sp.Rational(1, 2))
    Leff = g ** 2 / (2 * K) - (S / K) * j.subs(y, g ** 2 / S)
    ser = sp.series(Leff, g, 0, 7).removeO()
    n = min(sp.Poly(ser, g).monoms())[0]
    ck.check(f"(a) {name}: deep power n = {n} is even, g ~ r^({sp.Rational(-2, n - 1)}); flat curves impossible",
             n % 2 == 0 and n != 3, f"leading term {sp.factor(ser.coeff(g, n))} g^{n}")
ck.say("(a) Any L_eff analytic in g^2 has even deep power n >= 4 (n = 2 is Newton), so the deep law (n = 3) cannot emerge:"
       " the law needs a term non-analytic in g^2 (|g|^3).")

# (b) non-analytic sectors
f1 = s ** 2 / 2 - s + sp.log(1 + s) + (s ** 3 / 6 if ck.mutate else 0)
shapes = (("f1 adopted s^2/2 - s + ln(1+s)", f1), ("f2 s^3/(3+2s)", s ** 3 / (3 + 2 * s)),
          ("f3 (s^2/2)(1-exp(-2s/3))", (s ** 2 / 2) * (1 - sp.exp(-2 * s / 3))))
Ns = {}
for name, f in shapes:
    c3 = sp.series(f, s, 0, 4).removeO().coeff(s, 3)
    c2small = sp.series(f, s, 0, 4).removeO().coeff(s, 2)
    big = sp.limit(f / s ** 2, s, sp.oo)
    ck.check(f"(b) {name}: no s^2 at small s, s^2/2 at large s (Newton)", c2small == 0 and big == sp.Rational(1, 2),
             f"c3 = {c3}")
    Ns[name] = 1 / (3 * c3)
# known answer: f1 gives exactly the simple law g_N = g^2/(g + a0) with a0 = sqrt(S) (KAV1 / EQ1)
Leff1 = (S / K) * f1.subs(s, g / sp.sqrt(S))
flux = sp.simplify(K * sp.diff(Leff1, g))
ck.check("KA f1 reproduces the law g_N = g^2/(g + sqrt(S))", sp.simplify(flux - g ** 2 / (g + sp.sqrt(S))) == 0,
         f"K L'(g) = {flux}")
ck.check("(b) every frozen shape gives N = 1 only because c3 = 1/3 was written in; c3 is a free shape number",
         all(v == 1 for v in Ns.values()), str(Ns))
# general: L_eff ~ c3 |g|^3/(K sqrt S) => a0 = sqrt(S)/(3 c3)
c3s = sp.symbols("c3", positive=True)
deep = sp.solve(sp.Eq(3 * c3s * g ** 2 / sp.sqrt(S), gN), gN)[0]
ck.check("(b) deep regime g^2 = g_N sqrt(S)/(3 c3)", sp.simplify(deep - 3 * c3s * g ** 2 / sp.sqrt(S)) == 0)

# kappa for the natural units at N = 1
Lam = sp.symbols("Lambda", positive=True)
units = {"Lambda": Lam, "H^2 = Lambda/3": Lam / 3, "K rho_DE = Lambda/2": Lam / 2, "G rho_DE = Lambda/(8 pi)": Lam / (8 * sp.pi)}
res = {}
for un, Sv in units.items():
    kap = sp.simplify(sp.sqrt(8 * sp.pi * Sv / Lam))
    res[un] = (kap, float(kap), decoys_hit(float(kap)))
    ck.say(f"  unit {un}: kappa = {kap} = {float(kap):.4f}; decoys {decoys_hit(float(kap))}; 1/2? {reaches(float(kap), 0.5)}")
ck.check("KA K rho_DE unit gives 2 sqrt(pi) = 3.545 (KAV1 R2 / KDL1 C6)", res["K rho_DE = Lambda/2"][0] == 2 * sp.sqrt(sp.pi))
ck.check("KA G rho_DE unit gives kappa = 1 (K154: parameter-free shapes give 1)", res["G rho_DE = Lambda/(8 pi)"][0] == 1)
ck.check("MENU: natural units reach named decoys (2.894, 3.545) and not 1/2",
         any(r[2] for r in res.values()) and not any(reaches(r[1], 0.5) for r in res.values()))
need = {un: sp.nsimplify(sp.Rational(1, 2) / r[0]) for un, r in res.items()}
ck.say(f"  N (= 1/(3 c3)) that 1/2 needs per unit: {need}")
ck.check("1/2 needs N = 1/2 in the G rho_DE unit: the G unit plus the factor 1/2, premise A's two parts",
         need["G rho_DE = Lambda/(8 pi)"] == sp.Rational(1, 2))
ck.finish()
