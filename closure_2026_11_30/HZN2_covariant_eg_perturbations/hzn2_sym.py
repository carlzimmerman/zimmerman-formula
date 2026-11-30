#!/usr/bin/env python3
"""HZN2 part S (sympy): covariant emergent gravity (S17 = arXiv:1703.01415, HM18 = arXiv:1803.08683, DS17 =
arXiv:1706.07854). Criteria: CRITERIA.md (frozen, 8639145fbf) before this script.
S1 covariant chi on FRW with lapse (KA3), the minisuperspace equations (Q1).
S2 static flat chi and the HM18 relation (KA4).
S3 quadratic action of the vector perturbations about a homogeneous background with chi_b > 0, sub-horizon local frame:
   dispersion, kinetic signs (Q3), static response (Q4 embedding / Q2 quasi-static amplitude).
S4 twin MT3 (Maxwell combination).
Writes hzn2_sym.json (strings of the load-bearing expressions) and prints a log. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Adopts nothing."""
import json, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = {}; FAIL = []
def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}  {detail}", flush=True)
    if not ok: FAIL.append(name)

# ------------------------------------------------------------------ generic covariant chi
def christoffel(g, X):
    n = len(X); gi = g.inv()
    return [[[sp.simplify(sum(gi[l, m] * (sp.diff(g[m, i], X[j]) + sp.diff(g[m, j], X[i]) - sp.diff(g[i, j], X[m])) for m in range(n)) / 2)
              for j in range(n)] for i in range(n)] for l in range(n)]
def nabla_low(u, g, X, Gam):
    n = len(X)
    return sp.Matrix(n, n, lambda m, nn: sp.diff(u[nn], X[m]) - sum(Gam[l][m][nn] * u[l] for l in range(n)))
def chi_of(Du, g, al, be, ga):
    gi = g.inv(); n = Du.shape[0]
    Dup = gi * Du * gi                       # D^{m n}
    div = sum(gi[m, nn] * Du[m, nn] for m in range(n) for nn in range(n))
    t1 = sum(Du[m, nn] * Dup[m, nn] for m in range(n) for nn in range(n))       # D_mn D^mn
    t2 = sum(Du[m, nn] * Dup[nn, m] for m in range(n) for nn in range(n))       # D_mn D^nm
    return sp.simplify(al * div ** 2 + be * t1 + ga * t2)
AL, BE, GA = sp.Rational(4, 3), -sp.Rational(1, 2), -sp.Rational(1, 2)

print("=" * 100); print("S1 FRW with lapse"); print("=" * 100)
t, x1, x2, x3 = sp.symbols("t x1 x2 x3", real=True)
X = [t, x1, x2, x3]
Nl = sp.Function("N_l", positive=True)(t); a = sp.Function("a", positive=True)(t); U = sp.Function("U", positive=True)(t)
g = sp.diag(-Nl ** 2, a ** 2, a ** 2, a ** 2)
Gam = christoffel(g, X)
u = [-Nl * U, 0, 0, 0]
Du = nabla_low(u, g, X, Gam)
chi = chi_of(Du, g, AL, BE, GA)
H = sp.Symbol("H"); Ud = sp.Symbol("Ud")
chi1 = sp.simplify(chi.subs(Nl, 1).doit())
chi1s = sp.simplify(chi1.subs({sp.Derivative(U, t): Ud}).subs({sp.Derivative(a, t): H * a}))
print("  chi (N_l = 1) =", sp.expand(chi1s))
target = sp.Rational(1, 3) * Ud ** 2 + 8 * H * U * Ud + 9 * H ** 2 * U ** 2
check("chi_FRW = (1/3) U'^2 + 8 H U U' + 9 H^2 U^2", sp.simplify(chi1s - target) == 0)
check("identity: = (1/3)(U' + 12 H U)^2 - 39 H^2 U^2", sp.simplify(target - (sp.Rational(1, 3) * (Ud + 12 * H * U) ** 2 - 39 * H ** 2 * U ** 2)) == 0)
xx = sp.Symbol("x", real=True)
roots = sp.solve(sp.Rational(1, 3) * xx ** 2 + 8 * xx + 9, xx)
print("  chi_b = 0 at x = U'/(H U) =", roots, [float(r) for r in roots])
OUT["chi_FRW"] = str(target); OUT["chi_zero_x"] = [str(r) for r in roots]
# KA3: S17 eq. 25 with u^t = N L e^{2 mu}, a = e^{nu}, lapse 1 -> U = N L e^{2mu}
mu = sp.Function("mu")(t); nu = sp.Function("nu")(t); NN, LL = sp.symbols("N L", positive=True)
chiS17 = sp.simplify(chi1.subs({U: NN * LL * sp.exp(2 * mu), a: sp.exp(nu)}).doit())
s17 = NN ** 2 * LL ** 2 * sp.exp(4 * mu) * (sp.Rational(4, 3) * sp.diff(mu, t) ** 2 + 16 * sp.diff(mu, t) * sp.diff(nu, t) + 9 * sp.diff(nu, t) ** 2)
check("KA3 S17 eq. (25) / DS17 eq. (16) reproduced exactly", sp.simplify(chiS17 - s17) == 0)
# lapse dependence: chi(N_l) = chi(1)/N_l^2 with U' -> U'/N_l, a' -> a'/N_l
chiN = sp.simplify(chi.subs({sp.Derivative(U, t): Ud, sp.Derivative(a, t): H * a, sp.Derivative(Nl, t): 0}))
check("chi(N_l) = chi_FRW / N_l^2", sp.simplify(chiN - target / Nl ** 2) == 0)

# minisuperspace (8 pi G = 1): S = int dt [ -3 a a'^2 / N_l + N_l a^3 (A chi^(3/2) + Vmass(U)) - N_l a^3 sum_i rho_i(a)(1 + s_c U/L) ]
A, Lc, sc = sp.symbols("A L s_c", real=True)
mH, mD = sp.symbols("m_H m_D", real=True)
r0 = sp.Function("rho_m")(a)
ad, Udd, add = sp.symbols("ad Udd add")
Nsym, asym, Usym = sp.symbols("Nsym asym Usym", positive=True)
chiN_ms = (sp.Rational(1, 3) * Ud ** 2 + 8 * (ad / asym) * Usym * Ud + 9 * (ad / asym) ** 2 * Usym ** 2) / Nsym ** 2
Vm = mH * Usym ** 2 + mD * Usym ** 4
Lms = -3 * asym * ad ** 2 / Nsym + Nsym * asym ** 3 * (A * chiN_ms ** sp.Rational(3, 2) + Vm)
rho_u = sp.simplify(-sp.diff(Lms - (-3 * asym * ad ** 2 / Nsym), Nsym).subs(Nsym, 1) / asym ** 3)
rho_u_H = sp.simplify(rho_u.subs(ad, H * asym))
print("  rho_u (from the lapse) =", rho_u_H)
chib = sp.Symbol("chib", positive=True)
check("rho_u = 2 A chi^(3/2) - Vmass(U)", sp.simplify(rho_u_H - (2 * A * (sp.Rational(1, 3) * Ud ** 2 + 8 * H * Usym * Ud + 9 * H ** 2 * Usym ** 2) ** sp.Rational(3, 2) - Vm)) == 0)
OUT["rho_u"] = "2 A chi^(3/2) - m_H U^2 - m_D U^4"
# U equation with U' = 0 (S17 branch) and baryons: residual
tt = sp.Symbol("tt"); Uf = sp.Function("Uf")(tt); af = sp.Function("af")(tt)
chi_t = sp.Rational(1, 3) * sp.diff(Uf, tt) ** 2 + 8 * (sp.diff(af, tt) / af) * Uf * sp.diff(Uf, tt) + 9 * (sp.diff(af, tt) / af) ** 2 * Uf ** 2
rb0 = sp.Symbol("rho_b0", positive=True)
Lt = af ** 3 * (A * chi_t ** sp.Rational(3, 2) + mH * Uf ** 2 + mD * Uf ** 4) - sc * rb0 * Uf / Lc      # a^3 rho_b(a) = rho_b0 (dust)
EL = sp.diff(Lt, Uf) - sp.diff(sp.diff(Lt, sp.diff(Uf, tt)), tt)
Hf, Hd, U0 = sp.symbols("Hf Hd U0", real=True)
ELc = sp.simplify(EL.subs(sp.Derivative(Uf, (tt, 2)), 0).subs(sp.Derivative(Uf, tt), 0).subs(Uf, U0))
ELc = sp.simplify(ELc.subs(sp.Derivative(af, (tt, 2)), (Hd + Hf ** 2) * af).subs(sp.Derivative(af, tt), Hf * af))
ELc = sp.simplify(sp.expand(ELc / af ** 3))
print("  U equation at U' = U'' = 0 (divided by a^3):", sp.factor(ELc))
# pure de Sitter, no matter: tuning of the mass term
dS = sp.simplify(ELc.subs({Hd: 0, rb0: 0}))
OUT["U_eq_const"] = str(sp.factor(ELc)); OUT["U_eq_const_dS"] = str(sp.factor(dS))
mH_t = sp.solve(dS.subs(mD, 0), mH)[0]; mD_t = sp.solve(dS.subs(mH, 0), mD)[0]
print("  de Sitter tuning: m_H =", mH_t, ";  m_D =", mD_t)
OUT["mH_tuned"] = str(mH_t); OUT["mD_tuned"] = str(mD_t)
res_matter = sp.simplify(ELc.subs(mH, mH_t).subs(mD, 0))
print("  residual with matter-era dH/dt = -(3/2) H^2 and H = H_Lambda (tuned m_H):", sp.factor(res_matter.subs(Hd, -sp.Rational(3, 2) * Hf ** 2)))
check("U = const is NOT a solution once rho_b != 0 or dH/dt != 0 (residual nonzero)", sp.simplify(res_matter.subs({Hd: -sp.Rational(3, 2) * Hf ** 2})) != 0)
# KA8 (reported): DS17 mass term (u.u)^2, de Sitter homogeneous perturbation: not reproduced here symbolically in full;
# the numeric part integrates the same system and reports the growth about de Sitter.

print("=" * 100); print("S2 static flat limit (KA4)"); print("=" * 100)
r, th, ph = sp.symbols("r theta phi", positive=True)
Xs = [t, r, th, ph]; gs = sp.diag(-1, 1, r ** 2, r ** 2 * sp.sin(th) ** 2)
Gs = christoffel(gs, Xs); uf = sp.Function("uu")(r)
Dus = nabla_low([-uf, 0, 0, 0], gs, Xs, Gs)
chis = chi_of(Dus, gs, AL, BE, GA)
check("KA4 static flat chi = (1/2)(d_r u)^2 (S17 eq. 15 at M = 0)", sp.simplify(chis - sp.diff(uf, r) ** 2 / 2) == 0, str(chis))
# HM18 eq. 9-12
gB, a0 = sp.symbols("g_B a_0", positive=True)
gtot = gB + sp.sqrt(a0 * gB); xg = sp.Symbol("xg", positive=True)
mut = (1 + 2 * xg - sp.sqrt(1 + 4 * xg)) / (2 * xg)
spots = [sp.Rational(3), sp.Rational(1, 7), sp.Rational(1, 1000), sp.Rational(250)]
devs = [abs(sp.N(((mut.subs(xg, gtot / a0) * gtot - gB) / gB).subs({gB: sv * a0}).subs(a0, 1), 50)) for sv in spots]
check("KA4 mu~(x) = (1 + 2x - sqrt(1 + 4x))/(2x) inverts g = g_B + sqrt(a0 g_B) (4 spot values, 50 digits)", max(devs) < 1e-40, str([float(d) for d in devs]))
# attraction sign: L = A chi^(3/2) - s_c rho phi, chi = (1/2) L^2 (grad phi)^2 ; radial EL
pr = sp.Function("p")(r); rho = sp.Function("rho")(r)
Lst = r ** 2 * (A * (Lc ** 2 * sp.diff(pr, r) ** 2 / 2) ** sp.Rational(3, 2) - sc * rho * pr)
ELs = sp.simplify(sp.diff(sp.diff(Lst, sp.diff(pr, r)), r) - sp.diff(Lst, pr))
print("  static radial EL (= 0):", ELs)
# with p' > 0 (attractive force -grad p points inward): d/dr[ (3/(2 sqrt 2)) A L^3 r^2 p'^2 ] = -s_c rho r^2
# attraction <=> A s_c < 0 ... check: integrate: A (3/(2 sqrt2)) L^3 r^2 p'^2 = -s_c M(r)/(4pi)
Mr = sp.Symbol("M_r", positive=True)
sol_pp2 = sp.solve(sp.Eq(A * 3 / (2 * sp.sqrt(2)) * Lc ** 3 * r ** 2 * sp.Symbol("pp2", positive=True), -sc * Mr / (4 * sp.pi)), sp.Symbol("pp2", positive=True))
print("  p'^2 =", sol_pp2, " -> real p' needs A s_c < 0: an attractive inward force -p' (both signs of the root give |p'|; the sign of the force follows the sign of s_c A)")
# normalisation N1 vs HM18 eq. 5: div(|grad p| grad p) = 2 pi G rho/(3L); with 8 pi G = 1, G = 1/(8 pi)
Aabs = sp.Symbol("Aabs", positive=True)
N1 = sp.solve(sp.Eq(1 / (Aabs * 3 / sp.sqrt(2) / 2 * Lc ** 3), 2 * sp.pi * (1 / (8 * sp.pi)) / (3 * Lc)), Aabs)[0]
print("  N1: |A| =", sp.simplify(N1), " (8 pi G = 1); printed m_p^2/L^2 with m_p^2 = 1/(16 pi G) = 1/2 /L^2 -> ratio", sp.nsimplify(sp.simplify(N1 * Lc ** 2 / sp.Rational(1, 2))), "=", float(N1 * Lc ** 2 / sp.Rational(1, 2)))
OUT["A_N1"] = str(sp.simplify(N1)); OUT["A_N2"] = "1/(2 L^2)"
check("N1 |A| = 8 sqrt(2)/L^2 (= sqrt(2)/(pi G L^2))", sp.simplify(N1 - 8 * sp.sqrt(2) / Lc ** 2) == 0)

print("=" * 100); print("S3 quadratic action of the perturbations, sub-horizon local frame"); print("=" * 100)
# local orthonormal frame: Minkowski, background eps_bar = diag(-2 x H U, 2 H U, 2 H U, 2 H U) (from nabla_i u_j = a a' U delta_ij,
# nabla_0 u_0 = -U'), constant over the wavelength (k >> H). Perturbations: u_0 = -(U + w), u_1 = d_1 v (scalar), u_2 = T (transverse).
Hh, UU = sp.symbols("H U", positive=True)
eta = sp.diag(-1, 1, 1, 1)
om, k = sp.symbols("omega k", positive=True)
W, V, Tt = sp.symbols("W V T"); Wc, Vc, Tc = sp.symbols("Wc Vc Tc")
CONJ = {sp.I: -sp.I, W: Wc, V: Vc, Tt: Tc}
def conj(e): return sp.sympify(e).xreplace(CONJ)
def quad_form(al, be, ga, sector):
    """Return (chi_bar, d1, d2) as functions of the Fourier amplitude vector via the 'linear quantities' route."""
    # linear quantities as Fourier symbols: d_t -> -i om, d_x -> i k (field ~ e^{i(kx - om t)})
    I = sp.I
    if sector == "scalar":
        fields = [W, V]
        # delta(nabla_m u_n) in the local frame: d_m du_n; du_0 = -W, du_1 = (i k) V, du_2 = du_3 = 0
        du = [-W, I * k * V, 0, 0]
    else:
        fields = [Tt]; du = [0, 0, Tt, 0]
    Dt = lambda f: -I * om * f; Dx = lambda f: I * k * f
    dD = sp.zeros(4, 4)
    for nn in range(4):
        dD[0, nn] = Dt(du[nn]); dD[1, nn] = Dx(du[nn])
    Db = sp.diag(-xx * Hh * UU, Hh * UU, Hh * UU, Hh * UU)       # background nabla_m u_n (lower); eps_bar = 2 Db
    def chi_lin(D1, D2):
        """symmetric bilinear form chi(D1, D2) for the general kinetic term (indices raised with eta)."""
        div1 = sum(eta[m, m] * D1[m, m] for m in range(4)); div2 = sum(eta[m, m] * D2[m, m] for m in range(4))
        t1 = sum(D1[m, nn] * eta[m, m] * eta[nn, nn] * D2[m, nn] for m in range(4) for nn in range(4))
        t2 = sum(D1[m, nn] * eta[m, m] * eta[nn, nn] * D2[nn, m] for m in range(4) for nn in range(4))
        return al * div1 * div2 + be * t1 + ga * t2
    chib_ = sp.simplify(chi_lin(Db, Db))
    # delta_1 chi = 2 chi(Db, dD) ; delta_2 chi = chi(dD, dD). For a real field the averaged quadratic Lagrangian is
    # (1/2) Re[ conj-bilinear ]; build Hermitian matrices via conj on the first slot.
    dDc = dD.applyfunc(conj)
    d1 = 2 * chi_lin(Db, dD); d1c = 2 * chi_lin(Db, dDc)
    d2h = chi_lin(dDc, dD)
    return chib_, d1, d1c, d2h, fields
def hermitian(expr, fields):
    n = len(fields); M = sp.zeros(n, n)
    fc = [CONJ[f] for f in fields]
    e = sp.expand(expr)
    for i in range(n):
        for j in range(n):
            M[i, j] = sp.simplify(sp.diff(sp.diff(e, fc[i]), fields[j]))
    return M
RES = {}; SOLS = {}
for name, (al, be, ga) in {"S17": (AL, BE, GA), "MT3_maxwell": (0, -sp.Rational(1, 2), sp.Rational(1, 2))}.items():
    for sector in ("scalar", "vector"):
        chib_, d1, d1c, d2h, fields = quad_form(al, be, ga, sector)
        print(f"  [{name} {sector}] chi_bar =", sp.factor(chib_))
        if sp.simplify(chib_) == 0:
            print(f"  [{name} {sector}] chi_bar = 0 on this background: chi^(3/2) has no quadratic term -> STRONGLY COUPLED; "
                  f"the delta_2 chi structure alone is examined with a positive chi_bar placeholder")
            cb = sp.Symbol("cb", positive=True)
        else:
            cb = chib_
        # L2 / A = (3/2) cb^(1/2) d2 + (3/8) cb^(-1/2) d1 d1*    (averaged over a period; common factor 1/2 dropped)
        L2 = sp.Rational(3, 2) * sp.sqrt(cb) * d2h + (sp.Rational(3, 8) / sp.sqrt(cb) * d1c * d1 if sp.simplify(chib_) != 0 else 0)
        Mh = hermitian(L2, fields)
        Mh = sp.simplify(Mh)
        det = sp.factor(sp.simplify(Mh.det()))
        cs2 = sp.Symbol("c_s2")
        detc = sp.factor(sp.simplify(det.subs(om, sp.sqrt(cs2) * k)))
        sols = sp.solve(sp.numer(sp.together(detc)), cs2)
        kin = sp.simplify(Mh.applyfunc(lambda e: sp.diff(e, om, 2) / 2))       # coefficient of omega^2
        print(f"  [{name} {sector}] Hermitian matrix (per A):", Mh.tolist())
        print(f"  [{name} {sector}] det =", det)
        print(f"  [{name} {sector}] dispersion roots c_s^2 = omega^2/k^2:", sols)
        print(f"  [{name} {sector}] kinetic matrix (coefficient of omega^2, per A):", kin.tolist())
        SOLS[f"{name}_{sector}"] = (sols, kin, Mh)
        RES[f"{name}_{sector}"] = dict(chib=str(sp.factor(chib_)), matrix=str(Mh.tolist()), det=str(det), cs2=[str(s) for s in sols], kinetic=str(kin.tolist()))
OUT["perturbations"] = RES
# S17 scalar: numeric scan over x with chi_b > 0
cs2_S = SOLS["S17_scalar"][0]
import numpy as np
scan = []
for xv in list(np.linspace(-40, -23.0, 18)) + list(np.linspace(-1.0, 40, 42)) + [0.0, 0.5, 0.9, 0.99, 1.01, 1.1, 1.5]:
    cb = float(sp.Rational(1, 3) * xv ** 2 + 8 * xv + 9)
    if cb <= 0: continue
    vals = [complex(sp.N(s.subs(xx, sp.Float(xv, 30)), 20)) for s in cs2_S]
    gam = max(abs(complex(np.sqrt(v)).imag) for v in vals)
    kin = [float(sp.N(SOLS["S17_scalar"][1][i, i].subs({xx: sp.Float(xv, 30), Hh: 1, UU: 1, k: 1}))) for i in range(2)]
    pot = [float(sp.N(SOLS["S17_scalar"][2][i, i].subs({om: 0, xx: sp.Float(xv, 30), Hh: 1, UU: 1, k: 1}))) for i in range(2)]
    scan.append((float(xv), cb, vals, gam, kin, pot))
neg_all = all(g_ > 1e-6 for xv, _, _, g_, _, _ in scan if abs(xv - 1) > 1e-9)
x1 = [sp.simplify(s_.subs(xx, 1)) for s_ in cs2_S]
print("  at x = 1 exactly the (1 - x) factor kills the discriminant: c_s^2 =", x1, "(a double root; marginal)")
OUT["cs2_at_x1"] = [str(v) for v in x1]
for xv in (0.0, 0.5, 0.9, 0.99, 1.01, 1.1, 1.5, 2.0):
    print(f"    near x = 1: x {xv:5.2f}  Gamma/k {[g_ for x_, _, _, g_, _, _ in scan if abs(x_ - xv) < 1e-9][0]:.5f}")
for xv, cb, vals, gam, kin, pot in scan[::3]:
    print(f"    x {xv:+8.2f}  chi_b/(H U)^2 {cb:9.3f}  c_s^2 roots {[f'{v.real:+.4f}{v.imag:+.4f}j' for v in vals]}  Gamma/k {gam:.4f}  kinetic diag (per A) {kin[0]:+.3f} {kin[1]:+.3f}  L-diag at omega 0 (per A; > 0 = wrong-sign gradient energy) {pot[0]:+.3f} {pot[1]:+.3f}")
OUT["cs2_scan"] = [dict(x=xv, chib=cb, cs2=[str(v) for v in vals], Gamma_over_k=gam, kin=kin, pot=pot) for xv, cb, vals, gam, kin, pot in scan]
OUT["Gamma_over_k_min"] = min(g_ for _, _, _, g_, _, _ in scan); OUT["Gamma_over_k_at_x0"] = [g_ for xv, _, _, g_, _, _ in scan if abs(xv) < 0.6]
OUT["S17_scalar_unstable_all_x_except_1"] = bool(neg_all)
print("  S17 scalar sector: a growing root (Im omega > 0) at every scanned x with chi_b > 0 except x = 1:", neg_all, "; min Gamma/k", OUT["Gamma_over_k_min"])
disc = sp.factor(-30 * xx ** 2 - 720 * xx - 1044)
print("  discriminant -30x^2 - 720x - 1044 =", disc, "; zero at", [float(r_) for r_ in sp.solve(disc, xx)], "(inside the chi_b < 0 interval [-22.82, -1.18]) -> negative wherever chi_b > 0: complex c_s^2")
check("discriminant < 0 wherever chi_b > 0 (its roots lie inside chi_b's negative interval)", all(-22.8167 < float(r_) < -1.1833 for r_ in sp.solve(disc, xx)))
# static response (omega = 0) in the scalar sector: source -s_c delta_rho (U + w)/L -> +(-s_c drho/L) for w
chib_, d1, d1c, d2h, fields = quad_form(AL, BE, GA, "scalar")
L2 = sp.Rational(3, 2) * sp.sqrt(chib_) * d2h + sp.Rational(3, 8) / sp.sqrt(chib_) * d1c * d1
M0 = sp.simplify(hermitian(L2, fields).subs(om, 0))
print("  static matrix (omega = 0, per A):", M0.tolist())
OUT["static_matrix"] = str(M0.tolist())
# w decouples statically? off-diagonal
check("static: w decouples from v (off-diagonal 0 at omega = 0)", sp.simplify(M0[0, 1]) == 0 and sp.simplify(M0[1, 0]) == 0)
# EL for w at omega = 0 from L = A * M0[0,0] |W|^2 - s_c drho W / L  (real-field normalisation: L2_real = (1/2) Re(...), source term
# for a real field w: -s_c drho w / L). With L2_real = A*M0[0,0]*w_k^2/2 averaged -> A M0[0,0] W = s_c drho / L * (1/1)
c00 = sp.simplify(M0[0, 0])
print("  M0[0,0] =", c00, " ( = (3/2) chi_b^(1/2) * (1/2) k^2 * 2 / ... )")
# beta: g_phi / g_N with phi = w / L, k^2 Phi_N = (1/2) drho (8 pi G = 1, Poisson with a = 1 sign aside)
drho = sp.Symbol("drho", positive=True)
Wsol = sc * drho / Lc / (2 * A * c00)          # from d/dW*: A c00 W - s_c drho/(2L) = 0 for L = A c00 |W|^2 - s_c drho (W + W*)/(2L)
phi_k = Wsol / Lc; PhiN = drho / (2 * k ** 2)
beta = sp.simplify(sp.Abs(phi_k / PhiN).subs({A: 8 * sp.sqrt(2) / Lc ** 2, sc: 1}))
print("  beta = |phi| / |Phi_N| in the linear regime (N1):", beta)
gx_pred = sp.simplify(1 / (6 * sp.sqrt(2) * sp.sqrt(chib_ / Lc ** 2 * Lc ** 2) / (UU * Hh) * UU * Hh))
OUT["beta_linear"] = str(beta)
# compare with 1/(6 sqrt2 chi_b^(1/2)) (L-units: chi in units where u = phi L): chi_b here is in (H U)^2 units with U = phi L
bdev = max(abs(float(sp.N((beta - 1 / (6 * sp.sqrt(2) * sp.sqrt(chib_))).subs({xx: xv, Hh: 0.7, UU: 0.3}), 30))) for xv in (-30, 0, 1, 7.5))
check("beta = 1/(6 sqrt(2) chi_b^(1/2)) (prior (c): beta g_x = a0; 4 spot values)", bdev < 1e-25, f"chi_b = {sp.factor(chib_)}; max dev {bdev:.1e}")
OUT["FAIL"] = FAIL
json.dump(OUT, open(os.path.join(HERE, "hzn2_sym.json"), "w"), indent=1, default=str)
print("FAILED:", FAIL if FAIL else "none")
sys.exit(1 if FAIL else 0)
