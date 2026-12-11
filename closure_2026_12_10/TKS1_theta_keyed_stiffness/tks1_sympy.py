#!/usr/bin/env python3
"""TKS1 N1 (FROZEN_CRITERIA.md sections 1 and 3): the Euler-Lagrange equations of the weak-field Lagrangian with the
stiffness keyed on the clock's expansion, m(theta_e), theta_e = theta_xx (1+1) or laplacian theta (3-D), checked with
sympy for an arbitrary smooth m and W; the constant-m reduction to DJN1; the linearised mode systems (a) and (b).
    python3 tks1_sympy.py            -> tks1_sympy.out (exit 0 iff every residual is exactly 0 and each check holds)
    python3 tks1_sympy.py --mutate   -> prints only (MUTATE c: the flux term dropped must leave a nonzero residual)
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""
import os, sys, itertools, time
import sympy as sp
from sympy.calculus.euler import euler_equations

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
OUT = []; T0 = time.time(); OK = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, expr, want_zero=True):
    r = sp.simplify(sp.expand(sp.simplify(expr.doit())))
    good = (r == 0) if want_zero else (r != 0)
    OK.append(bool(good)); P(f"  {name}: residual {'0' if r == 0 else sp.sstr(r)[:160]} -> {'PASS' if good else 'FAIL'}")
    return r

K = sp.symbols("K", positive=True)
mfun, Wfun = sp.Function("m"), sp.Function("W")

# ---------------------------------------------------------------- generic EL with jet symbols
def jet_EL(L, fields, coords, jets):
    """jets: dict symbol -> (field function, multi-index tuple of coords). EL_f = sum_alpha (-D)^alpha dL/df_alpha."""
    back = {s: (f if not a else sp.Derivative(f, *a)) for s, (f, a) in jets.items()}
    res = {}
    for f in fields:
        e = 0
        for s, (g, a) in jets.items():
            if g != f: continue
            d = sp.diff(L, s).subs(back)
            e += (-1) ** len(a) * (sp.diff(d, *a) if a else d)
        res[f] = e
    return res, back

# ================================================================ 1+1
t, x = sp.symbols("t x", real=True)
rho, Pp, Phi, th, rb = (sp.Function(n)(t, x) for n in ("rho", "P", "Phi", "theta", "rho_b"))
j = dict(zip(sp.symbols("rho0 P0 Phi0 Phi_x th0 th_t th_x th_xx th_xt"),
             [(rho, ()), (Pp, ()), (Phi, ()), (Phi, (x,)), (th, ()), (th, (t,)), (th, (x,)), (th, (x, x)), (th, (x, t))]))
s = {str(k): k for k in j}
S_j = s["th_t"] + s["th_x"] ** 2 / 2 + s["Phi0"]
S_x_j = s["th_xt"] + s["th_x"] * s["th_xx"] + s["Phi_x"]          # total x-derivative of S, written in the jet
rb0 = sp.Symbol("rb0")
def L11(mexpr):
    return (-s["rho0"] * S_j - K * s["rho0"] ** 2 / (2 * mexpr) + s["P0"] * S_x_j - Wfun(s["P0"])
            - s["Phi_x"] ** 2 / (2 * K) - rb0 * s["Phi0"])
L = L11(mfun(s["th_xx"]))
EL, back = jet_EL(L, [rho, Pp, Phi, th], (t, x), j)
EL = {k: v.subs(rb0, rb) for k, v in EL.items()}
S = th.diff(t) + th.diff(x) ** 2 / 2 + Phi; v = th.diff(x); the = th.diff(x, x); N = rho + Pp.diff(x)
mp = sp.Derivative(mfun(sp.Symbol("xi")), sp.Symbol("xi")).subs(sp.Symbol("xi"), the)
Z = K * rho ** 2 * mp / (2 * mfun(the) ** 2)
P("TKS1 N1 (sympy %s)%s. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED." % (sp.__version__, " MUTATE" if MUT else ""))
P("1+1: L = -rho S - K rho^2/(2 m(theta_xx)) + P S_x - W(P) - Phi_x^2/(2K) - rho_b Phi, S = theta_t + theta_x^2/2 + Phi")
P("EL by the jet formula EL_f = sum_alpha (-D)^alpha dL/df_alpha (theta: -d_t dL/dth_t - d_x dL/dth_x + d_xx dL/dth_xx + d_xt dL/dth_xt)")
if MUT:
    P("MUTATE (c): charge law with the flux term Z_xx dropped")
    r = check("EL_theta - [N_t + (N v)_x]  (must be NONZERO)", EL[th] - (N.diff(t) + (N * v).diff(x)), want_zero=False)
    P("MUTATE c: " + ("PASS (nonzero residual; the flux is needed)" if OK[-1] else "FAIL"))
    sys.exit(0 if all(OK) else 1)
check("EL_rho = -S - K rho / m(theta_e)", EL[rho] - (-S - K * rho / mfun(the)))
check("EL_P = S_x - W'(P)", EL[Pp] - (S.diff(x) - sp.Derivative(Wfun(Pp), Pp)))
check("EL_Phi = Phi_xx/K - (rho_b + N)", EL[Phi] - (Phi.diff(x, x) / K - (rb + N)))
check("EL_theta = N_t + (N v)_x + Z_xx, Z = K rho^2 m'(theta_e)/(2 m^2)", EL[th] - (N.diff(t) + (N * v).diff(x) + Z.diff(x, x)))
lockrho = -mfun(the) * S / K
check("on the lock rho = -(m/K) S: Z = m'(theta_e) S^2 / (2K)", Z.subs(rho, lockrho) - mp * S ** 2 / (2 * K))
# independent route: sympy's own euler_equations on the same Lagrangian written with functions
Lf = (-rho * S - K * rho ** 2 / (2 * mfun(the)) + Pp * S.diff(x) - Wfun(Pp) - Phi.diff(x) ** 2 / (2 * K) - rb * Phi)
ee = euler_equations(Lf, [rho, Pp, Phi, th], [t, x])
for e, f, nm in zip(ee, [rho, Pp, Phi, th], ["rho", "P", "Phi", "theta"]):
    sg = 1 if sp.simplify((e.lhs - EL[f]).doit()) == 0 else -1
    P(f"  sympy euler_equations EL_{nm}: equals the jet formula times {sg:+d}")
    check(f"sympy euler_equations EL_{nm} - ({sg:+d}) x jet formula", e.lhs - sg * EL[f])
# constant m reduces to DJN1 (RESULT.md:30-31)
mu2 = sp.Symbol("mu2", positive=True)
ELc, _ = jet_EL(L11(mu2), [rho, Pp, Phi, th], (t, x), j); ELc = {k: vv.subs(rb0, rb) for k, vv in ELc.items()}
check("constant m = mu^2: EL_rho = -S - K rho/mu^2 (DJN1 EL_rho)", ELc[rho] - (-S - K * rho / mu2))
check("constant m: EL_theta = N_t + (N v)_x (DJN1 EL_theta)", ELc[th] - (N.diff(t) + (N * v).diff(x)))
check("constant m: EL_P, EL_Phi unchanged", (ELc[Pp] - EL[Pp]) ** 2 + (ELc[Phi] - EL[Phi]) ** 2)
# equation of motion (L4): with EL_P and EL_Phi, d_x(v_t + v v_x) = -K (rho_b + rho) + (W'' - K) P_x
W1 = sp.Function("W1")
eom_lhs = (v.diff(t) + v * v.diff(x)).diff(x)
# on shell: S_x = W1(P) and Phi_xx = K (rho_b + N); v_t + v v_x = S_x - Phi_x
on = (W1(Pp).diff(x) - K * (rb + N))
check("eom identity: d_x(v_t + v v_x) - [d_x S_x - Phi_xx] = 0 (pure kinematics)", eom_lhs - (S.diff(x, x) - Phi.diff(x, x)))
check("eom on shell: W1(P)_x - K(rho_b + N) = -K(rho_b + rho) + (W1'(P) - K) P_x", on - (-K * (rb + rho) + (sp.Derivative(W1(Pp), Pp) * Pp.diff(x) - K * Pp.diff(x))))

# ================================================================ 3-D
P("3-D: theta_e = laplacian theta, P a vector, W(P1, P2, P3) arbitrary")
y, z = sp.symbols("y z", real=True); X3 = (x, y, z)
f3 = {n: sp.Function(n)(t, x, y, z) for n in ("rho", "P1", "P2", "P3", "Phi", "theta", "rho_b")}
R3, Ps, F3, T3, RB3 = f3["rho"], [f3["P1"], f3["P2"], f3["P3"]], f3["Phi"], f3["theta"], f3["rho_b"]
jets3 = {}; sym = lambda n: sp.Symbol(n)
for n, fld in (("r", R3), ("p1", Ps[0]), ("p2", Ps[1]), ("p3", Ps[2]), ("f", F3), ("th", T3)): jets3[sym(n + "_")] = (fld, ())
for c in X3: jets3[sym("f_" + str(c))] = (F3, (c,))
for c in (t,) + X3: jets3[sym("th_" + str(c))] = (T3, (c,))
for a, b in itertools.combinations_with_replacement(X3, 2): jets3[sym("th_" + str(a) + str(b))] = (T3, (a, b))
for c in X3: jets3[sym("th_" + str(c) + "t")] = (T3, (c, t))
J = {str(k): k for k in jets3}
def thd(*ix):
    if len(ix) == 1: return J["th_" + str(ix[0])]
    a, b = sorted(ix, key=lambda q: "txyz".index(str(q)))
    if a == t: return J["th_" + str(b) + "t"]
    return J["th_" + str(a) + str(b)]
S3 = J["th_t"] + sum(thd(c) ** 2 for c in X3) / 2 + J["f_"]
gS3 = [thd(c, t) + sum(thd(d) * thd(d, c) for d in X3) + J["f_" + str(c)] for c in X3]
lap = sum(thd(c, c) for c in X3)
L3 = (-J["r_"] * S3 - K * J["r_"] ** 2 / (2 * mfun(lap)) + sum(p * g for p, g in zip([J["p1_"], J["p2_"], J["p3_"]], gS3))
      - Wfun(J["p1_"], J["p2_"], J["p3_"]) - sum(J["f_" + str(c)] ** 2 for c in X3) / (2 * K) - rb0 * J["f_"])
EL3, _ = jet_EL(L3, [R3] + Ps + [F3, T3], (t,) + X3, jets3)
EL3 = {k: vv.subs(rb0, RB3) for k, vv in EL3.items()}
S3f = T3.diff(t) + sum(T3.diff(c) ** 2 for c in X3) / 2 + F3
the3 = sum(T3.diff(c, c) for c in X3); N3 = R3 + sum(p.diff(c) for p, c in zip(Ps, X3))
mp3 = sp.Derivative(mfun(sp.Symbol("xi")), sp.Symbol("xi")).subs(sp.Symbol("xi"), the3)
Z3 = K * R3 ** 2 * mp3 / (2 * mfun(the3) ** 2)
flux = [N3 * T3.diff(c) + Z3.diff(c) for c in X3]
check("3-D EL_rho = -S - K rho / m(lap theta)", EL3[R3] - (-S3f - K * R3 / mfun(the3)))
for i, c in enumerate(X3):
    check(f"3-D EL_P{i+1} = d_{c} S - dW/dP{i+1}", EL3[Ps[i]] - (S3f.diff(c) - sp.diff(Wfun(*Ps), Ps[i])))
check("3-D EL_Phi = lap Phi / K - (rho_b + N)", EL3[F3] - (sum(F3.diff(c, c) for c in X3) / K - (RB3 + N3)))
check("3-D EL_theta = N_t + div(N grad theta + grad Z)  (flux = N v + grad Z)", EL3[T3] - (N3.diff(t) + sum(fl.diff(c) for fl, c in zip(flux, X3))))

# ================================================================ linear modes
P("Linear modes. Key with m(0) = m0, m'(0) = 0, m''(0) = m2, m'''(0) = m3 (m3 must drop out).")
m0, m2, m3, Nb, k, eps = sp.symbols("m0 m2 m3 Nbar k epsilon", positive=True)
xi = sp.Symbol("xi")
mpoly = m0 + m2 * xi ** 2 / 2 + m3 * xi ** 3 / 6
def ELsub(mexpr, Wexpr):
    L_ = L11(mexpr.subs(xi, s["th_xx"])).subs(Wfun(s["P0"]), Wexpr.subs(sp.Symbol("Pv"), s["P0"]))
    e, _ = jet_EL(L_, [rho, Pp, Phi, th], (t, x), j); return {kk: vv.subs(rb0, rb) for kk, vv in e.items()}
# (a) uniform background, Jeans swindle as a neutralising constant rho_b = -Nbar (exact static solution), W = K P^2 / 2
Pv = sp.Symbol("Pv"); ELa = ELsub(mpoly, K * Pv ** 2 / 2)
Sb = -K * Nb / m0
T_, R_, Q_, F_ = (sp.Function(n)(t) for n in ("T", "R", "Q", "F"))
E = sp.exp(sp.I * k * x)
subsA = {th: Sb * t + eps * T_ * E, rho: Nb + eps * R_ * E, Pp: eps * Q_ * E, Phi: eps * F_ * E, rb: -Nb}
lin = {}
for f in (rho, Pp, Phi, th):
    e = ELa[f].subs(subsA).doit()
    e0 = sp.simplify(e.subs(eps, 0)); OK.append(e0 == 0); P(f"  (a) background EL_{f.func}: {e0} -> {'PASS' if e0 == 0 else 'FAIL'}")
    lin[f] = sp.simplify(sp.diff(e, eps).subs(eps, 0) / E)
sol = sp.solve([lin[rho], lin[Pp], lin[Phi]], [R_, Q_, F_], dict=True)[0]
thdiv = -k ** 2 * T_                                  # divergence perturbation theta_e1
n1 = (R_ + sp.I * k * Q_).subs(sol)                 # N_1
c_ = m0 / (k ** 2 + m0); l2 = m2 * Sb ** 2 / (2 * K)
check("(a) theta_e1,t = -K c N_1, c = m0/(k^2 + m0)", sp.diff(thdiv, t) - (-K * c_ * n1))
# N_1,t from the charge law: lin[th] = N_1,t + Nbar (ik)^2 T + (ik)^4 l2 T  (the EL theta row) -> check the frozen form
check("(a) EL_theta linear = N_1,t + (Nbar - l2 k^2) theta_e1  [i.e. N_1,t = -(Nbar - l2 k^2) theta_e1]",
      lin[th] - (sp.diff(R_ + sp.I * k * Q_, t) + (Nb - l2 * k ** 2) * thdiv))
P(f"  (a) l2 = m2 Sbar^2/(2K) = {sp.simplify(l2)}; signs: K c > 0; inertia Nbar - l2 k^2 < 0 above k*^2 = Nbar/l2 (m2 > 0) -> "
  "theta_e,tt = K c (Nbar - l2 k^2) theta_e: growth below k*, bounded oscillation above. m3 absent: "
  + ("PASS" if not lin[th].has(m3) and not lin[rho].has(m3) else "FAIL"))
OK.append(not lin[th].has(m3) and not lin[rho].has(m3))
# (b) static held zone, P != 0, general background functions; exact linearised equations, then the WKB order count
P("  (b) static held zone: v = 0, background Sbar(x), Pbar(x), Nbar(x), rhobar = -(m0/K) Sbar; general W; m'(0) = 0")
Sbx, Pbx, rbx, Phbx = (sp.Function(n)(x) for n in ("Sbar", "Pbar", "rhobar_b", "Phibar"))
Wg = sp.Function("W"); W1g = lambda q: sp.Derivative(Wg(Pv), Pv).subs(Pv, q)
ELb = ELsub(mpoly, Wg(Pv))
T1, R1, Q1, F1 = (sp.Function(n)(t, x) for n in ("T1", "R1", "Q1", "F1"))
# background clock: theta = theta0(x) + Sc t with Phi chosen so that S = Sc t-independent ... v = 0 needs theta_x = 0: theta = s0 t
s0 = sp.Symbol("s0")
subsB = {th: s0 * t + eps * T1, rho: -(m0 / K) * Sbx + eps * R1, Pp: Pbx + eps * Q1, Phi: (Sbx - s0) + eps * F1, rb: rbx}
linb = {}
for f in (rho, Pp, Phi, th):
    e = ELb[f].subs(subsB).doit(); linb[f] = sp.expand(sp.diff(e, eps).subs(eps, 0)); e0 = sp.simplify(e.subs(eps, 0))
    P(f"    background EL_{f.func}: {sp.sstr(e0)[:110]}  (zero on the background equations)")
N1 = R1 + Q1.diff(x); l2x = m2 * Sbx ** 2 / (2 * K)
S1 = T1.diff(t) + F1; W2b = sp.Derivative(Wg(Pv), Pv, 2).subs(Pv, Pbx)
check("(b) exact linear EL_P: S1_x - W''(Pbar) Q1", linb[Pp] - (S1.diff(x) - W2b * Q1))
check("(b) exact linear EL_Phi: F1_xx/K - N1", linb[Phi] - (F1.diff(x, x) / K - (R1 + Q1.diff(x))))
check("(b) theta_e1,t - [(W''(Pbar) Q1)_x - K N1] = d_x(EL_P,1) - K EL_Phi,1 (so it holds on shell, any k)",
      T1.diff(x, x, t) - ((W2b * Q1).diff(x) - K * (R1 + Q1.diff(x))) - (linb[Pp].diff(x) - K * linb[Phi]))
check("(b) exact linear EL_rho: R1 = -(m0/K)(T1_t + F1)", linb[rho] - (-(T1.diff(t) + F1) - K * R1 / m0))
check("(b) exact linear EL_theta: N1_t + (Nbar_x... ) = N1_t + d_x(Nbar T1_x) + d_xx(l2(x) T1_xx)",
      linb[th] - (N1.diff(t) + ((-(m0 / K) * Sbx + Pbx.diff(x)) * T1.diff(x)).diff(x) + (l2x * T1.diff(x, x)).diff(x, x)))
# WKB count: T1 = a(t) A(x) e^{ikx}; theta_e1 = T1_xx; terms of the charge law by power of k
a_, A_ = sp.Function("a")(t), sp.Function("A")(x)
Tw = a_ * A_ * E; Nbx = -(m0 / K) * Sbx + Pbx.diff(x)
flux_div = (sp.expand(((Nbx * Tw.diff(x)).diff(x) + (l2x * Tw.diff(x, x)).diff(x, x)) / E))
lead = sp.expand(-(Nbx - l2x * k ** 2) * (-k ** 2) * a_ * A_)      # -(Nbar - l2 k^2) theta_e1 with theta_e1 ~ -k^2 T1
poly = sp.Poly(sp.expand(flux_div + lead), k)
P("    charge law N1_t = -[d_x(Nbar T1_x) + d_xx(l2 T1_xx)]; the frozen leading form is N1_t = -(Nbar - l2 k^2) theta_e1.")
P("    remainder (exact - leading) by power of k (each is dropped; relative order 1/(kL) or 1/(kL)^2 against l2 k^4 A):")
for (pw,), cf in sorted(poly.terms(), key=lambda q: -q[0][0]):
    P(f"      k^{pw}: {sp.sstr(sp.factor(cf))[:150]}")
top = poly.degree(); P(f"    highest power in the remainder k^{top} (leading terms are k^4 l2 and k^2 Nbar): "
                       + ("PASS (remainder down by >= 1/(kL))" if top <= 3 else "FAIL"))
OK.append(top <= 3)
# eom: theta_e1,t = D N1 + dropped terms. From S1 = T1_t + F1, S1_x = W''(Pbar) Q1, F1_xx = K N1:
P("    eom: theta_e1,t = (S1 - F1)_xx = (W''(Pbar) Q1)_x - K N1 = D N1 - W'' R1 + W'''(Pbar) Pbar_x Q1, D = W'' - K")
P("      dropped: -W'' R1 = W'' (m0/K) S1 ~ W''^2 m0 Q1/(K i k): relative to D N1 ~ D i k Q1 is O(m0 W''^2/(K D k^2)) (stiff limit);")
P("      W''' Pbar_x Q1: relative O(1/(kL)) (short waves). N1 = R1 + Q1_x ~ ik Q1 (1 + O(m0/k^2)).")
P(f"    D = W''(Pbar) - K = K u(2 - u)/(1 - u)^2 > 0 for 0 < u < 1 on the law's W' = K P/(1 - K P/a0) (checked below).")
u, a0 = sp.symbols("u a0", positive=True)
Wp = K * Pv / (1 - K * Pv / a0); W2e = sp.simplify(sp.diff(Wp, Pv).subs(Pv, u * a0 / K))
check("W''(P) - K = K u (2 - u) / (1 - u)^2 at K P = a0 u", W2e - K - K * u * (2 - u) / (1 - u) ** 2)
P("    so theta_e,tt = D N1_t = -D (Nbar - l2 k^2) theta_e: growth rate^2 = D (l2 k^2 - Nbar) > 0 above k* (m2 > 0, D > 0),")
P("    unbounded in k; with m2 < 0 (l2 < 0) or m2 = 0 the rate^2 = -D(Nbar + |l2| k^2) < 0: oscillation only.")
P("  spherical (stiff limit): q_t = -4 pi r^2 (Nbar v + d_r Z1), Z1 = l2 r^-2 d_r(r^2 v); v_t = (d acc/d q) q1")
P("    -> v_tt = -W2 [v + (1/Nbar) d_r(l2 r^-2 d_r(r^2 v))], W2 = (d acc/d q) 4 pi r^2 Nbar = D Nbar (the N5 operator).")
P(f"ALL N1 CHECKS: {'PASS' if all(OK) else 'FAIL'} ({sum(OK)}/{len(OK)})  [{time.time() - T0:.1f} s]")
open(os.path.join(HERE, "tks1_sympy.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(OK) else 1)
