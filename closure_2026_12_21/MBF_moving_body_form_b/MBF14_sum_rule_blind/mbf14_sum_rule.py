#!/usr/bin/env python3
"""MBF14 (blind analytic lane): sum rule for a co-falling body in form B's weak-field system, mu_K = 0.

Checks the algebra of RESULT.md. Small: sympy plus a numpy quadrature on a sphere. One process.

Mutation MBF14_MUTATE=1: the host's pull acts on the carried charge as on baryons (the +grad Xi term of the
charge's force law is dropped, c_Xi = 0), both in the force budget and in the stress used for the surface
integral. Outputs go to separate *_MUTATE.out files.

Information only. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.
"""
import os
import sys

import numpy as np
import sympy as sp

MUTATE = os.environ.get("MBF14_MUTATE", "0") == "1"
C_XI = 0 if MUTATE else 1          # coefficient of +grad Xi in the charge's force law
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "mbf14_sum_rule_MUTATE.out" if MUTATE else "mbf14_sum_rule.out")

lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    lines.append(s)
    print(s)


fails = []


def check(name, ok):
    say(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    if not ok:
        fails.append(name)


say("MBF14 sum-rule checks", "(MUTATE: c_Xi = 0)" if MUTATE else "(base: c_Xi = 1)")
say("")

# ---------------------------------------------------------------------------------------------------------
# 1. Stress identities implied by Poisson and the hold equation
# ---------------------------------------------------------------------------------------------------------
say("1. Stress identities")
x, y, z = sp.symbols("x y z", real=True)
X = (x, y, z)
phi = sp.Function("phi")(x, y, z)
Xi = sp.Function("Xi")(x, y, z)
JY = sp.Function("JY")       # generic J_Y(s)
s_expr = sum(sp.diff(Xi, v) ** 2 for v in X)

# 1a gravity: d_j(d_i phi d_j phi - 1/2 delta_ij |grad phi|^2) = d_i phi lap phi
lap = sum(sp.diff(phi, v, 2) for v in X)
ok = True
for i in range(3):
    Ti = [sp.diff(phi, X[i]) * sp.diff(phi, X[j]) - sp.Rational(1, 2) * (1 if i == j else 0) *
          sum(sp.diff(phi, v) ** 2 for v in X) for j in range(3)]
    div = sum(sp.diff(Ti[j], X[j]) for j in range(3))
    ok &= sp.simplify(sp.expand(div - sp.diff(phi, X[i]) * lap)) == 0
check("1a  d_j T^phi_ij = d_i phi lap phi (generic phi)", ok)

# 1b Xi: d_j(J_Y d_i Xi d_j Xi - 1/2 delta_ij Jcal(s)) = d_i Xi d_j(J_Y d_j Xi), with dJcal/ds = J_Y.
# The delta term's divergence is 1/2 d_i Jcal(s) = 1/2 J_Y(s) d_i s by the chain rule.
ok = True
for i in range(3):
    lhs = sum(sp.diff(JY(s_expr) * sp.diff(Xi, X[i]) * sp.diff(Xi, X[j]), X[j]) for j in range(3))
    lhs -= sp.Rational(1, 2) * JY(s_expr) * sp.diff(s_expr, X[i])
    rhs = sp.diff(Xi, X[i]) * sum(sp.diff(JY(s_expr) * sp.diff(Xi, X[j]), X[j]) for j in range(3))
    ok &= sp.simplify(sp.expand(lhs - rhs)) == 0
check("1b  d_j T^Xi_ij = d_i Xi div(J_Y grad Xi) (generic Xi, generic J_Y)", ok)

# 1c the action's J: Jcal(s) = -2 a0^2 [u - ln(1+u)], u = sqrt(s)/a0 has dJcal/ds = mu(u) - 1, mu = u/(1+u)
a0s, S = sp.symbols("a0 s", positive=True)
u = sp.sqrt(S) / a0s
Jcal = -2 * a0s ** 2 * (u - sp.log(1 + u))
mu_u = u / (1 + u)
check("1c  dJcal/ds = mu(u) - 1 for the action's J (up to the constant Lambda and c^4)",
      sp.simplify(sp.diff(Jcal, S) - (mu_u - 1)) == 0)
Fcal = S + Jcal
check("1d  held state: d(s + Jcal)/ds = mu, so T^phi + T^Xi at Xi = phi + C is the line-47 stress",
      sp.simplify(sp.diff(Fcal, S) - mu_u) == 0)

# 1e the same Xi identity with the action's J and a concrete Xi, numerically at random points (30 digits)
Xi_c = sp.Rational(3, 10) * x ** 2 * y - sp.Rational(7, 10) * z ** 3 + sp.Rational(1, 2) * x * y * z + 2 * x + y
a0v = sp.Rational(9, 10)
grads = [sp.diff(Xi_c, v) for v in X]
s_c = sum(gk ** 2 for gk in grads)
JY_c = (sp.sqrt(s_c) / a0v) / (1 + sp.sqrt(s_c) / a0v) - 1
Jcal_c = Jcal.subs({a0s: a0v, S: s_c})
rng = np.random.default_rng(14)
worst = 0
for _ in range(3):
    pt = {x: sp.Rational(int(rng.integers(-90, 90)), 37), y: sp.Rational(int(rng.integers(-90, 90)), 41),
          z: sp.Rational(int(rng.integers(-90, 90)), 43)}
    for i in range(3):
        T = [JY_c * grads[i] * grads[j] - sp.Rational(1, 2) * (1 if i == j else 0) * Jcal_c for j in range(3)]
        divT = sum(sp.diff(T[j], X[j]) for j in range(3))
        rhs = grads[i] * sum(sp.diff(JY_c * grads[j], X[j]) for j in range(3))
        val = sp.N((divT - rhs).subs(pt), 30)
        scale = sp.N(abs(rhs.subs(pt)) + 1, 30)
        worst = max(worst, float(abs(val) / scale))
check(f"1e  same identity with the action's J and a concrete Xi (worst rel. residual {worst:.1e})", worst < 1e-20)
# negative control: the wrong pressure term (factor 1 instead of 1/2) must leave a large residual
Tbad = [JY_c * grads[0] * grads[j] - (1 if j == 0 else 0) * Jcal_c for j in range(3)]
bad = sp.N((sum(sp.diff(Tbad[j], X[j]) for j in range(3))
            - grads[0] * sum(sp.diff(JY_c * grads[j], X[j]) for j in range(3))).subs(pt), 30)
check(f"1e' negative control (pressure factor 1): residual {float(abs(bad)):.3e} is not zero", abs(bad) > 1e-6)

# 1f flux identity: div(grad phi + J_Y grad Xi) = 4 pi G (rho_b + rho_tau) - 4 pi G rho_tau = 4 pi G rho_b
Gs, rb, rt = sp.symbols("G rho_b rho_tau")
lap_phi = 4 * sp.pi * Gs * (rb + rt)            # Poisson
div_JY = -4 * sp.pi * Gs * rt                   # hold equation at mu_K = 0
check("1f  flux identity: div(grad phi + J_Y grad Xi) = 4 pi G rho_b for any charge state",
      sp.simplify(lap_phi + div_JY - 4 * sp.pi * Gs * rb) == 0)
say("")

# ---------------------------------------------------------------------------------------------------------
# 2. Linearised stress about a uniform field
# ---------------------------------------------------------------------------------------------------------
say("2. Linearised surface stress about the host's uniform field")
g, eps = sp.symbols("g epsilon", positive=True)
hx, hy, hz = sp.symbols("h_x h_y h_z", real=True)
nx, ny, nz = sp.symbols("n_x n_y n_z", real=True)
px, py, pz = sp.symbols("p_x p_y p_z", real=True)    # grad psi (body's perturbation of phi)
qx, qy, qz = sp.symbols("q_x q_y q_z", real=True)    # grad chi (body's perturbation of Xi)
n = sp.Matrix([nx, ny, nz])
p = sp.Matrix([px, py, pz])
q = sp.Matrix([qx, qy, qz])
gvec = sp.Matrix([0, 0, g])          # host pull on a baryon: -grad phi_host = +g z_hat
G0 = -gvec                           # grad phi_host
hvec = sp.Matrix([hx, hy, hz])       # h = grad(Xi_host - phi_host); held host: h = 0
H0 = G0 + hvec                       # grad Xi_host

Jcal_of = sp.Lambda(S, Jcal)
JY_of = sp.Lambda(S, sp.diff(Jcal, S))
JYY_of = sp.Lambda(S, sp.diff(Jcal, S, 2))


def Tn(gradf, kind):
    """T_ij n_j for the phi stress (kind='phi') or the Xi stress (kind='Xi')."""
    sv = (gradf.T * gradf)[0]
    if kind == "phi":
        return gradf * (gradf.T * n)[0] - sp.Rational(1, 2) * sv * n
    return JY_of(sv) * gradf * (gradf.T * n)[0] - sp.Rational(1, 2) * Jcal_of(sv) * n


def lin(expr):
    return sp.Matrix([sp.diff(e, eps).subs(eps, 0) for e in expr])


lin_phi = lin(Tn(G0 + eps * p, "phi"))
lin_Xi = lin(Tn(H0 + eps * q, "Xi"))

s0 = (H0.T * H0)[0]
JY0 = JY_of(s0)
JYY0 = JYY_of(s0)
D_Xi = JY0 * sp.eye(3) + 2 * JYY0 * H0 * H0.T
exp_phi = G0 * (n.T * p)[0] + p * (G0.T * n)[0] - n * (G0.T * p)[0]
exp_Xi = H0 * (n.T * D_Xi * q)[0] + JY0 * (q * (H0.T * n)[0] - n * (H0.T * q)[0])
check("2a  lin T^phi n = G0 (n.p) + [p (G0.n) - n (G0.p)]",
      all(sp.simplify(e) == 0 for e in (lin_phi - exp_phi)))
num_ok = True
rng2 = np.random.default_rng(141)
for _ in range(4):
    vals = {s_: sp.Rational(int(rng2.integers(-60, 60)), 17) for s_ in (hx, hy, hz, nx, ny, nz, qx, qy, qz)}
    vals[g] = sp.Rational(int(rng2.integers(5, 60)), 13)
    vals[a0s] = sp.Rational(int(rng2.integers(5, 60)), 19)
    d = sp.N((lin_Xi - exp_Xi).subs(vals), 30)
    num_ok &= max(abs(complex(e)) for e in d) < 1e-20
check("2b  lin T^Xi n = H0 (n.D_Xi q) + J_Y0 [q (H0.n) - n (H0.q)], D_Xi = J_Y0 I + 2 J_YY0 H0 H0^T", num_ok)

# held case: h = 0, chi = psi: (I + D_Xi) = mu_e (I + L z z), L = 1/(1+x_e); the bracket terms are curls
xe = g / a0s
mu_e = xe / (1 + xe)
Lval = 1 / (1 + xe)
Dheld = (sp.eye(3) + D_Xi).subs({hx: 0, hy: 0, hz: 0})
Dexp = mu_e * (sp.eye(3) + Lval * sp.Matrix([[0, 0, 0], [0, 0, 0], [0, 0, 1]]))
check("2c  held host: I + D_Xi = mu(x_e) (I + L z_hat z_hat), L = 1/(1 + x_e)",
      all(sp.simplify(e) == 0 for e in (Dheld - Dexp)))
# not held: I + D_Xi = mu(x_H)(I + L(x_H) H_hat H_hat), x_H = |H0|/a0
xH = sp.sqrt(s0) / a0s
DnotH = sp.eye(3) + D_Xi
DnotH_exp = (xH / (1 + xH)) * (sp.eye(3) + (1 / (1 + xH)) * H0 * H0.T / s0)
ok = True
for _ in range(3):
    vals = {s_: sp.Rational(int(rng2.integers(-60, 60)), 17) for s_ in (hx, hy, hz)}
    vals[g] = sp.Rational(int(rng2.integers(5, 60)), 13)
    vals[a0s] = sp.Rational(int(rng2.integers(5, 60)), 19)
    d = sp.N((DnotH - DnotH_exp).subs(vals), 30)
    ok &= max(abs(complex(e)) for e in d) < 1e-20
check("2d  not-held host: I + D_Xi = mu(x_H) (I + L(x_H) H_hat H_hat), x_H = |grad Xi_host|/a0", ok)
say("")

# ---------------------------------------------------------------------------------------------------------
# 3. Far-field quadrature: anisotropic point solution, units G = M_b = a0 = 1
# ---------------------------------------------------------------------------------------------------------
say("3. Far-field quadrature on a sphere (units G = M_b = a0 = 1); c_Xi =", C_XI)
lam_phi = sp.lambdify((nx, ny, nz, px, py, pz, g, hx, hy, hz, a0s), list(lin_phi), "numpy")
lam_Xi = sp.lambdify((nx, ny, nz, qx, qy, qz, g, hx, hy, hz, a0s), list(lin_Xi), "numpy")

NT, NP = 400, 256
ct, wt = np.polynomial.legendre.leggauss(NT)
ph = np.linspace(0, 2 * np.pi, NP, endpoint=False)
CT, PH = np.meshgrid(ct, ph, indexing="ij")
W = np.outer(wt, np.full(NP, 2 * np.pi / NP))
ST = np.sqrt(1 - CT ** 2)
NX, NY, NZ = ST * np.cos(PH), ST * np.sin(PH), CT


def point_solution(muH, LH, r):
    """grad psi of div(mu_H (I + L_H z z) grad psi) = 4 pi delta (G = M = 1), on a sphere of radius r."""
    a = 1 + LH
    K = 1.0 / (muH * np.sqrt(a))
    Xp, Yp, Zp = r * NX, r * NY, r * NZ
    rp2 = Xp ** 2 + Yp ** 2 + Zp ** 2 / a
    fac = K * rp2 ** -1.5
    return fac * Xp, fac * Yp, fac * Zp / a


def sphere_int(F, r):
    return np.sum(F * W) * r ** 2


def f_avg(LH):
    a = 1 + LH
    b = LH / a
    return np.arcsin(np.sqrt(b)) / (np.sqrt(b) * np.sqrt(a))


far = {}
for xe_v in (0.1, 0.5, 1.0, 2.0, 10.0):
    for hfrac in (0.0, 0.3, -0.4):          # h = hfrac * g_vec (not-held cases are hfrac != 0)
        gv = xe_v
        hz_v = hfrac * gv
        H0z = -gv + hz_v
        xH = abs(H0z)
        muH, LH = xH / (1 + xH), 1 / (1 + xH)
        res = {}
        for r in (1.0, 3.0):
            Px, Py, Pz = point_solution(muH, LH, r)
            Dn = muH * (NX * Px + NY * Py + NZ * Pz * (1 + LH))
            flux_D = sphere_int(Dn, r)
            flux_N = sphere_int(NX * Px + NY * Py + NZ * Pz, r)
            Lp = lam_phi(NX, NY, NZ, Px, Py, Pz, gv, 0.0, 0.0, hz_v, 1.0)
            LX = lam_Xi(NX, NY, NZ, Px, Py, Pz, gv, 0.0, 0.0, hz_v, 1.0)   # chi = psi (relatively held)
            Fb = [-(sphere_int(Lp[i] + C_XI * LX[i], r)) / (4 * np.pi) for i in range(3)]
            res[r] = (flux_D, flux_N, Fb)
        flux_D, flux_N, Fb = res[1.0]
        M_N = flux_N / (4 * np.pi)
        M_tau_big = M_N - 1.0
        far[(xe_v, hfrac)] = dict(muH=muH, LH=LH, M_N=M_N, Fb=Fb, flux_D=flux_D, Fb3=res[3.0][2])
        if hfrac == 0.0:
            # base expectation F_big = M_b g ; mutation expectation F_big = M_N g
            exp_Fz = gv * (1.0 if C_XI == 1 else M_N)
        else:
            exp_Fz = gv * 1.0 + C_XI * hz_v * M_tau_big + (1 - C_XI) * gv * M_tau_big
        say(f"  x_e={xe_v:5.2f} h/g={hfrac:+.1f}: flux of (I+D_Xi)grad psi /4pi = {flux_D / (4 * np.pi):.12f}; "
            f"M_N,inf = {M_N:.9f} (f/mu_H = {f_avg(LH) / muH:.9f}); F_big = ({Fb[0]:+.2e}, {Fb[1]:+.2e}, "
            f"{Fb[2]:.9f}) vs expected z {exp_Fz:.9f}; r=3 gives z {res[3.0][2][2]:.9f}")
        check(f"3   x_e={xe_v} h/g={hfrac:+.1f}: flux = 4 pi G M_b", abs(flux_D / (4 * np.pi) - 1) < 1e-9)
        check(f"3   x_e={xe_v} h/g={hfrac:+.1f}: M_N,inf = f(L) M_b / mu_H", abs(M_N - f_avg(LH) / muH) < 1e-9)
        check(f"3   x_e={xe_v} h/g={hfrac:+.1f}: F_big matches, transverse zero, r-independent",
              abs(Fb[2] - exp_Fz) < 1e-8 and abs(Fb[0]) < 1e-10 and abs(Fb[1]) < 1e-10
              and abs(res[3.0][2][2] - Fb[2]) < 1e-9)
        if hfrac == 0.0:
            check(f"3   x_e={xe_v}: base word input F_big = M_b g (held host)", abs(Fb[2] - gv) < 1e-8)
# pulls of the far field
say("  far-field pulls (G = M_b = 1, r = 1): axis vs 1/mu_e, perpendicular vs 1/(mu_e sqrt(1+L))")
for xe_v in (0.1, 1.0, 10.0):
    muH, LH = xe_v / (1 + xe_v), 1 / (1 + xe_v)
    a = 1 + LH
    K = 1 / (muH * np.sqrt(a))
    axis = K * np.sqrt(a)       # |d_z psi| at (0,0,1): K a^{-1} (1/a)^{-3/2} = K sqrt(a)
    perp = K                    # |d_x psi| at (1,0,0)
    say(f"    x_e={xe_v}: axis {axis:.9f} (1/mu_e {1 / muH:.9f}), perp {perp:.9f} "
        f"(1/(mu_e sqrt(1+L)) {1 / (muH * np.sqrt(a)):.9f}), angle-avg f/mu_e {f_avg(LH) / muH:.9f}")
    check(f"3   x_e={xe_v}: axis pull = G M_b/(mu_e r^2)", abs(axis - 1 / muH) < 1e-12)
say("")

# ---------------------------------------------------------------------------------------------------------
# 4. Isolated held charge of the line-47 law; layer mass
# ---------------------------------------------------------------------------------------------------------
say("4. Isolated held charge and the layer")
r_, Mb, a0p = sp.symbols("r M_b a_0", positive=True)
gN = Gs * Mb / r_ ** 2
g_iso = (gN + sp.sqrt(gN ** 2 + 4 * gN * a0p)) / 2          # root of g^2/(g + a0) = g_N
check("4a  g_iso solves mu(g/a0) g = g_N", sp.simplify(g_iso ** 2 / (g_iso + a0p) - gN) == 0)
Mtau_r = g_iso * r_ ** 2 / Gs - Mb      # Gauss on Poisson minus baryons = Gauss on the hold equation
check("4b  M_tau(<r) = M_b (1/mu - 1) = M_b a0 / g(r)", sp.simplify(Mtau_r - Mb * a0p / g_iso) == 0)
th, Sig0, Rr = sp.symbols("theta Sigma_0 R", positive=True)
layer_mass = sp.integrate(sp.integrate(Sig0 * sp.cos(th) * Rr ** 2 * sp.sin(th), (th, 0, sp.pi)),
                          (sp.Symbol("vp"), 0, 2 * sp.pi))
layer_dip = sp.integrate(sp.integrate(Sig0 * sp.cos(th) * Rr * sp.cos(th) * Rr ** 2 * sp.sin(th),
                                      (th, 0, sp.pi)), (sp.Symbol("vp"), 0, 2 * sp.pi))
check(f"4c  layer net mass = {layer_mass}; mass moment = {sp.simplify(layer_dip)} (fixed, so zero momentum)",
      layer_mass == 0)
say("")

# ---------------------------------------------------------------------------------------------------------
# 5. Momentum budget and the sum rule
# ---------------------------------------------------------------------------------------------------------
say("5. Momentum budget and the product (G_eff/G)(A/g_ext)")
MD, ge, hpar = sp.symbols("M_D g_ext h_par", real=True)
xe_s = sp.Symbol("x_e", positive=True)
mue_s = xe_s / (1 + xe_s)
# host's net force per unit unscreened charge: k = -grad phi_host + c_Xi grad Xi_host = g (1 - c_Xi) + c_Xi h
k_held = ge * (1 - C_XI) + C_XI * 0
F_unit = Mb * ge + MD * k_held
A = F_unit / (Mb + MD)
say(f"  A = {sp.simplify(A)}")
prod_Rplus = sp.simplify((Mb + MD) / Mb * A / ge)
prod_axis = sp.simplify((1 / mue_s) * A / ge)
say(f"  product at R+ (angle-averaged pull, Gauss) = {prod_Rplus}")
say(f"  product far along the host axis = {prod_axis}")
MD_rt = Mb * (1 / mue_s - 1)
prod_axis_rt = sp.simplify(prod_axis.subs(MD, MD_rt))
A_rt = sp.simplify(A.subs(MD, MD_rt))
say(f"  at R = r_t,law (M_D = M_b(1/mu_e - 1) = M_b/x_e): A = {A_rt}; axis product = {prod_axis_rt}")
gN_host = mue_s * ge
say(f"  spherical held host: g_N,host = mu(x_e) g_ext, so A - g_N,host = {sp.simplify(A_rt - gN_host)}")
rule_Rplus = sp.simplify(prod_Rplus - 1) == 0
rule_axis_rt = sp.simplify(prod_axis_rt - 1) == 0
check("5a  product at R+ equals 1 for every R and carried share", rule_Rplus)
check("5b  far axis product equals 1 at R = r_t,law", rule_axis_rt)
Mleft = sp.Symbol("M_left", real=True)
prod_r = sp.simplify((Mb + MD + Mleft) / Mb * A / ge)
say(f"  product with charge M_left left behind inside the test body's separation = {prod_r}")
# isolated held profile carried to a general R: M_b + M_D(R) = M_b / mu(x_R), x_R = g_iso(R)/a0
xR = sp.Symbol("x_R", positive=True)
muR = xR / (1 + xR)
A_R = sp.simplify(A.subs(MD, Mb * (1 / muR - 1)))
prod_axis_R = sp.simplify(prod_axis.subs(MD, Mb * (1 / muR - 1)))
say(f"  isolated profile carried to R (x_R = g_iso(R)/a0): A = {A_R}; far axis product = {prod_axis_R} "
    f"(= mu(x_R)/mu(x_e))")
check("5c  far axis product = mu(x_R)/mu(x_e) for the isolated profile carried to R",
      sp.simplify(prod_axis_R - muR / mue_s) == 0)
# not-held host: host's net force per unit unscreened charge k = g (1 - c_Xi) + c_Xi h_par
k_nh = ge * (1 - C_XI) + C_XI * hpar
A_nh = sp.simplify((Mb * ge + MD * k_nh) / (Mb + MD))
say(f"  not-held host (h_par = component of grad(Xi_host - phi_host) along g): A = {A_nh}; "
    f"product at R+ = {sp.simplify((Mb + MD) / Mb * A_nh / ge)}; at the r_t,law share A = "
    f"{sp.simplify(A_nh.subs(MD, MD_rt))}")
say("")

# ---------------------------------------------------------------------------------------------------------
# 6. Numbers per footing (illustrative g_ext values; no data used)
# ---------------------------------------------------------------------------------------------------------
say("6. Per footing (never pooled); M_b = 1 solar mass for r_t,law; illustrative g_ext")
GSI, MSUN, AU = 6.674e-11, 1.989e30, 1.496e11
for name, a0v_ in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    say(f"  {name}: a0 = {a0v_:.4e} m/s^2")
    say("    g_ext[m/s^2]  x_e      mu_e      M_D/M_b    A/g_ext   A[m/s^2]    r_t[AU]   L      "
        "far avg   far perp  R+")
    for gext in (1e-11, 3e-11, 1e-10, 3e-10, 1e-9):
        xv = gext / a0v_
        mv = xv / (1 + xv)
        MDv = 1 / mv - 1                      # carried charge = isolated held charge inside r_t,law
        Av = (1 * gext + MDv * gext * (1 - C_XI)) / (1 + MDv)
        rt = np.sqrt(GSI * MSUN / (mv * gext)) / AU
        Lv = 1 / (1 + xv)
        avg = f_avg(Lv) / mv * Av / gext
        perp = 1 / (mv * np.sqrt(1 + Lv)) * Av / gext
        Rp = (1 + MDv) * Av / gext
        say(f"    {gext:9.1e}  {xv:7.4f}  {mv:8.5f}  {MDv:9.4f}  {Av / gext:8.5f}  {Av:10.4e}  {rt:9.1f}  "
            f"{Lv:5.3f}  {avg:8.5f}  {perp:8.5f}  {Rp:7.4f}")
say("")

word = "SUM-RULE-HOLDS" if (rule_Rplus and rule_axis_rt) else "SUM-RULE-FAILS"
say(f"WORD ({'MUTATE' if MUTATE else 'base'}): {word}")
if MUTATE:
    say("  (mutation: the host's pull acts on the carried charge as on baryons; A = g_ext, the product is "
        "(M_b + M_D)/M_b at R+ and 1/mu_e far on the axis; breaking term M_D g_ext)")
say(f"checks failed: {len(fails)}" + (": " + "; ".join(fails) if fails else ""))
with open(OUT, "w") as fh:
    fh.write("\n".join(lines) + "\n")
sys.exit(0)
