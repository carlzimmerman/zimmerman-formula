"""FPC1 A4 cross-check outside Lean (one short sympy script; sympy's own Euler-Lagrange routine).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
    python3 -I -B fpc1_a4_check.py > fpc1_a4_check.out
Lagrangian: ZBS2's L5 (zbs2_q1.py), 1+1; xi equation from sympy.calculus.euler.euler_equations.
Prints the residual of C1 (expect 0), C1 doubled (0), C2 (0), C3 in 3+1 (0), C4 = SPINE3's residual minus
d_x[(psi_x - chi_x)(xi_xxx - xi_xx)]/K (0), and of the twins A4-M1/M2/M3 (expect non-zero).
"""
import sympy as sp
from sympy.calculus.euler import euler_equations

t, x, y, z = sp.symbols("t x y z", real=True)
K, mu, a0, beta = sp.symbols("K mu_K a0 beta", positive=True)
Phi, xi, chi, cc = [sp.Function(n)(t, x) for n in ("Phi", "xi", "chi", "chi_c")]
rho, S = sp.Function("rho_b")(t, x), sp.Function("S")(t, x)
Q, V = sp.Function("Q"), sp.Function("V")
D = sp.diff


def lag(psi):
    g2 = D(chi, x) ** 2
    return (sp.Rational(1, 2) / K) * (-D(Phi, x) ** 2 + (D(psi, x) - D(chi, x)) ** 2
                                      + S * (a0 ** 2 * Q(g2 / a0 ** 2) - g2) + mu ** 2 * psi ** 2) \
        - rho * Phi + sp.Rational(1, 2) * (D(cc, t) ** 2 - D(cc, x) ** 2) - V(cc) + beta * cc * rho


def el(L, f):
    return euler_equations(L, [f], [t, x])[0].lhs


def charge(psi):
    return (D(psi, x, 2) - D(chi, x, 2)) / K - mu ** 2 * psi / K


def show(label, e):
    r = sp.simplify(sp.expand(e))
    print(f"{label:58s} residual = {r}")
    return r


psi = Phi - D(xi, t) - D(xi, x) ** 2 / 2
L = lag(psi)
N = charge(psi)
J = D(xi, x) * N
Exi, Exi2 = el(L, xi), el(2 * L, xi)
show("C1  d_t N + d_x (xi_x N) + EL_xi[L]", D(N, t) + D(J, x) + Exi)
show("C1d 2 (d_t N + d_x (xi_x N)) + EL_xi[2L]", 2 * (D(N, t) + D(J, x)) + Exi2)
show("C2  EL_Phi[L] - (Phi_xx/K - rho_b - N)", el(L, Phi) - (D(Phi, x, 2) / K - rho - N))
U = D(psi, x) - D(chi, x)
dLq = -mu ** 2 * psi / K                                   # SPINE3's dL/dq1, halved
spine3_EL = (-D(-mu ** 2 * psi / K, t) - D(-(U * D(xi, x, 3)) / K, x) + D(-U / K, x, t)
             + D(-(U * D(xi, x)) / K, x, 2) - D(dLq * D(xi, x), x))
show("C4  SPINE3 residual - d_x[U (xi_xxx - xi_xx)]/K",
     D(N, t) + D(J, x) + spine3_EL - D(U * (D(xi, x, 3) - D(xi, x, 2)) / K, x))
show("M1  d_t N + d_x (-xi_x N) + EL_xi[L]", D(N, t) - D(J, x) + Exi)
show("M2  1 (d_t N + d_x (xi_x N)) + EL_xi[2L]", (D(N, t) + D(J, x)) + Exi2)
psiM = Phi - D(xi, t)
NM = charge(psiM)
show("M3  psi = Phi - xi_t: d_t N + d_x (xi_x N) + EL_xi", D(NM, t) + D(D(xi, x) * NM, x) + el(lag(psiM), xi))

# C3: 3+1 (ZBS2's L3, chameleon dropped as there), divergence = sum of three partials
P3, X3, C3, R3, S3 = [sp.Function(n)(t, x, y, z) for n in ("Phi", "xi", "chi", "rho_b", "S")]
sv = [x, y, z]
psi3 = P3 - D(X3, t) - sum(D(X3, v) ** 2 for v in sv) / 2
gg = sum(D(C3, v) ** 2 for v in sv)
L3 = (sp.Rational(1, 2) / K) * (-sum(D(P3, v) ** 2 for v in sv) + sum((D(psi3, v) - D(C3, v)) ** 2 for v in sv)
                               + S3 * (a0 ** 2 * Q(gg / a0 ** 2) - gg) + mu ** 2 * psi3 ** 2) - R3 * P3
N3 = sum(D(psi3 - C3, v, 2) for v in sv) / K - mu ** 2 * psi3 / K
E3 = euler_equations(L3, [X3], [t, x, y, z])[0].lhs
show("C3  d_t N + sum_i d_i (xi_i N) + EL_xi (3+1)", D(N3, t) + sum(D(D(X3, v) * N3, v) for v in sv) + E3)
