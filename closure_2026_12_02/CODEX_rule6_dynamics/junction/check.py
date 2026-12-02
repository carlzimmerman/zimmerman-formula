"""Check radial contractions of the QX17 stress and current, in units c=1.

Run from anywhere with python3 -B path/to/check.py. The first spatial axis
points outwards on each leaf. All derivatives are tetrad components of
scalars. The check is local and uses no cosmological initial conditions.
"""
import sympy as sp


def check(name, actual, expected):
    residual = sp.factor(actual - expected)
    if residual != 0:
        raise AssertionError((name, residual))
    print(name, "= 0")


K, Q, gamma, Pi, F, Fp, W, mu2 = sp.symbols("K Q gamma Pi F Fp W mu2")
P, A, dlnQ, nFp, sFp = sp.symbols("P A dlnQ nFp sFp")
v, lorentz = sp.symbols("v lorentz")
eta = sp.diag(-1, 1)
n_cov = sp.Matrix([-1, 0])
P_cov = sp.Matrix([0, P])
h = eta + n_cov * n_cov.T


def twice_sym(u, w):
    return u * w.T + w * u.T


# E2 in the n, radial tetrad. E2 replaces K W'(K|P|) sign(P) by force.
b = 1 + gamma * Fp
force = b * A + gamma * sFp
lam = -b * dlnQ + gamma * nFp
grad_logQ = sp.Matrix([dlnQ, -A])
curly_D = sp.Matrix([nFp, sFp]) - Fp * grad_logQ
divP = Pi + P * A
pd = mu2 * (Q - 1)**2 / (2 * K)
rho_d = mu2 * (Q - 1) / K

# E4 as covariant two-tensors in a comoving orthonormal frame. For the
# one-sided quadratic Pi F'=2F, and the general blend keeps Pi F'.
T_Q = eta * pd + Q * rho_d * n_cov * n_cov.T
T_W = -eta * W + sp.diag(0, force * P)
T_P = (eta * P * A + twice_sym(P_cov, grad_logQ)
       + divP * n_cov * n_cov.T - lam * twice_sym(n_cov, P_cov)
       + gamma * (-eta * F + Pi * Fp * h + h * P * curly_D[1]
                  - twice_sym(P_cov, curly_D)))
T = T_Q + T_W + T_P
rho = (b * divP + gamma * P * sFp) / Q + rho_d
charge_spatial = -lam * P / Q
e, pr = T[0, 0], T[1, 1]
check("QX17 comoving radial energy flux", T[0, 1], 0)
check("QX17 radial pressure", pr, pd - W + gamma * (Pi * Fp - F))
check("QX17 comoving energy", e, Q * rho_d - pd + W + Pi + gamma * F)
check("QX17 comoving charge", rho, rho_d + (b * Pi + force * P) / Q)
check("radial enthalpy minus clock charge", e + pr - Q * rho, -force * P)

# U=(lorentz,-lorentz*v), m=(-lorentz*v,lorentz) in the leaf frame.
U = lorentz * sp.Matrix([1, -v])
m = lorentz * sp.Matrix([-v, 1])
J = sp.Matrix([rho, charge_spatial])
energy_flux = -(U.T * T * m)[0]
charge_flux = (J.T * eta * m)[0]
B = Q * lorentz
# S=b/Q, so n(S)=lam/Q and s(S)=force/Q on shell, wherever P!=0.
dS_surface = (U[0] * lam + U[1] * force) / Q
check("mixed radial flux defect", energy_flux - B * charge_flux, B * P * dS_surface)
check("static limit with pure exterior", (energy_flux - B * charge_flux).subs(
    {dlnQ: 0, nFp: 0}), -lorentz**2 * v * force * P)

# Independent exact sign control. Losing W's anisotropic contribution in E4
# changes the radial pressure by -force*P and doubles the enthalpy defect.
check("missing anisotropic stress detected", e + pr - force * P - Q * rho,
      -2 * force * P)
