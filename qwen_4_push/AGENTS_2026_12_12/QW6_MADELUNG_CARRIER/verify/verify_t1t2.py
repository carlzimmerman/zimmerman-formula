#!/usr/bin/env python3
"""Independent verification (agent sa-0-...): T1 Madelung algebra and T2 BBN numbers.

Written from the frozen criteria of QW6_MADELUNG_CARRIER (commit 912110c16f), not from the
lane's scripts.  Pure sympy/mpmath.  Prints its own numbers; exit 0 always (this is a verifier,
the lane's own gates decide words).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sympy as sp
from mpmath import mp, mpf, sqrt as msqrt, log as mlog, pi as mpi, nstr

print("=" * 100)
print("VERIFY T1 · Madelung split of the GP equation, independent derivation")
print("=" * 100)

x, y, z, t = sp.symbols("x y z t", real=True)
# explicit real test fields (generic polynomials; the split is algebraic in rho, theta)
rho_expr = 1 + x**2 + 2*y**2 + 3*z**2 + t**2 + x*t
th_expr = x + 2*y**2 + z*t + x*y*z
psi = sp.sqrt(rho_expr) * sp.exp(sp.I * th_expr)
mu0, rhos = sp.symbols("mu0 rho_s", positive=True)
Vp = mu0 ** 2 * rho_expr / rhos
lap = lambda f: sp.diff(f, x, 2) + sp.diff(f, y, 2) + sp.diff(f, z, 2)
res = sp.I * sp.diff(psi, t) + sp.Rational(1, 2) * lap(psi) - Vp * psi
res = sp.expand(res * sp.exp(-sp.I * th_expr) / sp.sqrt(rho_expr))
re, im = sp.simplify(sp.re(res)), sp.simplify(sp.im(res))
cont = sp.diff(rho_expr, t) + sp.diff(rho_expr * sp.diff(th_expr, x), x) + sp.diff(rho_expr * sp.diff(th_expr, y), y) + sp.diff(rho_expr * sp.diff(th_expr, z), z)
print("  continuity  rho_t + div(rho grad th)  - 2 rho * (imag part) :", sp.simplify(cont - 2 * rho_expr * im))
Q = -sp.Rational(1, 2) * lap(sp.sqrt(rho_expr)) / sp.sqrt(rho_expr)
vel2 = sp.diff(th_expr, x) ** 2 + sp.diff(th_expr, y) ** 2 + sp.diff(th_expr, z) ** 2
real_target = sp.diff(th_expr, t) + sp.Rational(1, 2) * vel2 + Vp + Q  # = -real part
print("  inertia  th_t + |grad th|^2/2 + mu_eff^2 - Q  + real part :", sp.simplify(real_target + re))

# c_s^2 = dP/drho with P = mu0^2 rho^2/(2 rho_s)
rho_sym = sp.symbols("rho_c", positive=True)
P = mu0 ** 2 * rho_sym ** 2 / (2 * rhos)
print("  dP/drho - mu0^2 rho/rho_s =", sp.simplify(sp.diff(P, rho_sym) - mu0 ** 2 * rho_sym / rhos))

# the gradient identity for a curl-free field: grad(|grad th|^2/2) = (grad th . grad) grad th
gx, gy, gz = sp.symbols("gx gy gz")
thx = gx * x + gy * y + gz * z
lhs = [sp.diff(sp.Rational(1, 2) * (sp.diff(thx, x) ** 2 + sp.diff(thx, y) ** 2 + sp.diff(thx, z) ** 2), c) for c in (x, y, z)]
print("  grad(|grad th|^2/2) == (grad th.grad) grad th in components :",
      all(sp.simplify(lhs[i] - (gx * sp.diff(sp.diff(thx, (x, y, z)[i]), x) + gy * sp.diff(sp.diff(thx, (x, y, z)[i]), y) + gz * sp.diff(sp.diff(thx, (x, y, z)[i]), z))) == 0 for i in range(3)))

print()
print("=" * 100)
print("VERIFY T1b · the record's 1D F[C,Q] with mu -> mu_eff(rho_c): degeneracy")
print("=" * 100)
r, M_, mu0_, rhos_ = sp.symbols("r M mu0 rho_s", positive=True)
Cs = sp.Function("C")(r)
Qs = sp.Function("Q")(r)
W = sp.Function("W")
rho_c = Cs.diff(r) * M_ / (4 * sp.pi * r ** 2)      # (N3) mass density
mu2 = mu0_ ** 2 * rho_c / rhos_                                       # the N1 law
Lkin = Cs.diff(r) ** 2 / (2 * mu2 * r ** 2)
print("  kinetic term after substitution:", sp.simplify(Lkin))
L = Lkin + r ** 2 * W((Qs - Cs) / r ** 2)
EL = sp.simplify(sp.diff(L, Cs) - sp.diff(sp.diff(L, Cs.diff(r)), r))
print("  EL residual (dL/dC - d/dr dL/dC_r):", EL)

print()
print("=" * 100)
print("VERIFY T2 · BBN with mu_eff(a) = mu0 a^-3/2, independent mpmath path")
print("=" * 100)
mp.dps = 60
c = mpf("299792458"); G = mpf("6.67430e-11"); hbar = mpf("1.054571817e-34"); kB = mpf("1.380649e-23")
Tcmb = mpf("2.7255"); Neff = mpf("3.046")
fnu = (mpf(7) / 8) * (mpf(4) / 11) ** (mpf(4) / 3)
Mpc = mpf("3.0856775814913673e22")
h = mpf("0.6740783101172539"); oc = mpf("0.12094167604861616")
H100 = mpf(10) ** 5 / Mpc
H0 = h * H100
rho_crit = 3 * H0 ** 2 / (8 * mpi * G)
Omega_c = oc / h ** 2
rho_g = mpi ** 2 * kB ** 4 * Tcmb ** 4 / (15 * hbar ** 3 * c ** 3 * c ** 2)
omega_g = 8 * mpi * G / (3 * H100 ** 2) * rho_g
omega_r = omega_g * (1 + Neff * fnu)
Omega_r = omega_r / h ** 2
mu0 = mpf(198) / Mpc
Omega_stiff0 = mpf(3) / 4 * Omega_c ** 2 * (H0 / (c * mu0)) ** 2
R0 = Omega_stiff0 / Omega_r
print(f"  Omega_c = {nstr(Omega_c,18)}  Omega_r = {nstr(Omega_r,18)}")
print(f"  Omega_stiff,0 = {nstr(Omega_stiff0,18)}  (Epoch H_A: 6.852053366514e-14)")
print(f"  R_0 constant-mu = {nstr(R0,18)}  (Epoch H_A: 7.441845064433e-10)")
z = mpf(3) * mpf(10) ** 8
print(f"  constant mu: R(3e8) = {nstr(R0 * (1 + z) ** 2,18)}  (Epoch: 6.697660602640e7)  DeltaN = {nstr(R0*(1+z)**2*(1+Neff*fnu)/fnu,18)} (Epoch 4.989224458875e8)")
# N1: R(z) = R0 (1+z)^-1 with rho_* = rho_c0  (R0 unchanged; the law's amplitude at z=0 is mu0)
for zz, name in [(mpf(0), "z=0"), (mpf("1089.3402189807564"), "z_rec"), (mpf("3424.162252219050"), "z_eq"), (z, "z=3e8"), (mpf(1) / mpf("2.35e-10") - 1, "1MeV"), (mpf(1) / mpf("3.36e-9") - 1, "D")]:
    R = R0 / (1 + zz)
    print(f"  p=3/2  {name:8s} z={nstr(zz,12):>18s}  R={nstr(R,12):>22s}  DeltaN(post-e)={nstr(R*(1+Neff*fnu)/fnu,12):>22s}")
print("  frozen line |Delta N_eff| < 0.1: max at z=0, R = %.3e" % float(R0))
print()
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
