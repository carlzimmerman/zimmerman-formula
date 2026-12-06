"""HOLD1 H3: a held (static) clock region joined to the free-fall cosmological clock (FROZEN_CRITERIA.md section 3, H3).

(i) known answer: law-sector normal stress of a static clock, T_NN = A J'(A) - J(A) = W(P), with the adopted
    J = (a0^2/K)[u - ln(1+u)], u = A/a0, and W = (a0^2/K)[-x - ln(1 - x)], x = K|P|/a0 (KAV1 R3 series).
(ii) RMF1 junction set: no stressed layer, only the dust-like polarization skin (surface energy sigma = jump of P_N,
    zero surface stress). [T_NN] = 0, or with the skin S^ab Kbar_ab = [T_NN] -> W(P) = +-sigma * (A or A/2).
(iii) the junction radius in Schwarzschild-de Sitter, vacuum inside or outside mu; S_lambda; no c.
(iv) (H r/c)^2 at the junction, M_b = 6e10 M_sun, both footings.
--mutate plants the wrong Legendre sign (W = A J' + J): the known answer must fail.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import math
import sympy as sp
from hold1_common import Checker, G as GN, C, MSUN, A0, RHO_DE, RHO_CRIT, H0, H_L

ck = Checker("verify_h3_junction")
A, a0, K, u, x, lam, r, M, G, rho = sp.symbols("A a0 K u x lambda r M G rho", positive=True)
J = (a0 ** 2 / K) * (u - sp.log(1 + u))
Jp = sp.diff(J, u) / a0  # dJ/dA
Wfromu = (u * a0) * Jp + (J if ck.mutate else -J)
P = sp.simplify(Jp)  # |P| = J'(A)
ck.check("KA |P| = J'(A) = (a0/K) u/(1+u) (KDL1 C1 / C2)", sp.simplify(P - (a0 / K) * u / (1 + u)) == 0)
Wx = (a0 ** 2 / K) * (-x - sp.log(1 - x))
W_sub = Wfromu.subs(u, x / (1 - x))
diff = sp.simplify(sp.expand_log(W_sub - Wx, force=True))
num = [abs(float((W_sub - Wx).subs({x: xv, a0: 1, K: 1}))) for xv in (0.01, 0.3, 0.7, 0.99)]
ck.check("KA T_NN = A J' - J equals W(P) = (a0^2/K)[-x - ln(1-x)], x = K|P|/a0", max(num) < 1e-12,
         f"numeric max residual {max(num):.1e} at x = 0.01..0.99 (sympy leaves log(1-x) + log(1/(1-x)) unsimplified)")
ser = sp.series(Wx, x, 0, 4).removeO()
ck.check("KA W series = p^2/(2K) + p^3/(3 K a0), p = K|P| (KAV1 R3)",
         sp.simplify(ser - ((a0 * x) ** 2 / (2 * K) + (a0 * x) ** 3 / (3 * K * a0))) == 0)
ck.check("(i) W > 0 for 0 < x < 1 (T_NN of the held clock is positive)",
         all(float(Wx.subs({x: xv, a0: 1, K: 1})) > 0 for xv in (1e-3, 0.1, 0.5, 0.9, 0.999)))

# (ii) junction conditions
Wu = sp.simplify(Wfromu)
dWdu = sp.simplify(sp.diff(Wu, u))
ck.check("(ii) no layer: [T_NN] = 0 with the free-fall side (P = 0, W = 0) forces u_j = 0 (A_j = 0)",
         Wu.subs(u, 0) == 0 and sp.simplify(dWdu - (a0 ** 2 / K) * u / (1 + u) ** 2) == 0,
         f"W(0) = 0 and dW/du = {dWdu} > 0 for u > 0, so W has no positive root")
for lab, rhs in (("skin weight sigma*A (one-sided)", P * u * a0), ("skin weight sigma*A/2 (averaged)", P * u * a0 / 2),
                 ("opposite sign -sigma*A/2", -P * u * a0 / 2)):
    h = sp.simplify((Wu - rhs) * K / a0 ** 2)
    vals = [float(h.subs(u, uv)) for uv in (1e-3, 0.1, 1, 10, 1e3)]
    signs = {math.copysign(1, v) for v in vals}
    ck.check(f"(ii) skin: W(P) = {lab} has no root u > 0", len(signs) == 1 and all(abs(v) > 0 for v in vals),
             f"residual (K/a0^2) at u = 1e-3..1e3: {[f'{v:.3g}' for v in vals]}")
ck.say("(ii) The action's only surface layer (dust-like skin, zero surface stress) cannot hold a held/free junction"
       " except where the held clock's acceleration vanishes.")

# (iii) junction radius in SdS
vac = sp.Rational(8, 3) * sp.pi * G * rho * r  # outward acceleration of the vacuum (rho + 3p = -2 rho)
r_in = sp.solve(sp.Eq(G * M / r ** 2, vac), r)  # vacuum inside mu: total Newtonian field vanishes
r_out = sp.solve(sp.Eq(sp.sqrt(G * M * a0) / r, vac), r)  # vacuum outside mu, deep law
ck.check("(iii) vacuum inside mu: r_0 = (3M/(8 pi rho))^(1/3), a0-free (KDL1 C2 turnaround)",
         len(r_in) == 1 and sp.simplify(r_in[0] - sp.cbrt(3 * M / (8 * sp.pi * rho))) == 0 and a0 not in r_in[0].free_symbols)
r0o = r_out[0]
ck.check("(iii) vacuum outside mu: r_0^2 = 3 sqrt(G M a0)/(8 pi G rho), exists for every a0 (identity in a0)",
         sp.simplify(r0o ** 2 - 3 * sp.sqrt(G * M * a0) / (8 * sp.pi * G * rho)) == 0)
ck.check("(iii) S_lambda: r_0 -> lambda r_0 (M -> lambda^3 M, a0 -> lambda a0, rho fixed); c absent",
         sp.simplify(r0o.subs({M: lam ** 3 * M, a0: lam * a0}, simultaneous=True) - lam * r0o) == 0)

# (iv) relativistic size at the junction
Mb = 6e10 * MSUN
for fo, rh in (("canonical", RHO_DE), ("alt", RHO_CRIT)):
    a0v = A0[fo]
    r1 = (3 * Mb / (8 * math.pi * rh)) ** (1 / 3)
    r2 = math.sqrt(3 * math.sqrt(GN * Mb * a0v) / (8 * math.pi * GN * rh))
    eps = max((H0 * r1 / C) ** 2, (H0 * r2 / C) ** 2)
    ck.check(f"(iv) {fo}: (H0 r_0/c)^2 small at the junction", eps < 1e-3,
             f"r_0 = {r1 / 3.0857e22:.3f} / {r2 / 3.0857e22:.3f} Mpc (inside / outside mu); (H0 r_0/c)^2 <= {eps:.2e}")
ck.say("(v) An added holding stress (tension sigma_h on the junction) adds one unknown with the one Israel equation:"
       " sigma_h or R_j stays free (TRADE), the KDL1 C7 / K497 class (K497: needs sigma = (4/3) a0 / G, nothing supplies it).")
ck.finish()
