#!/usr/bin/env python3
"""ARA3 family N, step N1 -- the slow-motion limit of ARA2's khronon action WITH the khronon perturbation sigma.

The Gaia DR4 wide-binary fit carried no registered label when this was written; this script does not use it.
kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

Action (ARA2, closure_2026_12_03/ARA2_bare_law_relativistic_action/ara2_derive.py header):
    S = (c^3/16 pi G) Int sqrt(-g) [R - 2 J(Y)] + S_m,  u_mu = -c N d_mu tau,  A_mu = u^nu nabla_nu u_mu,  Y = A_mu A^mu,
    J(Y) = Lambda - 2 a^2 F(sqrt(Y)/a),  F'(u) = (1 - mu(u)) u,  a = a0/c^2,  beta = lambda = 0 (no K_ij K^ij, no K^2).
ARA2 derived its static limit with tau = t (khronon at rest). Here tau = t + sigma(t, x)/c^2 (Blanchet & Skordis 2024,
arXiv:2404.06584 eq. 17; Flanagan 2023, arXiv:2302.14846 calls the same field pi), and the metric carries Phi = Psi and a
gravitomagnetic g_ti = -4 V_i / c^2.

Parts (sympy; every identity is checked as an exact symbolic residual):
  A  lapse of the khronon foliation:  ln N = Xi / c^2 + O(c^-4),  Xi = Phi - d_t sigma + |grad sigma|^2 / 2
  B  acceleration of the khronon normal from the Christoffel symbols:  c^2 A_i = d_i Xi + O(c^-2)  (V_i drops out)
  C  slow-motion Lagrangian L = [-|grad Phi|^2 + K(|grad Xi|^2)]/(8 pi G) - rho Phi, K(Y) = 2 a0^2 F(sqrt(Y)/a0), K' = 1 - mu;
     Euler-Lagrange:  Phi:   lap Phi = 4 pi G (rho + rho_T),   rho_T = div[K' grad Xi] / (4 pi G)
                      sigma: d_t rho_T + div(rho_T v_T) = 0,   v_T = -grad sigma          (continuity: the khronon charge)
  D  static limit sigma = 0: div[mu grad Phi] = 4 pi G rho (ARA2's AQUAL law); the sigma equation holds identically
  E  Galilean covariance: x' = x - V t, sigma' = sigma + V.x' + V^2 t/2 leaves Xi invariant, v_T' = v_T - V
  F  a source moving at V with the khronon charge LEFT at rest (v_T = 0): continuity residual = -V . grad rho_T != 0;
     the boosted static (AQUAL) solution needs v_T = V wherever grad rho_T != 0 (the khronon comoving with the source)
  G  geodesic branch grad Xi = 0: rho_T = 0 and lap Phi = 4 pi G rho (Newton) for ANY source motion, exactly
  H  hypersurface orthogonality: v_T = -grad sigma is curl-free; an axisymmetric single-valued sigma has v_phi = 0
Twin T1 (--twin T1): the |grad sigma|^2/2 term of Xi enters with the wrong sign; checks A and E must fail.
Writes n1_nr_limit[_TWIN_T1].json. Exit 0 iff every check passes (main) / iff a check fails (twin).
Usage: python3 n1_nr_limit.py [--twin T1]
"""
import json
import os
import sys
import time

import sympy as sp
from sympy.calculus.euler import euler_equations

HERE = os.path.dirname(os.path.abspath(__file__))
TWIN = sys.argv[sys.argv.index("--twin") + 1] if "--twin" in sys.argv else None
XSIGN = -1 if TWIN == "T1" else +1
CHECKS, FACTS = [], {}
T0 = time.time()


def check(label, ok, detail=""):
    CHECKS.append({"label": label, "pass": bool(ok), "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}   {detail}", flush=True)


print("famN n1_nr_limit.py -- the DR4 wide-binary fit carried no registered label; not used here."
      + (f"  TWIN {TWIN}" if TWIN else ""))

t, x, y, z = sp.symbols("t x y z", real=True)
e = sp.Symbol("e", positive=True)               # e = 1/c
X = (t, x, y, z)
Phi = sp.Function("Phi")(*X)
sig = sp.Function("sigma")(*X)
V = [sp.Function(f"V{i}")(*X) for i in range(3)]
sp_grad = lambda f: [sp.diff(f, v) for v in (x, y, z)]
gs = sp_grad(sig)
Xi_true = Phi - sp.diff(sig, t) + sp.Rational(1, 2) * sum(q ** 2 for q in gs)
Xi_used = Phi - sp.diff(sig, t) + XSIGN * sp.Rational(1, 2) * sum(q ** 2 for q in gs)

# ------------------------------------------------------------------ A: lapse
print("\nA  lapse of the khronon foliation")
c = 1 / e
g = sp.zeros(4, 4)
g[0, 0] = -(c ** 2 + 2 * Phi)
for i in range(3):
    g[0, i + 1] = g[i + 1, 0] = -4 * V[i] * e ** 2
    g[i + 1, i + 1] = 1 - 2 * Phi * e ** 2
ginv = g.inv()
tau = t + sig * e ** 2
dtau = [sp.diff(tau, v) for v in X]
Ninv2 = sp.expand(-c ** 2 * sum(ginv[m, n] * dtau[m] * dtau[n] for m in range(4) for n in range(4)))
Ninv2_s = sp.series(Ninv2, e, 0, 4).removeO()
lnN_s = sp.expand(sp.series(-sp.log(Ninv2_s) / 2, e, 0, 4).removeO())
lead = sp.expand(lnN_s.coeff(e, 2))
check("A1 ln N = Xi/c^2 + O(c^-4) with Xi = Phi - d_t sigma + |grad sigma|^2/2 (the sign of the |grad sigma|^2 term is "
      "fixed by the metric)", sp.simplify(lead - Xi_used) == 0 and lnN_s.coeff(e, 0) == 0 and lnN_s.coeff(e, 1) == 0,
      "twin plants the wrong sign" if TWIN else "")
check("A2 the gravitomagnetic V_i does not enter ln N at O(c^-2)", all(not lead.has(Vi) for Vi in V))

# ------------------------------------------------------------------ B: acceleration of the normal
print("\nB  acceleration of the khronon normal (Christoffel symbols; 2+1 dimensions, polynomials in 1/c truncated)")


def trunc(expr, nmax):
    """keep the terms of a Laurent polynomial in e with power <= nmax."""
    terms = sp.Add.make_args(sp.expand(expr))
    return sp.Add(*[tm for tm in terms if epow(tm) <= nmax])


def epow(tm):
    """power of e in one product term (collect-free: works with mixed derivatives)."""
    return tm.as_powers_dict().get(e, 0)


Xb = (t, x, y)
Pb = sp.Function("Phi")(*Xb)
sb = sp.Function("sigma")(*Xb)
Vb = [sp.Function(f"V{i}")(*Xb) for i in range(2)]
gb = sp.zeros(3, 3)
gb[0, 0] = -(1 / e ** 2 + 2 * Pb)
for i in range(2):
    gb[0, i + 1] = gb[i + 1, 0] = -4 * Vb[i] * e ** 2
    gb[i + 1, i + 1] = 1 - 2 * Pb * e ** 2
eta_inv = sp.diag(-e ** 2, 1, 1)
hb = gb - sp.diag(-1 / e ** 2, 1, 1)
NMAX = 4
ginv_b = sp.zeros(3, 3)
term = eta_inv
for n in range(4):                                   # Neumann series g^-1 = sum (-eta^-1 h)^n eta^-1
    ginv_b += term
    term = (-eta_inv * hb * term).applyfunc(lambda q: trunc(q, NMAX + 2))
ginv_b = ginv_b.applyfunc(lambda q: trunc(q, NMAX + 2))
check("B0 the truncated inverse metric satisfies g g^-1 = 1 to the kept order",
      all(trunc((gb * ginv_b - sp.eye(3))[i, j], 3) == 0 for i in range(3) for j in range(3)))
taub = t + sb * e ** 2
dtb = [sp.diff(taub, v) for v in Xb]
Xn = trunc(-(1 / e ** 2) * sum(ginv_b[m, n] * dtb[m] * dtb[n] for m in range(3) for n in range(3)) - 1, NMAX)
Nb = trunc(1 - Xn / 2 + 3 * Xn ** 2 / 8, NMAX)       # N = (1 + X)^(-1/2)
ub_lo = [trunc(-(1 / e) * Nb * dtb[m], NMAX + 1) for m in range(3)]
ub_up = [trunc(sum(ginv_b[m, n] * ub_lo[n] for n in range(3)), NMAX + 1) for m in range(3)]
check("B1 the normal is unit to the kept order: u_mu u^mu = -1 + O(c^-6)",
      trunc(sum(ub_lo[m] * ub_up[m] for m in range(3)) + 1, 3) == 0)
Gb = [[[trunc(sp.Rational(1, 2) * sum(ginv_b[a, d] * (sp.diff(gb[d, bb], Xb[cc]) + sp.diff(gb[d, cc], Xb[bb])
                                                      - sp.diff(gb[bb, cc], Xb[d])) for d in range(3)), NMAX)
        for cc in range(3)] for bb in range(3)] for a in range(3)]
Xi_b = Pb - sp.diff(sb, t) + XSIGN * sp.Rational(1, 2) * (sp.diff(sb, x) ** 2 + sp.diff(sb, y) ** 2)
okB = True
for i in (1, 2):
    Ai = sum(ub_up[nu] * (sp.diff(ub_lo[i], Xb[nu]) - sum(Gb[lam][nu][i] * ub_lo[lam] for lam in range(3)))
             for nu in range(3))
    Ai = trunc(Ai, 2)
    lead_i = sp.expand(sp.Add(*[tm for tm in sp.Add.make_args(Ai) if epow(tm) == 2]) / e ** 2)
    low = sp.Add(*[tm for tm in sp.Add.make_args(Ai) if epow(tm) < 2])
    res = sp.simplify(lead_i - sp.diff(Xi_b, Xb[i]))
    okB = okB and res == 0 and sp.simplify(low) == 0 and not any(lead_i.has(Vi) for Vi in Vb)
    print(f"  [info] c^2 A_{Xb[i]} - d_{Xb[i]} Xi (true sign) at O(c^-2): "
          f"{sp.simplify(lead_i - sp.diff(Pb - sp.diff(sb, t) + (sp.diff(sb, x) ** 2 + sp.diff(sb, y) ** 2) / 2, Xb[i]))}")
check("B2 c^2 A_i = d_i Xi + O(c^-2) from u^nu nabla_nu u_i, both spatial components; V_i absent at this order", okB)
print(f"  [info] parts A-B took {time.time() - T0:.1f} s")

# ------------------------------------------------------------------ C: slow-motion Lagrangian and its Euler-Lagrange equations
print("\nC  slow-motion Lagrangian; Euler-Lagrange equations (2 space dimensions + time, generic cubic K)")
G = sp.Symbol("G", positive=True)
k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
X2 = (t, x, y)
P2 = sp.Function("Phi")(*X2)
s2 = sp.Function("sigma")(*X2)
rho = sp.Function("rho")(*X2)
g2 = lambda f: [sp.diff(f, v) for v in (x, y)]
Xi2 = P2 - sp.diff(s2, t) + XSIGN * sp.Rational(1, 2) * sum(q ** 2 for q in g2(s2))
Y2 = sum(q ** 2 for q in g2(Xi2))
K = k1 * Y2 + k2 * Y2 ** 2 + k3 * Y2 ** 3
Kp = k1 + 2 * k2 * Y2 + 3 * k3 * Y2 ** 2
L = (-sum(q ** 2 for q in g2(P2)) + K) / (8 * sp.pi * G) - rho * P2
el = euler_equations(L, [P2, s2], X2)
div2 = lambda vec: sum(sp.diff(vv, w) for vv, w in zip(vec, (x, y)))
rhoT = div2([Kp * q for q in g2(Xi2)]) / (4 * sp.pi * G)
lap2 = lambda f: div2(g2(f))
eq_phi = sp.expand(el[0].lhs)
target_phi = (lap2(P2) - 4 * sp.pi * G * (rho + rhoT)) / (4 * sp.pi * G)
okC1 = sp.expand(eq_phi - target_phi) == 0
check("C1 Phi equation: lap Phi = 4 pi G (rho + rho_T), rho_T = div[K'(|grad Xi|^2) grad Xi]/(4 pi G)", okC1)
eq_sig = sp.expand(el[1].lhs)
vT = [-q for q in g2(s2)]
cont = sp.diff(rhoT, t) + div2([rhoT * q for q in vT])
D_sig = sp.expand(eq_sig)
C_cont = sp.expand(cont)
ratio = None
for cand in (1, -1, 2, -2, sp.Rational(1, 2), -sp.Rational(1, 2)):
    if sp.expand(D_sig - cand * C_cont) == 0:
        ratio = cand
        break
check("C2 sigma equation: d_t rho_T + div(rho_T v_T) = 0 with v_T = -grad sigma (the khronon charge is conserved and "
      "carried by the khronon flow)", ratio is not None, f"EL_sigma = {ratio} x continuity" if ratio is not None else
      "no constant ratio found")
FACTS["EL_sigma_over_continuity"] = str(ratio)
print(f"  [info] part C took {time.time() - T0:.1f} s cumulative")

# K' = 1 - mu for K(Y) = 2 a0^2 F(sqrt(Y)/a0), F'(u) = (1 - mu(u)) u
a0s, Ys = sp.symbols("a0 Y", positive=True)
mus = sp.Function("mu")
uu = sp.sqrt(Ys) / a0s
Kprime = 2 * a0s ** 2 * (1 - mus(uu)) * uu * sp.diff(uu, Ys)
check("C3 K(Y) = 2 a0^2 F(sqrt(Y)/a0) with F'(u) = (1 - mu) u gives K'(Y) = 1 - mu(|grad Xi|/a0); and ARA2's J term "
      "-2 J c^4/(16 pi G) = K/(8 pi G) + const at O(c^0)", sp.simplify(Kprime - (1 - mus(uu))) == 0)
Ffun = sp.Function("F")
Jterm = -2 * (sp.Symbol("Lambda") - 2 * (a0s * e ** 2) ** 2 * Ffun(sp.sqrt(Ys * e ** 4) / (a0s * e ** 2))) / (16 * sp.pi * G) / e ** 4
Jterm = sp.simplify(Jterm.subs(sp.Symbol("Lambda"), 0))
check("C4 the J term's slow-motion density is a0^2 F(|A|/a0)/(4 pi G), c-independent (Y = |A|^2/c^4, a = a0/c^2)",
      sp.simplify(Jterm - a0s ** 2 * Ffun(sp.sqrt(Ys) / a0s) / (4 * sp.pi * G)) == 0)

# ------------------------------------------------------------------ D: static limit
print("\nD  static limit")
eq_static = target_phi.subs(s2, 0).doit()
muK = 1 - Kp.subs(s2, 0).doit()                   # mu = 1 - K'
aqual = (div2([muK * q for q in g2(P2)]) - 4 * sp.pi * G * rho) / (4 * sp.pi * G)
check("D1 sigma = 0: the Phi equation is div[mu grad Phi] = 4 pi G rho with mu = 1 - K' (ARA2's AQUAL law)",
      sp.expand(eq_static + aqual) == 0 or sp.expand(eq_static - aqual) == 0)
P_st = sp.Function("Phi")(x, y)
rho_st = sp.Function("rho")(x, y)
eq_sig_static = el[1].lhs.subs({P2: P_st, s2: 0, rho: rho_st}).doit()
check("D2 sigma = 0 with time-independent Phi, rho solves the sigma equation identically (stationary systems only)",
      sp.expand(eq_sig_static) == 0)
eq_sig_nonstat = el[1].lhs.subs(s2, 0).doit()
check("D3 sigma = 0 with time-DEPENDENT Phi does not solve it: the residual is d_t rho_T (non-stationary systems need sigma)",
      sp.expand(eq_sig_nonstat - (ratio if ratio is not None else -1) * sp.diff(rhoT.subs(s2, 0).doit(), t)) == 0
      and sp.expand(eq_sig_nonstat) != 0)

# ------------------------------------------------------------------ E: Galilean covariance
print("\nE  Galilean covariance")
Vx, Vy = sp.symbols("V_x V_y", real=True)
# old fields Phi0(t, X), s0(t, X) evaluated at X = x' + V t; their partials at that point are the plain symbols below.
# new fields: Phi'(t, x') = Phi0, sigma'(t, x') = s0(t, x' + V t) + V.x' + V^2 t/2; chain rule:
#   d_t sigma' = s0_t + V.grad s0 + V^2/2,   grad' sigma' = grad s0 + V
P0, sT, sX, sY = sp.symbols("Phi0 s0_t s0_x s0_y", real=True)
dt_new = sT + Vx * sX + Vy * sY + (Vx ** 2 + Vy ** 2) / 2
gx_new, gy_new = sX + Vx, sY + Vy
Xi_new = P0 - dt_new + XSIGN * sp.Rational(1, 2) * (gx_new ** 2 + gy_new ** 2)
Xi_old = P0 - sT + XSIGN * sp.Rational(1, 2) * (sX ** 2 + sY ** 2)
resE = sp.expand(Xi_new - Xi_old)
check("E1 x' = x - V t, sigma' = sigma + V.x' + V^2 t/2 leaves Xi (hence A, rho_T and both equations) invariant", resE == 0,
      f"residual {resE}" if resE != 0 else "")
# the chain rule used above, checked by sympy on an explicit test function
s_test = sp.exp(t) * sp.sin(x) * sp.cos(2 * y) + t ** 2 * x * y
sig_new_test = s_test.subs({x: x + Vx * t, y: y + Vy * t}, simultaneous=True) + Vx * x + Vy * y + (Vx ** 2 + Vy ** 2) * t / 2
shift = {x: x + Vx * t, y: y + Vy * t}
okchain = (sp.simplify(sp.diff(sig_new_test, t) - (sp.diff(s_test, t) + Vx * sp.diff(s_test, x) + Vy * sp.diff(s_test, y)
                                                     ).subs(shift, simultaneous=True) - (Vx ** 2 + Vy ** 2) / 2) == 0
           and sp.simplify(sp.diff(sig_new_test, x) - sp.diff(s_test, x).subs(shift, simultaneous=True) - Vx) == 0)
check("E1b the chain rule of E1 holds on an explicit test function", okchain)
dv = [sp.expand(-gx_new - (-sX)), sp.expand(-gy_new - (-sY))]
check("E2 the khronon velocity transforms as a velocity, v_T' = v_T - V", dv[0] == -Vx and dv[1] == -Vy, f"{dv}")

# ------------------------------------------------------------------ F: moving source with the khronon charge at rest
print("\nF  moving source, khronon charge left at rest")
r0 = sp.Function("r0")
rho_mov = r0(x - Vx * t, y - Vy * t)
wx, wy = sp.symbols("w_x w_y", real=True)     # a uniform khronon velocity
resF = sp.simplify(sp.diff(rho_mov, t) + sp.diff(rho_mov * wx, x) + sp.diff(rho_mov * wy, y))
gradr = [sp.diff(rho_mov, x), sp.diff(rho_mov, y)]
okF = sp.simplify(resF - ((wx - Vx) * gradr[0] + (wy - Vy) * gradr[1])) == 0
check("F1 a phantom pattern rho_T(x - V t) carried by a uniform khronon flow w obeys continuity iff (w - V).grad rho_T = 0: "
      "the static law's phantom rides the source only if the khronon comoves with it", okF)

# ------------------------------------------------------------------ G: geodesic branch
print("\nG  geodesic branch (grad Xi = 0)")
C0 = sp.Symbol("C0", real=True)
# impose Xi = C0 (constant) by writing Phi = C0 + d_t sigma - |grad sigma|^2/2 (free fall of the khronon normal)
Phi_geo = C0 + sp.diff(s2, t) - XSIGN * sp.Rational(1, 2) * sum(q ** 2 for q in g2(s2))
elG_phi = sp.expand(el[0].lhs.subs(P2, Phi_geo).doit())
elG_sig = sp.expand(el[1].lhs.subs(P2, Phi_geo).doit())
newtonG = (lap2(Phi_geo) - 4 * sp.pi * G * rho) / (4 * sp.pi * G)
check("G1 on the geodesic branch Xi = const (khronon normal in free fall: d_t sigma = Phi + |grad sigma|^2/2 + const) the "
      "sigma equation holds identically and the Phi equation is Newton's lap Phi = 4 pi G rho, for ANY rho(t, x): every "
      "moving source has an exact Newtonian solution with rho_T = 0",
      elG_sig == 0 and sp.expand(elG_phi - newtonG) == 0)
PN = sp.Function("Phi_N")(*X2)
hj_v = sp.Function("s_hj")(*X2)
hj = sp.diff(hj_v, t) - (PN + sp.Rational(1, 2) * sum(q ** 2 for q in g2(hj_v)))
Xi_hj = (PN - sp.diff(hj_v, t) + sp.Rational(1, 2) * sum(q ** 2 for q in g2(hj_v)))
check("G2 with d_t sigma = Phi_N + |grad sigma|^2/2 (the khronon in free fall) Xi = 0 exactly", sp.simplify(Xi_hj + hj) == 0)

# ------------------------------------------------------------------ H: no vorticity
print("\nH  no vorticity")
curl_z = sp.simplify(sp.diff(-sp.diff(sig, y), x) - sp.diff(-sp.diff(sig, x), y))
R_, ph_, z_ = sp.symbols("R phi_c z_c", real=True)
sax = sp.Function("s_ax")(t, R_, z_)
vphi = -sp.diff(sax, ph_) / R_
check("H1 v_T = -grad sigma has zero curl; an axisymmetric single-valued sigma(t, R, z) has v_phi = 0, so the khronon "
      "cannot co-rotate with a disc (its circulation around any loop is zero)", curl_z == 0 and vphi == 0)

FACTS["runtime_s"] = round(time.time() - T0, 1)
out = {"twin": TWIN, "facts": FACTS, "checks": CHECKS}
json.dump(out, open(os.path.join(HERE, f"n1_nr_limit{'_TWIN_' + TWIN if TWIN else ''}.json"), "w"), indent=1)
nfail = sum(not cc["pass"] for cc in CHECKS)
print(f"\nruntime {time.time() - T0:.1f} s")
if TWIN:
    print("RESULT (twin):", "bites (a check fails)" if nfail else "DOES NOT BITE")
    sys.exit(0 if nfail else 1)
print("RESULT:", "all checks PASS" if nfail == 0 else f"{nfail} check(s) FAIL")
sys.exit(0 if nfail == 0 else 1)
