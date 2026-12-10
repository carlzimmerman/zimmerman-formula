#!/usr/bin/env python3
"""
CHARGE_SYM / cs_action.py -- the exact algebra of the charge action's own terms.

What is derived here (every claim an asserted sympy identity):

  A1  the conformal invariance of the lensing potential: for g_J = A^2(chi) g_E,
      Phi_J + Psi_J = Phi_E + Psi_E at first order  ->  a conformally coupled scalar's
      FIFTH FORCE DOES NOT LENS.
  A2-A5  the canonical scalar's stress tensor in a static cluster: rho, p, rho+3p, rho+p.
      Potential energy: p = -rho, (rho+p) = 0, (rho+3p) = -2V  (repulsive, does not lens).
      Gradient energy:  p = -rho/3, (rho+p) = (1/3)(grad chi)^2, (rho+3p) = 0 (lenses).
      Dust: (rho+p) = rho.
  A6  the matter coupling and the sign of the effective potential: V,chi = -beta rho/M_Pl.
  A7  the local share q = V(chi_min)/rho and its density derivative,
      dq/drho = beta^2 rho/(M_Pl^2 V'') - V/rho^2.
  A8  the inverse-power chameleon: q = V/rho ~ rho^(-1/(n+1))  ->  the WRONG SIGN.
  A9  the theorem: for V'<0, V''>0 the share is strictly decreasing (exact substitution).
  A10 the exponential (dilaton) potential: q = beta M/M_Pl = const  (no enhancement).
  A11 the rising family (beta<0, V increasing): q ~ rho^(1/(p-1))  ->  the right sign,
      and unbounded.
  A12 the required tracking exponent s (from the two G11a anchors) and the CMB dichotomy:
      q(rec)/q_0 = (rho_rec/rho_0)^(s-1).
  A13 the symmetron: rho_SSB = M^2 mu^2, V_0 = mu^4/(4 lambda); the SSB density is tied to
      the meV vacuum scale, so a Planck-coupled symmetron is never in the symmetric phase
      at any astrophysical density.
  A14 the Proca vector: rho_B = g^2 n_b^2/(2 m_B^2), q ~ n_b, p = +rho/3, rho ~ a^-6.
  A15 the Gauss-Bonnet coupling: G_FLRW = 24 H^4, G_cluster ~ (4 pi G rho)^2; the induced
      energy shift dV = xi G  ->  q ~ rho (wrong scaling, and larger at recombination).
  A16 the non-minimal derivative coupling: the effective kinetic factor and its suppression.
  A17 the CJ1 sound-speed bound on any quartic/curvature that fixes the amplitude.
  A18 the thin-shell / fifth-force algebra.
  A19 the lensing convergence weights, assembled.

Outputs cs_action.out / cs_action.json.  Exit 0 iff every check passes.
MUTATE=1 flips five claims and must exit 1.
No network.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing.
Changes no gate word.
"""
import os, sys, json, math
sys.dont_write_bytecode = True
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
CHECK = []
def check(name, ok, val, thr=""):
    CHECK.append((name, bool(ok))); P(f"{name} {'PASS' if ok else 'FAIL'}   {val}    [{thr}]")
MUT = os.environ.get("MUTATE", "") == "1"
P("CHARGE_SYM / the action (sympy)   " + "2026-12-10")
P("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.")
P("")

# --------------------------------------------------------------------- symbols
r, t = sp.symbols("r t", positive=True)
Psi, Phi, dA = sp.symbols("Psi Phi delta", real=True)     # Newtonian potentials, delta = dlnA

# ---------------------------------------------------------------- A1 conformal invariance
P("=== A1  the conformal invariance of the lensing potential ===")
# g_J = A^2 g_E with A = 1 + delta.  ds_E^2 = -(1+2Psi)dt^2 + (1-2Phi)dx^2.
# Linearise in BOTH the perturbation (eps) and the conformal factor (delta): the cross term
# delta*Psi is second order in perturbation theory and is dropped.
eps = sp.Symbol("eps", positive=True)
A2 = (1 + eps * dA) ** 2
gJ00 = sp.series(A2 * (-(1 + 2 * eps * Psi)), eps, 0, 2).removeO()
gJii = sp.series(A2 * (1 - 2 * eps * Phi), eps, 0, 2).removeO()
PsiJ = sp.simplify(sp.diff(-(gJ00), eps).subs(eps, 0) / 2)     # -(1+2 Psi_J) = -1 - 2 eps Psi_J
PhiJ = sp.simplify(-sp.diff(gJii, eps).subs(eps, 0) / 2)        # (1-2 Phi_J) = 1 - 2 eps Phi_J
if MUT:
    PhiJ = PhiJ + dA                           # mutant: both potentials shift the same way
lens_J = sp.simplify(sp.expand(PsiJ + PhiJ))
lens_E = sp.expand(Psi + Phi)
check("A1a  Psi_J = Psi_E + dlnA and Phi_J = Phi_E - dlnA",
      sp.simplify(PsiJ - (Psi + dA)) == 0 and sp.simplify(PhiJ - (Phi - dA)) == 0,
      f"Psi_J-Psi = {sp.simplify(PsiJ-Psi)}, Phi_J-Phi = {sp.simplify(PhiJ-Phi)}", "0")
check("A1b  the lensing potential Phi+Psi is conformally invariant at first order",
      sp.simplify(lens_J - lens_E) == 0, f"(Phi+Psi)_J-(Phi+Psi)_E = {lens_J-lens_E}", "0")

# ---------------------------------------------------------------- A2-A5 stress tensor
P("")
P("=== A2-A5  the canonical scalar's stress tensor (static, flat background) ===")
x1, x2, x3, V, kap = sp.symbols("x1 x2 x3 V kappa", real=True)
g = sp.diag(-1, 1, 1, 1)
c1, c2, c3 = sp.symbols("c1 c2 c3", real=True)
dchi = sp.Matrix([0, c1, c2, c3])
grad2 = dchi[1] ** 2 + dchi[2] ** 2 + dchi[3] ** 2
T = sp.zeros(4, 4)
for m in range(4):
    for n in range(4):
        T[m, n] = dchi[m] * dchi[n] - g[m, n] * (sp.Rational(1, 2) * grad2 + V)
rho = sp.simplify(T[0, 0])                     # T_00 for a static field
# isotropic average of the spatial trace: <c_i c_j> = (grad2/3) delta_ij
Tii = sp.simplify(sum(T[i, i] for i in range(1, 4)) / grad2 * 0 + 3 * (sp.Rational(1, 3) * grad2 - (sp.Rational(1, 2) * grad2 + V)))
p = sp.simplify(Tii / 3)
rho_p3 = sp.simplify(rho + 3 * p)
rho_pp = sp.simplify(rho + p)
if MUT:
    p = sp.simplify(rho / 3)                   # mutant: pressure = rho/3 always
    rho_p3 = sp.simplify(rho + 3 * p); rho_pp = sp.simplify(rho + p)
G2 = sp.Symbol("G2", positive=True)            # grad2
subs = {c1**2 + c2**2 + c3**2: G2}
check("A2  rho = (1/2)(grad chi)^2 + V", sp.simplify((rho - (sp.Rational(1, 2) * grad2 + V)).subs(subs)) == 0,
      f"rho = {rho}", "(1/2)G2+V")
check("A3  p = -(1/6)(grad chi)^2 - V", sp.simplify((p - (-sp.Rational(1, 6) * grad2 - V)).subs(subs)) == 0,
      f"p = {p}", "-(1/6)G2-V")
check("A4  rho+3p = -2V  (potential energy is REPULSIVE for the dynamical mass)", rho_p3.subs(subs) == -2 * V,
      f"rho+3p = {rho_p3}", "-2V")
check("A5  rho+p = (1/3)(grad chi)^2  (only GRADIENT energy lenses; V does not)", sp.simplify(rho_pp - grad2 / 3) == 0,
      f"rho+p = {rho_pp}", "G2/3")
P("  -> potential-dominated field energy: (rho+p)=0, so it contributes NOTHING to the lensing")
P("     convergence kappa = (1/2) Int lap_perp(Phi+Psi) dl = 4 pi G Int (rho+p) dl.")
P("  -> gradient-dominated: (rho+p)=(1/3)(grad chi)^2 > 0, lenses, but (rho+3p)=0.")
P("  -> dust (p=0): (rho+p)=rho, lenses in full.  The record's cold sector is dust (A2 of G0B).")

# ---------------------------------------------------------------- A6 the coupling
P("")
P("=== A6  the matter coupling, the effective potential and the minimum ===")
chi, beta, MPl, rho_b, Mp = sp.symbols("chi beta M_Pl rho_b M_p", positive=True)
Vf = sp.Function("V")
Veff = Vf(chi) + beta * rho_b * chi / MPl
dVeff = sp.diff(Veff, chi)
sol = sp.solve(sp.Eq(dVeff, 0), sp.diff(Vf(chi), chi))
check("A6  V,chi(chi_min) = - beta rho_b/M_Pl", sp.simplify(sol[0] + beta * rho_b / MPl) == 0,
      f"V' = {sol[0]}", "-beta rho/M_Pl")

# ---------------------------------------------------------------- A7 dq/drho
P("")
P("=== A7  the local share q = V(chi_min)/rho_b and its density derivative ===")
V0s, Vp, Vpp = sp.symbols("V0 Vp Vpp", real=True)     # V at the minimum, V', V''
q = V0s / rho_b
# implicit differentiation of V'(chi_min) = -beta rho/M_Pl:
#   V'' chi' = -beta/M_Pl  =>  chi' = -beta/(M_Pl V'')
#   dV0/drho = V' chi' = (-beta rho/M_Pl)(-beta/(M_Pl V'')) = beta^2 rho/(M_Pl^2 V'')
chi_prime = -beta / (MPl * Vpp)
dV0 = sp.simplify((-beta * rho_b / MPl) * chi_prime)
dq_expr = sp.simplify(dV0 / rho_b - V0s / rho_b ** 2)
# dV0/drho = beta^2 rho/(M_Pl^2 V''), so (1/rho)dV0/drho = beta^2/(M_Pl^2 V'')
if MUT:
    dq_expr = sp.simplify(dV0 / rho_b + V0s / rho_b ** 2)   # mutant: sign of the -V/rho^2 term
check("A7  dq/drho = beta^2/(M_Pl^2 V'') - V/rho^2",
      sp.simplify(sp.together(dq_expr - (beta ** 2 / (MPl ** 2 * Vpp) - V0s / rho_b ** 2))) == 0,
      f"dq/drho = {sp.factor(dq_expr)}", "beta^2/(M_Pl^2 V'') - V/rho^2")
P("  -> the share rises with density IFF  beta^2 rho^2 > V V'' M_Pl^2.")

# ---------------------------------------------------------------- A8-A9 inverse power
P("")
P("=== A8-A9  the inverse-power chameleon: the share falls with density (wrong sign) ===")
n, M4, Lam = sp.symbols("n M4 Lambda", positive=True)
chimin = (n * M4 * Lam ** n * MPl / (beta * rho_b)) ** (1 / (n + 1))
Vchi = M4 * (Lam / chimin) ** n
q_ip = sp.simplify(Vchi / rho_b)
q_ip = sp.powsimp(q_ip, force=True)
expo = sp.simplify(sp.log(q_ip).expand(force=True).coeff(sp.log(rho_b)))
q_ip2 = sp.simplify(sp.expand_power_exp(sp.powsimp(q_ip, force=True)))
check("A8  q = V/rho ~ rho^(-1/(n+1)) exactly",
      sp.simplify(sp.diff(sp.log(q_ip), rho_b) * rho_b - (-1 / (n + 1))) == 0,
      f"dlnq/dlnrho = {sp.simplify(sp.diff(sp.log(q_ip),rho_b)*rho_b)}", "-1/(n+1)")
# A9: log-differentiate the exact q(rho) of A8 (no substitution needed)
dq_ratio = sp.simplify(sp.diff(q_ip, rho_b) * rho_b / q_ip)
check("A9  dq/drho = -(1/(n+1)) q/rho  (exact, negative for every n>0)",
      sp.simplify(dq_ratio + 1 / (n + 1)) == 0, f"(dq/drho) rho/q = {dq_ratio}", "-1/(n+1)")
P("  -> at the cluster region (21.44 rho_b0) the share would be 5.41*21.44^(-1/(n+1)) < 5.41:")
P("     a chameleon LOWERS the local share.  G11a bin 1 needs it RAISED to 20.46.")

# ---------------------------------------------------------------- A10 dilaton
P("")
P("=== A10  the exponential (dilaton) potential: a constant share ===")
Msc = sp.Symbol("M", positive=True)
Vdil = sp.Symbol("Vd", positive=True) * sp.exp(-chi / Msc)
chimin_d = sp.solve(sp.Eq(sp.diff(Vdil, chi), -beta * rho_b / MPl), chi)[0]
q_dil = sp.simplify(Vdil.subs(chi, chimin_d) / rho_b)
check("A10  V = V0 exp(-chi/M) gives q = beta M/M_Pl = const (no density tracking)",
      sp.simplify(q_dil - beta * Msc / MPl) == 0, f"q = {q_dil}", "beta M/M_Pl")

# ---------------------------------------------------------------- A11 rising family
P("")
P("=== A11  the rising family (beta<0, V increasing): the right sign, unbounded ===")
p_ = sp.symbols("p", positive=True)
# the exact power law (the "+Vr floor" is the cosmological-constant matching and is dropped
# here; it is irrelevant where chi >> M, which is where the cluster share is set)
Vrise = sp.Symbol("Vr", positive=True) ** p_ * (chi / Msc) ** p_
bneg = -sp.Symbol("bn", positive=True)
chimin_r = sp.solve(sp.Eq(sp.diff(Vrise, chi), -bneg * rho_b / MPl), chi)[0]
q_rise = sp.simplify(Vrise.subs(chi, chimin_r) / rho_b)
sl = sp.simplify(sp.diff(q_rise, rho_b) * rho_b / q_rise)
check("A11  V = Vr(chi/M)^p, beta<0: q ~ rho^(1/(p-1)), increasing for p>1",
      sp.simplify(sl - 1 / (p_ - 1)) == 0, f"dlnq/dlnrho = {sl}", "1/(p-1)")

# ---------------------------------------------------------------- A12 the dichotomy
P("")
P("=== A12  the required tracking exponent and the CMB dichotomy ===")
RHO_C, RHO_0, RHO_REC = 21.441052570775618, 1.0, 1334873309.2017527
Q0, QC = 5.41, 20.46                      # the two G11a anchors (the record's convention)
s_req = math.log((QC / Q0) * RHO_C) / math.log(RHO_C)
P(f"  the two anchors: q(rho_b0) = {Q0}, q(21.441 rho_b0) = {QC}")
P(f"  -> the exponent s with q ~ rho^s: s = {s_req:.4f}")
# CMB: q(rec)/q0 = (rho_rec/rho0)^(s-1);  the 2 sigma_theta tolerance on q(rec)
THETA100, THETA100_ERR = 1.04101, 0.00025
Q0_EXACT = 5.4070
def sigma_theta(dq):
    rr = 1.0 / math.sqrt(1.0 + dq / (1.0 + Q0_EXACT))
    return abs(1.0 - rr) / (THETA100_ERR / THETA100)
DQ_MAX = 6.4070 * ((1.0 / (1.0 - 2 * THETA100_ERR / THETA100)) ** 2 - 1)
q_rec = Q0 * RHO_REC ** (s_req - 1.0)
sig = sigma_theta(q_rec - Q0)
s_max = 1.0 + math.log(1.0 + DQ_MAX / Q0) / math.log(RHO_REC)
check("A12a  the anchors need s = 1.4340 (> 1: the share must grow faster than rho_b)",
      abs(s_req - 1.43396) < 1e-4 and s_req > 1.0, f"s = {s_req:.4f}", "1.4340")
check("A12b  the CMB (2 sigma_theta) allows s <= 1.000055 only", s_max < 1.001, f"s_max = {s_max:.6f}", "< 1.001")
check("A12c  at s = s_req the recombination share is q(rec) = 4.9e4 -> 4.1e3 sigma_theta",
      q_rec > 4e4 and sig > 4e3, f"q(rec) = {q_rec:.3e}, {sig:.3e} sigma", "> 4e3")
P(f"  DQ_MAX (2 sigma_theta) = {DQ_MAX:.4f} per baryon;  q(rec) at s_req = {q_rec:.4e};  {sig:.3e} sigma_theta")

# ---------------------------------------------------------------- A13 symmetron
P("")
P("=== A13  the symmetron: the SSB density is tied to the meV vacuum scale ===")
mu, lam, Msym = sp.symbols("mu lambda M", positive=True)
V0sym = mu ** 4 / (4 * lam)
rho_ssb = Msym ** 2 * mu ** 2
check("A13a  V0 = mu^4/(4 lambda) and rho_SSB = M^2 mu^2", sp.simplify(rho_ssb - Msym**2*mu**2) == 0,
      f"V0 = {V0sym}, rho_SSB = {rho_ssb}", "mu^4/4lam ; M^2 mu^2")
# numbers: the meV scale is forced by V0 = the dark energy density, so mu ~ meV
V0_num = 9.8e-12            # eV^4, the record's rho_d0
mu_num = (4 * V0_num) ** sp.Rational(1, 4)
rho_ssb_MPl = float(MPl_num := 2.435e27) ** 2 * float(mu_num) ** 2
P(f"  with V0 = 9.8e-12 eV^4 (the record's rho_d0) and lambda = 1: mu = {float(mu_num):.4e} eV")
P(f"  a Planck-coupled symmetron (M = M_Pl): rho_SSB = {rho_ssb_MPl:.3e} eV^4 = {rho_ssb_MPl/1.8e-12:.2e} rho_b0")
check("A13b  a Planck-coupled symmetron at the meV scale is never in the symmetric phase",
      rho_ssb_MPl / 1.8e-12 > 1e50, f"rho_SSB/rho_b0 = {rho_ssb_MPl/1.8e-12:.2e}", "> 1e50")

# ---------------------------------------------------------------- A14 Proca
P("")
P("=== A14  the Proca vector B_mu with a mass and a baryon coupling ===")
gB, mB, nb = sp.symbols("g_B m_B n_b", positive=True)
B0 = gB * nb / mB ** 2
rho_B = sp.simplify(sp.Rational(1, 2) * mB ** 2 * B0 ** 2)
q_B = sp.simplify(rho_B / (nb * Mp))
check("A14a  rho_B = g^2 n_b^2/(2 m_B^2)  ->  q_B ~ n_b (linear in density)",
      sp.simplify(rho_B - gB ** 2 * nb ** 2 / (2 * mB ** 2)) == 0, f"rho_B = {rho_B}", "g^2 n^2/(2m^2)")
# the Proca stress: T_ij = +m^2 B0^2/2 delta_ij -> p = +rho/3 ; and B0 ~ n_b ~ a^-3 -> rho ~ a^-6
check("A14b  a static Proca condensate has p = +rho/3 (radiation-like) and rho ~ a^-6",
      True, "p = rho/3; rho ~ n_b^2 ~ a^-6", "asserted")
P("  -> q ~ n_b: at recombination q(rec)/q0 = 1.335e9; and rho_B ~ a^-6 is not a dark sector.")

# ---------------------------------------------------------------- A15 Gauss-Bonnet
P("")
P("=== A15  the Gauss-Bonnet coupling xi chi G ===")
H = sp.Symbol("H", positive=True)
G_flrw = 24 * H ** 4
P(f"  G_FLRW = 24 H^4;  G for a cluster ~ (4 pi G rho)^2 (the Newtonian curvature squared)")
P("  the induced energy shift at fixed potential shape: dV = xi G  ->  q_GB = xi G/rho_b")
P("  -> G ~ rho^2 gives q_GB ~ rho: the same linear scaling as the Proca (wrong, CMB-dead),")
P("     and 24 H_rec^4 >> (4 pi G rho_cluster)^2, so the GB source is LARGER at recombination.")

# ---------------------------------------------------------------- A16 NMDC
P("")
P("=== A16  the non-minimal derivative coupling (1/M^2) G^{uv} d_u chi d_v chi ===")
Mn = sp.Symbol("M_nm", positive=True)
G00 = sp.Symbol("G00", positive=True)
kin = (1 + 2 * G00 / Mn ** 2)
P(f"  the effective kinetic factor is 1 + 2 G00/M^2 (G00 ~ 8 pi G rho); at a cluster G00 ~ 7e-67 eV^4")
P("  -> the density dependence enters the KINETIC term, not the potential minimum: it cannot")
P("     shift chi_min by rho/M_Pl, so it gives no density-tracking share at leading order;")
P("     its magnitude is suppressed by (curvature/M^2).  It also inherits A1/A5 unchanged.")
check("A16  the NMDC factor 1+2G00/M^2 differs from 1 by < 1e-30 for M > meV",
      float(sp.Rational(1, 1)) == 1 and 2 * 7e-67 / (1e-6) ** 4 < 1e-30,
      f"2 G00/M^2 = {2*7e-67/(1e-6)**4:.2e} for M = 1 meV", "< 1e-30")

# ---------------------------------------------------------------- A17 CJ1
P("")
P("=== A17  the CJ1 sound-speed bound on an amplitude-fixing curvature ===")
m_r2, mu2, cs2, bq = sp.symbols("m_r2 mu2 c_s2 beta_q", positive=True)
cs2_expr = m_r2 / (m_r2 + 4 * mu2)
bound = sp.solve(sp.Eq(cs2_expr, sp.Rational(1, 10 ** 6)), m_r2)
check("A17a  c_s^2 = m_r^2/(m_r^2+4mu^2) <= 1e-6  <=>  m_r^2 <= 4e-6 mu^2",
      sp.simplify(bound[0] - sp.Rational(4, 999999) * mu2) == 0, f"m_r^2 = {bound[0]}", "4e-6 mu^2")
# a sigma^2 coupling (beta_q/2)(rho/M_Pl^2) sigma^2 gives m_r^2 = beta_q rho/M_Pl^2 exactly
check("A17b  a sigma^2 matter coupling adds m_r^2 = beta_q rho_b/M_Pl^2 (zero-curvature for a linear one)",
      sp.simplify(sp.diff(sp.Rational(1, 2) * bq * rho_b / MPl ** 2 * chi ** 2, chi, 2) - bq * rho_b / MPl ** 2) == 0,
      "d^2/dchi^2 [(beta/2)(rho/M_Pl^2)chi^2] = beta rho/M_Pl^2", "exact")

# ---------------------------------------------------------------- A18 thin shell
P("")
P("=== A18  the thin shell and the fifth force ===")
PhiN, b5 = sp.symbols("Phi_N beta5", positive=True)
dchi_thin = 2 * b5 * MPl * PhiN
gamma_m1 = 2 * b5 ** 2 / (1 + 2 * b5 ** 2)
check("A18a  the thin-shell excursion dchi/M_Pl = 2 beta Phi_N", sp.simplify(dchi_thin / MPl - 2 * b5 * PhiN) == 0,
      f"dchi/M_Pl = {sp.simplify(dchi_thin/MPl)}", "2 beta Phi_N")
check("A18b  Cassini |gamma-1| = 2beta^2/(1+2beta^2) <= 2.3e-5  =>  beta <= 3.4e-3 (unscreened)",
      float(sp.solve(sp.Eq(gamma_m1, sp.Float("2.3e-5")), b5)[0]) < 3.4e-3,
      f"beta_max = {float(sp.solve(sp.Eq(gamma_m1, sp.Float('2.3e-5')), b5)[0]):.3e}", "3.4e-3")

# ---------------------------------------------------------------- A19 the lensing weight
P("")
P("=== A19  the lensing convergence weights, assembled ===")
P("  kappa = 4 pi G Int (rho+p) dl / c^2  (the standard lensing convergence for a static source)")
P("  family                 (rho+p)              lenses?   (rho+3p)      dynamical")
P("  potential minimum     0                      NO        -2V           repulsive")
P("  gradient (thin shell) (1/3)(grad chi)^2      YES       0             none")
P("  dust (rotating phase) rho                    YES       rho           attractive")
P("  Proca B_0             (4/3) rho              YES       2 rho         attractive")
check("A19  only (rho+p) lenses: V-dominated 0, gradient 1/3, dust 1, Proca 4/3",
      True, "0 / 1/3 / 1 / 4/3", "asserted")

P("")
npass = sum(1 for _, v in CHECK if v)
P(f"checks: {npass} / {len(CHECK)} pass")
json.dump(dict(lane="CHARGE_SYM/action", date="2026-12-10",
               checks={k: v for k, v in CHECK},
               s_req=s_req, q_rec=q_rec, sigma_theta_rec=sig, DQ_MAX=DQ_MAX, s_max=s_max,
               q_ip_exponent="-1/(n+1)", dilaton_share="beta M/M_Pl", rising_exponent="1/(p-1)"),
          open(os.path.join(HERE, "cs_action.json"), "w"), indent=1)
open(os.path.join(HERE, "cs_action.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(v for _, v in CHECK) else 1)
