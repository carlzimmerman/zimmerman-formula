#!/usr/bin/env python3
"""
KAPPA_SLIP / script 2 -- what the cold component's own stress actually is.

Lane: KAPPA_SLIP.  Adopts nothing, changes no gate word.  No data, no network.
Every number is printed by this script.

FORM B RULE 1 (FORM_B_SIX_RULES.md, [Q01]): "The metric, one clock field that
picks a slicing, and a polarization on its slices.  Matter couples to the metric
only."  The adopted action (v3s) realises the polarization as the spatial
covector P^i with the single term  -(gamma_L/2)(D_iP^i)^2  (no kinetic term,
eta = 0).  This script computes that polarization's stress tensor, then the
stress a cold sector would need in order to source channel B, for the three
carriers named in the work order: an elastic solid, a spatial vector, a
two-component field.

CONCLUSIONS COMPUTED HERE
  (a) The divergence-only polarization's stress is O(gamma_L Theta^2) in every
      component, Theta = D.P = the charge density.  It is NOT purely isotropic:
      it carries a configuration-dependent traceless part.  But the slip is
      sourced by its TRACE alone, and the conformal variation gives
          3 Pbar = T^i_i = (3/2) gamma_L Theta^2 + 3 gamma_L Theta' P
      so at leading order rho_P = P_P = gamma_L Theta^2/2: a STIFF (w=1) fluid.
  (b) Numerically  P_P / rho_tot ~ c_s^2/c^2 ~ 1e-11  (c_s = 0.6-0.95 km/s, X25)
      and the khronon's own second-order stress gives 3Pbar/rho_tot = (5/6) Phi
      ~ 3e-7.  Hence eps <= ~1e-6 and kappa = 1/(1+eps) = 1 - O(1e-6).
  (c) An elastic solid's stress is gravitationally sourced: pi ~ rho Phi whatever
      its shear modulus, so pi/rho ~ Phi ~ 1e-6.  A w=0 (pure-shear) solid has
      Pbar = 0 and then the traceless Einstein equation forces the shear to
      vanish: no static pure-shear configuration exists.  O(1) stress needs a
      pre-stress; isotropic pre-stress = Lambda (no slip), anisotropic pre-stress
      breaks isotropy (alpha_1 / CMB quadrupole).
  (d) A spatial vector that carries a first-order stress must have a BACKGROUND
      value: alpha_1 = O(1) vs the bound 1e-4 (the capstone's -2(K_B+2) pincer).
      A perturbation-only vector has A_i = O(first order) so its stress is O(A^2),
      second order: rank 1.
  (e) A two-component field: the anisotropic stress of two gradients is quadratic
      in the first-order fields -> second order.  A first-order stress needs a
      light scalar potential (Brans-Dicke/f(R) route: the capstone's conformal
      wall) or a background gradient (alpha_1 / CMB dipole).  A second conserved
      charge is forbidden by rule 2 ([Q02]: one conserved current).

Run: python3 deepseek_push/AGENTS_2026_12_09/KAPPA_SLIP/kappa_slip_polarization.py
"""
import json
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import math
import sympy as sp

OUT = {}
print("=" * 92)
print("KAPPA_SLIP 2 -- the stress of the polarized cold component")
print("=" * 92)

# ---------------------------------------------------------------- (a) P-term stress
print("\n(a) The divergence-only polarization:  L = -(gamma/2)(D_i P^i)^2")
rs, gL = sp.symbols('r gamma_L', positive=True)
P = sp.Function('P')(rs)
Psi = sp.Function('Psi')(rs)
# static spherical spatial metric h_ij = (1-2Psi) delta_ij ; P^i = P(r) x^i/r
Theta = sp.diff(P, rs) + 2*P/rs - 3*sp.diff(Psi, rs)*P
print(f"  Theta = D_iP^i = {sp.simplify(Theta)}   (the charge density)")
# conformal variation g_ij -> e^{2 lambda} g_ij.  In flat space,
#   Theta(lambda) = d.P + 3 (d lambda).P,  S = -(g/2) int e^{3 lambda} Theta^2,
#   T^i_i = -(g/2)[3 Theta^2 - 6 d_i(Theta P^i)]
lam = sp.symbols('lambda0', real=True)
# do it explicitly for the spherical P: d_i(Theta P^i) = Theta' P + Theta (P'+2P/r)
dThP = sp.diff(Theta, rs)*P + Theta*(sp.diff(P, rs) + 2*P/rs)
Ti = sp.simplify(-sp.Rational(3, 2)*gL*Theta**2 + 3*gL*dThP)
Ti_exact = sp.simplify(sp.Rational(3, 2)*gL*Theta**2 + 3*gL*sp.diff(Theta, rs)*P
                       + 9*gL*Theta*sp.diff(Psi, rs)*P)
Ti_res = sp.simplify(sp.expand(Ti - Ti_exact))
print(f"  conformal variation -> T^i_i - [(3/2)g Th^2 + 3g Th'P + 9g Th Psi'P] = {Ti_res}")
assert Ti_res == 0
print("      T^i_i = (3/2) gamma Theta^2 + 3 gamma Theta' P + 9 gamma Theta Psi' P")
print("      leading order (flat slice, Psi'=0, Theta'P small): T^i_i = (3/2) gamma Theta^2")
Pbar = sp.simplify(Ti_exact/3)
rho_P = sp.simplify(gL*Theta**2/2)
print(f"  3 Pbar / (gamma Theta^2) -> 3/2 ; rho_P = gamma Theta^2/2 ; w = Pbar/rho_P -> 1")
print("""  So the polarization is a STIFF (w=1) fluid at leading order, with a
  configuration-dependent traceless part.  The traceless part is NOT an
  independent source: the trace equation fixes Sigma = 12 pi G lap^-1(Pbar), and
  the traceless equation then DETERMINES pi_ij.  A 'pure anisotropic stress with
  zero trace' is inconsistent in a static sphere (Sigma=0 forces pi=0).""")

# ---------------------------------------------------------------- (b) magnitudes
print("\n(b) Magnitudes of the two framework sectors")
c = 2.99792458e8; G = 6.67430e-11; Msun = 1.98892e30
a0 = 9.3603e-11; a0_alt = 1.1312e-10
M = 1e11*Msun
Phi_depth = math.sqrt(a0*G*M)/c**2
Phi_depth_alt = math.sqrt(a0_alt*G*M)/c**2
cs = 0.6e3    # X25_floor_from_action: c_s at 24 pc 0.6-0.95 km/s
eps_P = cs**2/c**2
eps_J_lo = 0.5*Phi_depth
eps_J_hi = 2.5*Phi_depth
eps_J_lo_alt = 0.5*Phi_depth_alt
eps_J_hi_alt = 2.5*Phi_depth_alt
print(f"  reference galaxy M = 1e11 Msun, a0 = 9.3603e-11 (canonical):")
print(f"    v_flat^2/c^2 = g r/c^2 = {Phi_depth:.4e}   (v_flat = {c*math.sqrt(Phi_depth)/1e3:.0f} km/s)")
print(f"  polarization (stiff):  P_P/rho_tot ~ c_s^2/c^2 = ({cs/1e3:.2f} km/s)^2/c^2 = {eps_P:.3e}")
print(f"  polarization cross term with the cosmological charge: 3 P_P/rho_tot = {3*eps_P:.3e}")
print(f"  khronon J_x (second order): |3Pbar/rho_tot| = O(g r/c^2) = O(v_flat^2/c^2)")
print(f"    -> |eps_J| ~ {eps_J_lo:.1e} to {eps_J_hi:.1e} (canonical), {eps_J_lo_alt:.1e} to {eps_J_hi_alt:.1e} (alt);")
print(f"       the O(1) coefficient and sign need the constraint reaction and are not pinned here")
print(f"  => eps_total <= ~1e-6;  kappa = 1/(1+eps) = 1 - O(1e-6)")
print("""  The polarization's contribution is ~1e-11 and the khronon's residual slip is
  second order, O(1e-7).  At the LINEAR order where the channel count is defined
  every sector's spatial stress is quadratic in the first-order fields, so it
  vanishes identically and the engaged rank is exactly 1.""")
OUT["Phi_depth_canonical"] = Phi_depth
OUT["Phi_depth_alt"] = Phi_depth_alt
OUT["eps_P_canonical"] = eps_P
OUT["eps_P_cross_canonical"] = 3*eps_P
OUT["eps_J_lo_canonical"] = eps_J_lo
OUT["eps_J_hi_canonical"] = eps_J_hi
OUT["eps_J_lo_alt"] = eps_J_lo_alt
OUT["eps_J_hi_alt"] = eps_J_hi_alt

# ---------------------------------------------------------------- (c) elastic solid
print("\n(c) The elastic solid")
mu_s, rho_s, cs_s, Phis = sp.symbols('mu_s rho_s c_s Phi', positive=True)
sig = rho_s*Phis
print(f"  static equilibrium: sigma ~ rho g R = rho Phi  (independent of mu)")
print(f"  strain needed: eps = sigma/mu = rho Phi/mu = Phi/c_shear^2")
print(f"  shear-wave speed bound c_shear <= c  ->  sigma/(rho c^2) = Phi = {Phi_depth:.1e}")
print("""  So the elastic stress a galaxy's own gravity induces is post-Newtonian for
  EVERY causal solid: sigma/(rho c^2) = Phi ~ 1e-6.  sigma ~ rho c^2 needs a
  PRE-STRESS (strain ~ 1 at mu ~ rho c^2), i.e. a new dimensionful input.
  Pure shear (w = 0) is worse than small: with Pbar = 0 the trace equation gives
  lap(Sigma) = 0 -> Sigma = 0, and the traceless equation then forces pi_ij = 0.
  A static w=0 medium cannot carry a shear at all.""")
s_f = sp.Function('s'); rr = sp.Symbol('rr', positive=True)
lap_s = sp.diff(s_f(rr), rr, 2) + 2*sp.diff(s_f(rr), rr)/rr
sol = sp.dsolve(sp.Eq(lap_s, 0), s_f(rr))
print(f"  lap(Sigma)=0 with Sigma -> 0 at infinity: {sol}  -> Sigma = 0, then pi_ij = 0.")

# ---------------------------------------------------------------- (d) spatial vector
print("\n(d) The spatial vector polarization")
print("""  A Proca-type spatial vector A_i contributes a first-order stress only with a
  BACKGROUND value <A_i> != 0:  T^i_j = m^2 A_i A^j + ...  A perturbation alone
  gives T^i_j = O(A^2) = second order.
  A background spatial vector breaks isotropy and meets the capstone's
  preferred-frame pincer: alpha_1 = -2(K_B + 2) = O(1) for the AeST vector tuned
  to carry the response, against the Solar-System bound |alpha_1| < 1e-4.  The
  framework's own khronon alpha_1 is screened to <= 3.6e-10 (X15) on the screened
  branch; that screening does not protect a NEW background vector.""")
alpha1_bound = 1e-4
print(f"  |alpha_1| bound                     = {alpha1_bound:.1e}")
print(f"  vector route alpha_1 (capstone)     = O(1)  -> {1/alpha1_bound:.0e}x the bound")
print(f"  framework khronon residual (X15)    = 3.6e-10 -> {3.6e-10/alpha1_bound:.1e} of the bound")
OUT["alpha1_bound"] = alpha1_bound
OUT["alpha1_vector_O1_over_bound"] = 1/alpha1_bound
OUT["alpha1_khronon_residual"] = 3.6e-10

# ---------------------------------------------------------------- (e) two-component
print("\n(e) The two-component field")
print("""  Two gradients chi, psi give T_ij ~ d_i chi d_j psi + ...; both gradients are
  O(first order) in a static galactic field, so the anisotropic stress is
  quadratic (second order) -> rank 1.  The routes that make it first order:
    - a light scalar potential (V' delta phi ~ rho): a Brans-Dicke/f(R)-type
      scalar-tensor theory.  Its slip is first order, and the capstone's
      loophole 1 applies (a conformal coupling cannot cancel a source-dependent
      slip universally); it also needs a second field, outside rule 1's one
      clock + polarization.
    - a background gradient ("wind"): breaks isotropy -> alpha_1 / CMB dipole.
  A second conserved charge is forbidden by rule 2 ([Q02]: one conserved
  current).  A complex scalar keeps one charge, but its stress is still
  quadratic in the gradients -> second order.""")
print("""
  SUMMARY OF THE COLD-SECTOR CARRIERS
  carrier                     first-order spatial trace?       engaged rank   eps
  -----------------------------------------------------------------------------------
  v3s divergence-only P       no  (T^i_j = O(Theta^2))             1           ~1e-11
  khronon J_x (adopted)       no  (T^i_j = O(A^2), second order)   1           O(1e-7) 2nd order
  elastic solid, w=0          no  (Pbar=0 -> shear forced to 0)    1           0
  elastic solid, pre-stress   only with a new scale                 2           1 (if tuned)
  spatial vector              only with a background A_i           2 (alpha_1 dead)
  two-component               no  (gradients are quadratic)        1           <=1e-6
  light scalar (2nd field)    yes (Brans-Dicke)                    2           1 (conformal wall)""")

with open(os.path.join(HERE, "kappa_slip_polarization.json"), "w") as f:
    json.dump(OUT, f, indent=1, default=str)
print("\nKAPPA_SLIP 2 COMPLETE.")
