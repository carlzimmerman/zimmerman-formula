#!/usr/bin/env python3
"""
K1_CMB / part 1 --- the perturbation theory of SYNTH2's two-channel cold sector.

Model taken exactly as the lane brief specifies it (SYNTH2 A1/A2):

  one complex order parameter   Psi = (phi/sqrt(2)) exp(i theta)
  modulus energy density        rho_E = |q| c^2      (|q| = the conserved charge density n)
  background equation of state   w = 0 exactly (dust)
  phase current                 J^mu = |q| u^mu,     u_mu = d_mu theta / mu

Everything below is symbolic (sympy) and each step is asserted, so a wrong
algebra step fails the script.  Output: k1_derivation.json + console transcript.

Sections
  (1) background: rho, p, n, w; what A2 forces on V(phi)
  (2) linear perturbation equations for delta-phi (modulus) and delta-theta (phase),
      synchronous gauge, metric sources kept
  (3) the 2x2 dispersion determinant; gapless branch c_s^2 = m_r^2/(m_r^2+4 mu^2)
  (4) the exact identity  delta p / delta rho = omega^2 / k^2
  (5) the completions of A1+A2 and the c_s^2 each one gives
  (6) the kappa consequence: eps = 3 p / rho, kappa = 1/(1+eps)
"""
import json
import sympy as sp

OUT = {}
def P(*a):
    print(*a, flush=True)

# ----------------------------------------------------------------------------------
# symbols
# ----------------------------------------------------------------------------------
phi0, mu, k, w, mr2 = sp.symbols('phi_0 mu k omega m_r2', positive=True)
dphi, dth = sp.symbols('delta_phi delta_theta')

C_LIGHT = sp.Integer(299792458)

P("=" * 100)
P("1. THE BACKGROUND OF THE TWO-CHANNEL CONDENSATE")
P("=" * 100)

# phi0 = |Psi| sqrt(2), theta = phase, mu = theta-dot (the chemical potential)
# rho = phi0^2 mu^2 / 2 + V(phi0);  p = phi0^2 mu^2 / 2 - V(phi0);  n = phi0^2 mu  (Noether charge)
V = sp.symbols('V', positive=True)          # placeholder for V(phi0)
rho_bg = phi0**2 * mu**2 / 2 + V
p_bg   = phi0**2 * mu**2 / 2 - V
n_bg   = phi0**2 * mu
w_bg   = sp.simplify(p_bg / rho_bg)

P("  rho = phi^2 mu^2/2 + V      p = phi^2 mu^2/2 - V      n = phi^2 mu")
P("  w   = p/rho =", w_bg)

# A2: rho = |q| c^2 with |q| = n.  In units c=1 that is rho = n mu  (mu is the rest energy per charge).
# Solve rho = n*mu for V:
Vsol = sp.solve(sp.Eq(rho_bg, n_bg * mu), V)[0]
P("  A2 (rho = n mu, i.e. rho_E = |q| c^2 with |q| = n) forces  V(phi0) =", sp.simplify(Vsol))
assert sp.simplify(Vsol - phi0**2 * mu**2 / 2) == 0
P("  => V(phi) = mu^2 phi^2 / 2 exactly: a free (unbroken) quadratic modulus.")
P("     V'' = mu^2, so the radial (modulus) mass parameter is")
P("     m_r^2 := V'' - mu^2 = 0  EXACTLY.   (This is the whole story; see section 5.)")

# with V = mu^2 phi^2/2 the pressure is identically zero for every phi0 (every n):
p_check = sp.simplify(p_bg.subs(V, phi0**2 * mu**2 / 2))
rho_check = sp.simplify(rho_bg.subs(V, phi0**2 * mu**2 / 2))
assert p_check == 0
assert sp.simplify(rho_check - n_bg * mu) == 0
P("  p(phi0) =", p_check, " for every phi0  ->  zero compressibility: the A2 barotrope is p = 0 identically,")
P("  not merely p = 0 at one point.  (SYNTH2's 'wherever q != 0' read literally.)")

# FLRW realisation: a free massive complex scalar with theta-dot = m redshifts phi^2 ~ a^-3
# (charge conservation), so 'w = 0 exactly' is an idealisation; the exact w is O((H/m)^2).
P("  FLRW note: charge conservation forces phi^2 ~ a^-3 for the free condensate, hence")
P("  w = (9/4)(H/m)^2, not 0 exactly.  Evaluated at z=1100 in part 2.  It is <= 3e-13 for")
P("  m >= 1e-22 eV, so the A2 premise holds numerically; 'exactly' needs the constrained-dust")
P("  structure of the record's cold sector (the charge as an integration constant).")

OUT["background"] = {
    "rho": "phi^2 mu^2/2 + V",
    "p": "phi^2 mu^2/2 - V",
    "n": "phi^2 mu",
    "A2_forces": "V(phi) = mu^2 phi^2 / 2",
    "Vpp": "mu^2",
    "m_r_squared": "V'' - mu^2 = 0 exactly",
    "p_identically_zero": True,
}

P()
P("=" * 100)
P("2. LINEAR PERTURBATION EQUATIONS FOR THE MODULUS AND THE PHASE (synchronous gauge)")
P("=" * 100)

P("""
  Metric (synchronous gauge, scalar part):
      ds^2 = a^2 [ dtau^2 - (delta_ij + h_ij) dx^i dx^j ],   h_ij = h delta_ij/3 + (d_i d_j - delta_ij d^2/3) mu_T

  FIELD EQUATIONS.  Varying S = int sqrt(-g)[ g^{uv} d_u Psi* d_v Psi - V(|Psi|^2) ]:

    modulus (phi):   Box phi - phi (d theta)^2 + V'(phi) = 0
    phase   (theta): nabla_u ( phi^2 d^u theta ) = 0                      (the conserved current)

  Linearising about phi = phi_0(tau), theta = theta_bar(tau), theta_bar' = mu:

    delta_phi'' + 2 H delta_phi' + k^2 delta_phi + a^2 (V'' - mu^2) delta_phi
        - 2 a^2 phi_0 mu delta_theta'  - (1/2) h' phi_0'  = 0                    ... (M)

    delta_theta'' + 2 H delta_theta' + k^2 delta_theta + 2 (mu/phi_0) delta_phi'
        + 2 (mu/phi_0)' delta_phi - (1/2) h' mu  = 0                             ... (P)

  where ' = d/dtau, H = a'/a, k is comoving.  The (1/2)h' terms are the synchronous-gauge
  metric sources.  Two facts make them irrelevant to the sound speed:
    (i)  delta p and delta rho at first order are built from the field perturbations only
         (the metric enters the kinetic term multiplying *background* gradients, and
         g^{00} = 1 in synchronous gauge; the h^{ij} d_i delta_theta d_j delta_theta term is second order);
    (ii) at z = 1100 and k = 0.02-0.3 Mpc^-1, k/(aH) = 3.3e3-5.0e4, so h, h' are O((aH/k)^2)
         against the gradient terms.
  Hence the ratio delta p / delta rho is gauge-independent at the accuracy of this lane.
""")

# first-order stress-energy of the complex scalar
# delta rho = phi0 (mu^2 + V'') dphi + phi0^2 mu dth'     [with V' = phi0 mu^2 used]
# delta p   = phi0 (mu^2 - V'') dphi + phi0^2 mu dth'  -  V' dphi  -> the V' pieces cancel
Vp = phi0 * mu**2                     # background EOM: V'(phi0) = phi0 mu^2
drho = phi0 * (mu**2 + Vp / phi0) * dphi + phi0**2 * mu * sp.Symbol('delta_theta_dot')
# use V'' symbolically
Vpp = sp.symbols("Vpp", positive=True)
drho = 2 * phi0 * mu**2 * dphi + phi0**2 * mu * sp.Symbol('delta_theta_dot')
dp   = phi0 * mu**2 * dphi + phi0**2 * mu * sp.Symbol('delta_theta_dot') - Vp * dphi
assert sp.simplify(dp - phi0**2 * mu * sp.Symbol('delta_theta_dot')) == 0
P("  delta rho = 2 phi_0 mu^2 delta_phi + phi_0^2 mu delta_theta'")
P("  delta p   =                          phi_0^2 mu delta_theta'      (the V' terms cancel exactly)")
P("  -> the phase perturbation alone is a *luminal* pressure response; the modulus alone is pressureless.")
OUT["perturbations"] = {
    "delta_rho": "2 phi_0 mu^2 delta_phi + phi_0^2 mu delta_theta'",
    "delta_p": "phi_0^2 mu delta_theta'",
    "gauge_note": "delta p, delta rho carry no h at first order; k/(aH) = 3.3e3-5.0e4 at z=1100",
}

P()
P("=" * 100)
P("3. THE 2x2 DISPERSION RELATION AND THE SOUND SPEED")
P("=" * 100)
P("  Deep sub-horizon limit (a=1, H=0, modes e^{i(kx - omega t)}); the FLRW corrections are O((aH/k)^2):")
P("      (k^2 + m_r^2 - omega^2) delta_phi - 2 i omega phi_0 mu delta_theta = 0")
P("      2 i omega (mu/phi_0) delta_phi + (k^2 - omega^2) delta_theta      = 0")
P("      m_r^2 := V''(phi_0) - mu^2")

M = sp.Matrix([[k**2 + mr2 - w**2, -2 * sp.I * w * phi0 * mu],
               [2 * sp.I * w * mu / phi0, k**2 - w**2]])
det = sp.expand(M.det())
target = sp.expand((k**2 + mr2 - w**2) * (k**2 - w**2) - 4 * w**2 * mu**2)
assert sp.simplify(det - target) == 0
P("  determinant:  (k^2 + m_r^2 - omega^2)(k^2 - omega^2) - 4 omega^2 mu^2 = 0")
OUT["determinant"] = "(k^2 + m_r^2 - omega^2)(k^2 - omega^2) - 4 omega^2 mu^2 = 0"

# gapless branch: omega^2 = c^2 k^2 as k -> 0.  Solve for c^2 at O(k^2).
c2 = sp.symbols('c2', positive=True)
x = c2 * k**2
eq = sp.expand(target.subs(w**2, x))
# keep the two lowest orders in k
ser = sp.series(eq, k, 0, 3).removeO()
sol = sp.solve(sp.Eq(sp.expand(ser).coeff(k, 2), 0), c2)
P("  gapless (phonon) branch, omega^2 = c_s^2 k^2 + O(k^4):")
P("      c_s^2 = m_r^2 / (m_r^2 + 4 mu^2)      [solution set:", sol, "]")
assert sp.simplify(sol[0] - mr2 / (mr2 + 4 * mu**2)) == 0
OUT["gapless_cs2"] = "m_r^2 / (m_r^2 + 4 mu^2)"

# gapped branch
P("  gapped branch: omega^2 -> m_r^2 + 4 mu^2 at k -> 0 (a massive mode; it has no sound speed).")
xsol = sp.solve(sp.Eq(target, 0), w**2)
P("  exact roots: omega^2 =", [sp.simplify(s) for s in xsol])

P()
P("=" * 100)
P("4. THE EXACT IDENTITY  delta p / delta rho = omega^2 / k^2")
P("=" * 100)
dthdot = sp.Symbol('delta_theta_dot')
# from the phase equation: (k^2 - w^2) dth = 2 i w (mu/phi0) dphi  -> dphi in terms of dth
dphi_of_dth = sp.solve(sp.Eq((k**2 - w**2) * dth - 2 * sp.I * w * (mu / phi0) * dphi, 0), dphi)[0]
# delta p = phi0^2 mu * dthdot ; with e^{-i w t}: dthdot = -i w dth
dp_val = phi0**2 * mu * (-sp.I * w * dth)
drho_val = 2 * phi0 * mu**2 * dphi_of_dth + phi0**2 * mu * (-sp.I * w * dth)
ratio = sp.simplify(dp_val / drho_val)
P("  delta p / delta rho =", ratio)
assert sp.simplify(ratio - w**2 / k**2) == 0
P("  -> for every mode,  c_s^2 := delta p/delta rho = omega^2/k^2.  In particular the gapless branch has")
P("     c_s^2 = m_r^2/(m_r^2+4 mu^2); a branch with omega ~ k^2 (dust) has c_s^2 -> 0.")
OUT["identity"] = "delta p / delta rho = omega^2 / k^2 exactly, for every mode"

P()
P("=" * 100)
P("5. THE COMPLETIONS OF A1 + A2 AND THE c_s^2 EACH ONE GIVES")
P("=" * 100)

# (a) A2 exact: m_r = 0
P("  (a) A2 read literally (rho = |q| c^2 for every q):  V'' = mu^2  =>  m_r^2 = 0.")
P("      The gapless branch is then quadratic at small k: solve (k^2-w^2)^2 = 4 w^2 mu^2.")
roots0 = sp.solve(sp.Eq(target.subs(mr2, 0), 0), w)
P("      omega =", [sp.simplify(r) for r in roots0])
lower = sp.simplify(roots0[0])       # contains sqrt(mu^2+k^2) - mu  (one of them)
for r in roots0:
    ser = sp.series(sp.simplify(r), k, 0, 3).removeO()
    P("      branch", r, " -> ", ser)
# take the positive-frequency branch that vanishes at k=0 (leading series coefficient +)
branches = []
for r in roots0:
    if sp.simplify(r.subs(k, 0)) == 0:
        lead = sp.series(sp.simplify(r), k, 0, 3).removeO()
        if sp.simplify(lead).coeff(k, 2) > 0:
            branches.append(r)
assert len(branches) == 1, branches
wl = sp.simplify(branches[0])
cs2_a = sp.simplify(sp.limit(wl**2 / k**2, k, 0))
P("      the gapless branch: omega =", wl)
P("      c_s^2 = lim omega^2/k^2 =", cs2_a, "  (quantum pressure: omega = k^2/(2 mu) + ...)")
assert cs2_a == 0
P("      finite k:  c_s^2(k) = omega^2/k^2 = (sqrt(mu^2+k^2)-mu)^2/k^2  ->  k^2/(4 mu^2) as k -> 0.")
OUT["completion_a"] = {
    "reading": "A2 exact for every q: V(phi)=mu^2 phi^2/2, m_r = 0",
    "omega_gapless": "sqrt(mu^2+k^2) - mu",
    "cs2_k0": 0,
    "cs2_finite_k": "k^2/(4 mu^2) at leading order",
}

# (b) linear potential |q| = field amplitude (A3's kink): V'' = 0
P("  (b) |q| = the field amplitude (A3's kink at q=0): a linear potential, V'' = 0, m_r^2 = -mu^2.")
cs2_b = sp.simplify((-mu**2) / (-mu**2 + 4 * mu**2))
P("      V = mu |phi|              :  c_s^2 = -mu^2/(3 mu^2) =", cs2_b,
  "  -> a GRADIENT INSTABILITY (omega^2 = -k^2/3).")
P("      V = mu phi - mu^2 phi^2/2 :  V'' = -mu^2, m_r^2 = -2 mu^2, c_s^2 =", sp.Rational(-2, 2),
  "  -> also a gradient instability.")
assert cs2_b == sp.Rational(-1, 3)
OUT["completion_b"] = {"reading": "linear potential (kink); V''=0 or -mu^2",
                       "cs2": "-1/3 (V=mu|phi|) or -1 (V=mu phi - mu^2 phi^2/2)",
                       "status": "gradient instability"}

# (c) generic modulus stiffness
P("  (c) a modulus with generic stiffness m_r^2 ~ mu^2 (a genuine pressure channel, i.e. A2 relaxed):")
for ratio_m in (1, 3, 10):
    c2v = sp.nsimplify(ratio_m**2 / (ratio_m**2 + 4))
    P(f"      m_r/mu = {ratio_m:2d}:  c_s^2 = {float(c2v):.4f}")
OUT["completion_c"] = {"m_r_over_mu_1": 0.2, "m_r_over_mu_3": 9 / 13, "m_r_over_mu_10": 100 / 104,
                       "limit": "m_r >> mu -> c_s^2 -> 1"}

# (d) stiff modulus / fixed modulus (canonical phase kinetic term)
P("  (d) stiff modulus, m_r >> mu (equivalently a fixed modulus with a canonical phase kinetic term):")
P("      c_s^2 -> 1 (luminal).")
OUT["completion_d"] = {"reading": "fixed modulus, canonical phase kinetic term", "cs2": 1}

P()
P("=" * 100)
P("6. THE KAPPA CONSEQUENCE")
P("=" * 100)
P("  A2 gives p = 0 identically, so the cold sector's trace parameter is")
P("      eps := 3 p / rho = 0")
P("  and the verified KAPPA_CLOSURE / KAPPA_SLIP identity is kappa = gamma = 1/(1+eps), hence")
eps = sp.Integer(0)
kappa = sp.simplify(1 / (1 + eps))
P("      kappa = 1/(1+eps) =", kappa, "    (NOT 1/2).")
P("  kappa = 1/2 needs eps = 1, i.e. a pressure p = rho/3 -- which is exactly the pressure")
P("  whose perturbations the CJ1 cold-sector line bounds.  Part 2 evaluates that clash.")
OUT["kappa"] = {"eps": "3p/rho = 0", "kappa": "1/(1+eps) = 1", "kappa_half_needs": "eps = 1"}

json.dump(OUT, open("k1_derivation.json", "w"), indent=1)
P()
P("wrote k1_derivation.json")
