#!/usr/bin/env python3
"""
KAPPA_SLIP / script 1 -- the exact linearized structure of the two-channel map,
and what "engaged rank" means for a cold component that carries stress.

Lane: KAPPA_SLIP (the capstone's dust loophole).  Adopts nothing, changes no gate word.
Reads no data.  Pure sympy + arithmetic.  Every number is printed by this script.

THE CAPSTONE'S OBSTRUCTION (CAPSTONE_kappa_nogo.md, K_AUDIT_two_channel_dust_obstruction.py):
  channel A: G^0_0 = -2 lap(Psi)     sourced by rho
  channel B: G^i_i =  2 lap(Phi-Psi) sourced by "pressure / anisotropic stress"
  for dust the anisotropic stress is zero and gamma=1 sets Phi=Psi
  -> channel B un-sourced -> engaged rank 1 -> kappa = 1, not 1/2.

THIS SCRIPT DERIVES THE EXACT VERSION OF THAT STATEMENT and then asks what a
cold component with its own stress can do.

PART A  The identity  G^i_j = (delta^i_j lap - d^i d_j)(Phi-Psi)  -- the whole
        spatial sector depends on the slip alone.  Consequences:
          (i)  the slip is sourced by T^i_j, not by rho;
          (ii) at first order in a static consistent source, the trace and the
               traceless parts are tied: pi_s = -(3/2) Pbar  (Bianchi).
        So "give the cold component an anisotropic stress" is not a free knob:
        a traceless stress with zero trace cannot be a static source at all.

PART B  The source->response map and its rank.  Source (rho, Pbar); response
        (Psi, Sigma=Phi-Psi).  Rank 2 iff Pbar != 0 at first order; the second
        singular value equals eps = 3 Pbar / rho_tot.

PART C  The channel count and kappa.  The OR algebra with unequal weights gives
        a deep-MOND coefficient n = sum_i eps_i = 1 + eps, hence
          kappa = 1/(1+eps)  and  gamma = Psi/Phi = 1/(1+eps)  =>  kappa = gamma.
        Equal channels (the equal engagement kappa=1/2 needs) => kappa=gamma=1/2.
        The lensing observable F = M_lens/M_dyn = (1+gamma)/2 = 2F-1 = kappa.

PART D  The post-Newtonian bound.  Every framework sector's spatial stress is
        quadratic in the first-order fields -> T^i_j^(1)=0 -> eps=0 exactly at
        the order of the count.  A first-order stress needs a non-minimal
        coupling/background vector; then eps <= c * Phi ~ v^2/c^2.

Run: python3 deepseek_push/AGENTS_2026_12_09/KAPPA_SLIP/kappa_slip_structure.py
"""
import json
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import sympy as sp

OUT = {}
print("=" * 92)
print("KAPPA_SLIP 1 -- the exact linearized two-channel structure")
print("=" * 92)

# ---------------------------------------------------------------- PART A
print("\nPART A -- the identity G^i_j = (delta^i_j lap - d^i d_j)(Phi-Psi), verified")
x, y, z = sp.symbols('x y z', real=True)
coords = [sp.Symbol('t', real=True), x, y, z]
r = sp.sqrt(x**2 + y**2 + z**2)
PHI = sp.Function('Phi')(r)
PSI = sp.Function('Psi')(r)
eta = sp.diag(-1, 1, 1, 1)
h = sp.diag(-2*PHI, -2*PSI, -2*PSI, -2*PSI)
lap = lambda f: sp.diff(f, x, 2) + sp.diff(f, y, 2) + sp.diff(f, z, 2)

def d(f, i):
    return 0 if i == 0 else sp.diff(f, coords[i])

def hmix(rho, nu):
    return eta[rho, rho]*h[rho, nu]

htr = sum(eta[a, a]*h[a, a] for a in range(4))

def Ric(mu, nu):
    t1 = sum(d(d(hmix(rho, nu), rho), mu) for rho in range(4))
    t2 = sum(d(d(hmix(rho, mu), rho), nu) for rho in range(4))
    t3 = lap(h[mu, nu])
    t4 = d(d(htr, mu), nu)
    return sp.simplify(sp.Rational(1, 2)*(t1 + t2 - t3 - t4))

Rdiag = [sp.simplify(Ric(a, a)) for a in range(4)]
Rsc = sp.simplify(sum(eta[a, a]*Rdiag[a] for a in range(4)))
Gmix = [sp.simplify(eta[a, a]*(Rdiag[a] - sp.Rational(1, 2)*eta[a, a]*Rsc)) for a in range(4)]
SIG = PHI - PSI

res00 = sp.simplify(Gmix[0] + 2*lap(PSI))
res11 = sp.simplify(Gmix[1] - (lap(SIG) - sp.diff(SIG, x, 2)))
res22 = sp.simplify(Gmix[2] - (lap(SIG) - sp.diff(SIG, y, 2)))
res33 = sp.simplify(Gmix[3] - (lap(SIG) - sp.diff(SIG, z, 2)))
res12 = sp.simplify(eta[1, 1]*Ric(1, 2) + sp.diff(SIG, x, y))
trac = sp.simplify(sum(Gmix[1:]) - 2*lap(SIG))
trless = sp.simplify(Gmix[1] - sp.Rational(1, 3)*sum(Gmix[1:])
                     - (sp.Rational(1, 3)*lap(SIG) - sp.diff(SIG, x, 2)))
print(f"  G^0_0 + 2 lap(Psi)                       = {res00}")
print(f"  G^1_1 - (lap - d_x^2)Sigma               = {res11}")
print(f"  G^2_2 - (lap - d_y^2)Sigma               = {res22}")
print(f"  G^3_3 - (lap - d_z^2)Sigma               = {res33}")
print(f"  G^1_2 + d_x d_y Sigma                    = {res12}")
print(f"  G^i_i - 2 lap(Sigma)                     = {trac}")
print(f"  [G^1_1 - (1/3)trace] - [(1/3)lap - d_x^2]Sigma = {trless}")
okA = all(v == 0 for v in (res00, res11, res22, res33, res12, trac, trless))
print(f"  ALL ZERO: {okA}")
assert okA

print("""
  READING.
  (1) G^0_0 = -2 lap(Psi) loads ONLY Psi; the whole spatial sector G^i_j loads
      ONLY Sigma = Phi-Psi.  The two potentials are fixed by two disjoint pieces
      of the stress tensor.  "Channel A" is rho -> Psi; "channel B" is T^i_j -> Sigma.
  (2) In a static, spherically symmetric, consistent source the trace and the
      traceless parts of T^i_j are NOT independent: the Bianchi identity (the
      conservation of T) ties them.  In Fourier space the two Einstein equations
          trace     : k^2 Sigma = -12 pi G Pbar          (3 Pbar = T^i_i)
          traceless : k^2 Sigma =  8 pi G pi_s
      give  pi_s = -(3/2) Pbar.  A pure anisotropic stress with Pbar = 0 forces
      Sigma = 0 and then pi_s = 0: it cannot be a static source at all.
  (3) Therefore the correct statement of the capstone's channel-B source is the
      spatial TRACE Pbar, not the anisotropic stress.  A cold component with
      w = 0 (dust, or a solid with zero bulk stress) has Pbar = 0 and cannot
      engage channel B no matter what anisotropic stress it carries.""")

# ---------------------------------------------------------------- PART B
print("\nPART B -- the source->response map and its rank")
# Source space (admissible, after the consistency relation): s = (rho, Pbar).
# Response: r = (Psi, Sigma).
#   lap(Psi)   = 4 pi G rho
#   lap(Sigma) = 12 pi G Pbar = 4 pi G (3 Pbar)
# With a proportional cold sector 3 Pbar = eps * rho_tot:
#   M = 4 pi G lap^{-1} * diag(1, eps)
rho, Pbar, eps = sp.symbols('rho Pbar epsilon', positive=True)
M = sp.Matrix([[1, 0], [0, eps]])          # in units of 4 pi G lap^{-1}
print(f"  M (units 4 pi G lap^-1) = {M.tolist()}")
print(f"  det(M) = {sp.simplify(M.det())},  rank(M) with eps != 0 = {M.rank()}")
M0 = M.subs(eps, 0)
print(f"  rank(M) with eps = 0     = {M0.rank()}")
print("  singular values (in the same units): 1 and eps")
print("""
  READING.  The map has rank 2 whenever the cold sector carries a first-order
  spatial trace (eps != 0), and rank 1 when it does not.  The second singular
  value IS eps.  So 'the engaged rank' is 2 in principle for a stressed cold
  component -- but the same eps fixes the SIZE of the slip (PART C), which is
  what the lensing RAR measures.""")

# ---------------------------------------------------------------- PART C
print("\nPART C -- channel count, kappa, and kappa = gamma")
# OR algebra with unequal per-channel weights: mu = 1-(1-p1)(1-p2), p_i = eps_i Y
Y, p1, p2 = sp.symbols('Y p_1 p_2', positive=True)
mu = 1 - (1 - p1)*(1 - p2)
slope = sp.simplify(sp.diff(mu.subs({p1: 1*Y, p2: eps*Y}), Y).subs(Y, 0))
print(f"  mu = 1-(1-p1)(1-p2) with p1 = Y, p2 = eps*Y  ->  mu'(0) = {slope}")
n_ch = slope
kappa = sp.simplify(1/n_ch)
print(f"  kappa = 1/mu'(0) = {kappa}")
# the slip
Sigma_over_Psi = sp.simplify(eps)           # Sigma = eps Psi
gamma = sp.simplify(1/(1 + Sigma_over_Psi))  # Psi/Phi = Psi/((1+eps)Psi)
print(f"  Sigma = eps*Psi  ->  Phi = (1+eps)Psi  ->  gamma = Psi/Phi = {gamma}")
print(f"  kappa - gamma = {sp.simplify(kappa - gamma)}")
# the lensing observable
F = sp.simplify((1 + gamma)/2)
kap_from_F = sp.simplify(2*F - 1)
print(f"  F = M_lens/M_dyn = (1+gamma)/2 = {F}")
print(f"  kappa in terms of F: 2F-1 = {kap_from_F}")
# a0 ratio (deep-MOND zero-point shift of the lensing RAR)
a0ratio = sp.simplify(F**2)
print(f"  a0_lens/a0_dyn = ((1+gamma)/2)^2 = F^2 = {a0ratio}")
print("\n  table (exact):")
print("   eps    F=M_lens/M_dyn   a0_lens/a0_dyn   gamma   kappa=1/(1+eps)   dchi2_required")
import math
tab = []
for e in (0.0, 0.05, 0.10, 0.20, 0.279, 0.5, 1.0):
    f = (2 + e)/(2*(1 + e))
    g = 1/(1 + e)
    k = 1/(1 + e)
    a2 = f*f
    tab.append(dict(eps=e, F=f, a0_ratio=a2, gamma=g, kappa=k))
    print(f"   {e:5.3f}   {f:12.5f}   {a2:14.5f}   {g:7.4f}   {k:14.4f}")
sigma = 1
print("""
  READING.
  - The equal-channel case eps = 1 (the only case that gives the two channels
    equal weight, i.e. PD01's OR algebra with n=2 equal channels) gives
        kappa = 1/2, gamma = 1/2, F = 3/4, a0_lens/a0_dyn = 9/16 = 0.5625.
  - kappa = gamma is EXACT here, not a coincidence: the channel-B weight and the
    slip are the same number because both are 3 Pbar / rho_tot.  Deriving
    kappa = 1/2 from a sourced channel B therefore PREDICTS gamma = 1/2.
  - The observed lensing amplitude is F = 1 to ~a few % in the KiDS covariance;
    F = 3/4 is the killer (script 3).""")
OUT["partC_table"] = tab
OUT["kappa_equals_gamma"] = bool(sp.simplify(kappa - gamma) == 0)
OUT["equal_channel"] = dict(eps=1.0, kappa=0.5, gamma=0.5, F=0.75, a0_ratio=0.5625)
assert OUT["kappa_equals_gamma"]

# ---------------------------------------------------------------- PART D
print("\nPART D -- the post-Newtonian / order bound on eps")
print("""  Every sector of form B's adopted action (v3s) contributes a spatial stress
  that is QUADRATIC in the first-order fields:
    baryons (matter)      : dust, T^i_j = 0 at first order
    khronon J(Y), Y = A.A : T^i_j ~ (1/8piG)(J delta^i_j - 2 J_Y A^i A_j) = O(A^2)
    khronon dust K(Q)     : the pressureless khronon dust (T^i_j = 0 at Q=1)
    polarization P         : L = -(gamma_L/2)(D.P)^2, T^i_i = (3/2)gamma_L Theta^2 + ... = O(Theta^2)
  So at the linear order where the channel count is defined there is NO
  first-order spatial trace -- with one exception: the polarization's cross term
  with its own cosmological charge, Theta = Theta_0 + dTheta, contributes
  3Pbar = 3 gamma_L Theta_0 dTheta = 3 c_s^2 dTheta, i.e.
      eps_P = 3Pbar/rho_tot = 3 (c_s^2/c^2)(dTheta/rho_tot) ~ 3e-11.
  That is the ONLY first-order engagement, and it is 1e-11.  Hence the engaged
  rank is 2 only in the formal sense, with second singular value 1.2e-11; in the
  static-galaxy idealisation that drops the cosmological charge it is exactly 1.
  A first-order spatial trace of order rho_tot needs a term LINEAR in a
  first-order field: a non-minimal scalar coupling (Brans-Dicke/f(R) type), a
  background vector, or a background gradient -- the capstone's routes.""")

G = 6.67430e-11; c = 2.99792458e8; Msun = 1.98892e30; kpc = 3.0857e19
a0 = 9.3603e-11; a0_alt = 1.1312e-10
M = 1e11*Msun
# MOND point-mass: g = sqrt(a0 G M)/r, so Phi_depth = g r / c^2 = sqrt(a0 GM)/c^2
Phi_depth = math.sqrt(a0*G*M)/c**2
Phi_depth_alt = math.sqrt(a0_alt*G*M)/c**2
print(f"\n  reference galaxy M = 1e11 Msun:")
print(f"    v_flat^2/c^2 = g r/c^2 = sqrt(a0 G M)/c^2 (canonical) = {Phi_depth:.4e}")
print(f"    v_flat^2/c^2 = g r/c^2 = sqrt(a0 G M)/c^2 (alt)       = {Phi_depth_alt:.4e}")
print(f"    v_flat = c sqrt(v^2/c^2) = {c*math.sqrt(Phi_depth)/1e3:.1f} km/s")
# J_x kernel: T^i_i = (1/8piG)(3J - 2 J_Y Y); small-u J ~ -A^2 -> |T^i_i| = O(g^2/(8 pi G)).
# Dividing by rho_tot = g/(4 pi G r) gives |3Pbar/rho_tot| = O(g r/c^2) = O(v_flat^2/c^2).
# The O(1) coefficient and sign depend on the constraint reaction (the J-term's own
# stress is not the whole khronon sector), so only the scaling is quoted.
eps_J_lo = 0.5*Phi_depth
eps_J_hi = 2.5*Phi_depth
print(f"    J_x kernel small-u: |3Pbar/rho_tot| = O(g r/c^2) = O(v_flat^2/c^2);")
print(f"    O(1) coefficient unpinned by this lane -> |eps_J| ~ {eps_J_lo:.1e} to {eps_J_hi:.1e}")
# P-term magnitude from X25's c_s
cs = 0.6e3   # m/s, X25_floor_from_action: c_s at 24 pc 0.6-0.95 km/s
print(f"    P-term: c_s = 0.6 km/s -> 3Pbar/rho ~ c_s^2/c^2 = {cs**2/c**2:.3e}")
OUT["Phi_depth_canonical"] = Phi_depth
OUT["Phi_depth_alt"] = Phi_depth_alt
OUT["eps_J_lo_canonical"] = eps_J_lo
OUT["eps_J_hi_canonical"] = eps_J_hi
OUT["eps_J_lo_alt"] = 0.5*Phi_depth_alt
OUT["eps_J_hi_alt"] = 2.5*Phi_depth_alt
OUT["eps_P"] = cs**2/c**2
OUT["eps_P_cross"] = 3*cs**2/c**2
print(f"    (P cross term with the cosmological charge: eps_P = 3 c_s^2/c^2 = {3*cs**2/c**2:.3e})")
print(f"""
  READING.  The framework's own eps is <= ~1e-6 (khronon, second order) and
  ~1e-11 (polarization).  kappa = 1/(1+eps) = 1 - O(1e-6).  To reach eps = 1
  (kappa = 1/2) the cold sector needs a first-order spatial trace comparable to
  the total density -- a relativistic stress, i.e. not cold dust.""")

with open(os.path.join(HERE, "kappa_slip_structure.json"), "w") as f:
    json.dump(OUT, f, indent=1, default=str)
print("\nKAPPA_SLIP 1 COMPLETE. all identities verified.")
