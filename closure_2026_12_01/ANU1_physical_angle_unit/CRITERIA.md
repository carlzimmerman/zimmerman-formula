# ANU1 frozen criteria: is the unit of solid angle physical?

Frozen 2026-12-01, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md, marked "before any graded number" or POST HOC. Under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`. kappa = 1/2 and 5.41 FITTED. Cold dark
energy is a gravitating field component, never a particle. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 0. Why

STR1 (K857) found that 1 sr is selected only by the steradian unit itself, which failed its unit-independence test U2:
per square degree the count is 3.0e-4, per spat (one whole sky) it is 4 pi. U2 assumed that no unit of angle is
physically privileged. The owner (2026-12-01): "look for a reason the unit of solid angle is physical then". ANU1 tests
that assumption directly: does any physical law select the radian / steradian over the turn / spat (or any other unit),
and if so, does it make the vacuum source count per steradian (lambda = 1)?

Record checked first: STR1 (K857), PEV1 Q0 (K854: relabelling G shifts every pi-degree), K810 (per-steradian mass gap:
the 4 pi stays on the source), K843 (KC2 premise screen, per-steradian coupling). The angle-as-base-quantity proposals
in metrology (angle given its own dimension, hbar then carries J s / rad) are background; no number is taken from them.

## 1. Setup

Let the unit of plane angle be u radians (radian u = 1, turn u = 2 pi, degree u = pi / 180); the solid-angle unit is
u^2 sr (steradian 1, spat = 4 pi sr at u = 2 sqrt(pi), square degree). A law relating angles (or an angle to lengths)
has a coefficient c(u) = c0 u^p in unit u, where p is the net angle power. The law SELECTS the unit u* at which
c(u*) = 1, i.e. u* = c0^(-1/p). A law with p = 0 selects nothing. A law whose u* depends on a free label (a spin, a
charge) selects no universal unit.

Laws (rows), each tagged LOCAL (a pointwise / infinitesimal / analytic statement) or GLOBAL (a whole turn, whole sphere,
topological count):
- L1 arc length s = r theta (LOCAL).
- L2 small angle / analyticity: sin theta = theta + O(theta^3); Euler e^{i theta} (LOCAL).
- L3 cap area dA = r^2 dOmega (LOCAL).
- L4 rotation generators: R = exp(-i theta J / hbar), [J_i, J_j] = i hbar eps_ijk J_k with hbar per unit angle (LOCAL).
- L5 Berry phase of spin s: gamma = s Omega (LOCAL in Omega's loop, coefficient depends on s).
- L6 periodicity: a full turn returns every state, e^{i 2 pi m} = 1 (GLOBAL).
- L7 Gauss-Bonnet: integral of K dA = 2 pi chi, an angle of chi turns (GLOBAL).
- L8 monopole / Chern count: total solid angle of the sphere = n units for integer n (GLOBAL; the sphere is 4 pi sr).
- L9 Gauss flux of a point mass: Phi = Omega_sky G M with Omega_sky = 4 pi sr (GLOBAL).
- L10 Poisson trace: div g = -Omega_sky G rho (local equation; its coefficient is the whole sphere of directions, GLOBAL).
- L11 Newton two-body force F = G M m / r^2 (no angle; p = 0).
- L12 per-direction tidal eigenvalue of an isotropic medium: (Omega_sky / 3) G rho (one direction of the trace).

Gravity rows L9-L12 give the vacuum rate s^2 = lambda G rho with lambda read in steradians. Premise A needs lambda = 1.

## 2. Tests (declared now)

- S1 selection: the row selects a unique universal unit u* (p != 0, no free label).
- S2 source: the row is a law in which an isotropic homogeneous rho enters the rate, and with solid angle in the unit the
  row's own law selects (or in sr, for L11, which selects none), lambda = 1 with Newton's G.
- Q2 (report): with angle as a base dimension Theta (sr = Theta^2), if Newton's G is read as per steradian (G = G_f /
  (4 pi sr), G_f angle-free), then a0 = kappa c sqrt(G rho) requires kappa to carry Theta: kappa = 1/2 would be half a
  radian, i.e. 1 / (4 pi) turn or 28.6 degrees. If G is read as angle-free, kappa is a pure number. Reported, not graded.

## 3. Words (frozen)

- **PHYSICAL STERADIAN FOUND**: one row passes S1 with u* = 1 (radian / steradian) and is a source law (S2) with
  lambda = 1.
- **RADIAN LOCAL, SOURCE GLOBAL**: some row passes S1 with u* = 1, but every source law that passes S1 selects another
  unit (or lambda != 1 in sr), and lambda = 1 appears only in a row that selects no unit.
- **NO PRIVILEGED UNIT**: no row passes S1.
Reported with each word: every row's u*, its LOCAL / GLOBAL tag, and lambda in sr for L9-L12; the kappa = f sqrt(lambda)
values for f in {1/2, 1, 2 pi, 1 / (2 pi)} on each footing's 2 sigma window (canonical 0.417 +- 0.095, alt 0.345 +-
0.078, CFG493; never pooled). The word is the first that applies in the order FOUND > RADIAN LOCAL > NO PRIVILEGED.

## 4. Known answers (all must pass, else NOT EVALUABLE)

- KA1 L1 selects u* = 1: arc of angle 1 rad on radius 1 has length 1 (numerical).
- KA2 Gauss-Bonnet on the unit sphere: integral of K dA = 4 pi (numerical quadrature), so chi = 2 in turns.
- KA3 spin-1/2 Berry phase for an equatorial loop (Omega = 2 pi) is pi.
- KA4 Gauss flux of 1/r^2 through a sphere (numerical quadrature) is 4 pi.
- KA5 1 spat = 4 pi sr, so the spat's u* = 2 sqrt(pi) = 3.545.

## 5. Twins (MUTATE=1; exit 1 when all bite, chain6 convention)

- TW1 a sky of 1 sr (Omega_sky = 1): L9 / L10 select the steradian with lambda = 1, and the word must become PHYSICAL
  STERADIAN FOUND.
- TW2 drop the LOCAL rows L1-L5: the word must change (no row then selects the radian).
- TW3 spin fixed to s = 1: L5 must select u* = 1 (shows the free-label test bites).

## 6. Lean

ANU1.lean (Mathlib, `lake env lean` in fable_independent_2026/lean_2026): 4 pi != 1 (the sky is not one steradian);
2 pi != 1 (the turn is not the radian); (1/2) (2 pi) = pi (spin-1/2 equatorial Berry phase); (2 sqrt pi)^2 = 4 pi (the
spat's u*). ANU1_MUTATE.lean flips two and must fail.

## 7. Register

Row K858 (family PS), appended in a separate commit after the result; kappa_campaign_lee.py rerun.
