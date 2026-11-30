No part of this lane adds a constant to the record's action. The constructs it tests carry Neon's own new constants
(Z_a and a key mu_eff(p) in A; alpha_B and q_B in B; zeta_P, and beta for an escape check, in C).

# NEON07 RESULT: three class-wide closure claims from Gemini's Neon (2026-11-30 UTC)

Written by Claude (Opus), a subagent of the lead session, on a reply from Gemini's model "Neon" to NEON06. This is not
Neon's own work. Neon's algebra was not taken as given: every relation was re-derived in sympy, every number recomputed
in SI, and the algebraic cores certified in Lean 4.
- Criteria: `CRITERIA.md`, sha256 9a08c8d15b18a25ef4c14e5f0d61b34e5ca1cd7a666786585463e418833dacbf, frozen
  2026-11-30T01:24:05Z, committed alone (679780d269) before any script or number. Not blind: the criteria list what had
  been seen and reasoned before freezing.
- Amendments (`AMENDMENTS.md`): A0 fixes implementation choices before any number. A1 is POST HOC as to timing: seven
  code faults found in development runs. No frozen word was set from a faulty run.

Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing. Nothing here says the data favour the
framework or LCDM.

## 1. Words

| | canonical | alt |
|---|---|---|
| **Lane** | **THREE CLOSURES HOLD, WITH CORRECTIONS OR HYPOTHESES** (A and B corrected steps) | **THREE CLOSURES HOLD, WITH CORRECTIONS OR HYPOTHESES** (same) |
| A, auxiliary repulsion | **HOLDS WITH A CORRECTED STEP**: Neon's determinant omits the Newtonian constraint. The record's health line is D(1 - Z_a) > 1, not D > 0, and Z_a does not drop out. Neon's cap survives as a valid but looser bound. | **HOLDS WITH A CORRECTED STEP** (same) |
| B, spin-1 mediator | **HOLDS WITH A CORRECTED STEP**: the cosmological constraint is not q_B^2 < K. On FRW a gauged clock must have zero charge, so with rule 3 q_B = 0 exactly and the mediator does not act on dust at all. | **HOLDS WITH A CORRECTED STEP** (same) |
| C, gap-speed wall | **HOLDS AS STATED**, under the hypothesis Neon itself states: one mu_K at the BBN line. As a wall it is the record's known mu_K gap again: the KiDS ceiling is 3-21 % of the wall's bound. | **HOLDS AS STATED** (KiDS is 3-16 % of the wall) |
| Known answers KA-A1..A3, KA-B1, B2, KA-C1, C2 | all PASS | all PASS |
| Twins | MT1 (psi'^2 sign): no cap, the identity fails (bites). MT2a (alpha_B sign): phantom coefficient K + \|q_B alpha_B\| (bites). MT2b (alpha_B^2 = 2K): outward dust force from x = 3.40 r_M (bites). MT3 (zeta_P < 0): tachyonic gap -K/\|zeta\| and c_L^2 < 0 (bites). Lean mutant: 3 errors, exit 1. | same |
| Lean `NEON07.lean` (14 theorems) | exit 0 | |

The parts are footing-blind in their algebra. Only the numbers differ by footing.

Priors (frozen) against the outcome:
- A: corrected step or added hypothesis 75 % -> corrected step. A7, the key CLOSED ON DUST-FILLED BACKGROUNDS, 50 % -> closed.
- B: corrected step or added hypothesis 70 % -> corrected step.
- C: added hypothesis 65 %, as stated 20 % -> as stated. The hypothesis I expected to have to add is in Neon's own
  statement.
- Lane: corrections or hypotheses 70 % -> that word.

**Said plainly.**
- **All three conclusions survive, but two of Neon's derivations are wrong in a step that matters.**
- **A.** Neon's kinetic determinant is the Hessian before the Newtonian potential is eliminated. That is NEON06's D4, not
  the record's health test (NEON06's D5).
  - With Phi eliminated, the ultraviolet line at Z_a = 0 is (mu_eff dPhi_bar/ds / a0)^2 < F'(s) = s(2-s)/(1-s)^2.
    Neon's line is 1/(1-s)^2.
  - Z_a does not drop out: h_aa = 1/D + Z_a, and health needs 0 < h_aa < 1.
  - Health still forces D > 0 for every Z_a (Lean). So Neon's cap is a valid bound, but looser than the true one.
  - The true force cap is sqrt(s(2-s)) |d ln s/dr| / mu_eff. That is 3e-6 to 7e-6 of gravity at 10 kpc and 2e-7 to
    6e-7 at 100 kpc, against Neon's 1.12e-5 / 1.12e-6.
- **A, the key escape.** Making mu_eff drop with s is an assertion in Neon's reply. It is not a derivation, and it is not
  AEK1's mechanism. On Neon's own N_d = 0 background the key is invisible at quadratic order, except through Kc_hh.
  - So a key does lift the cap there: mu_eff <= 100 per Mpc at galactic s gives a barrier of 0.5-53 times gravity at
    10 kpc.
  - On a background still filled with dust (the state from which clearing has to start), the key's curvature enters
    Kc_pp as (mu^2)'' w~^2/2 (and slope terms times psi').
  - Every key that lifts the cap fails the record's health test there: 12 of 12 per footing.
  - The densities at which they fail are 1e-27 to 1e-23 kg/m^3, well below a galaxy's at those s.
  - So the escape is closed, by the key's own curvature times the charge: the structure of AKD1's R.
- **A, a hidden hypothesis that only helps Neon.** A static single-valued clock with N_d = 0 on an open set needs
  Phi + Phi_bar = constant, a barrier exactly equal to gravity. The cap forbids that.
  - So Neon's cleared background is not a static clock state (NEON06 D8, in another form).
  - The no-go then holds a fortiori. A cleared static galaxy does not exist in this class.
- **B.** Neon's Gauss law and effective potential are right, for the sign q_B alpha_B < 0. But the bound q_B^2 < K "from
  clustering" is not what the cosmology requires.
  - On a homogeneous background F_mn = 0, so the B_0 equation reads (mu^2/K) q_B (Q_B - 1) = 0.
  - A gauged clock with q_B != 0 therefore has Q_B = 1: no cold dust in FRW at all. The gauge field eats the
    homogeneous charge.
  - The conserved charge (E3) survives as a current, but its cosmic mean is forced to zero. Rule 3's 5.41 per baryon
    then needs q_B = 0 exactly.
  - Then Phi_eff = Phi for dust: the mediator cannot act on it in any geometry. That is stronger than Neon's
    eta < 1 argument, and it does not need alpha_B^2 < K.
- **B, local keep-out.** Neon argued a global sign. A keep-out needs only a local outward force.
  - In spherical symmetry the enclosed-mass form g_eff = K[M_b + (1-eta) M_ph + (1-zeta) M_d]/(4 pi r^2) excludes any
    local outward force for eta, zeta < 1 (Lean).
  - alpha_B^2 < K is load-bearing for that: at alpha_B^2 = 2K, the force turns outward from 3.4 r_M (MT2b).
  - Off spherical symmetry this lane does not prove it for q_B != 0, but q_B = 0 makes the question empty.
- **C.** The quartic, the gap m_P = sqrt(K/zeta_P), the UV speed and the flux S_k = -zeta_P (div Pdot) P_k are all right.
  - c_L^2 = m_P^2/mu_K^2 + c_d^2 is exact. Neon's c_L = m_P/mu_K is its cold limit.
  - The flux comes entirely through the constraint multiplier lambda: the Maxwell part's own Poynting flux is 0 for a
    longitudinal P.
  - The flux vanishes at zeta_P = 0 (OUT1 L2) and wherever Pdot = 0.
  - The wall mu_K <= 1/R_k gives 4.7-30 per Mpc across the cells. That is 3e5-1.9e6 below the BBN line, as Neon said.
  - But it is weaker than the record's own KiDS ceiling (1.00 / 0.77 per Mpc). A stiffness that already meets KiDS in
    the region around a galaxy today passes this wall.
  - So C is a correct closure of "Maxwell P with one mu_K", but not a new wall. It is the old mu_K gap again.
- **C, escapes.** A (div P)^2 gradient term lifts the speed wall, since c_L^2 = beta/zeta + 1/(A zeta) no longer needs
  mu_K. But escape then needs beta >= K R_k^2, which changes the static law by 2 beta/(K r^2) >= 2 (R_k/r)^2 inside R_k
  (Lean). A scale-dependent mu_K is a key, so it is the record's open problem, not an escape from it.
- **C, transverse.** The curl stiffness is real, and on the propagation side it is huge. The law's P has nonzero curl
  off spherical symmetry (sympy), and 1/(m_P L)^2 = 9.4e8 at 10 kpc for m_P = (c 1 Gyr)^-1. On the escape side
  (m_P = 2965 per Mpc) it is 1.1e-3. How badly it "wrecks" a disc is the size of P's transverse part, which was not
  computed: NOT VERIFIED.

## 2. Part A in detail (`neon07.out`, sympy residuals 0 unless stated)

Normalisation: the Lagrangian times K (NEON06's). p = K|P|, s = p/a0, W_law'' = 1/(1-s)^2, gravity -(grad Phi)^2/2,
w = c^2 (Q - 1).

| sub-claim | mark | what was found |
|---|---|---|
| A1 identities | **VERIFIED** (on the vacuum only) | From d/dp Kc_h(psi(p), p) = 0 and U' = Kc_p: Kc_hp = -Kc_hh psi' and Kc_pp - U'' = Kc_hh psi'^2. Off the vacuum (h = psi + delta) Kc_hp + Kc_hh psi' = delta (mu^2)', which is not 0. |
| A2(i) det before Phi | **VERIFIED** | det = Kc_hh (1 + Z_a W'')/(W'' - Kc_hh psi'^2): NEON06's D4 generalised |
| A2(ii) det after Phi (UV) | **FALSE** as Neon's health statement | K_XX = h_aa/(1 - h_aa), det K = det H/(1 - h_aa), h_aa = 1/D + Z_a, D = W'' - Kc_hh psi'^2. KA-A1: it reproduces NEON06's D5, mu^2/(D - 1). |
| A3 "iff \|dPhi_bar/ds\| <= a0/(mu_eff (1-s))", "Z_a drops out" | **FALSE** | d(det K)/dZ_a != 0. At Z_a = 0 health is D > 1, i.e. (mu_eff dPhi_bar/ds/a0)^2 < F'(s). For any Z_a, health implies D > 0 (Lean `health_implies_D_pos`), so Neon's line is necessary, not sufficient. |
| A4 force cap | **VERIFIED WITH HYPOTHESIS** (for the 1/(mu r) form: \|d ln g_N/d ln r\| <= 2, i.e. d ln M_b/d ln r <= 4) | d ln s/d ln r = beta (1-s)/(2-s), beta = d ln g_N/d ln r (point mass beta = -2, KA-A2). A Plummer sphere has \|beta\| <= 2.000. A thin shell (1 %) has beta = 201, giving an UV cap of 1.6e-4 / 1.8e-4. A thin disc's vertical gradient (z_d = 0.3 kpc) gives about 1.9e-4. All are still far below 0.1. |
| A5 potential cap | **VERIFIED** as a bound (looser than the true one) | Neon (a0/mu_K) ln(1/(1-s)); true (a0/mu_K) integral_0^s sqrt(t(2-t))/(1-t) dt |
| A6 units | **VERIFIED** | a0/mu_K has units of m^2/s^2 (a potential), with mu_K an inverse length and Phi_bar = c^2 psi; no stray c |
| A7 key mu_eff(s) | **VERIFIED** in effect, by a different mechanism than AEK1's (CLOSED ON DUST-FILLED BACKGROUNDS) | see 2.2 |
| A8 the N_d = 0 background | hidden hypothesis, used, helps the no-go | a static clock gives Phi + Phi_bar = E on the cleared set, i.e. barrier = gravity, against the cap; the background is not a static clock state |

### 2.1 Numbers (point mass; mu_K = 8.89e6 per Mpc)

| | canonical | alt |
|---|---|---|
| a0/mu_K (KA-A3) | 3.2489e5 m^2/s^2 = (0.5700 km/s)^2 | 3.9263e5 m^2/s^2 = (0.6266 km/s)^2 |
| 1/(mu_K r), Neon's bound, at 10 / 100 kpc | 1.1249e-5 / 1.1249e-6 | same |
| cap at 10 kpc, Neon's line, log M_b 9.4 / 10.45 / 11.5 | 1.02e-5 / 7.78e-6 / 2.98e-6 | 1.03e-5 / 8.07e-6 / 3.35e-6 |
| cap at 10 kpc, UV line | 5.75e-6 / 6.61e-6 / 2.94e-6 | 5.59e-6 / 6.69e-6 / 3.30e-6 |
| cap at 100 kpc, UV line | 2.17e-7 / 3.79e-7 / 5.95e-7 | 2.07e-7 / 3.64e-7 / 5.79e-7 |
| potential cap at s = 0.1 / 0.5 / 0.9, sqrt, Neon's | 0.185 / 0.475 / 0.865 km/s | 0.203 / 0.522 / 0.951 km/s |
| the same, UV line | 0.101 / 0.383 / 0.806 km/s | 0.111 / 0.421 / 0.886 km/s |

- Consistent with NEON06: its healthy barrier maximum of 2.2e-5 / 2.6e-5 was reached on dust-filled backgrounds with
  baryon-core gradients.
- The cap form allows that much only where |grad ln s| is about 2 mu_K x 2.6e-5, which is a gradient scale of about
  4 kpc (not checked radius by radius).

### 2.2 The key (A7; frozen family, A0)

- The key: ln mu_eff^2 ramps from the BBN line at s <= 0.01 to mu_lo, over Delta_s.
- psi_s = 0.9 (a0/mu_eff) sqrt(F'). Such a member is healthy on N_d = 0 by construction (margin 0.19).
- Dust-filled backgrounds use w~ = K rho_d/mu_eff^2. In the UV at Z_a = 0, health is D > 1, i.e.
  F'(s) > Kc_pp(key) = (mu^2)'' w~^2/2 - 2 (mu^2)' w~ psi' - mu^2 w~ psi'' + mu^2 psi'^2 (derived; the cross term
  Kc_hp drops out of the UV determinant).

| mu_lo (per Mpc) | F_bar/g at 10 kpc, 10.45 cell (canonical / alt) | lifts (>= 0.1)? | lowest frozen rho_d (kg/m^3) at which health fails, Delta_s = 0.01 / 0.03 / 0.1 / 0.3 (both footings) |
|---|---|---|---|
| 1 | 52.8 / 53.5 | yes | 1e-27 / 1e-27 / 1e-26 / 1e-25 |
| 10 | 5.29 / 5.35 | yes | 1e-26 / 1e-26 / 1e-25 / 1e-24 |
| 100 | 0.528 / 0.535 | yes | 1e-25 / 1e-25 / 1e-24 / 1e-23 |
| 1000 | 0.053 / 0.054 | no | 1e-24 / 1e-24 / 1e-23 / 1e-22 |

- The failures sit at s = 0.018-0.26, where the ramp bends. The reference layout's cold density at those radii of a
  galaxy is well above 1e-23 kg/m^3.
- The pure stiffness key (psi = 0) gives no barrier. It also fails health in 15 of 16 members (as reported).
- Word: CLOSED ON DUST-FILLED BACKGROUNDS on both footings.
- This lane tested the frozen family only. A key shaped to keep (mu^2)'' w~^2 small at every density the clearing passes
  through was not searched for.

## 3. Part B in detail

| sub-claim | mark | what was found |
|---|---|---|
| B1 Gauss law | **VERIFIED** | EL(B_0) of (1/2)(grad B_0)^2 + alpha_B B_0 div P (by parts from alpha_B F_0i P^i) + (mu^2/2K)(E - Phi - q_B B_0)^2: nabla^2 B_0 = alpha_B div P - q_B N_d, N_d the dust's own density. With it, nabla^2 Phi = K(rho_b + N_d + div P). |
| B2 Phi_eff | **VERIFIED** for q_B alpha_B < 0 | the dust feels Phi + q_B B_0; nabla^2 Phi_eff = K rho_b + (K + q_B alpha_B) rho_ph + (K - q_B^2) N_d |
| B3 alpha_B^2 < K | **VERIFIED WITH HYPOTHESIS** (transverse convexity of the Legendre form) | the law near P = 0 needs W_bare''(0) = K - alpha_B^2. Eliminating B_0 adds -(alpha_B^2/2)\|P_L\|^2 to the longitudinal part only, so W_bare''(0) > 0 is what the transverse P needs |
| B4 q_B^2 < K from clustering | **FALSE** as the operative constraint | FRW: dL/dB_0 = (mu^2/K) q_B a^3 (q_B B_0 + N - taudot)/N = 0, so Q_B = 1 and N_d = 0. With rule 3, q_B = 0 exactly |
| B5 eta < 1 | **VERIFIED** given B3, B4 (Lean `cauchy_schwarz_eta`); superseded by q_B = 0 | |
| B6 E3 | **VERIFIED**, with its total forced to zero | EL(tau) is d_t[a^3 (mu^2/K)(Q_B - 1)] = 0; EL(B_0) sets the charge to 0 |
| B7 local keep-out | spherical: **no local outward force** for eta, zeta < 1 (Lean `enclosed_positive`); off sphere: not shown for q_B != 0 | at eta = zeta = 0.99, min g_eff/g_N = 1.000 (cleared halo); MT2b (eta = 1.342) turns outward from x = 3.40 r_M |
| B8 signs | **VERIFIED** | only the product q_B alpha_B enters; \|q_B alpha_B\| < K bounds both signs |
| B9 modes | partly: **VERIFIED** at alpha_B = 0; the quartic with alpha_B, W_bare'', S_u is **NOT VERIFIED** | N_d = 0: the longitudinal kinetic term is (1/2) m^2/(k^2 + m^2) \|bLdot\|^2 > 0 with m^2 = mu^2 q_B^2/K, and omega = 0. N_d > 0: omega^2 = c_d^2 (k^2 + mu^2 q_B^2/K), gapped and healthy. S_u = Z_u c_S^2 is a frame kinetic coefficient that is not in the stated Lagrangian. The F u a^(u) corner and AEK1's c14 = 0 pole were not computed. |

Known answers:
- KA-B1: q_B = alpha_B = 0 gives Phi_eff = Phi and B decouples.
- KA-B2: at alpha_B = 0 the force between dust lumps is -(q_B^2/K) times gravity.

## 4. Part C in detail

| sub-claim | mark | what was found |
|---|---|---|
| C1 F = 0 for static spherical P | **VERIFIED** | F_ij = 0 for P = f(r) rhat; F_0i = 0 for static P with P_0 = n.P = 0 |
| C2 quartic | **VERIFIED** | from (A/2) chidot^2 - (A c_d^2/2)(chi')^2 + (zeta/2) Pdot^2 - (K/2) P^2 + chidot div P, with P.A = -P.grad h integrated by parts and W ~ K\|P\|^2/2. The K is the record's 4 pi G (W''(0) of W(K\|P\|) in \|P\|). The discriminant is (x - y)^2 + z^2 + 2z(x + y) > 0 (Lean), so both roots are positive. |
| C3 m_P, c_L | **VERIFIED** (Neon's c_L is the cold limit) | k -> 0: w^2 -> 0 and K/zeta_P. k -> oo: w^2/k^2 -> 0 and 1/(A zeta_P) + c_d^2. So m_P/c_L = mu_K at c_d = 0 (Lean `gap_speed_ratio`) |
| C4 flux | **VERIFIED** | lambda n.P gives T_0k = lambda P_k (Hilbert variation); EL(P_0) gives lambda_zeta = -zeta div Pdot; so S_k = -zeta (div Pdot) P_k. Maxwell's own n h T = zeta F_0j F_kj = 0 for longitudinal P. The flux is 0 at zeta = 0 and where Pdot = 0. The cancellation of the non-zeta parts is OUT1 L2's, inherited, not re-derived. |
| C5 wall and numbers | **VERIFIED** | see table; Neon's "2900 per Mpc" is 2965 |
| C6 transverse wrecks discs | premise **VERIFIED**, magnitude **NOT VERIFIED** | curl[nu(\|g\|) g] != 0 for a point mass in a uniform field and 0 without it; ratio 1/(m_P L)^2 below |
| C7a scale-dependent mu_K | an escape only in the sense of the record's own open problem | the wall bounds mu_K in the falling region today, not at BBN |
| C7b (div P)^2 | lifts the speed wall, breaks the law inside R_k | c_L^2 = beta/zeta + 1/(A zeta) at c_d = 0; escape needs beta >= K R_k^2; for deep-MOND P = C/r the static change is 2 beta/(K r^2) >= 2 at R_k, 18 at R_k/3 |
| C8 relation to the mu_K gap | the wall is weaker than KiDS | KiDS ceiling / wall bound = 0.033-0.213 (canonical), 0.026-0.164 (alt) |

| cell (z = 0) | R_k (kpc) | v_k (km/s), canonical / alt | wall mu_K <= 1/R_k (per Mpc) | BBN / wall |
|---|---|---|---|---|
| k 2, 9.4 | 42.4 | 163.1 / 171.0 | 23.6 | 3.77e5 |
| k 2, 10.45 | 95.0 | 299.1 / 313.5 | 10.5 | 8.45e5 |
| k 2, 11.5 | 213.2 / 213.1 | 549.0 / 575.1 | 4.69 | 1.90e6 / 1.89e6 |
| k 3, 9.4 | 33.2 | 171.5 / 179.7 | 30.1 | 2.95e5 |
| k 3, 10.45 | 74.6 / 74.5 | 314.5 / 329.5 | 13.4 | 6.63e5 |
| k 3, 11.5 | 167.4 / 167.3 | 577.4 / 604.9 | 5.97 / 5.98 | 1.49e6 |

Neon's own estimates:
- m_P <= (c x 1 Gyr)^-1 = 3.2616e-3 per Mpc (KA-C2) gives c_L = m_P/mu_K = 3.669e-10 c, which is 0.110 m/s.
- c_L >= 100 km/s needs m_P >= 2965 per Mpc.
- Curl stiffness over W, 1/(m_P L)^2, at L = 1 / 10 / 30 kpc:
  - at m_P = (c 1 Gyr)^-1: 9.4e10 / 9.4e8 / 1.0e8;
  - at m_P = 2965 per Mpc: 0.11 / 1.1e-3 / 1.3e-4.

## 5. Against Neon, claim by claim

- (A) the two identities: hold (on the vacuum, which is Neon's background).
- (A) det K formula: holds for the Hessian before the Newtonian constraint. It is not the health test.
- (A) "ghost-free iff ...", "Z_a drops out": false. The true line is D(1 - Z_a) > 1 (UV, Phi eliminated), which is
  stricter for Z_a >= 0. D > 0 is necessary for every Z_a.
- (A) F_bar/g <= |d ln s/dr|/mu_eff: holds as a bound (with the true line, times sqrt(s(2-s))).
- (A) "< 1/(mu_eff r)": holds where d ln M_b/d ln r <= 4.
- (A) the numbers 1.12e-5 / 1.12e-6: hold as upper bounds.
- (A) the potential cap and 0.570 / 0.627 km/s: hold.
- (A) "a dropping mu_eff reduces to AEK1's closed acceleration key": an assertion. On Neon's own background it is
  false: the key lifts the cap there. On dust-filled backgrounds the frozen key family fails health, through the key's
  curvature times the charge squared. So the conclusion holds, not the stated reason.
- (B) the Gauss law and Phi_eff: hold (repulsive branch q_B alpha_B < 0).
- (B) alpha_B^2 < K: holds, given transverse convexity.
- (B) q_B^2 < K from clustering: not the real constraint. FRW forces q_B = 0 (zero cosmic charge).
- (B) eta < 1, so no sign flip: holds, and the stronger statement is that the mediator does not reach dust at all.
- (B) the transverse and longitudinal positivity claims: not verified beyond alpha_B = 0.
- (C) F = 0 for static spherical P; the quartic; m_P; c_L; the flux; the wall algebra; the numbers: hold. c_L is the
  cold-dust limit of c_L^2 = m_P^2/mu_K^2 + c_d^2.
- (C) the gap of about 1e6: holds. But the wall is weaker than the record's KiDS ceiling, so it closes nothing that the
  mu_K gap had not already closed.
- (C) "wrecks non-spherical discs": premise holds, size not computed.
- (C) a non-Maxwell (div P)^2 term escapes the speed wall but breaks the law inside R_k.

## 6. Limits

- Linear, WKB, flow terms dropped, Z_a constant. The UV health test is the record's (NEON06 A0), not a full
  nonlinear analysis.
- A7 tests one frozen family of keys. It is not a theorem over all functions mu_eff(s).
- B assumes u is AEK1's independent frame. If u were built from tau, the alpha_B term would need the gauged normal; not
  done. B's FRW argument uses exact homogeneity and isotropy (F_mn = 0). A neutralising second carrier would evade it,
  and the record forbids one.
- C's flux inherits OUT1 L2's cancellation for the non-zeta parts. The size of the disc change in C6 is not computed.
- PROVISIONAL from memory: none used; all record numbers are from the files named in the criteria.

## 7. Files

- `CRITERIA.md`, `CRITERIA_SHA256.txt` (frozen, committed alone)
- `AMENDMENTS.md` (A0, A1)
- `neon07.py`; `neon07.out` / `.json` (graded run); `neon07_MT1.out` / `.json`, `neon07_MT2.out` / `.json`,
  `neon07_MT3.out` / `.json` (twins); `run_main.log`, `run_MT1.log`, `run_MT2.log`, `run_MT3.log`, `time_main.txt`
- `NEON07.lean` and `compile.txt` (exit 0); `NEON07_MUTATE.lean` and `compile_MUTATE.txt` (3 errors, exit 1)
- `run_commands.txt`

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Rule 6 adopted, not derived. Not theory closed.
