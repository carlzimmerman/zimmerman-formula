No part of this lane adopts or adds a constant to the record's action. The constructs it tests carry Neon's own new
constants and functions: part A the functions Kc, W and Z_a (and any key mu_eff(p)); part B alpha_B, q_B and W_bare;
part C zeta_P (and, for the escape checks, a gradient coefficient beta or a scale-dependent stiffness). They are tested,
not adopted.

# NEON07 CRITERIA: three class-wide closure claims from Gemini's Neon (frozen before any script or number)

Written by Claude (Opus), a subagent of the lead session, on a reply from Gemini's model "Neon" to NEON06's finding.
This is not Neon's own work. Neon's algebra is not taken as given: every relation is re-derived in `neon07.py`
(sympy), every number recomputed in SI (numpy / mpmath), and the algebraic cores certified in Lean 4 (`NEON07.lean`).
The claims are treated as hypotheses to break. Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, run side by side, never pooled. kappa = 1/2 and 5.41
FITTED. Adopts nothing. Nothing here will say the data favour the framework or LCDM.

## 0. Conventions

- Record normalisation (`neon_push/01_THEORY.md` 1.3): K = 4 pi G, gravity R/(4K), so the Newtonian Lagrangian is
  -(grad Phi)^2/(2K); dust term (mu_K^2/2K)(Q - 1)^2; law term P.A - W(K|P|), W(p) = (a0^2/K)[-p/a0 - ln(1 - p/a0)].
  In SI the dust density is rho_d = mu_K^2 w/(4 pi G) with w = c^2 (Q - 1) (FLH1 L1, as in NEON06).
- For the derivations the whole Lagrangian is multiplied by K (NEON06's normalisation): p = K|P| (an acceleration),
  s = p/a0, the law's W'' = 1/(1-s)^2, the gravity term -(grad Phi)^2/2, and Kc becomes K Kc. A mode is a WKB plane wave
  of wavenumber k on a static background, flow terms dropped (as NEON06 D5).
- "Health" means the record's test (NEON06 4.1 and A0): the kinetic matrix of the dynamical variables, with every
  auxiliary field (P, and Phi through its constraint) eliminated exactly, is positive definite in the ultraviolet
  (k -> infinity). The matrix before Phi is eliminated is also reported.

## 1. The three questions

### Part A, the universal auxiliary-repulsion no-go

Class (Neon): L(h, a, p) = Kc(h, p) + p a - W(p) + (Z_a/2) a^2, h = Q - 1, p = |P|, N_d = Kc_h, Kc_hh = mu_eff^2(p)/K > 0;
psi(p) = h_vac(p) with Kc_h(h_vac, p) = 0; Phi_bar = c^2 psi; U(p) = Kc(h_vac(p), p); W - U = W_law, a = W_law'(p) =
a0 s/(1-s), s = K p/a0, W_law'' = K/(1-s)^2.

Sub-claims, each graded VERIFIED / VERIFIED WITH HYPOTHESIS (named) / FALSE / NOT VERIFIED:
- A1 Kc_hp = -Kc_hh psi' and Kc_pp - U'' = Kc_hh psi'^2 (state where they hold: on the vacuum only, or everywhere).
- A2 det K = Kc_hh (1 + Z_a W_law'')/(W_law'' - Kc_hh psi'^2) for (delta phidot, delta udot) after eliminating delta p,
  on the N_d = 0 background. Graded twice: (i) before Phi is eliminated; (ii) after Phi is eliminated by its constraint,
  UV (the record's health test).
- A3 ghost-freedom iff |dPhi_bar/ds| <= a0/(mu_eff (1-s)), and Z_a drops out.
- A4 force cap F_bar/g <= |d ln s/dr|/mu_eff < 1/(mu_eff r), with |d ln s/dr| = 2(1-s)/((2-s) r) in a spherical a0-law
  halo; numbers < 1.12e-5 at 10 kpc and < 1.12e-6 at 100 kpc at mu_K = 8.89e6 per Mpc. State the radius and baryon
  conditions under which |d ln s/dr| = 2(1-s)/((2-s) r) holds.
- A5 potential cap Phi_bar <= (a0/mu_K) ln(1/(1-s)); sqrt(a0/mu_K) = 0.570 / 0.627 km/s.
- A6 units of every cap (a0/mu_K as a potential; c factors).
- A7 "making mu_eff drop with s reduces to AEK1's closed acceleration key". Tested, not assumed: (i) on Neon's N_d = 0
  background, does a key mu_eff(s) enter the quadratic action other than through Kc_hh? (ii) on a dust-filled background
  (the state from which clearing has to start), the key's slope and curvature terms in Kc_pp and Kc_hp, for the frozen
  key family of section 3, at the frozen densities; the key is CLOSED ON DUST-FILLED BACKGROUNDS if every member that
  lifts the cap to F_bar/g >= 0.1 at r = 10 kpc fails health (UV, Z_a = 0) at some frozen density, OPEN otherwise.
- A8 hidden hypotheses: does Neon's N_d = 0 background exist as a static single-valued clock (NEON06 D8)? Is it used?

Headline A: "no ghost-free member of the class gives a dust barrier as large as 0.1 of gravity in a cleared galaxy".

### Part B, the spin-1 gauge-mediator no-go

Construct (Neon): L/sqrt(-g) = -(1/4) F^2 + alpha_B F_mn u^m P^n + P^m a_m - W_bare(K|P|) + (mu_K^2/2K)(Q_B - 1)^2,
Q_B = sqrt(-g^mn (d_m tau - q_B B_m)(d_n tau - q_B B_n)); u is AEK1's independent frame (assumption, stated by the
brief's lineage; if u is built from tau the construct is not gauge invariant as written, reported).

Sub-claims:
- B1 static Gauss law nabla^2 B_0 = alpha_B div P - q_B N_d (signs and factors; with N_d the dust's own density).
- B2 the dust's effective potential: nabla^2 Phi_eff = K rho_b + (K - q_B |alpha_B|) rho_ph + (K - q_B^2) N_d (which sign
  of q_B alpha_B gives the minus; rho_ph = div P).
- B3 alpha_B^2 < K from W_bare''(0) = K - alpha_B^2 > 0 (is W_bare''(0) > 0 required, and by what?).
- B4 q_B^2 < K from clustering; what the cosmology really requires of q_B (the FRW background of a charged clock).
- B5 eta = q_B |alpha_B|/K < 1 (Cauchy-Schwarz from B3, B4).
- B6 the gauged clock keeps the record's conserved charge (E3), and what constrains its total.
- B7 a keep-out needs only a local outward force on dust, not a global sign flip: test in spherical symmetry (enclosed
  masses) and say what is and is not shown off spherical symmetry.
- B8 signs of alpha_B, q_B that could escape.
- B9 transverse positivity and the longitudinal quartic (alpha_B^2, W_bare'', S_u, A): reproduce what can be reproduced
  from the stated Lagrangian (at least the unitary-gauge longitudinal mode at alpha_B = 0); mark the rest NOT VERIFIED.
  The F_mn u^m a^(u)n corner and AEK1's c14 = 0 pole: reported only.

Headline B: "the mediator cannot make dust feel a net outward (keep-out) force in a galaxy".

### Part C, the propagating-P gap-speed wall

Construct (Neon): add -(zeta_P/4) F^(P)_mn F^(P)mn, F^(P) = dP, n.P = 0.

Sub-claims:
- C1 F^(P) = 0 identically for a static spherical P (the law untouched).
- C2 the falling-region longitudinal quartic A zeta_P w^4 - [A K + (1 + A zeta_P c_d^2) k^2] w^2 + A K c_d^2 k^2 = 0,
  A = mu_K^2/K, both roots positive; dimensions (which K).
- C3 m_P = sqrt(K/zeta_P), c_L = 1/sqrt(A zeta_P) = m_P/mu_K (exact or limiting; units of c).
- C4 the clock-frame flux S_r = -zeta_P (div Pdot) P_r, nonzero, escaping OUT1 L2; zero at zeta_P = 0.
- C5 the wall: m_P <~ 1/(c t_dyn) and c_L >~ R_k/(c t_dyn) give mu_K <~ 1/R_k ~ 10 per Mpc; Neon's estimates
  c_L <= 3.7e-10 c at m_P <= (c 1 Gyr)^-1 = 3.26e-3 per Mpc, and c_L >= 100 km/s forcing m_P >= 2900 per Mpc.
- C6 the transverse (curl) stiffness wrecks non-spherical discs: is curl P nonzero for the law's P off spherical
  symmetry, and how large is the curl stiffness against W at disc scales, at Neon's two m_P values.
- C7 escapes: (a) a mu_K that is scale dependent (different at BBN and in the falling region today); (b) a non-Maxwell P
  kinetic term, a gradient term -(beta/2)(div P)^2 with (zeta_P/2) Pdot^2: does it lift the speed wall, and what does it
  do to the static spherical law inside R_k?
- C8 relation of the wall to the record's existing mu_K gap (KiDS ceilings 1.00 / 0.77 per Mpc).

Headline C: "no Maxwell-propagating P can carry the conversion's energy out of R_k within a dynamical time while
mu_K sits at the BBN line".

## 2. Inputs (read only)

- `neon_push/01_THEORY.md` (normalisation, W, the dust term, the six rules).
- `neon_push/work/NEON06_conformal_repulsion_triage/neon06_derive.py` and RESULT.md: D4 (det Hessian(a, w) = mu^2/D),
  D5 (UV det K = mu^2/(D - 1), healthy iff D > 1), the printed ghost line (mu_K v_*^2 B'/a0)^2 < F'(s) + Sigma B''(s),
  a0/mu_K = 3.2489e5 / 3.9263e5 m^2/s^2, the healthy barrier max 2.2e-5 / 2.6e-5 of gravity.
- `closure_2026_11_28/OUT1_outlet_in_the_action/RESULT.md` L2 (zero clock-frame energy flux of the P + F sector with
  PAPER70's lambda).
- `closure_2026_11_28/AEK1_aether_kinetic_law_frame/RESULT.md` Q4 (the frame-acceleration key closed three ways; AKD1's
  R = p (mu0 q0/g_c)^2 structure).
- R_k (kpc) at z = 0, k = 2 and 3, log M_b 9.4 / 10.45 / 11.5, both footings: `closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json`
  (rows `<footing>|z0.0|k<k>|<logMb>`, field R_k_kpc).
- v_k (km/s), same cells: `closure_2026_11_29/SLP1_slip_keyed_dust_stiffness/slp1_numbers.json`, T2, K1(n=1/2), v0_kms.
- Record numbers: mu_K BBN line 8.89e6 per Mpc; KiDS ceilings 1.00 (canonical) / 0.77 (alt) per Mpc; SPARC 7.08 / 5.62.
- Constants (SI): G = 6.67430e-11, c = 2.99792458e8, Mpc = 3.0856775814913673e22 m, kpc = Mpc/1000, Gyr = 3.15576e16 s.

## 3. Frozen tests and families

- A-cap: on the N_d = 0 background with Z_a = 0, the largest healthy barrier slope dPhi_bar/ds from (a) Neon's line and
  (b) the line after Phi is eliminated (UV); the force caps F_bar/g at r = 10 and 100 kpc for a point mass (s from the
  law at log M_b 9.4 / 10.45 / 11.5, both footings) and the potential caps at s = 0.1, 0.5, 0.9.
- A-rho: |d ln s/d ln r| for a Plummer sphere (b = 0.3 r_M, record's resolved baryons) and for a thin shell of baryons
  (to test the condition of A4); and a thin exponential disc's vertical gradient (|d ln g_N/dz| ~ 1/z_d, z_d = 0.3 kpc),
  reported as F_bar/g <= |grad ln s|/mu_eff.
- A-key family (A7): ln mu_eff^2(s) linear in s from mu_K (8.89e6 per Mpc) at s <= s1 to mu_lo at s >= s1 + Delta_s,
  with mu_lo in {1, 10, 100, 1000} per Mpc, s1 = 0.01, Delta_s in {0.01, 0.03, 0.1, 0.3}, smoothed at the corners by
  replacing the piecewise-linear ramp with 0.5 Delta_s [1 + tanh] form of the same width (implementation fixed in the
  script before any number); psi(s) at Neon's line (saturating the cap) and psi = 0 (pure stiffness key). Dust-filled
  backgrounds: rho_d in {1e-27, 1e-26, 1e-25, 1e-24, 1e-23, 1e-22} kg/m^3 (cosmic mean today to a galactic centre), with
  w~ = K rho_d / mu_eff^2. Health: UV, Phi eliminated, Z_a = 0, on s in [1e-4, 0.99].
  "Lifts the cap" means F_bar/g >= 0.1 at r = 10 kpc in the 10.45 cell with psi at Neon's line.
- B-sph: spherical static, enclosed masses: dust force g_eff = K [M_b + (1 - eta) M_ph + (1 - zeta) M_d]/(4 pi r^2), with
  q_B alpha_B = -eta K, q_B^2 = zeta K (to be derived, not assumed).
- B-FRW: the B_0 field equation on a homogeneous FRW background with N_d != 0.
- C-num: m_P, c_L for t_dyn = 1 Gyr and for t_dyn = R_k/v_k per cell; the wall mu_K <= 1/R_k per cell; the gap
  8.89e6 R_k; Neon's estimates; the curl-stiffness ratio 1/(m_P L)^2 at L = 1, 10, 30 kpc at Neon's two m_P values.
- C-div (C7b): the beta needed for escape and the static-law change ratio 2 beta/(K r^2) at r = R_k/3, R_k (derived).

## 4. Verdict words (frozen)

Per part, one word per footing, from the headline and the sub-claim marks:
- **HOLDS AS STATED**: the headline holds and every load-bearing sub-claim is VERIFIED.
- **HOLDS WITH A CORRECTED STEP (named)**: the headline holds, but a load-bearing sub-claim is FALSE and the headline
  survives by a corrected or different route that this lane derives.
- **HOLDS WITH AN ADDED HYPOTHESIS (named)**: the headline holds only under a hypothesis Neon did not state (if a
  corrected step is also needed, this word is used and the step is listed).
- **FALSE AS STATED**: a configuration inside Neon's stated class and stated hypotheses violates the headline, and it
  passes the record's health test.
- **NOT EVALUABLE**: the headline cannot be decided by this lane's derivations.
- Precedence: FALSE AS STATED > NOT EVALUABLE > HOLDS WITH AN ADDED HYPOTHESIS > HOLDS WITH A CORRECTED STEP >
  HOLDS AS STATED.

Lane word (per footing):
- **ALL THREE HOLD AS STATED** if A, B and C read HOLDS AS STATED.
- **THREE CLOSURES HOLD, WITH CORRECTIONS OR HYPOTHESES (named)** if none is FALSE AS STATED or NOT EVALUABLE and at
  least one reads a CORRECTED STEP or ADDED HYPOTHESIS word.
- **AT LEAST ONE CLOSURE FALSE (named)** if any part reads FALSE AS STATED.
- **PARTLY NOT EVALUABLE (named)** if none is FALSE and at least one is NOT EVALUABLE.
- **NO VERDICT** if any known answer fails, or if a wrong twin does not fail in its part.

## 5. Known answers (all must pass, else every word is NO VERDICT)

- KA-A1: the general Hessian, specialised to NEON06's Kc = (mu^2/2K)(h - v_*^2 B(s))^2 with W = W_law on its N_d = 0
  background (Sigma = 0), reproduces NEON06's D4 det Hessian(a, w) = mu^2/D and D5 UV det K = mu^2/(D - 1),
  D = W'' - (mu v_*^2 B'/a0)^2 (sympy residual 0), hence NEON06's printed ghost line at Sigma = 0.
- KA-A2: for a point mass the law gives d ln s/d ln r = -2(1-s)/(2-s) (sympy residual 0; numerically to 1e-10).
- KA-A3: a0/mu_K = 3.2489e5 / 3.9263e5 m^2/s^2 (to 4 digits), sqrt = 0.570 / 0.627 km/s.
- KA-B1: at q_B = alpha_B = 0 the dust is the record's plain dust: Phi_eff = Phi, c_s^2 = w~, Jeans wavenumber mu_K
  (NEON06 D2), and B decouples.
- KA-B2: at alpha_B = 0 the static B_0 field of two dust lumps gives a force of sign opposite to gravity's, with
  strength q_B^2 against K (like charges repel).
- KA-C1: at zeta_P = 0 the quartic reduces to the quadratic -[A K + k^2] w^2 + A K c_d^2 k^2 = 0 (the record's dust with
  slaved P), and the extra clock-frame flux from zeta_P vanishes (OUT1 L2's zero).
- KA-C2: (c x 1 Gyr)^-1 = 3.26e-3 per Mpc (to 3 digits); r_M(10.45, canonical) = 6.4783 kpc.

## 6. Wrong twins (each must fail; run with flags, separate outputs)

- MT1 (part A): the sign of the psi'^2 term flipped (Kc_pp - U'' = -Kc_hh psi'^2). Required: no ghost line at all
  (healthy for every barrier slope), so the A-cap test returns "no cap"; the Lean mutant of the identity fails.
- MT2 (part B): the coupling sign convention flipped (q_B alpha_B > 0 taken as the repulsive branch) and, separately,
  the hypothesis alpha_B^2 < K dropped (alpha_B^2 = 2K, q_B^2 = 0.9K). Required: the first gives the phantom coefficient
  K + |q_B alpha_B| (more attraction, the code's sign bookkeeping caught); the second gives eta > 1 and an outward dust
  force in the B-sph test (the hypothesis is load-bearing); the Lean mutant of the Cauchy-Schwarz bound fails.
- MT3 (part C): zeta_P < 0. Required: a negative root w^2 < 0 at some k (tachyon) and c_L^2 < 0; the Lean mutant of the
  positivity fails.

## 7. Priors (before any number)

- A: HOLDS WITH A CORRECTED STEP or HOLDS WITH AN ADDED HYPOTHESIS 75 %; FALSE AS STATED 15 %; HOLDS AS STATED 10 %.
  The key escape (A7) CLOSED ON DUST-FILLED BACKGROUNDS 50 %.
- B: HOLDS WITH A CORRECTED STEP or ADDED HYPOTHESIS 70 %; HOLDS AS STATED 15 %; FALSE AS STATED 10 %; NOT EVALUABLE 5 %.
- C: HOLDS WITH AN ADDED HYPOTHESIS 65 %; HOLDS AS STATED 20 %; FALSE AS STATED 10 %; NOT EVALUABLE 5 %.
- Lane: THREE CLOSURES HOLD, WITH CORRECTIONS OR HYPOTHESES 70 %.

## 8. What I had seen when writing this

- Neon's reply as relayed in the lead session's brief (the claims of section 1, its numbers, and its own flags).
- Read: `neon_push/START_HERE.md`, `01_THEORY.md`, `work/README.md`; NEON06 CRITERIA, AMENDMENTS, RESULT (sections 1-3
  head), run_commands and `neon06_derive.py` in full; OUT1 RESULT section 1-2 head; AEK1 RESULT Q4 and section 5;
  SLP1's Lean file, run_commands and compile logs; the key names of `rrg1_budget.json` and `slp1_numbers.json`, and the
  R_k and v_k values of the cells listed in section 2 (printed to the terminal while choosing inputs).
- Reasoning done in my head before freezing (not lane numbers, to be checked by the scripts): (1) the two identities of
  A1 follow from differentiating Kc_h(psi(p), p) = 0 and U' = Kc_p, so they hold on the vacuum only; (2) Neon's A2
  determinant looks like the (a, w) Hessian before Phi is eliminated (NEON06 D4, not D5), so the UV line with gravity may
  differ by the "-1" of D5 and Z_a may not drop out; (3) the |d ln s/dr| formula is the point-mass one and needs
  d ln M_b/d ln r <= 4; (4) on an FRW background a massless gauge field cannot be sourced by a homogeneous charge, which
  may force N_d = 0 when q_B != 0; (5) the quartic of C2 appears to follow from (zeta/2) Pdot^2 - (K/2) P^2 + h div P plus
  dust; (6) the C5 wall mu_K <~ 1/R_k lies above the record's KiDS ceiling of ~1 per Mpc, so a stiffness already inside
  the KiDS ceiling in the falling region today would pass it; (7) a (div P)^2 term would give c_L independent of mu_K but
  acts on the static law. None of these was computed before this file was hashed.
