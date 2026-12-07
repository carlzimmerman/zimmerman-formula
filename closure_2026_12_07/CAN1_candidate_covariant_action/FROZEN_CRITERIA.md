# CAN1 frozen criteria: the candidate covariant action S[g, Phi], graded as one action

These criteria were committed alone, before any CAN1 script or number. The record check is `RECORD_CHECK.md` (pin
4fd80dc279).

- This is a TEST lane, and it adopts nothing.
- kappa = 1/2 and 5.41 are FITTED.
- Form B, rule 6 and P9 stay ADOPTED.
- The footings are never pooled: canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2.
- Words change only by the owner's dated decision.

## 0. The candidate, fixed for grading

    S = ∫ sqrt(-g) [ (M_Pl^2/2)( R + 4 a0^2 S(z) J(x) - 2 alpha (D.a)^2 ) + K(Q) ],   J(x) = x - ln(1+x)

- M_Pl^2 = 1/(8 pi G), with c = 1 inside the action. a0 means a0/c^2 there.
- D_mu a_nu = h_mu^rho h_nu^sigma grad_rho a_sigma.
- |D a| = sqrt(D_mu a_nu D^mu a^nu), the Frobenius norm.
- D.a = h^{mu nu} D_mu a_nu.

**The weak static limit** (Newtonian gauge, the clock at rest):
- a_i = d_i Phi_N, and D_i a_j = d_i d_j Phi_N at first order.
- So |D a| = |Hess Phi_N| / c^2. For a point mass this is sqrt(6) GM / (c^2 r^3).

**K(Q):**
- K = 0 (mu_K = 0) for the law checks.
- At P9 it is form B's mu_K^2 (Q-1)^2/(2K), mu_K = 1e9 per Mpc. Those consequences are carried from the record (RTS1
  [R28], JDB1).

**alpha >= 0.** RGR1's bound l = sqrt(alpha) <= 38.6 um is carried when it lands. Until then it is printed as
"Lee+ 2020 Yukawa range at gravitational strength, an ASSUMPTION on the sign as in RGR1".

**S, fixed before any number.** The candidate leaves S open, so two families are graded:
- one shape for both: **S(z) = 1 - exp(-z^-2)**, the shape handed to this lane with n = 2;
- S -> 1 with every derivative vanishing as z -> 0, and S ~ z^-2 for z >> 1;
- S = 1/2 at z_h = 1/sqrt(ln 2) = 1.2011;
- n = 4 is printed beside, as information only.

The two families:
- **Family A (literal):** z_A = L*^2 |D a| (SI: L*^2 |Hess Phi_N| / c^2), with L* = 25 pc. This is the candidate's
  argument exactly as written, and it is already dimensionless.
- **Family B (record-matched):** z_B = L* |D a| / |a| (SI: L* |Hess Phi_N| / |grad Phi_N|), with L* = 25 pc.
  - The example handed to this lane, L*^2 |D a| / a, has units of length. B is its one-L* dimensionless repair.
  - For an isolated point mass z_B = sqrt(6) L*/r. B screens "inside L* of a mass", the record's operating screen
    scale (RTS1: L* = 25 pc).
  - On FRW and Minkowski (a = 0) z_B is 0/0. That non-analyticity is printed under item 4. It is not a separate word.

**Fairness rule.** An item PASSES for the candidate if some frozen family passes it AND the same family passes every
other computed item (1-4 and 7). Families are never mixed across items. Each family's own words are printed.

## 1. Item 1: static weak limit

- **1a (sympy).** In spherical symmetry: metric -(1+2 Phi_N) dt^2 + (1-2 Psi)(dr^2 + r^2 dOmega^2), exact sqrt(-g) R,
  exact a_r and |D a| on the spatial metric. Scale Phi_N, Psi, a0 -> eps (Phi_N, Psi, a0), keep x = O(1), and take the
  Euler-Lagrange equations at O(eps). Use S = 1, alpha = 0, K = 0.
  - **REPRODUCES THE LAW** iff the Psi equation gives Psi = Phi_N, the Phi_N equation is div[mu grad Phi_N] = 4 pi G rho
    with mu = x/(1+x), and its Gauss law inverts to g = [g_N + sqrt(g_N^2 + 4 a0 g_N)]/2.
  - Otherwise **DOES NOT REPRODUCE THE LAW**.
- **1b (sympy).** The alpha term at O(eps) must add -alpha lap^2 Phi_N to the Phi_N equation. For a point mass that is
  Phi_N = -(GM/r)(1 - e^{-r/sqrt(alpha)}) at mu = 1, which is X14's C2 Poisson factor (1 + s l^2 k^2) with
  l^2 = alpha and s = +1.
  - **C2 IDENTIFIED (s = +1)**, or **NOT C2**.
- **1c (sympy).** Write the O(eps) Phi_N equation for general S(z) in spherical symmetry. Print the S' terms.
  - At fixed S the equation is mu_eff = 1 - S/(1+x).
- **1d (numbers): S at galaxy scales.** SPARC, 175 galaxies, QX8's loader (`Q8.load_sparc`), every point with
  Vobs > 0. Upsilon_disc = 0.5, Upsilon_bulge = 0.7 at 3.6 um. g_obs = Vobs^2/R, and g_N from SPARC's baryonic
  components at those Upsilons.
  - **Stellar midplane density:** rho_* = (Upsilon_d SBdisk + Upsilon_b SBbul) / (2 z_d), with z_d = 0.196 R_d^0.633
    kpc (QX8's).
  - **Smooth galactic screen:** T = sqrt((dg/dR)^2 + (g/R)^2 + (4 pi G rho_*)^2), from g = g_obs, with dg/dR by
    centred differences in ln R. Then z_A = L*^2 T / c^2 and z_B = L* T / g_obs, and S_gal = S(z).
  - **Granular holes around stars:** S < 1/2 inside d_h around each star.
    - Family A: d_h^3 = sqrt(6) L*^2 G M / (c^2 z_h). This gives the volume fraction f_A = (4 pi/3)(sqrt(6)/z_h) L*^2 G rho_* / c^2.
    - Family B: d_h^3 = sqrt(6) L* G M / (g z_h). This gives f_B = (4 pi/3)(sqrt(6)/z_h) L* G rho_* / g_obs.
    - Neither depends on the stellar mass function. Holes are Newtonian (mu = 1), and f is capped at 1.
  - **Coarse-grained mu (dilute spherical inclusions, mu_in = 1, Maxwell Garnett):**
    mu_cg = mu_s [1 + kappa_f f (1 - mu_s) / (1 + 2 mu_s - f (1 - mu_s))], with mu_s = 1 - S_gal/(1+x).
    - The bracket is kappa_f = 3 (isotropic) and kappa_f = 2.4 (the uniaxial deep-MOND medium seen by a sphere).
    - Both are printed. The word uses kappa_f = 3, the larger shift.
  - **The shift:** solve x mu_cg(x) = g_N/a0 at each point. Delta = log10(g_new / g_law), both footings.
  - **Words per family and footing:**
    - **LAW KEPT** iff max |Delta| <= 0.010 dex over all points;
    - **LAW MOVED** iff the median Delta of any SBdisk tercile (ESM1's split at the frozen points' SBdisk terciles) has
      |median| >= 0.020 dex, the magnitude of ESM1's kill line;
    - **SMALL SHIFT** otherwise.
  - Printed beside: median, 5th and 95th percentile, and the tercile medians.

**Item 1 word, per family:**
- **PASSES** iff 1a REPRODUCES THE LAW, 1b C2 IDENTIFIED, and 1d LAW KEPT on both footings.
- **PASSES WITH A SHIFT** iff 1d reads SMALL SHIFT on either footing and LAW MOVED on neither.
- **MOVES THE LAW (FAILS AT 1)** iff 1d reads LAW MOVED on either footing.
- **FAILS AT 1** iff 1a or 1b fails.

The P9 caveat is printed with the word, not graded: at mu_K != 0 the static limit gains +mu_K^2 Phi (RTS1 [R28]), so
the law holds only at mu_K = 0, as in form B.

## 2. Item 2: Solar System

**2a. Cassini Q2 at the primary field 1.778e-10, both footings, per family.**
- Solver: ARA2's `q2_aqual_new.py` (`SA.Grid()` default, `SA.solve`, `SA.quadrupole`, `SA.q2_si`), the same as CQ2X1.
- Kernel: mu_eff = 1 - S(r, theta)(1 - mu_1(x)), with mu_1 = x/(1+x).
- S is evaluated on the Newtonian point mass plus the uniform external field (a frozen screen), at each face position:
  - |Hess| = sqrt(6) GM/r^3;
  - |grad Phi_N| = sqrt(1/r^4 + eta^2 - 2 eta cos(theta)/r^2) in solver units;
  - the outer boundary uses the unscreened mu.
- Line: Hees 2014, 9.0e-27 s^-2.
- Words:
  - **PASSES** iff |Q2| <= 0.9e-27, a tenth of the line (margin for the frozen screen and the S' terms left out);
  - **FAILS** iff |Q2| >= 9.0e-27;
  - **NOT DECIDED** between.

**2a'. Planetary tail.** Sun alone, spherical. Solve x mu_eff = g_N/a0 at Mars (1.524 AU) and Saturn (9.537 AU) with
the local S. Compare delta g = g - g_N with 1.4e-15 / 7.0e-15 m/s^2 (ARA2 S2).
- **PASSES** iff both are under their bounds on both footings.

**2b. PPN.**
- gamma = 1 is item 3's Phi_N = Psi.
- beta: screened -> GR, printed.
- alpha1, alpha2: the local khronometric a^2 coefficient in BPS form, (M_Pl^2/2) eta a^2, is
  eta_eff = (1/2) d^2[4 a0^2 S J]/da^2 = 2 S(z) / (1+x)^2 at fixed S. It is evaluated at 1 AU per family and footing.
  - alpha1 = -4 eta_eff (X15, beta = 0).
  - **alpha1 PASSES** iff |alpha1| <= 1e-4. This line is the LLR order, from memory and not fetched; the fetched-line
    question is left to the owner.
  - alpha2: X15's formula is singular at beta = 0 (the candidate has no K_ij K^ij term). The word is **CARRIES G9's
    beta = 0 STATUS** with eta_eff printed, or **ALPHA2 UNDEFINED, NONZERO eta** if eta_eff > 1e-20 at 1 AU.

**2c. LLR and binary pulsars, order of magnitude.**
- eta_eff at the Earth-Moon system and in a double neutron star (separation 1e9 m, M = 2.8 Msun), per family.
- The alpha-term correction to neutron-star structure: 2 pi G alpha rho / c^2 at rho = 5e17 kg/m^3.
- Order lines, from memory and not fetched: alpha1-hat ~ 1e-5, alpha2-hat ~ 1e-9.
- Words: **BELOW BY >= 10^3**, **BELOW**, or **ABOVE**.

**Beside item 2:** K(Q) at P9 without rule 6 is JDB1 Case A, BOUNDED: OUTSIDE by about 1e7. This is carried and
charged to item 5, as RTS1 and the G8 package charge it to G0.

**Item 2 word, per family:**
- **PASSES** iff 2a PASSES, 2a' PASSES and alpha1 PASSES.
- **FAILS AT 2** iff 2a FAILS or 2a' or alpha1 fails.
- **NOT DECIDED** otherwise.

## 3. Item 3: lensing

Use 1a's reduction with S general and alpha > 0.
- **PHI = PSI AT O(GM) HOLDS** iff the O(eps) Psi equation is lap(Psi - Phi_N) = 0 with no S, S', J or alpha term.
- Otherwise **SLIP AT O(GM)**, with the term printed.

Information: the O(eps^2) Psi source, printed symbolically, and its order a0 r / c^2.

## 4. Item 4: DOF and stability

**4a. Structure.** In unitary gauge, a_i = d_i ln N and a_0 = N^i d_i ln N (RTS1's A_m = -h_m^n d_n l).
- S(z) and (D.a)^2 then contain N, d_i N, d_i d_j N, h_ij and d_k h_ij, with no time derivative.
- sympy checks that the expressions built from a generic N(t, x), h_ij(t, x) carry no d_t.
- **3 DOF (UNITARY GAUGE, STRUCTURAL)** iff no time derivative appears, so N stays auxiliary and DOF1's count of 3
  carries. Otherwise **COUNT OPEN**.

**4b. Linear PN.** X3/X14's `disp`, copied from GDS1 (which copied X14B 106-126 at 9180e3f7ec), with:
- C2: pois_factor = 1 + alpha k^2;
- S's leading term: Hm -> Hm / S0, S0 in (0, 1], because J -> S0 J makes W -> S0 W(P/S0).

Read at mu_K = 0 and at P9, on Minkowski (rho0 = 0, M_theta = 1) and on a zero-charge M_theta > 1 background.

Words, by GDS1's rules:
- **NO GHOST** / **GHOST** (from the term's energy sign and the root count);
- **GRADIENT STABLE** / **GRADIENT UNSTABLE**: omega^2 < 0 at some real k on a background where the adopted action has
  omega^2 >= 0.
- Also: whether any sign changes relative to S0 = 1.

RGR1's (a) word is imported and printed beside, if it has landed.

**4c. Covariant safety of D a.** D a holds third derivatives of the clock outside unitary gauge. Whether its extra
solutions are instantaneous (non-propagating) modes is **NOT DONE** here, declared in advance. It would need a
covariant Dirac analysis that DOF1 does not have either. It carries G8c's instantaneous-constraint status by analogy
only, and the word stays NOT DONE.

**Item 4 word, per family:**
- **PASSES** iff 4a reads 3 DOF and 4b reads NO GHOST, with no gradient instability beyond form B's own at S0 = 1.
- **FAILS AT 4** iff either fails.
- 4c NOT DONE is printed with the word and does not block it.

## 5. Item 5: rule 6 from K(Q)

- **(i) Form B's K(Q) at P9:** carry RTS1 [R23] and JDB1 Case A.
- **(ii) General shift-symmetric K(Q)** (a barotropic irrotational dust): carry JCL1's member-sense closure, doors H1
  (FLH1), H8 (OUT1's 533-1621 / 576-1756 km/s) and H10 (CKC1).
- **(iii) sympy:** does S or the alpha term enter the clock's shift current except through a, that is, form B's
  rho_Q structure?
- **NOT PRODUCED (CARRIED)** iff (iii) finds no new term in the current beyond form B's. Otherwise **OPEN: NEW TERM**,
  named, with no word on the cluster rows.
- The cluster rows (QX18 +0.210 / +0.189 dex, QX20 X-COP +0.467 / +0.435) are printed as targets only.

## 6. Item 6: rule 5, "counted once"

**NOT PRODUCED** iff no term of the candidate refers to a system's thermal state, its infall history or a 5.41 share
per infallen baryon. This is checked by listing the action's terms. The shift current's conservation is rule 2, which
form B already has. Otherwise **OPEN**.

## 7. Item 7: GW speed

- sympy: expand 4 a0^2 S(z) J(x) and -2 alpha (D.a)^2 to O(eps^2) in a TT wave h_xx = -h_yy = eps gamma(z_coord).
  The background has a = (a_x, 0, a_z) constant and a constant tidal background Da0. Extract the coefficient of
  eps^2 gamma'^2 against GR's.
- Bound |c_T^2 - 1| by its maximum over z, with |dS/dw| <= 4 e^-2 at w = z^2 = 1/2 for this shape, at:
  - a galaxy (x up to 100, z ~ 1 at most);
  - the Sun's z = 1 shell per family;
  - a cluster (x ~ 0.3).
- The alpha term: print its h^2 coefficient without derivatives (a mass term, not c_T).
- **PASSES** iff the local max of |c_T - 1| <= 7e-16 (GW170817's upper side, from memory: -3e-15 <= dv/c <= +7e-16),
  on both footings and in both families.
- **FAILS LOCALLY** otherwise, with the path-averaged value printed beside.

## 8. Final word

One of:
- **CANDIDATE PASSES ITEMS 1-7.** Some family passes 1-4 and 7, and items 5 and 6 read PRODUCED. Not expected.
- **FAILS AT <item>.** Every family fails some item among 1-4 and 7. The word names each family's first failing item.
- **REDUCES TO FORM B + <what is new>, still needing rules 5/6.** Some family passes 1-4 and 7 (PASSES WITH A SHIFT
  counts as passing; 4c NOT DONE does not block), and items 5 and 6 read NOT PRODUCED. "What is new" names that
  family's S and the C2 term.

## 9. Controls (all must pass; the lane says GRADER FAILED otherwise and prints the words beside)

- **K1:** S = 1, alpha = 0, K = 0 gives the law (1a), with the J coefficient a0^2/(4 pi G) = a0^2/K (RTS1 Legendre) and
  the inversion of [R29].
- **K2:** S = 1 in the 2a solver reproduces CQ2X1:
  - q_zz 0.2642 canonical / 0.2221 alt, within 1e-3;
  - Q2 3.114e-26 / 3.480e-26 within 1e-3.
- **K3:** S = 0 gives Newton, |q_zz| <= 1e-6.
- **K4:** GDS1's KA1, KA2 and KA3 are reproduced in this lane's copy of disp.
- **K5:** 1d at S = 1, f = 0 gives Delta = 0 at every SPARC point (max |Delta| <= 1e-12).
- **K6:** alpha's point-mass solution, Phi_N = -(GM/r)(1 - e^{-r/l}), satisfies 1b's equation symbolically.

## 10. MUTATE twin

`--mutate`, exit 1 required, with words changed:
- (m1) the J coefficient is (M_Pl^2/2) 2 a0^2. K1 must FAIL, because the law is not reproduced.
- (m2) the screen is inverted, S -> 1 - S, in 1d and 2a. K2 and K3 must FAIL, because the inverted screen is no longer
  S = 1 or 0 where the control sets it, and the item 2 words change.

## 11. By-hand expectation (written now, before any number)

- **1a:** the law, because the candidate at S = 1 is form B at gamma_L = 0 after eliminating P. 1b: C2 with s = +1.
- **1d:**
  - A: z_A ~ 1e-9 in galaxies and the holes reach only ~81 AU around a Sun-like star, so LAW KEPT.
  - B: f_B ~ 0.7 % at the Sun's radius and up to ~6 % in LSB outer discs, so Delta ~ -0.005 to -0.04 dex, lowering g.
    The expected reading is SMALL SHIFT or LAW MOVED in the low-SBdisk tercile. Uncertain.
- **2a:**
  - A screens only r < ~81 AU ~ 0.01 r_M, inside the solver's inner boundary. Q2 ~ unscreened 3.1e-26, so FAILS.
  - B screens to ~0.3 pc ~ 9 r_M. Q2 ~ 3e-26 (r_e/R_s)^3 ~ 1e-29, so PASSES.
  - 2a': both pass. alpha1: both pass (eta_eff ~ 1e-15 at most for A, ~0 for B).
- **3:** HOLDS.
- **4:** 3 DOF. Signs unchanged for S0 > 0, so the words are form B's and C2's.
- **5 and 6:** NOT PRODUCED.
- **7:** PASSES (A ~ 0; B <~ 1e-16).
- **Expected final:** FAILS AT 2 for A, and for B either PASSES WITH A SHIFT -> "REDUCES TO FORM B + family-B screen +
  C2, still needing rules 5/6", or MOVES THE LAW -> FAILS AT 1.

## 12. Lean

- `CAN1.lean` decides the word logic on the printed numbers, as rational instances: thresholds -> words -> final word.
  It must exit 0.
- `CAN1_MUTATE.lean` plants a reversed inequality, and must exit 1.

## 13. Run

- Commands: `OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN1_candidate_covariant_action/can1.py [--mutate]`.
- The heavy part (2a) runs about 12 AQUAL solves at ~15 s each. It is preemptible: each solve's result is written to
  `parts/` as it lands and reused on a rerun.
