# HOLD1 INVENTORY: what the record holds for a holding mechanism that ties a0 to Lambda (2026-12-06)

> kappa = 1/2 is FITTED and stays FITTED. 5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11 m/s^2 against
> rho_DE; alt a0 = 1.1312e-10 m/s^2 against rho_crit). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating
> field component, never a particle. This lane adopts nothing and changes no gate word.

Written before FROZEN_CRITERIA.md and before any candidate script. Read-only everywhere outside this folder.

## 0. The owner's words (verbatim, 2026-12-06, about 13:50 UTC)

- "keep pushing for a breakthrough to derive kappa to 1/2"
- Asked "Do you want the next lane spent on a holding mechanism that ties a0 to Lambda, at low odds, or held for the
  RV read?", the owner answered: "Spend the lane".

## 1. The target in the forms used here

a0 = kappa c sqrt(G rho_DE); rho_DE = Lambda c^2 / (8 pi G); so I1 = a0^2 / (c^4 Lambda) = kappa^2 / (8 pi), and
kappa = 1/2 <=> I1 = 1/(32 pi) (KDL1 C5, Lean `KDL1.lean`). Equivalent speed form used in this lane:
**a0 / sqrt(G rho_DE) = kappa c**, i.e. the speed built from a0 and the vacuum's gravitational rate must be c/2.

## 2. The coordinating session's three-step argument, and where the record stands on each step

1. "kappa needs c": CFG893 (`campaign_fresh_gravity/CFG893_kappa_from_cold_energy_structure/README.md`) shows
   {a0, G, rho} have no dimensionless combination; galaxy inputs give a0 / (G rho^(2/3) M_b^(1/3)) and a0 / (G rho L*);
   the c-free cold-energy system is invariant under S_lambda (x -> lambda x, M -> lambda^3 M, a0 -> lambda a0 at fixed
   density and time), so any c-free balance returns a0 proportional to M_b^(1/3) or holds for every a0. To be checked
   here with the full list of the theory's lengths (L*, 1/mu_K) and with the rule set (rules 5, 6, v*), not only the
   cold-energy dynamics CFG893 used.
2. "c meets a0 and Lambda only at the horizon, where the action's clock free-falls": KDL1 C3 (static slicing: law
   sector energy diverges as 2 pi a0 / (H K eps), regular only at a0 = 0; the action's own de Sitter solution is the
   cosmological slicing with A = 0) and C7 (clock wall: Israel leaves (Delta_l, R) free; natural point 5.789). To be
   checked here quantitatively: at what scale can a law-regime system (|A| <= a0) have speeds of order c?
3. "G0 FAILS; the galaxy regime rests on rules": RTS1 `FORM_B_RELATIVISTIC_THEORY.md` sections 4-6 (rules 5, 6 are
   rules, not solutions; G0 FAILS; at P9 the static weak limit reduces to the law only at mu_K = 0). Taken from the
   record, not re-derived.

## 3. What the record holds, per candidate of the brief

### H1, rule-level over-determination
- Rules (RTS1 section 4, verbatim there): rule 2 one conserved charge, X = 5.41 per unit baryons FITTED; rule 4 the
  law; rule 5 "A halo is made of the charge its region brought", a hot system holds 5.41 times its baryons; rule 6 the
  law's own halo, unscaled, inside the third caustic R_3, below v*(z).
- v*: `closure_2026_11_13/CJ1_candidate_completion/COMPLETED_FORM.md` lines 34-52: v*(0) = a0 / (10 (1 + X) H0) =
  668.5 / 807.9 km/s, "an algebraic speed intersection, not a derivation of a transition"; it equates the 200c virial
  relation v_200^3 = 10 G q M_b H (q = 1 + X) with the law's flat speed v^4 = G M_b a0. The same-radius ratio is 1 at
  v_200 = q v* / (q - 1).
- R_3: "0.535 R_fold today, 0.47-0.51 at z 2.2-4.4", "a lane's construction (FLD1's shells), not derived from the
  action" (RTS1 section 5; FLD1 in `fable52_push/FLD1_fold_reach/`; its shell ODE is Newtonian: M_X, U(y) = a0 y/(a0 - |y|)).
- CFG893 R5-R7 (supply / catchment / turnaround matching): MASS-DEPENDENT, exponent 1/3. R6: supply fixes x_* = r_*/r_M,
  an identity in a0.
- FBC1 (`closure_2026_11_20/FBC1_form_b_whole_theory_certificate/RESULT.md` rows 7-8): hot-branch halo amount; the
  candidate rule 6 speed intersection.
- Caustic radii: the record uses FLD1's numerical shells (R_2 / R_fold = 0.68, R_3 / R_fold = 0.535 at z = 0, RRG1 KA3).
  No closed-form secondary-infall caustic radii are used on the record for rule 6; this lane uses the record's ratios
  as given and does not import outside values.

### H2, the law as an output of a one-scale clock sector
- KDL1 C6 (b = r a0^2 / K: 3.545, 4.342; rational r reaches sqrt(2 pi/3), 5.789): do not repeat.
- KDL1 C1 line c (known answer, KAV1 R3): W = p^2/(2K) + p^3/(3 K a0) + ...; J(A) = (a0^2/K)[u - ln(1 + u)].
- Ledger: K154 (single-field AQUAL in dark-energy units, parameter-free shapes give kappa = 1, MISS), K151 (monotone
  scale-free kernels cannot carry the amplitude), K813 (one-scale scalar; F0 unfixed), K738 (Zhao 2008 switch
  rho c^2 ~ a0^2 / (8 pi G), kappa^2 = 8 pi, 5.013, MISS), K747 (pi bookkeeping for one-scale media).

### H3, a held clock joined to the cosmological clock
- RMF1 junction set (`closure_2026_12_05/RMF1_junction_conditions_and_moving_front/RESULT.md` lines 30-58): [tau] = 0;
  [J.N] = 0; Bernoulli [h + w^2/2] = 0; J-P met identically; Israel with the only surface layer a dust-like
  polarization skin with zero surface stress; [T_mn N^m] = 0 without a layer. SHR1: "the harness has no a0".
- KDL1 C7 (pure-tension clock wall, menu, 5.789); ledger K497 (two-sided Israel junction of a MOND wall with the
  vacuum: needs sigma = (4/3) a0 / G, nothing supplies it); membrane rows K008, K089, K144, K149, K365, K562.
- KDL1 C2 line 6: the SdS static operator's degenerate surface is the a0-free turnaround (3 G M / Lambda)^(1/3).

### H4, the localised-source normalisation
- KDL1 C5: pi-weight rule; only G in place of K with q = 1/4 gives 1/2 (premise A, KFP1 P1 + P2).
- Ledger: K843 (premise screen, 16 candidates incl. per-steradian coupling), K810 (per-steradian mass gap: "the 4pi
  stays on the source"), K725 (point-source Green response in a matrix model), K182 / K746 (string / line sources:
  Nambu-Goto active density 0), K433 (pi-free horizon area: Milgrom r = 1, excluded).

### Holding mechanisms already graded (headlines read; none ties a0 to Lambda)
- JCL1 sections 5, 7, 9: the joint is closed in the member sense; four results hold whatever the term (law and supply
  are one structure; one length mu_K; the switch has a fixed price 5.7-242 x the infall energy; no energy flux).
  Reopening needs a term outside the family that sources the law without the charge, holds two lengths, pays the
  switch and carries energy away.
- FCL1 (form C closed, member sense), CKC1, PMX1, MSE1 (held halos and edges: about the cold charge's placement; their
  RESULT files carry a0 only as the law's input; none outputs kappa), NIS1 (L* stays fitted), X14B (gates P1-P6;
  P4 = 3 DOF), RMF1 (above), SHR1 (no a0 in the harness), OCT1 today (NONE; Pi = D_i P^i).
- None of these lanes treats the vacuum as setting the holding scale. That is the gap this lane tests.

### Own-candidate rows already on the ledger
- "Largest held system" type: the a0 = 2 c H_Lambda family K171, K191, K324, K457, K461 (all 5.79, MISS); a0 = c H
  readings K203, K361 (2.894); the HT pi-parity (L4 / LN5 / CFG263).
- Jeans / stiffness holding: K104 (vacuum Jeans frequency is 0), K346 (Jeans-scale reading 1/sqrt(pi)), K595 (the
  stiffness term's own vacuum: TRADE with L*), JCL1 [N39] (the dust's Jeans wavenumber is exactly mu_K).

## 4. What I sketched by hand before writing the criteria (disclosed; not blind)

- The dimensional point: with lengths L* and 1/mu_K and the speed c, a mass-free a0 from (G, rho_DE) needs one of them;
  only c gives an O(1) coefficient (L*, 1/mu_K need coefficients ~1e4-1e13). Expected H1 word: TRADE (v*) / NEWTONIAN.
- v* / c = kappa sqrt(3 Omega_Lambda / (8 pi)) / (10 q): expected TRADE of kappa for v*.
- H2: an analytic one-scale function of A^2 / Lambda gives even powers only, so the deep-law |A|^3 needs a
  non-analytic term whose coefficient is free; natural coefficients reach 2.894, 0.4607, 5.789, 5.013. Expected MENU.
- H3: [T_NN] = 0 with no stressed layer forces the held clock's W(P) to vanish at the junction, i.e. the
  zero-acceleration radius, which exists for every a0. Expected identity / NEWTONIAN.
- H4: point and line sources are pi-free in G, uniform volumes are pi-free in K; the Hubble-sphere mass at the Hubble
  radius gives sqrt(2 pi / 3). Expected CONDITIONAL (premise A).
- A law-regime system (|g| <= a0) moving at c must be larger than c^2 / a0 = Z R_Lambda (Z = 5.79 at kappa = 1/2),
  i.e. outside the de Sitter static patch. This is a candidate result for step 2 of the argument, not yet computed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
