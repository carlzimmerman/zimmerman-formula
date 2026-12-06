PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA4 criteria: is the superfluid scale = the dark-energy scale more than a coincidence?

Frozen 2026-12-06 (UTC), committed alone before any script or computed number. Departures are appended below, each
committed alone before use. Both footings (canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2), never pooled.
kappa = 1/2 and 5.41 stay FITTED. POST HOC, information only. A pass is not an adoption. No gate word of the
framework changes. Inside this folder the 5.41 x baryon component is called the dark medium.

## The owner's words

A pasted third-party text noted that in a two-phase superfluid dark medium a0 = alpha^3 Lambda_s^2 / M_Pl, and that
the Lambda_s needed is close to rho_Lambda^(1/4) (a few meV), calling it a coincidence the model does not explain.
The owner's answer, verbatim (2026-12-06, about 18:45 UTC): "dig into the coincidence because its probably not".

The owner's condition of 2026-12-06 (closure_2026_12_06/OWNER_DECISION_2026-12-06b_PARTICLE_RULE_AND_UNLIKE_BARYONS.md),
verbatim: "you can drop never a particle if you need to.." / "but it must be unlike barynoic matter".

## The question

POSTULATE Lambda_s^4 = rho (the superfluid scale is the dark-energy scale). Does that one identification make the
record's other fitted numbers come out, or does it contradict them? A coincidence is shown to be more than one only
by over-determination: more numbers reproduced than put in.

## The model (derived in step 1 with sympy; nothing quoted from memory is used unchecked)

Condensed-phase phonon Lagrangian, hbar = c = 1, M_Pl the REDUCED Planck mass (8 pi G)^(-1/2):
L = (2 Lambda_s (2 m)^(3/2) / 3) X sqrt|X| - alpha (Lambda_s / M_Pl) theta rho_b, X = theta_dot - m Phi_N - (grad theta)^2/(2 m).

Step 1 derives: (i) n = dP/dX at rest, rho = m n, P(rho) (expected rho^3 / (12 Lambda_s^2 m^6)), c_s^2 = dP/drho;
(ii) the static equation, its spherical solution in the gradient-dominated regime, the force on baryons
alpha Lambda_s grad(theta) / M_Pl and the a0 it implies, with the convention stated (reduced vs unreduced Planck
mass); (iii) the ideal Bose gas condition n lambda_dB^3 >= zeta(3/2), lambda_dB = sqrt(2 pi) hbar / (m sigma),
written as m < m_*(rho, sigma), m_*^4 = (2 pi)^(3/2) hbar^3 rho / (zeta(3/2) sigma^3); (iv) the breakdown radius r_b
around a point mass M by two criteria: B1 the superflow |grad theta| / m reaching the sound speed (Landau), and B2 X
changing sign (gradient term equal to the rest chemical potential at the ambient density). Both are given; if they
coincide the script shows it with sympy.

## Inputs, pinned (units stated)

- c, G, H0 = 67.4 km/s/Mpc, Omega_L = 0.6847 (canonical) and 1.0 (alt): EQN1_facts.json (pin 5aec09fa8e, sources
  closure_2026_11_20/VNT1_oort_comets_form_b/vnt1.py:7-10). rho_can = 5.8424e-27, rho_alt = 8.5329e-27 kg/m^3
  (EQN1_facts.json lines 561, 571). a0 = kappa c sqrt(G rho), kappa = 1/2 (vnt1.py:9).
- K_min = 1.585e-6 (canonical) / 1.0e-6 (alt) (km/s)^2 kpc^6 Msun^-2 in P = K_min rho^3 (rho in Msun/kpc^3):
  closure_2026_11_06/QX28_superfluid_two_phase/qx28.out lines 12 and 20; qx28.json per_foot K_min. R = 5.562.
- PA2's windows and Jeans line: particle_path_a/PA2_local_phase_rule/RESULT.md section 1 and 3 (G3 [5.252, 5.556) /
  [5.356, 5.762) eV; G5 [0.0092, 3.423) / [0.0186, 3.423) eV; G4 none; diagnostic 2.0 / 2.7 eV; line 0.646 Mpc
  comoving = 0.42/h with h = 0.65; lambda_J with K_min 4.31 / 1.1e3 / 4.21e5 and 3.42 / 874 / 3.34e5 Mpc).
- v*(0) = 668.5 / 807.9 km/s: closure_2026_12_06/HOLD1_holding_mechanism_tie_a0_to_lambda/LEDGER.md line 17 (CJ1);
  v* is the record's dividing circular speed v_200 (LEDGER.md line 51).
- L* = 25 pc as run, floor 21.7 / 22.9 pc: closure_2026_12_05/RTS1_relativistic_theory_specification/
  FORM_B_RELATIVISTIC_THEORY.md lines 20, 59, 154.
- Third caustic: R_3 = 0.535 R_fold today (FORM_B_RELATIVISTIC_THEORY.md line 159), a lane construction with no
  single absolute number.
- QX28's TF radii at M_b 1e11: 142 / 131 kpc (qx28.out line 15 canonical, line 23 alt).

## The identification on each footing (frozen reading)

Lambda_s^4 = the footing's own density rho c^2 (rho_DE canonical, rho_crit alt), so that a0 = kappa c sqrt(G rho)
is read with the same rho. The alt footing with Lambda_s^4 = rho_DE (Omega_L 0.6847) is reported as a variant only.
(This reading is needed for alpha^3 = kappa / sqrt(8 pi) to hold on both footings, as the brief asks.)

## Steps and frozen comparison points

1. Lambda_s in meV per footing (energy density in eV^4 via hbar c = 1.973269804e-7 eV m and 1 eV = 1.602176634e-19 J,
   checked a second way through the Planck units). alpha from a0 with the derived formula; check alpha^3 = kappa /
   sqrt(8 pi) (with any derived extra factor carried); alpha with the unreduced Planck mass too. Word on alpha:
   TRADE (a free coupling traded for kappa) unless a later step constrains it.
2. m from K_min = 1 / (12 Lambda_s^2 m^6) (after unit conversion); sensitivity m ~ K_min^(-1/6). Compare with PA2's
   windows (INSIDE / OUTSIDE by factor). Condensation at m: MW-like point rho = 1e7 Msun/kpc^3, sigma = 156 km/s;
   cluster point rho = 1e5 Msun/kpc^3, sigma = 1000 km/s. Word per point CONDENSED / NORMAL with m_*/m.
3. Predictions with nothing left to adjust:
   (a) transition dispersion sigma_c(rho) where m = m_*; circular-speed equivalent V_c = sqrt(2) sigma_c, at the
       PRIMARY density rho_med = (5.41/6.41) x 200 rho_crit (the medium's share of the mean density inside r_200),
       against v*. Reported also at QX28's rhoX = 184.19 Msun/kpc^3 and at 1e7 Msun/kpc^3.
   (b) r_b around 1 Msun at the PRIMARY ambient density 1e7 Msun/kpc^3, against L* = 25 pc; around 1e6 Msun the same
       (no record number: NOT COMPARABLE). Context: the radius sqrt(G M / a0) where Newton equals a0.
   (c) c_s and the self-gravitating Thomas-Fermi (n = 1/2 polytrope) radius of a MW-like condensate of mass
       5.562 x 1e11 Msun; c_s at 1e7 Msun/kpc^3. Against QX28's 142 / 131 kpc (which includes baryons).
   (d) comoving Jeans length of the condensed medium at the cosmic mean at z = 10, 100, 1089, against 0.646 Mpc,
       using PA2's / QX28's cosmic corner (Omega_d h^2 0.1196, H0 65) so the line is like for like.
   Words: MATCHES (within a factor 2) / OFF BY (factor) / NOT COMPARABLE (why).

   Sketched by hand before freezing (stated): c_s^2 = 3 K rho^2, the TF radius and lambda_J depend on K_min ONLY,
   not on how K splits into Lambda_s and m. So (c) and (d) are labelled K-ONLY: they test the inherited EOS, not the
   identification, and are not counted as matches or contradictions of it. (d) is then PA2's P3b by construction.
   I also had already seen QX28's printed Lambda m^3 = 2.0e-5 / 2.5e-5 eV^4 (qx28.out lines 19, 27), so the rough
   size of m (a few tenths of an eV) was known by hand before freezing. The abundance 5.41 is left to initial
   conditions in this model (NOT COMPARABLE). The third caustic has no counterpart in an equilibrium condensate and no
   single record number (NOT COMPARABLE).

4. The count and lane word (frozen rule). Inputs: the postulate, kappa (fixes alpha), K_min (fixes m). Counted
   outputs: the identification-dependent comparable items, (a) at the primary density and (b) for 1 Msun.
   - MORE THAN A COINCIDENCE: both MATCH and none of the counted items is off by more than 10.
   - CONSISTENT BUT NOT OVER-DETERMINED: nothing counted is off by more than 10, fewer than two match.
   - CONTRADICTED: any counted item off by more than a factor 10 (name it and the factor).
   - NOT DECIDED: a counted item cannot be computed.
   The K-ONLY items are reported with their factors and a second line says what the word would be if they were
   counted; that line is not the lane word.
5. Alternative reading: Lambda_s free, fixed by K_min and PA2's diagnostic mass (2.0 / 2.7 eV) and by the PA2 G3
   window centre (5.40 / 5.56 eV); the factor Lambda_s / rho^(1/4) per footing.
6. Owner's condition: list every property used; MEETS THE CONDITION / FAILS THE OWNER'S CONDITION.

## Checks

- Known answers first: P(rho) from the Lagrangian (sympy), a0 SI value from kappa and rho reproduces 9.3603e-11 /
  1.1312e-10 to 1e-4, unit conversions two ways (direct hbar c, and via Planck units) agree to 1e-6, the ideal Bose
  T_c of helium-4 3.13 K, c_s from K in (km/s) agrees with the natural-unit c_s to 1e-6.
- Every script has --mutate: plants an error (exponent or factor), detects it, exits non-zero.
- Every number verified in SI independently of the natural-unit route.

## Wording

Never "confirms", "supports", "rules out", "proves", "favours", "closes". kappa = 1/2 and 5.41 FITTED; nothing
derived; POST HOC. A pass is not an adoption. Adopts nothing.

## Departures (append-only)

(none)
