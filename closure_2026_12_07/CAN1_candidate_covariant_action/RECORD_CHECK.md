# CAN1 record check (written before any CAN1 number; pin 4fd80dc279)

A TEST lane. It adopts nothing. kappa = 1/2 and 5.41 are FITTED. Form B (RTS1), rule 6 and P9 stay ADOPTED. The
footings are never pooled (canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2). Cold dark energy is a gravitating
field component, never a particle.

Lane id CAN1 checked free at the pin: `ls closure_2026_12_07/` and `git log --oneline -20` show no CAN1, and no
tracked `.md` file uses the id.

## The candidate, as proposed in chat (a candidate, not a result)

    S[g, Phi] = ∫ d^4x sqrt(-g) [ (M_Pl^2/2) ( R + 4 a0^2 S(L*^2 grad_perp a) [x - ln(1+x)] - 2 alpha (grad_perp . a)^2 ) + K(Q) ]

- Q = sqrt(-(grad Phi)^2), u_mu = -grad_mu Phi / Q, a_mu = u^nu grad_nu u_mu, x = |a| / a0.
- S is a gradient screen meant to carry the Solar System screen.
- K(Q) is a shift-symmetric dust sector meant to give the cold component (the proposer's "rule 6").
- alpha is a Horava-type UV regulator.
- The proposer claims Phi = Psi, 3 DOF, rule 5 from S and rule 6 from K(Q).

Here Phi is the clock field (the record's khronon tau), not the Newtonian potential. Below, "Phi_N" and "Psi" are the
metric potentials.

## What the record already holds, term by term

1. **The law term is form B's J term.** RTS1 section 2 and its audit (section 9) give
   max_P [P.A - W(K|P|)] = (a0^2 / K)[u - ln(1 + u)], with u = |A| / a0 and K = 4 pi G.
   With M_Pl^2 = 1 / (8 pi G), (M_Pl^2 / 2) 4 a0^2 = a0^2 / (4 pi G) = a0^2 / K. So the candidate with S = 1, alpha = 0
   is form B with the stiffness off (gamma_L = 0) after P is eliminated. P enters algebraically, so the elimination is
   exact.
2. **The static weak limit of that action is on the record.** RTS1 [R28] reads "Static, weak, gamma_L = 0:
   div[mu(|grad Phi| / a0) grad Phi] + mu_K^2 Phi = 4 pi G rho_b, phi = psi". Then [R29]: "Spherical, mu_K = 0: the law
   g_N = g^2 / (g + a0)". At P9 the dust term's range is about 200 AU, so no static solution yields the law in
   galaxies, and the galaxy regime rests on rules 4 and 6 (RTS1 section 7). The candidate's K(Q), if it is form B's
   2 mu_K^2 (Q - 1)^2 / (4K) at P9, inherits this unchanged.
3. **K(Q) is already in form B:** [R2] mu_K^2 (Q - 1)^2 / (2K), with mu_K = 1e9 per Mpc at P9 [R07]. RTS1 [R23] says
   "Rule 6 alone keeps the cold dark energy out of them" (galaxies and the Solar System at P9). JDB1
   (`closure_2026_12_04/JDB1_dust_band_at_p9_consequences/RESULT.md`) measured the action alone (Case A, no rule 6) in
   the Solar System: the planetary ephemerides are exceeded by about 1e7 times their bounds.
4. **Rule 6 is closed in the member sense.** JCL1 (`closure_2026_11_28/JCL1_joint_closure_statement/`) says "The joint
   is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family." The doors that bear on a
   shift-symmetric dust sector are:
   - H1: FLH1, no constant stiffness keeps the cold part out (caps 2.80-21.46 per Mpc against the forest's 17.0);
   - H8: OUT1, dust pressure would need a sound speed of 533-1621 / 576-1756 km/s;
   - H10: CKC1, "NO CARRIER IN THE CLASS", where the switch costs 5.653-128.6 / 10.62-241.5 times the infall energy,
     and the tidal key misses by +3.92 / +3.88 dex.
   ARA3 (7 completion families) and ARA7 (3,712 draws, whose grammar has "cold dark energy K(Q) at the CMB share")
   died at named gates.
5. **Rule 5 is "counted once" bookkeeping:** "A halo is made of the charge its region brought" [R19], and "(The hot
   branch is a rule, not a solution of the action.)" [R20]. It is not the L* screen. The conserved shift current is
   rule 2, which form B's action already delivers (E3).
6. **The screen in form B** is the P and Pi stiffness with the Pi^6 blend: gamma_L = K L*^2 / 2, L* = 25 pc as run,
   floor 21.7 / 22.9 pc. G1 PASSES (form B Q2 about 1.9e-34). Inside L* the Sun's field is the "Cassini hedgehog"
   (EQUATIONS_IN_ORDER 8.1). SSG1 shows that screened stars sum to the smooth law at first order, because form B's
   response is linear. That linearity is specific to the Pi stiffness. A multiplicative S on J has no such property,
   so the candidate's galaxy-scale static limit is a new question (item 1d).
7. **The unscreened law fails Cassini.** CQ2X1 (`closure_2026_12_07/CQ2X1_cassini_efe_quadrupole/`) gives exact AQUAL
   Q2 at 1.778e-10 of 3.114e-26 (canonical) and 3.480e-26 s^-2 (alt), against Hees 2014's line 9.0e-27. Its solver is
   ARA2's `q2_aqual_new.py`, with lengths in r_M = sqrt(GM_sun / a0) and an inner boundary at 0.01 r_M. Q2 is set near
   r_M, not at the planets (CQ2X1 "CONFIRMED").
8. **Screens keyed elsewhere died before.** ARA3 FAMILIES records:
   - "Family S at a post hoc shorter length: DEAD at G3 (planets) and G6";
   - Mars needs L* >= 9.98 pc (ARA6);
   - "Family E (second field screened around each mass): DEAD at G1 or G0, every member."
   No record lane grades a screen that multiplies J by a function of the tidal tensor grad_perp a. Greps for "tidal
   screen", "gradient screen", "grad_perp" and "grad a" find only JCL1's H10 tidal KEY (CKC1/TDK1). That key is a
   stiffness key for the cold charge, not a screen on the law term.
9. **The alpha term is X14's C2** (`rebuild_2026_10_22/X14_caustic_completion/`): the Poisson factor
   -k^2 (1 + s l*^2 k^2). s = +1 gives PASS-WITH-BOUND and 3 DOF; s = -1 FAILS with a pole. C2 fails X14's caustic
   (fold) task: "sheet kick unchanged". RGR1 (`closure_2026_12_07/RGR1_regulated_clock_fold/`, running at the pin:
   criteria 282acda9b1, D1, D2, no RESULT) re-grades C2 in GDS1's disp, the 1+1D fold and the covariant count, with
   l <= 38.6 um from Lee+ 2020. CAN1 imports RGR1's words if its RESULT lands before CAN1's result is written, and does
   not duplicate them.
10. **The DOF count.** DOF1 (`closure_2026_12_05/DOF1_constraint_analysis_degrees_of_freedom/`) counts form B at 3 in
    unitary gauge (Dirac-Bergmann, linear and nonlinear frozen-coefficient), at mu_K = 0 and P9. It covers no
    regulator.
11. **The rows behind items 2 and 7:**
    - lensing: EQUATIONS_IN_ORDER 7.1, "phi = psi in the static limit: the Psi equation has no source at O(GM)" (V3W W1/W3);
    - c_T: RTS1 [R14], "the tensor principal part is GR's, so c_T = c" (G4, |dv/c| <= 5.1e-32 / 6.2e-32);
    - PPN: ARA3 G9 says alpha1 = alpha2 = 0 at beta = 0. X15's formula alpha2 = eta(eta(1+2beta) - beta)/(beta(2 - eta))
      has beta in its denominator, so the beta = 0 value rests on A22 and C8's estimate;
    - D0PN1 (12-06): form D0's alpha_2 ~ 1/c2, with no slow-motion limit at c2 = 0;
    - planetary anomaly bounds (ARA2 S2): 1.4e-15 m/s^2 at Mars, 7.0e-15 m/s^2 at Saturn.

## What CAN1 adds

- The static limit of the full candidate with a fixed S, including the S' terms.
- What a multiplicative S does at galaxy scales (smooth and granular, around each star).
- Cassini Q2 and the planetary tail with S.
- alpha1 / alpha2 orders with S.
- Phi_N = Psi with S and alpha.
- The PN dispersion with S's leading term and C2.
- c_T with S on a background with a != 0.

Items 5 and 6 are carried from the record unless the candidate's new terms touch the cold charge.

## A dimension note on S's argument

As written, L*^2 |grad_perp a| is already dimensionless (c = 1: a has units of 1/length, its gradient 1/length^2). With
c restored it is L*^2 |grad grad Phi_N| / c^2. The example form handed to this lane, (L*^2 |grad_perp a| / a), has units
of length and is not dimensionless. The criteria therefore fix two families: the literal argument, and the
one-L* repair that keeps the record's "screened inside L* of a mass".
