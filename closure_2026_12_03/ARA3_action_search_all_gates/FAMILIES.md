# ARA3 — families: who computes which (dated lines; FROZEN_CRITERIA.md section 2)

> The Gaia DR4 wide-binary fit carried NO registered label when this was written.

- 2026-12-02 21:15 UTC. Families A (isotropic external-field response) and B (modified inertia) are computed in the lead
  session's lanes, `closure_2026_12_03/ARA3_isotropic_external_field/` and `closure_2026_12_03/ARA4_modified_inertia/`
  (decision 2026-12-02n). This lane's own A and B agents were stopped before writing anything. Their verdicts enter this
  lane's gate table only after this lane re-runs or re-derives their numbers.
- 2026-12-02 21:15 UTC. The lead also runs a DR4 shape test (`ARA5_dr4_shape_test/`, post hoc) and form B's screen moved
  shorter (`ARA6_form_b_screen_moved/`). The latter enters this search as family S at a post hoc length, gated by G1
  (Cassini) and G6 (outer globular clusters) like any other.
- Computed here: E (distance-screened second field; start from Babichev, Deffayet & Esposito-Farese 2011, arXiv:1106.2538),
  F (AeST / TeVeS two-field limit), N (khronon non-stationary response), the G6 row for Arm A's kernel, a red team of the
  lock, and an independent blind re-derivation of ARA2's numbers.
- 2026-12-02 about 21:25 UTC. **Family B (modified inertia): DEAD at G5, lensing consistent with dynamics** (the lead's
  lane `closure_2026_12_03/ARA4_modified_inertia/RESULT.md`, local commits 071a5c1e27 criteria and 66e622c1af result).
  - Re-read here: the lane's RESULT first paragraph; the record's own number at `PREREGISTRATION_DR4.md` lines 833-836
    (M_dyn/M_lens = 6.44 against 1.0-1.3, about 21 sigma) is on its lines at 8231835034.
  - Also FAILS G0 (no local covariant action; time-nonlocal by Milgrom 1994) and G13 (clusters).
  - PASSES G1 (no phantom density, no quadrupole).
  - Its registered wide-binary numbers (1.1582 radial / 1.1617 magnitude canonical, 1.1964 / 1.2007 alt) are arithmetic
    against an unlabelled fit, not support.
  - Kept for the search: the Solar System passes because the response depends on the body's own total acceleration, not
    on a potential.
- 2026-12-02 about 21:35 UTC. **POST HOC information from the lead's DR4 shape test** (`closure_2026_12_03/ARA5_dr4_shape_test/RESULT.md`,
  local commits 8e9cb98433 criteria, d7a7e0faa8 results; statistical errors only, no registered weight).
  - Measured r_b, 2-30 kAU in seven bins: +0.031 to +0.104, a small excess rising slowly.
  - Arm A's shape (QUMOND route) predicts 0.15-0.26 beyond 7 kAU: chi2 37.5 / 74.5 for 7 bins.
  - The isotropic version is worse (62.7 / 111.9).
  - A switch-off inside r_s fits best at r_s = 8 kAU, the grid top.
  - Newton times a constant 1.044, the kind of factor unseen companions give, fits at chi2 5.1.
  - **Tension recorded, not resolved:** this lane's frozen G2 is Arm A's registered band. A form fitted to the DR4 shape
    would read FAILS at G2 as frozen. The shape stays information beside the gates; no gate is changed after the data.
- 2026-12-02 about 21:45 UTC. **POST HOC information from the lead's AST1 lane** (`closure_2026_12_03/AST1_astra_ideas_against_dr4/RESULT.md`,
  local commits 29a77d5f76 criteria, d3103553ef results).
  - One fixed screen length cannot serve both wide binaries and outer globular clusters: 0.050 / 0.048 pc half-screens a
    1.25 Msun pair at 10 kAU, and at that length outer globulars pay Delta chi2 +18.9 / +21.2.
  - A mass-scaled screen would need p about 0.45. A Vainshtein radius (p = 1/3) and native stiffness (p < 1/4) sit where
    FN6's DR4 seal reads EXCLUDED on canonical. **p is carried as a gate-relevant number for families S and E.**
  - A kappa-tied per-system length xi = r_M / 2 has no free parameter, but the Sun and most pairs fall below the
    Amendment 14 Solar-System floor. It enters as a row of family S.
  - The DR4 excess depends on pair mass (low-mass half larger, +0.061 +- 0.019 at fixed separation). That is predicted
    by neither an acceleration-keyed law nor a fixed screen, and is what a noise or contamination systematic would give
    (lead lane DR4NZ1 running). **The size of the excess to be explained is UNCERTAIN downward; no screen is tuned to
    the current bins.**
- 2026-12-02 about 21:55 UTC. **THE REGISTERED WIDE-BINARY LABEL EXISTS: UNDECIDED on both footings**
  (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out`, commit 8dd8f50f84, sha256
  1e8b20a5e18fb6d2...; the R statistic is not yet supplied).
  - Canonical: gamma-hat 1.1375; sigma_fit 0.0475; sigma_sys(b) 0.0412; total 0.0629. Distances +2.19 from Newton and
    +0.38 to Arm A's floor. Robustness (a), (e) and (g2) all UNDECIDED.
  - Alt: 1.1575; 0.0487; 0.0300; 0.0572. Distances +2.75 and +0.60. Robustness (e) SCREENED_EXCLUDED, (a) and (g2)
    UNDECIDED.
  - Neither the screened form nor the bare law is excluded.
  - **Gate G15 for every family therefore reads NOT DECIDED (UNDECIDED).** It is not a pass, so no family can pass
    every gate tonight and the name of decision 2026-12-02m cannot be earned while this label stands.
- 2026-12-02 about 21:55 UTC. **Family A (isotropic external-field response): DEAD at G2** (the lead's lane
  `closure_2026_12_03/ARA3_isotropic_external_field/RESULT.md`, pushed; first line re-read here).
  - G1 passes: Q2 is about 1e-3 of the bound with a smoothing length >= 0.3 pc.
  - gamma_v through the frozen estimator is 1.23-1.33, above Arm A's band on both footings.
  - Post hoc, its bin shape is disfavoured (chi2 62.7 / 111.9).
  - Kept as a tool: a Lagrangian that removes Q2.
- 2026-12-02 about 21:55 UTC. **Family S at a post hoc shorter length: DEAD at G3 (planets) and G6 (outer globular
  clusters)** (the lead's lane `closure_2026_12_03/ARA6_form_b_screen_moved/RESULT.md`, pushed).
  - DR4's bins want v3s's Lstar about 0.09 pc.
  - Mars needs Lstar >= 9.98 pc; the anomaly at the fitted length is 1.27e4 times Mars's bound.
  - Outer globulars need >= 21.68 / 22.85 pc.
  - The Amendment 14 chain's filter length is 2.7 / 2.4 times below its Solar-System floor.
- 2026-12-02 about 22:10 UTC. **The once-only R statistic: R = 1.1033 +- 0.1590 (435 pairs), UNDECIDED.** The registered
  label is unchanged, UNDECIDED on both footings, and every registered step of the wide-binary chain is complete
  (lead's message; the release-day session's files).
- 2026-12-02 about 22:10 UTC. **POST HOC: the noise lane** (`closure_2026_12_03/DR4NZ1_noise_inflation/RESULT.md`,
  pushed).
  - Gaia's stated errors give about 5 % of the excess: NOISE NEGLIGIBLE.
  - The excess is carried by the low-mass half: r_b +0.077 +- 0.014 below 1.25 Msun, against +0.014 +- 0.012 above,
    which reads close to Newton.
  - The difference persists at fixed separation (+0.061 +- 0.019) and at fixed s / r_M (+0.053 +- 0.020), and the excess
    rises with (proper-motion error x distance) / v_circ.
  - An acceleration-keyed law predicts no mass dependence at fixed s / r_M, and a fixed-length screen none at fixed
    separation.
  - **Every surviving family must state its mass dependence. The pooled excess is not presented as a target for a law of
    gravity without saying that the high-mass half of DR4 reads close to Newton.**
- 2026-12-02 about 22:30 UTC. **POST HOC: the hidden-companion diagnostics** (`closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/RESULT.md`,
  pushed; frozen word MIXED).
  - The excess tracks astrometric quality inside the registered cut. By terciles of the pair's larger RUWE it is
    +0.010 +- 0.015 in the cleanest third against +0.110 +- 0.018 in the top third.
  - It is larger for stars over-luminous for their colour and for M-dwarf pairs, and pairs with known multiples read
    +0.139.
  - **The pooled 1.14-1.16 is not used as the amplitude a law of gravity must produce. The cleanest third reads close to
    Newton with an error near 0.08.**
  - The word is MIXED: no single added velocity fits the bins, the mass split and the trend together, and RUWE also
    responds to calibration.
- 2026-12-02 about 22:45 UTC. **Family N (khronon non-stationary response): DEAD at G2, Newtonian.**
  (`famN_khronon_nonstationary/RESULT.md`; its three scripts re-run here: identical output apart from timing lines, all
  checks pass, and the twins T1, T2 and T3 each produce their FAIL lines.)
  - With ARA2's couplings (beta = lambda = 0) the phantom density is a charge carried by the clock's irrotational flow,
    which responds at about 0.33-0.35 km/s at r_M.
  - The Sun and every wide binary move through it at >= 220 km/s (Mach 630-1100). That strips the phantom from both:
    - the moving Sun's |Q2| is <= 0.013 of the Park bound (an estimate with stated margins, not the gate's solver);
    - moving binaries keep <= 1.4e-4 of Arm A's static boost: Newtonian, so G2 FAILS.
  - No single suppression factor serves both: G1 needs <= 0.16 and G2 needs >= 0.85.
  - Post hoc, the bins go to Newton's chi2 27.65.
  - **Consequence for ARA2.** Its S3 FAIL and its row W (Arm A's band) describe a system at rest in the clock frame,
    within about 0.3 km/s. For the real, moving Sun and binaries its own equations give Newtonian binaries and a Solar
    System inside the bound (estimates). The red team's critical findings 1 and 2 are therefore upheld; ARA2's documents
    are revised accordingly.
  - Health findings on the static branch (reported, not gated):
    - the longitudinal coefficient changes sign above 3.187 a0;
    - the phantom density is negative in a belt across the Galactic field, which breaks Flanagan's stability condition.
  - Open: couplings beta, lambda > 0 (a transonic window needing a 3-D time-dependent solve).
- 2026-12-02 about 23:05 UTC. **Gate G6 (outer globular clusters) for Arm A's kernel: FAILS on both footings**
  (`gateG6_outer_globulars/RESULT.md`).
  - Re-run here: 10/10 checks pass. The output is identical apart from timing and one warning line, and the twin bites
    (B1, B3, B4).
  - Excluded in 9 of 9 cells per footing: dchi2 4.83-20.79 canonical, 6.12-22.66 alt.
  - Not robust in the weakest cell (MF-slope prior, E_hi): f_b = 0, E-V or a segregated tracer bring it under 3.84.
  - Pal 4 and Pal 14 drive it. Arm A needs Pal 4 at Ups_V about 0.11-0.17, against a counted-star floor of >= 0.32.
  - The sharp mu_10 fails G6 too. G6 kills one-field acceleration-keyed kernels in the deep regime, not the boost as
    such.
- 2026-12-02 about 23:05 UTC. **Family N as a candidate in its own right** ("the bare law self-screened by motion",
  the lead's suggestion): **DEAD at G8, health, whatever the frame.**
  - Carried by a dynamical clock, Arm A's kernel violates the clock-inertia condition (yq)' >= 0 (the record:
    `real_research/reviews/THE_THEORY_AS_IT_STANDS_2026-09-22.md`, table at lines 270-276; 243/243 cells: "a direction
    with C < 0 is a ghost or a tachyon ... nu_RAR and mu_exp both violate it").
  - Family N's own computation on ARA2's action finds the clock's longitudinal coefficient changing sign at 3.187 a0,
    with local growth inside that radius (`famN_khronon_nonstationary/RESULT.md` line 162).
  - The galaxy-frame question is therefore not reached. ARA2's H1 and H2 PASSES were overclaims and are corrected to
    FAILS.
  - What survives as a piece: motion through the clock field screens local systems with no added length, for kernels
    that meet (yq)' >= 0. Form B's simple law meets it, which is what makes v3s healthy at rest; Arm A's nu_RAR does not.
- 2026-12-02 about 23:35 UTC. **Family E (second field screened around each mass): DEAD at G1 or G0, every member.**
  (`famE_distance_screening/RESULT.md`; its seven scripts re-run here with identical output, and the twins of e0, e1,
  e2 and e5 produce FAIL lines.)
  - Members and where each dies:

    | member | screen scaling | dies at |
    |---|---|---|
    | E1, BDE11 Galileon k-mouflage (Babichev, Deffayet & Esposito-Farese 2011) | M^(1/4) | G1; also an unstable screen |
    | E1c, cubic Galileon | M^(1/3) | G1, with G2 inside the band; also superluminal radially |
    | E2, k-mouflage | M^(1/2) | G1 and G2 (1.096 / 1.114) |
    | E3a, Newtonian-field key without an action | — | G0 (no action); Newtonian binaries |
    | E3b, the same key as a real action | — | G1, the tide returns: 8.0-10.8x Park |

  - **The core finding.** A screen at r_s << 0.3 r_M only changes how the externally made tide continues inward.
    Vainshtein and k-mouflage screens are stiffer radially than tangentially and enhance the tide; the isotropic-key
    suppression holds only without an action.
  - Post hoc, against the bins: E3a's window predicts zero excess (chi2 27.6), and E1c matches Arm A's chi2.
  - G6 holds for every member: outer globulars are unscreened at every scanned radius.
- 2026-12-03 about 00:30 UTC. **Family F (AeST m_x -> 0 / TeVeS two-field limit carrying nu_RAR): DEAD at G1 for every
  healthy member, at G8 above f_G = 0.96755** (`famF_two_field_limit/RESULT.md`).
  - Re-run here: famF_derive and famF_kernel are identical and their twins D1, K1 and K2 bite. The two-field Q2 solve is
    being re-run.
  - Q2 rises with the share f_G carried by the scalar: 6.13x / 6.89x Park at f_G -> 0, up to 22.0x / 27.3x at 0.96. The
    scalar sees a weaker external field and responds more anisotropically. That refutes the earlier remark that a
    two-field split could at most halve Q2.
  - At f_G = 1 the scalar's carrier z = y/(e^sqrt(y) - 1) peaks at y = 2.54, so ellipticity is lost near every mass (H2).
  - Post hoc, the members nearest the DR4 bins are the ones failing G1 worst and G2.
- 2026-12-03 about 00:30 UTC. **The clusters / CMB additions table** (`cluster_cmb_additions/TABLE.md`, 33 rows, 287
  citations; its verifier re-run here reads every excerpt on its line and reproduces the table).
  - The smallest no-particle addition carrying the CMB peaks is one cold component of 5.41 times the baryons.
  - The closest to passing clusters and the CMB together is form B, which still FAILS:
    - the outer cluster shear (+4.41 statistical, about +3.0 to +3.5 with systematics);
    - the groups;
    - the weak-lensing amplitude (row 25);
    - KiDS pooled points and four dwarf / UDG systems.
  - Form B's X-COP and Bullet rows are NOT DECIDED, and its halo is placed by rule 6, not constructible in its family
    (JCL1).
  - The record's own scoped statements: FINAL_THEORY section 4 (no term in reach reconciles the CMB, clusters and
    galaxies) and JCL1 line 14. Both are in the member sense, not theorems over every term.
- 2026-12-03 about 01:30 UTC. **Family K re-opened under the registered DR4 result (ARA7 engine, 14 kernel-only draws:
  mu_2, mu_3, mu_4, mu_5, mu_10, beta-QUMOND 2.5 and the original mu_exp, one-field AQUAL and QUMOND-type): every draw
  DEAD, 12 first at G1 and 2 (mu_10) at G6** (`../ARA7_mutation_search_two_readings/engine/RESULT.md`).
  - Calibration 8 / 8 cases and 7 / 7 tool checks; planted twins H0 and G3 caught. G1 for mu_5 and mu_exp re-run here
    with ARA2's solver, independently of the engine's wiring: 0.637x / 1.271x and 4.115x / 5.224x Park, equal to the
    engine.
  - Only mu_10 passes G1 on both footings (0.19x / 0.50x); it is Newtonian at wide-binary separations (G2 FAILS), fails G6
    9 / 9, and loses to nu_RAR on SPARC (`STANDING.md` line 386 at HEAD).
  - Against the registered label, UNDECIDED: no kernel is excluded (gamma-hat crosses neither the screened line 1.1887 /
    1.1716 nor the law-first line 0.9727 / 1.0201). G15 NOT DECIDED for every draw.
  - Post hoc only: the original mu_exp's unscreened gamma_v (1.035 / 1.071) lies nearest the cleanest RUWE third (-0.46 /
    -0.12 sigma); it fails G1 at 4.11x / 5.22x and G3.
- 2026-12-03 about 01:30 UTC. **Where the search stands:** no action passes every gate; the name is not earned. The
  owner-facing summary is `../CLOSING_STATEMENT.md`; form B's full-gate table is `formB_full_gates/TABLE.md` (9 PASSES,
  6 FAILS, G15 NOT DECIDED).
