# HZN1 frozen criteria: a triage of published horizon / entropic / inertia mechanisms for a0

Written and hashed before any script or graded number. A triage, not a derivation. kappa = 1/2 and 5.41 FITTED.
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.

## 0. The question

An outside model (Gemini "Neon") proposed that if a0 proportional to sqrt(rho_DE) is fundamental, its likeliest origin is
the cosmological horizon (a de Sitter length L_Lambda proportional to 1/sqrt(G rho_DE), a Gibbons-Hawking temperature,
an acceleration c^2/L_Lambda), not a locally polarizing vacuum, and that no horizon approach has a working cosmological
equation, least of all at z = 1100. HZN1 grades the published horizon / entropic / inertia mechanisms against the record
on gates G1-G7, and says whether any passes G1-G4.

## 1. The record's cosmology and footings (inputs, not fitted here)

- H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.685, flat, Omega_m = 0.315, radiation neglected below z 1.3 (kappa_closure/k03
  lines 27-30; deepseek_push/THE_HORIZON_EQUATION.md line 7; neon_push/01_THEORY.md 1.2). G = 6.674e-11,
  c = 2.99792458e8, Mpc = 3.0857e22 m.
- rho_DE = Omega_Lambda 3 H0^2 / (8 pi G); rho_crit = 3 H0^2 / (8 pi G); H_Lambda = H0 sqrt(Omega_Lambda).
- Canonical footing a0 = 9.3603e-11 m/s^2 = (1/2) c sqrt(G rho_DE). Alt footing a0 = 1.1312e-10 = (1/2) c sqrt(G rho_crit)
  = c H0 / sqrt(32 pi / 3).
- Implied kappa of a mechanism on each footing's definition: kappa_can = a0_mech / (c sqrt(G rho_DE)),
  kappa_alt = a0_mech / (c sqrt(G rho_crit)). Each footing's own value is 1/2. Reported separately, never pooled.
- The record's measured kappa (on the rho_DE definition, one H0 convention): 0.450 +- 0.073 (BTFR), 0.58 +- 0.18
  (distance-free), combined 0.417 +- 0.095 (CFG493; STANDING.md lines 400-405).
- a0(z) data as the record holds them: MUSE-DARK (Ciocan et al., arXiv:2604.22613) weighted ln-slope 0.4262 +- 0.0806
  per unit z on bins z 0.502 / 0.824 / 1.046 / 1.274 with CSA1's weights (closure_2026_11_19/CSA1_.../csa1_late.py
  lines 121-126); MDZ1's own label NO VERDICT (its brackets span both words). MSA-3D JWST discs slope -1.42 +- 0.74
  (canonical), MSA1 label NO VERDICT, "shape row has no power". Form B's histories 0.003-0.056 (CSA1 RESULT line 30).

## 2. Mechanisms graded (formulas as read from the texts before freezing; section 6 says where)

| id | mechanism | a0 it gives (deep limit g = sqrt(a0 g_N), i.e. v^4 = G M a0) |
|---|---|---|
| H1a | Verlinde 2016 emergent gravity (arXiv:1611.02269), as printed | a_M = c H0 / 6 (eq. 1.7 with d = 4; H0 the present-day value, sec. 8.2) |
| H1b | Verlinde 2016, the paper's own suggestion in sec. 8.2 (a0 defined by the dark-energy density) | a_M = c H_Lambda / 6 |
| H2 | Covariant emergent gravity (Hossenfelder 2017, arXiv:1703.01415) with "Verlinde-matching" (Hossenfelder and Mistele 2018, arXiv:1803.08683) | a0~ = c^2 / (6 L), 1/L = 1.05 sqrt(Lambda/3) at Omega_Lambda 0.7: a0~ = 1.05 c H_Lambda / 6 |
| H3a | Milgrom 1999 de Sitter Unruh modified inertia (astro-ph/9805346), eqs. 8-9 | a0^ = 2 c H_Lambda |
| H3b | Milgrom 1999, eqs. 10-11 (a dT/da) | a0 = c H_Lambda |
| H4a | Gibbons-Hawking / Unruh reduced wavelength on the de Sitter horizon (record k03, A72-A75) | a0 = c H_Lambda / (2 pi) |
| H4b | The same with H0 (the "2 pi a0 = c H0" coincidence, e.g. Milgrom 2020, arXiv:2001.09729) | a0 = c H0 / (2 pi) |
| H5 | McCulloch MiHsC / quantised inertia (arXiv:1207.7007; MNRAS 2007) | v^4 = 2 G M c^2 / Theta, Theta = Hubble diameter = 2c/H0: a0_eff = c H0 (record H0); the paper's own number 6.7e-10 also reported |
| H6 | Brodie 2026 two-horizon entropy sharing (Zenodo 18677307; audited in sol61_push/HORIZON_SHARING_RESULTS.md) | s = c H / 6 with H = H0 |
| H7 | Future event horizon as the IR length (record's real_research/THE_EVENT_HORIZON_DOOR.md, motivated by Li 2004, hep-th/0403127) | a0 proportional to 1 / R_e(z); no coefficient |

Other horizon proposals found and not graded separately (named in RESULT limits): Ho-Minic-Ng 2010 ("MONDian dark
matter", adds a dark-matter particle: outside the record's ground rules), Klinkhamer-Kopp 2011, Smolin 2017, Pikhitsa 2010
(coefficient-level ideas without a cosmology in the abstracts seen; not read in full).

## 3. Gates, lines and words

Words per mechanism per gate: PASSES / FAILS (with the line) / NO EQUATION (the published mechanism has no equation for
the gate's quantity) / NOT EVALUABLE (an equation exists but the solution the gate needs is not published and is beyond
this lane's light compute, or the reading is ambiguous). A reading split (a / b) is graded per reading.

- **G1 the coefficient.** PASSES if a0_mech lies within 2 sigma of the record's measured a0, i.e. kappa_can within
  0.417 +- 2(0.095) = [0.227, 0.607]. Reported beside it, per footing: a0_mech / a0_footing and the word MATCHES
  (within the record's BTFR mass-budget floor, 9.47 %, k03 P1) or DIFFERS. A mechanism with no fixed coefficient:
  NOT EVALUABLE.
- **G2 a0(z).** The mechanism's predicted ln a0(z) is put through CSA1's weighted ln-slope (same bins and weights; no
  fit to data). PASSES if |0.4262 - slope| / 0.0806 <= 2, FAILS otherwise; every G2 word carries "[FRAGILE: MDZ1's
  brackets span both words]" because the record's own label for the MUSE comparison is NO VERDICT. The MSA1 slope
  (-1.42 +- 0.74) pull is reported, not graded (MSA1: no power). Scalings: sqrt(rho_DE(z)) with Lambda is flat
  (slope 0); c H(z) with E(z) = sqrt(0.315 (1+z)^3 + 0.685); 1/R_e(z) computed numerically. A mechanism whose
  epoch-dependence is not stated: NOT EVALUABLE, with both bracketing readings reported.
- **G3 covariant field equation.** PASSES if the published mechanism has a generally covariant action or field
  equation from which its a0 law follows in the static weak-field limit. NO EQUATION otherwise.
- **G4 the CMB at z = 1100.** PASSES if the mechanism, with a published cosmological perturbation calculation,
  supplies a pressureless component not coupled to photons at about 5.2-5.4 x omega_b (CSA1: 5.214 +- 0.058 H0 free;
  5.410 / 5.412 tied), the record's CMB1-3 line. NO EQUATION if there is no cosmological equation; NOT EVALUABLE if a
  covariant theory exists but no perturbation calculation is published.
- **G5 lensing = dynamics.** PASSES if the mechanism gives light bending from the same enhanced field as dynamics, by
  a derivation. FAILS if light follows the baryonic metric while dynamics is enhanced (the record's line:
  real_research/reviews/mi_lensing_axis_2026.py, modified inertia predicts M_dyn/M_lens = 1/f_bar = 6.4 in clusters
  against 1.0-1.3 observed, about 20 sigma). NO EQUATION if lensing is assumed, not derived.
- **G6 clusters (X-COP).** FAILS on a published X-COP (or equivalent hydrostatic-cluster) test reporting a shape or
  level failure; for a mechanism that only supplies the a0 law, the record's bare-law cluster residual (STANDING.md,
  section 4 table: "Residual is real, ~50-71% covered with no new particle") is the line and the word is FAILS.
  NOT EVALUABLE if the mechanism's cluster prediction differs from the bare law and is not published.
- **G7 published refutations.** Listed with arXiv ids, each marked READ (abstract or text read in this lane) or
  PROVISIONAL (read only from a search summary). No word; a list.

**Lane word.** NO HORIZON MECHANISM PASSES G1-G4 if no mechanism (reading) has PASSES on all of G1, G2, G3, G4.
ONE CANDIDATE (name, CANDIDATE only) if exactly one does; CANDIDATES (names) if more. If no mechanism passes all four
but some pass G1 and G3, that is reported under the lane word as "nearest", not as a candidate.

## 4. Known answers (must reproduce, or the lane stops)

- KA1 k03 / A75: kappa = sqrt(8 pi / 3) / (2 pi) = 0.460659 (to 1e-6) from H4a's formula.
- KA2 a0 = c H0 / (2 pi) at H0 = 67.4: printed and checked equal to c H0 / (2 pi) by a second route
  (H0 in s^-1 recomputed from km/s/Mpc).
- KA3 the footings: (1/2) c sqrt(G rho_DE) within 0.1 % of 9.3603e-11; c H0 / sqrt(32 pi/3) within 0.1 % of 1.1312e-10.
- KA4 CSA1's Lambda row: a flat a0(z) gives slope 0 and pull 5.29 (to 0.01) with CSA1's weights.
- KA5 H7: a0(z)/a0(0) for the event horizon at z 0.5 / 1.0 / 2.0 within 0.03 of THE_EVENT_HORIZON_DOOR's 1.09 / 1.20 /
  1.47, and R_e(0) within 0.03 of its 1.15 c/H0.
- KA6 H2: a0~ within 10 % of Hossenfelder-Mistele's printed 0.96e-10 (their H0 differs from the record's).

## 5. Wrong twins (must bite)

- MT1 for H1b and H4a (which claim the dark-energy scaling): replace sqrt(rho_DE(z)) by H(z). Bites if the G2 slope
  moves by more than 2 x 0.0806.
- MT2 drop the 2 pi in H4a: kappa must leave KA1's value by more than a factor 6.
- MT3 Milgrom 1999 read with a0 = (Lambda/3)^(1/2) in place of a0^ = 2 (Lambda/3)^(1/2) in eqs. 8-9: kappa must
  halve (a check that the factor 2 is carried).

## 6. Priors and what had been seen before freezing

- Read in full or in part before freezing: Verlinde 2016 abstract, eq. 1.5-1.7 and sec. 8.2 (pdftotext of the arXiv
  PDF): a0 = c H0, a_M = a0/6, H0 the present-day value, a0 "should actually be defined in terms of the dark energy
  density", the CMB "beyond the scope", no relativistic equations (sec. 1 line near "will not attempt"). Hossenfelder
  2017 intro, sec. 5.2 and 6: covariant Lagrangian; integration constant "treated as a free parameter"; FRW with no
  baryons; perturbation theory left for later. Hossenfelder and Mistele 2018 sec. 3-4: a0~ = 1/(6L), Verlinde-matching
  1/L = 1.05 sqrt(Lambda/3), 0.96e-10, redshift dependence "small". Milgrom 1999 eqs. 8-11. McCulloch 2012 abstract and
  eq. for v^4 (Theta 2.7e26 m, 6.7e-10). Renda 2019 abstract and conclusions. arXiv abstracts of 1612.07288,
  2106.11677, 1702.04355, 1706.00785, 1710.00946, 1612.03034, 1703.01179, 1204.2507, 2001.09729; search summaries only
  for 1702.04358 (Hees, Famaey, Bertone) and 1901.05505 (Tamosiunas et al.).
- Mental arithmetic before freezing (not graded): Verlinde-H0 kappa about 0.58, CEG about 0.51, GH 0.461, MiHsC about
  3.5, Milgrom 1999 about 5.8; the c H(z) slope on the MUSE bins about 0.6 (pull about -2.1, near the line).
  These priors are stated so that the G1 and G2 lines are seen to have been chosen before the exact numbers.
- Prior record work and its standing: k03 (2026-09; kappa 0.461 "4 FAIL of 4 (data cannot separate)") and STANDING
  A72-A75 (an "external postulate", a rival of kappa = 1/2) are reused as KA1 only. deepseek_push/THE_HORIZON_EQUATION.md
  (2026-09-16) rewrites kappa = 1/2 as a0 = c H_Lambda / Z; it is the record's identity, not a mechanism, and is not
  graded. real_research horizon files (June 2026) are claims to check: THE_EVENT_HORIZON_DOOR's a0(z) table is used
  only as KA5; NATIVE_CONSEQUENCES_HORIZON_INERTIA and TOE_EMERGENT_HORIZON are programmes, not graded.
  sol61 HORIZON_SHARING (2026-09-30) audited Brodie's rule (non-integrable entropy one-form, no covariant closure);
  its result is used in H6's G3. fable L83 is about a scalar mode's near-horizon strong coupling in another candidate,
  not about a0's origin; not used. What HZN1 adds: one table placing all published horizon mechanisms on the same
  gates with the record's cosmology, the a0(z) slope of each through CSA1's own weights, and the literature verdicts.
- Compute: numpy only, one process, nice 10. Lean: none planned; the only algebra is kappa = coefficient /
  sqrt(3/(8 pi)) type identities checked in sympy inside the script. If a step turns out load-bearing, that is an
  amendment.
- Numbers read from a paper are PROVISIONAL unless read from the paper's own text; section 6 says which.
