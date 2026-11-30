# HZN1 RESULT: published horizon / entropic / inertia mechanisms for a0, graded against the record

**Lane word: NO HORIZON MECHANISM PASSES G1-G4.** The nearest is H2, Hossenfelder's covariant emergent gravity with
Verlinde-matching. It PASSES G1 (kappa 0.507) and G3 (it has a covariant Lagrangian). G2 and G4 are NOT EVALUABLE: no
a0(z) formula is printed and there is no perturbation calculation. That is "nearest", not a candidate.

Criteria: CRITERIA.md, frozen and committed alone (483707c0d9) before any script. Its sha256 is in CRITERIA_SHA256.txt
(2026-11-30T02:37:45Z). Script hzn1.py; output hzn1.out and hzn1.json, exit 0. Known answers KA1-KA6 pass and twins
MT1-MT3 bite. Amendments and POST HOC notes are in AMENDMENTS.md. kappa = 1/2 and 5.41 FITTED. Cold dark energy is a
gravitating field component, never a particle. Footings never pooled. Adopts nothing.

## Words table

G2 words all carry "[FRAGILE: MDZ1's brackets span both words]".

| id | mechanism | G1 coefficient | G2 a0(z) | G3 covariant eq. | G4 CMB z 1100 | G5 lensing = dynamics | G6 clusters | G7 refutations |
|---|---|---|---|---|---|---|---|---|
| H1a | Verlinde 2016, as printed (c H0 / 6) | PASSES (0.583) | FAILS (flat as printed, pull +5.29; H(z) reading -2.11) | NO EQUATION | NO EQUATION | NO EQUATION (assumed) | FAILS (X-COP, Ettori 2017) | yes, listed |
| H1b | Verlinde 2016, sec. 8.2 (c H_Lambda / 6) | PASSES (0.482) | FAILS (flat, +5.29) | NO EQUATION | NO EQUATION | NO EQUATION (assumed) | FAILS (X-COP, Ettori 2017) | yes, listed |
| H2 | Covariant EG + Verlinde-matching (1.05 c H_Lambda / 6) | PASSES (0.507) | NOT EVALUABLE (no formula; flat +5.29, event horizon +2.76, c H -2.11 all fail) | PASSES | NOT EVALUABLE | NOT EVALUABLE | FAILS (bare-law line) | Verlinde's apply to its limit |
| H3a | Milgrom 1999, eqs. 8-9 (2 c H_Lambda) | FAILS (5.79) | NOT EVALUABLE (both readings fail) | NO EQUATION | NO EQUATION | FAILS (modified inertia) | FAILS (bare-law line) | record line |
| H3b | Milgrom 1999, eqs. 10-11 (c H_Lambda) | FAILS (2.89) | NOT EVALUABLE (both readings fail) | NO EQUATION | NO EQUATION | FAILS (modified inertia) | FAILS (bare-law line) | record line |
| H4a | Gibbons-Hawking reduced wavelength (c H_Lambda / 2 pi; k03) | PASSES (0.461) | FAILS (flat, +5.29) | NO EQUATION | NO EQUATION | NO EQUATION | FAILS (bare-law line) | none found |
| H4b | the same with H0 (c H0 / 2 pi) | PASSES (0.557) | FAILS (flat +5.29; H(z) -2.11) | NO EQUATION | NO EQUATION | NO EQUATION | FAILS (bare-law line) | none found |
| H5 | McCulloch MiHsC / QI (2 c^2 / Theta) | FAILS (3.50; paper's Theta 3.56) | FAILS (H(z) -2.11; fixed Theta +5.29) | NO EQUATION | NO EQUATION | FAILS (modified inertia) | NOT EVALUABLE | yes, listed |
| H6 | Brodie 2026 entropy sharing (c H0 / 6) | PASSES (0.583) | FAILS (+5.29 / -2.11) | NO EQUATION | NO EQUATION | NO EQUATION | FAILS (bare-law line) | record audit |
| H7 | future event horizon as IR length | NOT EVALUABLE (no coefficient) | FAILS (+0.204, pull +2.76) | NO EQUATION | NO EQUATION | NO EQUATION | FAILS (bare-law line) | none |

No mechanism passes G4. Only H2 passes G3. Every scaling's G2 slope fails the MUSE line: flat +5.29, event horizon
+2.76, and c H(z) -2.11, which misses by 0.11 sigma (AMENDMENTS PH3).

## Coefficients on both footings (G1, from hzn1.out)

kappa_can = a0 / (c sqrt(G rho_DE)) and kappa_alt = a0 / (c sqrt(G rho_crit)). Each footing's own value is 1/2. The
record's cosmology is H0 67.4 and Omega_Lambda 0.685. The record's measured kappa_can is 0.417 +- 0.095, so the 2 sigma
band is [0.227, 0.607]. A ratio is marked MATCHES when it is within the 9.47 % BTFR floor.

| id | a0 (m/s^2) | kappa_can | kappa_alt | a0 / 9.3603e-11 (canonical) | a0 / 1.1312e-10 (alt) |
|---|---|---|---|---|---|
| H1a, H6 | 1.0914e-10 | 0.5829 | 0.4824 | 1.166 DIFFERS | 0.965 MATCHES |
| H1b | 9.0328e-11 | 0.4824 | 0.3993 | 0.965 MATCHES | 0.799 DIFFERS |
| H2 | 9.4844e-11 | 0.5065 | 0.4192 | 1.013 MATCHES | 0.838 DIFFERS |
| H3a | 1.0839e-09 | 5.7888 | 4.7911 | 11.58 DIFFERS | 9.58 DIFFERS |
| H3b | 5.4197e-10 | 2.8944 | 2.3955 | 5.790 DIFFERS | 4.791 DIFFERS |
| H4a | 8.6257e-11 | 0.4607 | 0.3813 | 0.922 MATCHES | 0.763 DIFFERS |
| H4b | 1.0422e-10 | 0.5566 | 0.4607 | 1.113 DIFFERS | 0.921 MATCHES |
| H5 (record H0) | 6.5483e-10 | 3.4971 | 2.8944 | 6.996 DIFFERS | 5.789 DIFFERS |
| H5 (Theta 2.7e26 m) | 6.6574e-10 | 3.5555 | 2.9427 | 7.112 DIFFERS | 5.885 DIFFERS |

Exact forms (sympy): c H_Lambda / 2 pi gives sqrt(6) / (3 sqrt(pi)) = 0.460659. c H_Lambda / 6 gives
sqrt(6 pi) / 9 = 0.4824. c H0 / 6 gives sqrt(6 pi) / (9 sqrt(Omega_Lambda)). 2 c H_Lambda gives 4 sqrt(6 pi) / 3. A
horizon coefficient on H_Lambda carries no Omega_Lambda. On H0 it carries 1/sqrt(Omega_Lambda), which is why each H0
form matches the alt footing and each H_Lambda form matches the canonical one.

## G2 a0(z) slopes (CSA1's own MUSE weights, no fit)

| scaling | slope per unit z | MUSE pull (0.4262 +- 0.0806) | MSA1 pull (-1.42 +- 0.74), reported |
|---|---|---|---|
| sqrt(rho_DE(z)), Lambda (= CSA1's Lambda row, KA4) | 0 | +5.29 | -1.92 |
| future event horizon 1 / R_e(z) | +0.204 | +2.76 | -2.19 |
| c H(z) | +0.597 | -2.11 | -2.73 |
| form B's histories (CSA1, not recomputed) | 0.003-0.056 | 4.6-6.2 | |

What the record's numbers say: on MUSE-DARK the c H(z) scaling is nearest and the flat one furthest. On MSA-3D the
order is reversed. Both are labelled NO VERDICT in the record (MDZ1, MSA1), so neither scaling is favoured.

## Per mechanism

**H1 Verlinde 2016 (arXiv:1611.02269, read: eqs. 1.5-1.7 and sec. 8.2).**
- The formula is a0 = c H0 and a_M = a0 / 6 in d = 4. H0 is the present-day value, held constant because the paper
  assumes the universe is dominated by dark energy.
- Sec. 8.2 adds that a0 "should actually be defined in terms of the dark energy density" (H1b). H1b is the only
  published horizon coefficient that tracks sqrt(rho_DE) by the author's own word.
- The paper says it will not attempt the full relativistic equations, and calls the CMB, large-scale structure and
  the cosmological evolution open questions.
- Its apparent dark matter is an estimate for isolated spherical systems in a dark-energy-dominated universe. At
  z = 1100 that premise fails by 1.6e-9 in density share (AMENDMENTS PH1). This is the outside model's point, and
  Verlinde states it himself.

**H2 Covariant emergent gravity (Hossenfelder 2017, arXiv:1703.01415; Hossenfelder and Mistele 2018,
arXiv:1803.08683; read: secs. 3-6 and 3-4).**
- There is a covariant Lagrangian with a massive vector "imposter" field that couples to baryons, so G3 passes.
- The covariant solution has an integration constant that "should be treated as a free parameter" (2017, sec. 6).
- The 2018 paper fixes L by Verlinde-matching, 1/L = 1.05 sqrt(Lambda / 3) at Omega_Lambda 0.7. In the authors'
  words the argument "lacks rigor", and it gives 0.96e-10 (KA6 reproduces 0.948e-10 on the record's H0).
- The static limit is g = g_B + sqrt(a0~ g_B), a different interpolation from the record's law, with the same deep
  limit.
- The FRW solution has no baryons, and perturbation theory is named as the next step. So G4 is NOT EVALUABLE: the
  equation exists and the calculation does not.
- The redshift dependence is said to come through the horizon size and to be "small". No formula is printed, so G2 is
  NOT EVALUABLE. Every bracketing scaling fails the MUSE line.
- The coefficient sits 1.3 % from the canonical footing. That is the closest of any mechanism here, and it rests on
  the matching postulate.

**H3 Milgrom 1999 (astro-ph/9805346, read: eqs. 8-11 and the text after them).**
- The construction is 2 pi (T - T_Lambda) = a mu^(a / a0^), with a0^ = 2 (Lambda / 3)^(1/2). In SI that is
  a0^ = 2 c H_Lambda, which reproduces k03's "2 c H_Lambda, excluded". Eq. 10-11 gives c H_Lambda.
- Both are a factor 6-12 too large: kappa 5.79 and 2.89.
- Milgrom says the de Sitter lesson "does not tell us which" cosmological parameter is a0 in a Friedmann universe.
  That is why G2 is NOT EVALUABLE.
- It is modified inertia. The record's line: light follows the baryonic metric, so M_dyn / M_lens = 6.4 is predicted
  in clusters against the observed 1.0-1.3, about 20 sigma (real_research/reviews/mi_lensing_axis_2026.py).

**H4 Gibbons-Hawking reduced wavelength (record k03 and A72-A75).**
- KA1 reproduces kappa 0.460659. It is a coefficient, not a dynamics. The record's A75 calls it an "external
  postulate", because the classical action has no hbar or k_B.
- Its a0 is fixed by Lambda, so it is flat in z and fails MUSE exactly as form B's Lambda history does.
- k03's precision verdict stands: kappa 1/2 and 0.461 are not separable by present data.
- H4b (H0 in place of H_Lambda) is the numerical coincidence Milgrom reviews (arXiv:2001.09729). It is not a mechanism.

**H5 MiHsC / quantised inertia (McCulloch 2012, arXiv:1207.7007, read: abstract and the v^4 equation).**
- The law is v^4 = 2 G M c^2 / Theta, with Theta the Hubble diameter of 2.7e26 m, giving 6.7e-10 m/s^2.
- That is 7.0 / 5.8 times the canonical / alt a0, and 33 sigma from the record's measured kappa.
- The paper says MiHsC violates the equivalence principle. There is no action and no cosmology.
- Renda 2019 (arXiv:1908.01589, read: abstract and conclusions) found "two major flaws" in the derivation.
- The Pioneer anomaly, an early motivation, is accounted for by thermal recoil (Turyshev et al. 2012,
  arXiv:1204.2507, read: abstract).
- No published Solar System test aimed at MiHsC was found in two searches. McCulloch 2017 (arXiv:1703.01179) is said
  in a search summary to leave Solar System consistency open (PROVISIONAL, not read).

**H6 Brodie 2026 (Zenodo 18677307).**
- The rule gives s = c H / 6 and f(a) = a / (a + s), the same coefficient as H1a.
- The record's sol61 audit (2026-09-30) found two things. The entropy one-form eta f(a) dA is not exact
  (d omega != 0). A trace-only covariant completion fails its integrability condition.
- The source leaves its covariant completion unproved. Hence G3 is NO EQUATION.

**H7 Future event horizon (the record's June 2026 file, motivated by Li 2004, hep-th/0403127).**
- There is no coefficient, since the normalisation is chosen.
- KA5 reproduces the June table to 0.01: R_e(0) = 1.150 c / H0, and the ratios are 1.086 / 1.201 / 1.471 at z 0.5 /
  1 / 2.
- Its a0(z) slope is +0.204, pull +2.76. That FAILS MUSE. It is also further from MSA1 than the flat scaling.
- The June file's claim that the event horizon "threads the needle" is not borne out on the record's own MUSE weights.

## G7 published refutations and tests

| source | target | finding | status |
|---|---|---|---|
| Ettori et al. 2017, arXiv:1612.07288 | Verlinde on X-COP (A2142, A2319) | apparent-DM profile shape differs; discrepancies of a factor 2-3 inside 200 kpc; agreement only near R500 | READ (abstract) |
| Lelli, McGaugh, Schombert 2017, arXiv:1702.04355 | Verlinde on the RAR | consistent only with substantially lower M/L; predicts radius-correlated residuals that are not observed | READ (abstract) |
| Hees, Famaey, Bertone 2017, arXiv:1702.04358 (PRD 95, 064019) | Verlinde in the Solar System | perihelion advances off by about seven orders of magnitude; the weak-field formula is strongly disfavoured | PROVISIONAL (search summary) |
| Pardo 2017, arXiv:1706.00785 | Verlinde on 452 isolated dwarfs | under-predicts above about 100 km/s and over-predicts below it | READ (abstract) |
| Dai and Stojkovic 2017, arXiv:1710.00946 | Verlinde, internal | the elastic-strain derivation, done consistently, gives Newton, not MOND | READ (abstract) |
| Tamosiunas et al. 2019, arXiv:1901.05505 (JCAP) | Verlinde on Coma and 58 stacked clusters | factor 2 at about 1 Mpc in Coma; strong tension beyond 10 Mpc in the stack | PROVISIONAL (search summary) |
| Brouwer et al. 2017, arXiv:1612.03034 | Verlinde, KiDS x GAMA lensing | agreement in four mass bins, assuming apparent DM lenses like mass on a LCDM background (no lensing equation in EG) | READ (abstract) |
| Brouwer et al. 2021, arXiv:2106.11677 | MOND and Verlinde, KiDS-1000 lensing RAR | agreement overall; early and late types differ by at least 6 sigma, which a property-blind modification cannot give | READ (abstract) |
| Renda 2019, arXiv:1908.01589 | MiHsC / QI derivation | two major flaws; a corrected F(a) | READ (abstract, conclusions) |
| Turyshev et al. 2012, arXiv:1204.2507 | Pioneer anomaly (MiHsC motivation) | thermal recoil; no anomalous acceleration remains | READ (abstract) |
| record, mi_lensing_axis_2026.py (2026-08-08) | any pure modified inertia (H3, H5) | M_dyn / M_lens 6.4 predicted against 1.0-1.3 observed, about 20 sigma | record line |

## Said plainly

The outside model is right on both counts, as far as the published literature goes.

Horizon mechanisms are where an a0 tied to the dark energy most naturally comes from. Four published constructions put
the coefficient within the record's measured kappa: Verlinde's c H / 6 on either H, Hossenfelder-Mistele's matched
1.05 c H_Lambda / 6, and Gibbons-Hawking's c H_Lambda / 2 pi. A fifth, c H0 / 2 pi, is a coincidence with no mechanism
behind it. The best of these, the matched covariant emergent gravity, lands at kappa 0.507. Milgrom's own de Sitter
construction and McCulloch's quantised inertia miss by factors of 3 to 12.

But none has a cosmological equation that has been solved:
- Verlinde says the CMB is beyond his paper.
- Hossenfelder's covariant version has an FRW background without baryons and no perturbations.
- The rest have no covariant equation at all.

So no horizon mechanism reaches the CMB at z = 1100. That epoch is the one place where the record's 5.41 is fixed, and
there the de Sitter horizon is not the universe's horizon.

Every horizon scaling of a0(z) fails the MUSE slope on the record's weights. The flat scaling misses by 5.3 sigma, the
event horizon by 2.8 and c H(z) by 2.1. The MSA-3D discs point the other way, and both records are NO VERDICT.

A horizon origin would explain why no local action derives kappa = 1/2. It does not supply one, and it would hand back
the cold share and the CMB unsolved. Nothing here derives kappa, and nothing here is adopted.

## Limits

- Triage of the published forms only. No new solution of any mechanism's equations was attempted (light compute).
- H2's G2, G4 and G5 could become evaluable with a perturbation calculation of the covariant theory with baryons. That
  calculation is not in the literature read here, and it is the one open door this lane names.
- The 1.05 factor in H2 is read from the paper's text at Omega_Lambda 0.7 and applied unchanged at 0.685 (PROVISIONAL
  to that extent).
- Graded only by name, not read in full: Ho, Minic and Ng 2010 (adds a dark-matter particle, outside the ground rules),
  Klinkhamer and Kopp 2011, Smolin 2017, Pikhitsa 2010. Two refutations are PROVISIONAL (search summaries).
- Grafting H4a's 0.461 onto the record's v3s action is the record's own theory with another kappa. That is k03's
  precision question, not a horizon mechanism, and it is not graded here.
- G6's "bare-law line" is the record's own cluster residual for a law without a cold component, not a new cluster test.
- Lean: none was needed. The only algebra, the kappa identities, is checked in sympy inside hzn1.py.

## Files

- closure_2026_11_30/HZN1_horizon_mechanisms_triage/CRITERIA.md, CRITERIA_SHA256.txt (frozen first)
- closure_2026_11_30/HZN1_horizon_mechanisms_triage/hzn1.py, hzn1.out, hzn1.json
- closure_2026_11_30/HZN1_horizon_mechanisms_triage/AMENDMENTS.md (A1 implementation; PH1-PH3 POST HOC)

kappa = 1/2 and 5.41 FITTED. Cold dark energy is a gravitating field component, never a particle. Footings never pooled.
Adopts nothing.
