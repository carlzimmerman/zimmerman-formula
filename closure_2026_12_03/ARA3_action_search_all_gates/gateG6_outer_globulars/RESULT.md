**G6 (outer globular clusters), Arm A's kernel nu_RAR = 1/(1 - exp(-sqrt y)): canonical FAILS, alt FAILS.** This is the record's own row (D10) recomputed for Arm A, with nothing changed but the law. Arm A is excluded in 9 of 9 cells on each footing (dchi2 4.83-20.79 canonical, 6.12-22.66 alt). The reason: at a stellar M/L, Arm A predicts dispersions for Pal 4 and Pal 14 that are 2.2-2.6 times the Newtonian ones, and the observed values (0.88 and 0.71 km/s) sit at the Newtonian level. **Label: not robust in the weakest cell (MF-slope prior P2, E_hi).** There, f_b = 0, the virial estimator or a segregated tracer brings dchi2 under 3.84 on canonical, and segregation or f_b = 0 with E-V does so on alt. The failure rests on the M/L of Pal 4 and Pal 14 and on two single-epoch dispersions of 23 and 16 stars.

> The Gaia DR4 wide-binary fit carried no registered label when this was written. kappa = 1/2 FITTED. Footings never
> pooled. Rule 6 stays ADOPTED. This lane adopts nothing and commits nothing. Literature reads are PROVISIONAL. The rule
> is `G6_CRITERIA.md`, written before any Arm A number.

The words as printed by `g6_arm_a_globulars.py`:

- `G6 [canonical] Arm A: FAILS (not robust to f_b=0, E-V, segregated tracer b = 0.8 a (...), f_b=0 and E-V together in the P2 E_hi cell)`
- `G6 [alt] Arm A: FAILS (not robust to segregated tracer b = 0.8 a (...), f_b=0 and E-V together in the P2 E_hi cell)`

## 1. The recomputed row (primary set NGC 2419 + Pal 4 + Pal 14, f_b 0.3, E-P)

dchi2_rec is measured against the minimum over D10's grid (AQUAL, 24 L* values, Newton) and Arm A, as the record does.
The column "vs Newton" is Arm A against Newton alone.

| cell | canonical dchi2_rec | canonical vs Newton | alt dchi2_rec | alt vs Newton |
|---|---|---|---|---|
| P1 (SPS) E_lo / E_mid / E_hi | 20.79 / 19.16 / 16.14 | 20.73 / 19.10 / 16.09 | 22.66 / 21.00 / 18.26 | 22.61 / 20.94 / 18.21 |
| P2 (MF-slope K) E_lo / E_mid / E_hi | 9.02 / 7.53 / 4.83 | 6.61 / 5.09 / 2.36 | 10.57 / 8.88 / 6.12 | 8.16 / 6.47 / 3.68 |
| P3 (MF-slope S) E_lo / E_mid / E_hi | 11.32 / 9.65 / 6.59 | 10.36 / 8.68 / 5.64 | 13.15 / 11.32 / 8.24 | 12.21 / 10.38 / 7.31 |

- **Arm A is D10's unscreened law to within 0.05-0.16 in chi2.** Its dchi2 is 0.05-0.16 below the simple-mu AQUAL in
  every cell. In the globulars' regime the two kernels share nu = 1/sqrt(y) + 1/2 + O(sqrt y).
- **Against Newton alone, Arm A is excluded in 8 of 9 cells on each footing.** The exception is P2 E_hi: 2.36 canonical,
  3.68 alt. The same holds for D10's own AQUAL (2.42 / 3.74), which the record's "all 18 cells" wording does not show.
- **Predicted sigma_p at R_bin, km/s, E_mid, Ups 1.67:**

  | cluster | Arm A (canonical / alt) | Newton | observed |
  |---|---|---|---|
  | Pal 4 | 2.158 / 2.250 | 0.972 | 0.880 +- 0.185 |
  | Pal 14 | 1.412 / 1.474 | 0.561 | 0.710 +- 0.160 |
  | NGC 2419 | 5.760 / 5.938 | 4.364 | 4.771 +- 0.481 |
  | Pal 3 | 1.933 / 2.018 | 0.771 | 1.700 +- 0.340 |

  At the MF-slope K value (Pal 4 Ups 0.60), canonical: Arm A 1.561 against Newton 0.584.
- **Per cluster, chi2(Arm A) - chi2(Newton) at P1 E_mid:**

  | cluster | canonical | alt |
  |---|---|---|
  | Pal 4 | +12.77 | +13.40 |
  | Pal 14 | +5.20 | +5.86 |
  | NGC 2419 | +1.14 | +1.68 |
  | Pal 3 (reported only) | -1.50 | -1.25 |

  Pal 4 drives the row, then Pal 14, as in D10.
- **Variants at the central cell (P1 E_mid), reported as dchi2_rec canonical / alt:**

  | variant | canonical | alt |
  |---|---|---|
  | f_b 0 | 17.79 | 20.06 |
  | f_b 0.1 | 18.70 | 21.15 |
  | f_b 0.5 | 21.28 | 23.81 |
  | E-V | 17.84 | 19.84 |
  | E-W | 22.45 | 24.38 |
  | all four clusters | 17.71 | 19.80 |
  | MW field from D10's simple law instead of Arm A's | same to 0.01 | same to 0.01 |

- **Variants at the weakest cell, P2 E_hi (the robustness label):**

  | variant | canonical | alt |
  |---|---|---|
  | f_b 0 | 3.46 | 4.58 |
  | E-V | 3.67 | 4.83 |
  | segregated tracer 0.8 a | 0.65 | 1.70 |
  | f_b 0 and E-V together | 2.40 | 3.34 |

- **Other one-field kernels, same row:**
  - Standard mu_2: canonical 3.86-18.23, alt 4.86-20.09.
  - Sharp mu_10: canonical 3.98-17.64, alt 4.78-19.34.
  - Both are excluded in 9 of 9 cells on each footing. The sharp kernel, which the ARA3 calibration expects to fail G2 (no
    wide-binary boost), fails G6 by almost the same margin as Arm A.

## 2. What sets the answer: the M/L of Pal 4 (and Pal 14)

These come from the profile likelihood with no prior (E_mid, f_b 0.3), from `g6_arm_a_globulars.out` and `g6_followups.out`.

| cluster | Arm A needs Ups_V (canonical) | 2-sigma upper | Arm A (alt) | 2-sigma upper | Newton needs | 2-sigma range |
|---|---|---|---|---|---|---|
| Pal 4 | 0.118 | 0.369 | 0.107 | 0.331 | 1.090 | up to 3.02 |
| Pal 14 | 0.366 | 1.097 | 0.336 | 1.002 | 2.369 | up to 7.03 |
| NGC 2419 | 0.884 | 0.33-1.66 | 0.791 | 0.29-1.52 | 1.904 | 1.03-2.91 |

- At f_b 0, Arm A needs Pal 4 Ups 0.165 (2-sigma upper 0.392) canonical and 0.150 (0.350) alt.
- **A floor that needs no population model.** Frank et al. 2012 counted 5960 +- 110 Msun of Pal 4 main-sequence stars
  in 0.55-0.85 Msun inside 2.26 arcmin. That count has no extrapolation and no remnants. Divided by the record's L_V it
  gives Ups_V >= 0.324. Arm A's -2 dlnL at that floor is:

  | footing | f_b 0.3 | f_b 0 |
  |---|---|---|
  | canonical | 2.99 | 2.59 |
  | alt | 3.82 | 3.35 |

  So the stars that were actually counted already sit 1.6-2.0 sigma (per footing) from what Arm A allows. The stars
  below 0.55 Msun and the white dwarfs exist and add mass. Frank's photometric totals give Ups_V about 1.0 (declining
  MF) to 1.5 (Kroupa), far outside Arm A's 2-sigma range.
- **Pal 14 with the originally published dispersion** (Jordi et al. 2009, 0.38 +- 0.12 km/s; the record uses the
  catalogue's 0.71):
  - Arm A gets worse. Central dchi2_rec is 27.57 canonical and 29.70 alt; P2 gives 13.47 / 15.24.
  - Arm A then needs Pal 14 Ups about 0.10 (2-sigma upper 0.35).
  - This lane did not trace why the catalogue value differs from the paper's.

## 3. Mass segregation (reported only; `g6_followups.py`, written after the first run)

This uses the same likelihood. The reference is the minimum of Newton, D10's AQUAL and Arm A in the same geometry; D10's
L* curve is not re-solved. The table counts the cells excluded per footing (dchi2 > 3.84).

| geometry | canonical | alt | weakest cell |
|---|---|---|---|
| baseline (mass = light), vs Newton | 8/9 | 8/9 | P2 E_hi 2.36 / 3.68 |
| S3: mass scale from Baumgardt's N-body fits (s = 1.019 Pal 4, 1.046 Pal 14, 1.023 NGC 2419) | 8/9 | 8/9 | P2 E_hi 1.94 / 3.21 |
| S1: tracer at 0.8 a (the variant the criteria named) | 6/9 | 8/9 | P2 E_hi 0.65 / 1.70 |
| S2: tracer at r_h,l, mass at 1.25 r_h,l (strong segregation) | 5/9 | 5/9 | P2 E_hi 0.00 (Newton worse) |

Under the SPS prior every geometry still excludes Arm A, by at least 11.2 (S2 P1 E_hi canonical). Segregation acts
through the MF-slope cells, where Newton itself is starved of mass.

## 4. Literature status (read at arXiv abstract or HTML pages through a summarising fetch; PROVISIONAL)

- **Baumgardt et al. 2009, MNRAS 396, 2051** (arXiv:0904.3329). NGC 2419, Keck/HIRES, 40 stars.
  - sigma 4.14 +- 0.48 km/s; M/L_V 2.05 +- 0.50, consistent with a normal stellar population.
  - The analysis assumes isotropic orbits.
  - The low outer dispersion "could pose a problem" for MOND.
- **Jordi et al. 2009, AJ 137, 4586** (arXiv:0903.4448). Pal 14, 17 giants (16 definite members).
  - sigma 0.38 +- 0.12 km/s, matching the Newtonian prediction.
  - The lower mass limit exceeds the mass MOND needs.
  - Their reading: this argues against MOND for a circular orbit unless the cluster lost much mass.
- **Haghi et al. 2009, MNRAS 395, 1549** (arXiv:0902.1846). N-body MOND (N-MODY) with the external field, and formulae
  for the intermediate regime. Pal 14 is the test case.
- **Gentile et al. 2010, A&A 509, A97** (arXiv:0911.4485). A KS test on Jordi's 17 stars excludes the MOND prediction
  "only with a very low confidence level". The arXiv title says "not inconsistent", the journal title "consistent".
- **Kuepper & Kroupa 2010, ApJ 716, 776** (arXiv:1005.0384).
  - 0.38 km/s needs a binary fraction below 0.1; normal binaries would make the true dispersion lower still (a "deep
    freeze").
  - Mass segregation would raise the predicted sigma, which makes this worse.
  - That would trouble Newton in the opposite sense to MOND.
- **Haghi, Baumgardt & Kroupa 2011, A&A** (arXiv:1101.1952). AM 1, Eridanus, Pal 3, Pal 4, Pal 15 and Arp 2, with the
  external field. MOND predicts much larger dispersions; about 30-80 stars per cluster would decide.
- **Frank et al. 2012, MNRAS 423, 2917** (arXiv:1205.2693). Pal 4, 23 members.
  - sigma 0.87 +- 0.18 km/s.
  - Dynamical mass: Newtonian 32,000 +- 13,000 Msun (M/L_V 1.63 +- 0.67); MOND 3,900 (+1,400/-1,500) Msun (M/L_V 0.20 +- 0.08).
  - Photometric mass 29,800 +- 800 Msun (M/L 1.52 +- 0.09, Kroupa), or 20,100 +- 600 with a declining MF.
  - Counted stars in 0.55-0.85 Msun: 5,960 +- 110 Msun.
  - A KS test at the photometric mass gives MOND P = 0.19 (0.27 with star 12) and Newton P = 0.87 (0.68). The summary
    reads MOND as compatible at about 20 per cent.
  - Primordial mass segregation; the dispersion is not corrected for binaries.
- **Ibata et al. 2011a, ApJ 738, 186** (arXiv:1106.4909). NGC 2419, Keck/DEIMOS.
  - Isotropic models are ruled out in both theories.
  - The best MOND Michie model is 10^4 times less likely than the Newtonian one. General Jeans models give a ratio of 350.
  - An N-body check of the external field changes nothing significant.
- **Sanders 2012** (arXiv:1107.4953; MNRAS Letters). High-order polytropes in MOND fit NGC 2419's dispersion profile.
- **Ibata et al. 2011b, ApJ 743, 43** (arXiv:1110.3892). The best MOND polytrope is about 5000 times worse than the
  Newtonian Michie model, and a published MOND polytrope is ruled out.
- **Sollima et al. 2012, ApJ 744, 196** (arXiv:1111.1689). Pal 14 Monte Carlo models: Newtonian models with f_b < 30 %
  fit. MOND fits only with an M/L below what stellar evolution predicts under standard assumptions.
- **Derakhshani 2014, ApJ 783, 48** (arXiv:1404.2202). NGC 2419 with the external field: a Newtonian Plummer model
  beats MOND by about an order of magnitude in total chi2.
- **Sollima et al. 2023, MNRAS** (arXiv:2307.09514; doi 10.1093/mnras/stad2186). Eighteen clusters with Gaia proper
  motions and radial velocities, QUMOND with the external field.
  - Neither theory is significantly incompatible for any cluster.
  - For NGC 5024 the QUMOND M/L lies 2.8 sigma below the isochrone minimum.
  - Mass segregation is not treated.
- **No later study found.** This search found no 2024-2026 study of Pal 4, Pal 14 or NGC 2419 in MOND with Gaia-era
  data. The search was not exhaustive.

**Where the literature stands.** The dispersions alone (KS tests) do not exclude MOND at high confidence for Pal 4 or
Pal 14. The exclusion comes from adding the stellar mass, and every MOND fit needs an M/L well below the stellar
population's (Frank 0.20 against 1.5; Sollima 2012; Sollima 2023 for NGC 5024). NGC 2419 is contested (Ibata against
Sanders) but weighs little in this row. This lane's numbers agree with that picture.

## 5. Conclusion and caveats

- **G6 reads FAILS for Arm A's kernel on both footings, under the rule frozen before the numbers.** It carries the
  robustness label above. It is not NOT EVALUATED: every reproduction and kernel check passes (10/10) and the twin is
  caught.
- **Why the word is FAILS and not NOT DECIDED.**
  - With stellar-population M/L (SPS) the exclusion is 16-23 in chi2, and at least 11 under every binary, estimator,
    field and segregation variant tried.
  - With no M/L prior at all, Pal 4's own counted main-sequence stars sit 1.6-2.0 sigma from Arm A's allowed mass,
    before remnants and low-mass stars are added.
  - Only the MF-slope prior cells, with legitimate variants on top, open a window: P2 E_hi falls to 0-3.7.
- **Caveats.**
  - **M/L.** This is the decisive input. Arm A needs Pal 4 at Ups_V of about 0.1-0.2 (2-sigma upper 0.33-0.39). The
    record's MF-slope estimate is 0.60-0.67, its SPS value 1.6, Frank's photometric value 1.0-1.5, and the counted-star
    floor 0.32.
  - **Binaries.** The data are single epoch. f_b = 0 lowers Arm A's dchi2 by 0.9-1.5 (central and weakest cells), and f_b > 0.3 raises it. Pal 14's
    binary fraction is disputed (Kuepper & Kroupa 2010; Sollima et al. 2012). Multi-epoch radial velocities would settle
    it.
  - **Mass segregation.** At the level in Baumgardt's N-body fits (2-5 % in scale) it changes little: 8 of 9 cells
    still exclude on each footing. A 25 % mass/light offset leaves 5 of 9. Pal 4's segregation is primordial (Frank
    2012) and its size is uncertain.
  - **Small N.** 23 and 16 stars give sigma errors of 21-23 %. A test on the dispersion alone does not exclude MOND at
    high confidence (Gentile 2010; Frank 2012 KS P = 0.19). The row's power comes from the M/L prior.
  - **Data.** The record's Pal 14 dispersion (0.71, Baumgardt's catalogue) is not the published 0.38 +- 0.12. The
    published value makes Arm A worse.
  - **Model.** Isotropic Jeans on the monopole; Plummer profiles; the static field at today's R_GC (internal crossing
    times of about 40 Myr are much shorter than the orbits); no tides. NGC 2419 adds little.
  - **Statistics.** chi2 here is -2 ln of a marginal likelihood, and the 3.84 threshold is D10's, not a calibrated
    p-value.
- **What this means for the search: G6 does not test the wide-binary boost.**
  - The globulars sit at x_e of about 0.08-0.14. There the Galactic field alone multiplies G by about 8-13 in Arm A's
    law. The wide binaries sit at x_e of about 1.6-1.9, where it multiplies G by about 1.5 (`g6_regimes.out`).
  - So the globulars test the deep regime that the galaxy RAR fixes (G10), not the transition where the wide-binary
    boost lives. That is why the sharp mu_10 kernel, which loses the boost, fails G6 as badly as Arm A.
  - It follows that every one-field kernel computed here fails G6 on this data, boost or not. A law keyed on acceleration
    that keeps the RAR at x of about 0.1 is expected to behave the same way (not computed for families A, F, N).
  - Shaping the kernel (family K) cannot pass G6.
- **Reasoning only, not computed: how a screen would have to work.** To pass G6 a theory must screen the outer
  globulars by something other than acceleration. The globulars (10^4-10^6 Msun, 15-30 pc) lie between the wide binaries
  (1-2 Msun, <= 0.15 pc), which must keep their boost, and the Milky Way's dwarf spheroidals at similar Galactocentric
  distance (a standard observation, not computed here). The dwarfs sit in the same external field and show dispersions
  well above their Newtonian stellar mass. A screen keyed on one monotone variable (mass, size or the external field)
  that is off for both neighbours and on for the globulars therefore looks impossible. Families S and E should be read
  with that in mind.

## Reproduce (from the repository root)

```
D=closure_2026_12_03/ARA3_action_search_all_gates/gateG6_outer_globulars
OMP_NUM_THREADS=1 nice -n 10 python3 $D/g6_arm_a_globulars.py           # ~13 min, 10/10 PASS, exit 0
OMP_NUM_THREADS=1 nice -n 10 python3 $D/g6_arm_a_globulars.py --twin    # ~3 s, B1/B3/B4 FAIL, exit 1 (twin caught)
OMP_NUM_THREADS=1 nice -n 10 python3 $D/g6_followups.py                 # ~6 min, F1 PASS (needs the main run's json)
python3 $D/g6_regimes.py                                                # < 1 s, check PASS
```
