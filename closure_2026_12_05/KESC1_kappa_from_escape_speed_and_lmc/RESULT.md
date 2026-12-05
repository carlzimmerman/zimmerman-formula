# KESC1 RESULT: kappa from the Milky Way's escape speed and from the LMC, a forecast. Neither beats the rotation curve

2026-12-05. FORECAST AND FEASIBILITY: no new data, no fetch, no fit to any data. kappa is MEASURED or FITTED, never
derived. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Criteria `FROZEN_CRITERIA.md`, committed alone first. Departures D1 and D2 are in `DEPARTURES.md`. Outputs:
`kesc1.out`, `kesc1.json`, `kesc1_checks*.out`.

## Words, as frozen

| route | what the record already has | forecast sigma(kappa)/kappa (canonical / alt) | dominant term | word |
|---|---|---|---|---|
| (1) Milky Way curve, 5-27 kpc | KDR4: 0.580 (68 %: 0.4975-0.6775) / 0.4825 (0.4125-0.5600) at the central stellar mass | 0.168 / 0.166 (census prior); Fisher at fixed mass 0.159 / 0.156 against KDR4's 0.155 / 0.153 | MWB1's 3 % normalisation term (without it: 0.125 / 0.122) | the reference |
| (3) escape speed, 8 + 20-50 kpc, 5 % | DPR1 row 14 (490 / 507 km/s from 30 kpc out; "depends on the escape convention") | 0.479 / 0.480 (3 %: 0.367 / 0.366; 10 %: 0.611 / 0.618) | the corona (alone 0.41) and the escape convention (alone 0.35) | **WEAKER** (2.86 / 2.90 times the curve's error) |
| (2) LMC disc curve, 1-8 kpc, 5 % | RFX1 (reflex, mass), no internal curve | reading K: 0.865 / 0.859; reading S: no kappa dependence | inclination (alone 0.61), LMC mass (alone 0.44) | **NOT A KAPPA ROUTE** |
| all together | CFG493: 0.417 +- 0.095 / 0.345 +- 0.078 (galaxies) | 0.164 / 0.162 at 5 % escape errors (0.165 / 0.163 with the kernel term) | the curve's normalisation | no named rival separated |

Every escape scenario reads WEAKER, on both footings and at every error level (ratios 2.2 to 4.2).

## Route (3), the escape-speed curve

- **v_esc at kappa = 1/2, R = 8.122 kpc**, canonical / alt: E1 (to infinity under the actual-field reading) 601 / 631 km/s;
  E2 (to the takeover radius, 789 / 866 kpc) 560 / 587; E3 (to 300 kpc) 507 / 527; E4 (to 460 kpc) 531 / 552. At 50 kpc:
  462 / 489 (E1) down to 330 / 345 (E3). The convention moves v_esc by about 18 % at the Sun and 40 % at 50 kpc.
  Information: LIT1's quoted local values are 544 and 550 km/s (PROVISIONAL). They sit inside this convention spread.
  No comparison is graded.
- **Sensitivities (E1, canonical):**
  - d ln v_esc / d ln kappa = 0.25 at 8 kpc, rising to 0.31 at 50 kpc.
  - d ln v_esc / d ln M_star = 0.26 to 0.27, almost the same at every radius.
  - One Miller and Bregman corona raises ln v_esc by 0.10 to 0.16.
  - The convention term is 0.085 to 0.17.
  - kappa, the stellar mass and the corona all move the escape curve with nearly the same radial shape. That is why the
    route is weak: with no prior on the stellar mass, escape speed alone leaves kappa at +-175 %, with a
    kappa-to-stellar-mass correlation of -0.96.
- **Twin T1:** set the convention's uncertainty to zero and every scenario reads sharper (Xall 5 %: 0.479 -> 0.424). The
  convention is not the only limit, though. With the convention known and the corona fixed, the stellar mass alone still
  leaves 0.12.
- **Degeneracy: DOES NOT break it** (q = 0.98 / 0.98). With no prior on the stellar mass, the curve's ellipse is sigma
  ln kappa 0.172, sigma ln s 0.091, correlation -0.36. Adding the escape curve gives 0.169 / 0.090 / -0.39. The curve
  already pins the stellar mass to about 9 % through its shape, and the escape curve adds almost nothing.

## Route (2), the LMC

Arithmetic in SI at kappa = 1/2. Inputs from the record: baryons 3.2e9 Msun, 49.08 kpc, 320.1 km/s. Textbook speeds
(PROVISIONAL): 40 / 90 / 92 km/s at 1 / 4 / 8 kpc.
- **The Milky Way's field at the LMC** is 2.16e-11 / 2.35e-11 m/s^2, that is 0.230 / 0.208 a0 (e_N 0.043 / 0.036).
  - The LMC's own field is 0.55 / 0.70 / 0.37 a0 at 1 / 4 / 8 kpc (canonical).
  - The ratio of the Milky Way's field to the LMC's own is 0.42 / 0.33 / 0.63 (alt: 0.45 / 0.36 / 0.68).
- **Jacobi radius** (flat-curve form, crude): 15.8 kpc with the law's mass, 7.7-7.9 kpc with baryons only.
- **The LMC's place under the rules:**
  - The LMC's own R_3 is 36.0 kpc (RGK1's grid). It sits at 49 kpc, inside the Milky Way's R_3 (99.49 / 99.45 kpc).
  - R_A = 2GM/w^2 is 0.27 kpc for its baryons and 1.3 kpc for its textbook dynamical mass.
  - gpar = 0.090. That is the value of XF2's LOST cell (information; XF2 is NOT DECIDED).
- **Rule 5 or rule 6.**
  - Rule 5 is the hot branch (clusters, groups) and does not apply.
  - The LMC is a slow system, so rule 6 would place the law's own halo inside its R_3. But it is a hosted system with an
    extended halo, inside the host's R_3. KFR2's text leaves that case "NOT GRADED", and RTS1 leaves the clock's frame
    for hosted systems unadopted.
- **"Milky-Way-independent" DOES NOT HOLD**, on both footings:
  - the Milky Way's field is 0.6-0.7 of the LMC's own at 8 kpc;
  - the Jacobi radius with baryons only is inside 8 kpc.
- **The two readings:**
  - **Reading K** (the LMC keeps its clock, with the Milky Way's field as an external field) predicts 82 / 85 km/s at 4 kpc
    and 81 / 85 km/s at 8 kpc. d ln v / d ln kappa is 0.16-0.22. Statistically, a 5 % curve gives sigma(kappa)/kappa
    0.09. With the inclination (5 deg), the LMC's mass (30 %), the Milky Way's field (10 %), non-equilibrium (5 %) and
    the bar it is 0.86. Information (D2): with the inclination known to 1 deg and the mass to 10 %, it would be 0.27-0.28.
  - **Reading S** (the host's clock sweeps the LMC beyond R_A) predicts 51 km/s at 4 kpc and 41 km/s at 8 kpc, with no
    kappa dependence.
  - The two readings differ by a factor of about two at 8 kpc. The textbook curve (92 +- 19 km/s, PROVISIONAL) sits near
    reading K. That is information about the frame question, not a kappa measurement, and nothing is graded.
- **Word: NOT A KAPPA ROUTE** on both footings, by the frozen rule. Reading S has no kappa dependence, and reading K's
  error with systematics is above 0.5.

## Route (1), what would improve it

| stellar-mass prior | canonical | alt | extended to 40 kpc (canonical / alt) |
|---|---|---|---|
| 10.5 % (census) | 0.1675 | 0.1655 | 0.1586 / 0.1575 |
| 5 % | 0.1636 | 0.1609 | 0.1562 / 0.1545 |
| 2 % | 0.1615 | 0.1584 | 0.1548 / 0.1528 |
| fixed | 0.1609 | 0.1578 | 0.1545 / 0.1524 |

- A better stellar mass buys little: 10.5 % to 2 % is a 4 % gain in the error.
- Extending to 40 kpc at today's outer error model buys about 5 %. That error model is 15.6 % per bin and leaves out the
  distance scale. The record says the distance scale beyond about 13 kpc is not settled: Zhang's distances run 4 % to
  23 % longer than DR4's parallaxes at 13 to 22 kpc (MWD1), and OCR1's Cepheid gate fails on DR4's parallax zero-point.
  So the extension's real gain is smaller, or none.
- The term that matters is MWB1's 3 % normalisation. Without it the error is 0.125 / 0.122; without both it and the 2 %
  floor, 0.112 / 0.109 (D2, information).
- KDR4's own union-of-variants envelope (0.4675-0.7350 / 0.3875-0.6075) is wider than this Fisher error, because it
  takes the union of the 68 % intervals across the stellar-mass variants.

## All routes together

- Best reachable from Milky-Way-system data under the adopted theory, from the curve plus the escape curve at 5 %:
  sigma(kappa)/kappa 0.164 / 0.162. At 3 % escape errors it is 0.160 / 0.158. Adding the kernel term (KDR4 with nu_simple
  in place of nu_mono, MWK1: 2.2 % / 1.6 %) gives 0.165 / 0.163.
- 2-sigma separation from 1/2 would need, as a fraction of kappa:

  | rival | canonical | alt |
  |---|---|---|
  | cH_Lambda/2pi (0.4608) | 0.039 | not in the alt list |
  | cH0/2pi (canonical 0.5567, alt 0.4607) | 0.057 | 0.039 |
  | 1/sqrt(pi) (0.5642) | 0.064 | 0.064 |
  | 0.6 | 0.100 | 0.100 |

  None is reached. The best Milky Way-system error is 1.6 to 4.2 times what each separation needs.
- The best error is also above CFG493's 9.3 % shared-systematics floor of the galaxy routes. The Milky Way routes do not
  share that floor's gas-mass scale, but their own normalisation term plays the same part.
- The Milky Way system gives a kappa measurement at about the 16 % level. That is no sharper than the record's galaxy
  routes (23 %), and it cannot tell 1/2 from any named rival.

## Known answers and twins

- K1: at kappa = 1/2 the RM-v curve reproduces CFG553's sealed P2 V_c exactly (deviation 0), both footings.
- K2: a planted kappa = 0.60 is recovered as 0.6000 from escape data, both footings.
- K3, as restated by D1: RM-v / spherical law = 1.0030 / 1.0029 at 100 kpc.
- K4: the curve Fisher gives 0.159 / 0.156, against KDR4's fixed-mass width of 0.155 / 0.153.
- T1 passes in every scenario.
- T2 (a0 ~ kappa^2) bites: K2 recovers 0.5475 and fails.

## Departures

- **D1.** The first checks run failed K3: the 40 kpc join between the RM-v form and the spherical law jumped 3.8 %. The
  join was removed, KDR4's RM-v form is used at every radius of its grid, and K3 was restated. This was committed alone
  before any forecast. The failing run is kept as `kesc1_checks_run1_K3_FAIL.out`.
- **D2.** Information-only prints name each route's dominant term. They were added after the first full run; the frozen
  numbers are identical (`kesc1_run1_before_D2.out`).

## Limits

- This is a model forecast. Real escape-speed analyses fit a high-velocity tail with their own truncation, and the
  convention nuisance only stands in for that.
- The corona prior (one MB15, 4.3e10 at 250 kpc) is a choice. The literature in LIT1 runs from none to 2.6e11.
- The LMC section uses textbook speeds, scale length, inclination and systematic sizes (PROVISIONAL) and a crude Jacobi
  form. The Milky Way's field at the LMC is the in-plane RM-v field at 49 kpc.
- The Fisher forecasts are linear about kappa = 1/2.
- No LambdaCDM number was computed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
