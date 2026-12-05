# DR4TS3 frozen criteria: the escape-speed edge with measured eccentricity laws

**POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads.** kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Nothing this lane
writes says the data confirm, support, rule out, prove, favour or close anything.

**Why post hoc.** DR4TS2's data values for E and K have been seen (`closure_2026_12_05/DR4TS2_dynamical_signature_splits/
ts2_data.out`, c323cd9541: E 1.5663 +- 0.0097, K +0.0125 +- 0.0062, U and V given). The third statistic D_E was read off
DR4TS2's files by the coordinator after the fact (thermal skies: data -0.062 +- 0.019, C -0.041, BL +0.013 / +0.012, TP6 -0.007
/ +0.006). The eccentricity law is measured from the same pairs' angles (DR4EC1). Every number here is information.

Committed alone, before any sky is drawn and before any script that forms a velocity (the only earlier script,
`ts3_memprobe.py`, loads one sample and one orbit pool and forms no vtilde (the proper-motion columns are read into memory with the sample); it is committed with the code). Order: these criteria;
code; checks K0 / KA0 and the forecasts (mock skies only); the data run, once; RESULT.md. Changes go in an append-only
DEPARTURES.md, each committed alone before use, naming the numbers seen. DR4TS2's folder is read-only (its code is imported,
its saved skies are read for check KA0).

## 1. DR4EC1's eccentricity law, as it stands (`closure_2026_12_03/DR4EC1_eccentricity_law_from_angles/`)

- **Estimate.** f(e) proportional to e^alpha, fitted from the folded angle between the sky separation and the relative proper
  motion, sample U only (d < 250 pc). Pooled: close pool (0.3-2 kAU) alpha = 1.390 +- 0.058, wide pool (2-30 kAU)
  alpha = 1.371 +- 0.073 (difference 0.02 +- 0.09). Per bin 1.08 to 1.67 (12 bins), every bin's GOF p 0.025-0.90. Variants:
  parallax S/N >= 10 gives 1.391 / 1.311; errors x 1.3 give 1.396 / 1.382; even / odd mock draws agree.
- **Dependence on separation.** None resolved: close and wide agree; the per-bin values scatter about the pool value; 30-100
  kAU is uninformative (1.16 +- 0.48).
- **Its own word and caveats.** NO WORD (twin TA failed once at alpha = 0.3; D1 shows a fluke, but the close error is about
  30 % too small at low alpha, and alpha = 1 skies read low by 0.034 +- 0.013 in the close pool). Statistical errors only;
  composite likelihood only approximately calibrated. The angle model is Newtonian Kepler without inner companions.
- **What companions can distort (its twin TC).** An added random velocity isotropises the angle and pushes the fitted law
  toward flat: 0.10 km/s per axis on half the pairs moves the wide alpha by -0.08 (per bin -0.11 to -0.56 beyond 3 kAU) and
  leaves the close pool nearly unchanged. Blending at 1-4 arcsec and photocentre motion of unresolved inner companions also add
  direction noise. So if companions are present the outer orbits' true law could be steeper than measured; the RUWE thirds
  read 1.66 / 1.50 (cleanest, close / wide) against 1.28 / 1.32 (top RUWE). The measurement and the excess it is used to explain
  come from the same pairs: the law is POST HOC and partly circular. It was measured on U only; using it for V (250-500 pc) is
  an assumption.
- **Laws used here** (S2 is a wide-pool statistic, so the wide-pool value): (a) thermal alpha = 1 (DR4TS2), (b) central
  alpha = 1.371, (c) low 1.298, (d) high 1.444 (the wide pool's +-1 sigma). The orbit pool of a law is DR4EC1's
  `orbit_pool_alpha` (alpha = 1: DR4NZ1's thermal pool), same pool seed for every law.

## 2. Skies

Per law and per sample (U, V), with DR4TS2's seed rule and family indices (sky k of family f: SEED[t] + 1000 FAMIDX[f] + k,
the same seed under every law, so laws are paired):

| family | content | skies |
|---|---|---|
| REF | Newton + noise | 32 |
| N | Newton + noise, other seeds | 24 |
| C, HI, LO | Newton + DR4TR1's companion populations | 24, 12, 12 |
| TP6c, TP6a | slight boost, no companions | 12 each |
| BLc | bare law, canonical, no companions | **24** (k = 0-23; k = 12-23 are DR4TS2's D1 seeds) |
| BLa | bare law, alt, no companions | 12 |
| K10 | velocity x 1.10, no companions | **24** |

188 skies per sample per law, 1,504 in all. One process loads one sample and one law's pool (resident memory measured; under
2 GB). The reference of each law is that law's REF: E is calibrated so that Newton + noise at that law reads sqrt 2.

## 3. Statistics (wide pool 2-30 kAU, vtilde < 6)

- **E** and **K**: exactly DR4TS2's (`ts2_lib.Edge`): E = sqrt(2) v_e / v_e(REF pooled), K = [v_e / v_e(REF)] / [median /
  median(REF)] - 1, where v_e is where the smoothed density (step 0.005, Gaussian SD 0.06) falls below 0.25 of its peak.
  Combined over U and V with DR4TS2's fixed weights (E: 0.2568 / 0.7432; K: 0.2994 / 0.7006).
- **D_E = E(U) - E(V)**, each sample calibrated against its own REF at that law.
- **Median shift** dmed = median / median(REF) - 1 (information; combined with DR4TS2's weights 0.2186 / 0.7814).
- Data errors: bootstrap over the wide pool's pairs (200 resamples per sample) in quadrature with the reference noise (SD over
  four disjoint REF subsets of eight skies, / 2); D_E's error is the U and V errors in quadrature; combined errors as DR4TS2.
- Forecast error per law: sigma_fore = SD over the N skies (E, K combined with the weights; D_E = E_U - E_V per sky index) in
  quadrature with the reference noise computed on N sky 0 (for D_E: U and V reference noise in quadrature).
- **Separation** of a boost reading B (TP6c, TP6a, BLc, BLa) from the companion reading C, per law and statistic:
  |mu_B - mu_C| / sigma_fore. HI and LO printed beside.

## 4. Known answers, twins and words

- **K0:** `pool_for(1.0)` equals DR4NZ1's `orbit_pool` and `pool_for(1.371)` equals DR4EC1's `orbit_pool_alpha` (minus its
  stored e), bit for bit, on 200,000 orbits with seed 4711. **KA0 (the thermal law reproduces DR4TS2):** every thermal sky
  equals DR4TS2's saved sky (float32 vtilde) bit for bit; the thermal data values of E and K equal DR4TS2's (1.5663, +0.0125)
  to 1e-4. A failed K0 or KA0 stops the lane before any other law is read.
- Gates per law (as frozen in DR4TS2, restated; the extra skies make them better tested): **KA1** the N family's combined
  mean within 2.5 SEM of its null (E: sqrt 2; K: 0; D_E: 0). **KA2** K10: median shift within 0.01 of +0.10, E / sqrt 2 within
  0.025 of 1.10, |K| < 0.03, D_E within 2.5 SEM of 0. **KA3** the combined E of BLc's skies 0-11 and 12-23 agree within 2.5 of
  their combined SEM, and BLa's skies 0-5 and 6-11 likewise; for both, the E shift relative to N has the sign of the median
  shift. Gate for E: KA1(E), KA2 (median shift and E), KA3. Gate for K: KA1(K), KA2(K). Gate for D_E: KA1(D_E), KA2(D_E), KA3.
- **Twins on the data, per law:** TW-E (DR4TS2's): 100 random halvings of each sample's wide pool; mean of E(half 1) - E(half
  2) within 2.5 standard errors of 0 and SD 0.7-1.4 times 2 sigma_boot (combined; same for K). TW-D: in the same halvings,
  [E_U(h1) - E_V(h1)] - [E_U(h2) - E_V(h2)], same two conditions against 2 sigma_boot(D_E).
- A failed gate or twin: **NO WORD (check failed)** for that statistic under that law, the frozen rule's reading printed beside.
- **Words** (per law, statistic, reading B against C; HI, LO information), DR4TS2's section 7 with numeric lines:
  1. forecast separation < 2: **NO POWER**;
  2. |mu_B - mu_C| / sigma_d < 2 (the data error larger than the forecast's): **NO POWER**;
  3. z_B = (T_d - mu_B) / sqrt(sigma_d^2 + SEM_B^2), z_C likewise: |z_B| < 2 and |z_C| >= 2 **AS A BOOST PREDICTS**;
     |z_C| < 2 and |z_B| >= 2 **AS COMPANIONS PREDICT**; otherwise **BETWEEN** (qualified "within 2 sigma of both" or
     "outside both, beyond the boost / companion side").
- 3 statistics x 4 readings x 4 laws = **48 graded words**, all reported.

## 5. The summary line, fixed now

For each statistic (E, K, D_E): if every reading's final word is the same under all four laws, **ROBUST TO THE ECCENTRICITY
LAW**; otherwise **DEPENDS ON THE ECCENTRICITY LAW**, listing the readings and laws whose words differ. One overall line:
ROBUST TO THE ECCENTRICITY LAW only if all three statistics are.

## 6. The grid (information; a grid is not a fit)

Cells: 4 laws x the companion populations on record {none (N), LO, C, HI} (the brief speaks of five populations; the record
has these four between the HI and LO bracket and no fifth is invented), and 4 laws x the four boost readings (no companions;
boost plus companions is not built). A cell **reproduces the data** if the median shift, E, K and D_E each lie within 2 of
sqrt(sigma_d^2 + SEM_cell^2) of the data under that cell's law. Every cell's four z values are printed. Nothing is fitted
between grid points, and a cell that reproduces the data is not a measurement of the population or the law.

## 7. Machine

At most 2 processes, `caffeinate -i nice -n 17`, each under 2 GB resident (measured with `time -l` and `getrusage`, printed);
`memory_pressure | tail -1` at least 30 % free before every run (scripts wait); free disk at least 154 GB before every stage;
`work/` (git-ignored) under 2 GB; atomic per-sky parts, SIGTERM exits cleanly, reruns resume. No network.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
