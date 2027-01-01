# OKZ1 frozen criteria, part A: the forecast (can we grade ODF1's flattened shape ourselves, blind, from Gaia?)

Written 2027-01-01 and committed alone, before any program of this lane exists and before any number of this lane is
computed. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical
(a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), never pooled. Cold dark energy, never a particle.
The action is the one on record (STA1's push with the even clock, OWH14); at rest, ODF1's equation and frozen tables.

**Standing for the gate.** Carl's decision of 2027-01-01 (ODF1 folder) lets a blind grade of ODF1's shape count under
G16-P, but PRX1 D16 (ii) asks for a published analysis by a Milky Way dynamics team. A measurement by this project is
therefore **information only for the gate** whatever it finds. Part B (the blind measurement) is written only if part A
opens it (section 6), as a separate frozen page committed alone before any new data are read.

## 0. What has been seen before this page

- KZD1 (closure_2026_12_02): its result, criteria, addendum A1, departures and `kzd1_dr4.out` (every cell's K_z, stat
  error and systematic shifts a..h). Its rows (825,362 DR4 rows, 518,301 tracers, |b| >= 20 deg, d <= 6.3 kpc, G <= 15)
  and its 18 measured cells (R 5-12 kpc, |z| 0.5, 1.1, 2.0, and R0) are SEEN. The first two rows of one chunk file were
  printed while checking the column names (they show tentative_parallax_bias near -0.065 mas).
- ODF1: its result (K_z(R0, 1.1) per baryon row, s at (R0, 1.1), shares), tables and decision file; MWF1's word (the
  same disc-hugging shape FAILS by a hair against STRAINED on Bovy and Rix's 43 pulls), SHO24's 66.4 Msun/pc^2.
- DR4OC1's note that a published local dark density (0.0117 Msun/pc^3) is read in G12. Not used here.

**Data read by part A:** none new. The program reads only ODF1's frozen tables, KZD1's frozen predictions and code
(for LCDM's halo predicted in advance), KZD1's printed shifts (`kzd1_dr4.out`), and one summary of a seen column: the
median of tentative_parallax_bias over KZD1's rows (to turn KZD1's bias shift into a shift per microarcsecond). No K_z
is computed from any star in part A.

## 1. Models (per footing)

- **ODF1 (the shape graded):** column `*_total` of `ODF1_TABLE_{footing}.csv`, five baryon rows (mcmillan2017, low,
  middle1, middle2, high); band = hull over the five rows. The cold part = total minus `*_newton_baryons`.
- **Round reading RM-v:** column `*_round_reading_RMv` of the same tables, same five rows, same hull.
- **Algebraic law** (`*_algebraic_law`): printed as information only.
- **LCDM, the halo predicted in advance:** LFL1's contracted halo on CFG553's census baryons (four masses x five s),
  built by executing `kzd1_predict.py` up to its class definitions, read-only; band = hull over the 20. Check K2b: it
  reproduces KZD1's frozen `kzd1_predictions.json` LCDM values of Kz11_R0, Kz20_R0 and Sigma11_dark to 1e-6 relative.
  (It is not on ODF1's five rows: the like-for-like halo on those rows does not exist on record; said with every line.)
- Cross-check K1: the program reproduces ODF1's K_z(R0, 1.1)/2piG for the McMillan row, 92.7 / 97.3 (ODF1) and
  74.9 / 76.3 (RM-v), to 0.1 Msun/pc^2. R0 = 8.122 kpc; values at R0 by linear interpolation in R between 8.0 and 8.5.

## 2. Candidate statistics (all at model frame, R0 = 8.122 kpc unless a cell is named)

- **S1** K_z(R0, 1.1)/2piG.
- **S2** H = K_z(R0, 2.0)/K_z(R0, 1.1).
- **S3** E = [K_z - K_z,b](R0, 1.1)/2piG: the vertical pull beyond the Newtonian pull of the baryons.
- **S4** Sigma_cold(<1.1) at R0: the column of the cold part, |z| < 1.1, from Poisson on the table,
  Sigma(<z) = [K_z,c(z) - int_0^z (1/R) d(R g_R,c)/dR dz']/2piG (R derivative by central differences on the 0.5 kpc grid,
  z integral by the trapezoid on the 0.1 kpc grid); the halo's from its own dark density, as KZD1.
- **S5** rho_cold slab: [Sigma_cold(<2.0) - Sigma_cold(<1.1)]/(2 x 900 pc), Msun/pc^3.
- **S6** radial ratios: K_z(R, 1.1)/K_z(8, 1.1) for R = 6, 10 and K_z(R, 2.0)/K_z(8, 2.0) for R = 6, 10, 12 (grid cells).
- **S7** E(2.0)/E(1.1): how the excess grows with height (flattened saturates, round grows about as z).
- **S8** g_R(R0, z)/g_R(R0, 0) at z = 1.1 and 2.0: the inward pull at height (information; see 3).

## 3. Measurement error budgets (per statistic; stat and each systematic propagated through the statistic itself)

Per-cell inputs: KZD1's bootstrap stat error and its fully correlated shift vectors a (parallax bias, x0 vs x2),
b (tilt), c (north-south), d (extinction mix), e (latitude), f (window / estimator), g (radial weighting), as printed in
`kzd1_dr4.out` at the cells the statistic uses. Each shift is applied to every cell of the statistic at once (ratios
computed from shifted values), so what cancels in a ratio cancels. Stat errors of different cells independent.
A statistic that needs a cell KZD1 did not measure is NOT FORECASTABLE by this budget and says so.
- **B-KZD1:** every shift as printed, no floor (KZD1's own scalar rule).
- **B-honest (the word rests on this one):** a scaled by f = 15 uas / |median tentative_parallax_bias| (the parallax zero
  point known to +-15 uas: DR3's bright-star residuals after its recipe spread over about +-15 uas between independent
  checks, and DR4's bias is tentative); b x 0.5 (a tilt model with the measured radial derivative, no T = 0 run, as A1
  did for H); c, d, e, f, g as printed; plus a disequilibrium term (phase spiral, breathing) of 3 % of K_z per cell,
  independent between cells.
- **B-best:** a with 5 uas (in-sample red-clump calibration); b x 0.25; c..g x 0.5; disequilibrium 2 %.
- Baryon subtraction (S3, S4, S5, S7): sigma(K_z,b(R0, 1.1)/2piG) = sigma(Sigma_b(<1.1)) = 4.0 Msun/pc^2 (B-KZD1 and
  B-honest), 2.5 (B-best); at 2.0 kpc the same plus 1.0 in quadrature; a rotation term (S4, S5) sigma = 1.3 Msun/pc^2 at
  1.1 and 2.4 at 2.0 (dlnV/dlnR known to +-0.02), 0.7 / 1.2 in B-best.
- **S8** has no pipeline of ours: its budget is ESTIMATED (8 % / 5 % / 3 % on the ratio for B-KZD1 / B-honest /
  B-best). It is printed and can never open part B by itself.

## 4. Separation and words (per footing, never pooled)

gap(X, Y) = distance between the two bands (0 if they overlap); n(X, Y) = gap / sigma_meas (sigma at the nearer edges'
midpoint value where relative errors are used). Printed for every statistic, budget and footing: n(ODF1, RM-v),
n(ODF1, halo), n(RM-v, halo), and the precision needed for n(ODF1, RM-v) = 3.
- **FORECAST POWER** on a footing if some statistic S1-S7 reaches n(ODF1, RM-v) >= 3 under B-honest. The halo's position
  is printed beside it (n(ODF1, halo)); it does not enter the word.
- **NO POWER OURSELVES** on a footing otherwise; printed with, per statistic, the precision that n = 3 needs and which
  budget (if any) reaches it, and what data would.
- A statistic whose n(ODF1, RM-v) >= 3 comes only from B-best, or only from S8, is reported as "power only on the best
  case" and does not open part B.

## 5. Checks and sabotages (the forecast is NOT READY if any check fails or any sabotage does not bite)

- K1, K2b above. K3: B-KZD1 reproduces KZD1's total error on K_z(R0, 1.1) (14.10) to 0.05.
- Sabotage X1: the ODF1 column replaced by RM-v: every n(ODF1, RM-v) must be 0.
- Sabotage X2: every systematic set to zero and stat divided by 10: the largest n(ODF1, RM-v) must grow by at least x3.
- Sabotage X3: the ratio statistics computed with shifts applied to the numerator only: H's B-KZD1 error must change.

## 6. What follows

- FORECAST POWER on a footing: part B is written (frozen, committed alone) for that statistic: blind data not yet
  analysed (named, with why it is blind), mocks with ODF1, round and halo truths and a sabotage, a second independent
  method; data checked on disk or fetchable anonymously (Heidelberg TAP only; no login; no epoch-RV products or
  per-star RV-variability summaries); any fetch over about 1 GB or 1 hour waits for the coordinating session.
- NO POWER OURSELVES on both footings: the lane stops with the needed precision and the data that would reach it.

Every output is reported, whatever it says.
