# EBM3 frozen criteria: a co-moving unbound population fitted to the tail, asked to predict the rest

Written 2026-12-08 18:50 UTC, before any EBM3 script, fit or number. Committed alone. Post hoc with respect to EBM1 and EBM2;
not blind. No new fetch: the only outside data are Devine's Zenodo 24903799 tables already on disk under Carl's
earlier GO. Information only: adopts nothing, changes no gate word, whatever EBM3 finds. kappa = 1/2 and 5.41
FITTED. Footings never pooled. Mocks are not a measurement of gravity. Opened on Carl's words "keep all lanes
cranking i need closure asap".

## 1. Question

EBM2 (origin 0325d80bfc) left one case untested: a non-orbital population with most of its members inside the core
of the v~ distribution. It also found, post hoc, that the excess in his in-domain pairs sits in the bulk of the
14-30 kAU bin (core median about 9 % high) with the inner bins flat, and that his tail thins with speed.

One physical population has those features by construction: **pairs that move together but are not bound, with a
relative sky velocity of fixed dispersion.** Its v~ = dv / v_c(s) grows with separation because v_c falls, and its
share grows with separation because it follows projected area. **Fit that population to his ten published tail
counts only. Does it then predict (a) the step in his widest bin, (b) his flat inner bins, (c) his pooled
statistic, and (d) what our estimator reads on his pairs? None of (a)-(d) enters the fit.**

## 2. The population and its fit

- Relative sky velocity: two-dimensional Gaussian, per-axis dispersion sigma_v (km/s), the same at every
  separation. Number before any cut in his bin b: K w_b, with w_b = (hi_b^2 - lo_b^2) / (30000^2 - 14000^2)
  (uniform in projected area; K is the number in the widest bin).
- For each of his real Tier 1 pairs i (v~ < 3) with circular speed v_c,i: P_kept,i = 1 - exp(-(3 v_c,i)^2 / (2
  sigma_v^2)) and P_tail,i = exp(-(1.5 v_c,i)^2 / (2 sigma_v^2)) - exp(-(3 v_c,i)^2 / (2 sigma_v^2)); bin means
  p_kept,b and p_tail,b.
- Model tail count in bin b: T_b = K w_b p_tail,b + f0 N_b, where N_b is his N(v~ < 3) and f0 is a flat floor (fast
  pairs of any other origin, taken as tail only with his tail's own speed distribution, as EBM2's shape S2).
- Fit: minimise chi2 = sum over his ten bins of (t_b - T_b)^2 / max(T_b, 1), t_b his tail count, on the grid
  sigma_v = 0.05 to 1.00 km/s step 0.01, f0 = 0 to 0.006 step 0.0002, K = 0 to 3000 step 2. Three parameters, ten
  counts. The fit's p value (7 degrees of freedom) is printed; below 0.01 sets the flag TAIL FIT POOR.

## 3. The mock

Bound base: EBM2's three Newtonian base mocks (seeds 3101, 3102, 3103; identical by construction), so EBM2's A = 0
fits and statistics are the paired zero points and are not re-run. In each of his bins the mock receives
round(N_b^mock x K w_b p_kept,b / B_b) population members and round(N_b^mock x f0 N_b / B_b) floor members, with
B_b = N_b - K w_b p_kept,b - f0 N_b his implied bound count. A member copies separation, masses and distance from a
bound mock pair of the bin drawn with probability proportional to that pair's P_kept, and takes dv from the
Gaussian law restricted to v~ < 3. Through the estimators exactly as EBM2 (ours: in domain, v~ < 3, frozen child
fit; his: `ebm1.his_stat`).

## 4. Predictions and words, per footing (paired shifts against A = 0, three seeds, EBM2's error rules and floors)

- **P1, his widest bin.** C_4 = 1 + mean paired shift of his C in the 14-30 kAU bin. PREDICTS THE STEP if C_4 >=
  1.0531 (his 1.0882 minus his error 0.0351); NO STEP if the shift <= max(2 s, 0.02); PART OF THE STEP otherwise.
- **P2, our estimator.** T_o = 1 + D_o. REPRODUCES OUR READING if T_o >= 1.1200 (canonical) / 1.1100 (alt);
  DOES NOT MOVE OURS if D_o <= max(2 s, 0.02); CARRIES PART otherwise, with D_o / (R_o - 1) printed.
- **P3, his inner wide bins.** INNER BINS STAY FLAT if in each of the bins 3.2-5, 5-8 and 8-14 kAU, 1 + shift <=
  his C + 2 x his error (1.0409, 1.0494, 1.0495); INNER BINS LIFTED otherwise.
- **P4, his pooled statistic.** T_h = 1 + D_h; HIS READING KEPT if T_h <= 1.0856 (canonical) / 1.0833 (alt).
- **P5, the tail's speed distribution.** The model's fractions of tail members in v~ [1.5, 2), [2, 2.5), [2.5, 3)
  over bins >= 2 kAU against his 59 / 28 / 22; chi2 on 2 degrees of freedom; p < 0.01 sets the flag TAIL SHAPE NOT
  HIS.

**Primary:** **A CO-MOVING POPULATION FITTED TO THE TAIL ACCOUNTS FOR BOTH READINGS** if P2 reads REPRODUCES OUR
READING, P3 reads INNER BINS STAY FLAT and P4 reads HIS READING KEPT. **IT DOES NOT ACCOUNT FOR THEM** if P2 reads
DOES NOT MOVE OURS. **IT ACCOUNTS FOR PART** otherwise. Flags (TAIL FIT POOR, TAIL SHAPE NOT HIS, KAPPA OUTSIDE THE
FROZEN WINDOW) sit beside the word and do not change it. Comparisons on integer twins (x 1e5).

## 5. Controls

- K1, K2: EBM2's (ours and his at A = 0, three-seed means), already PASS; quoted, not re-run.
- K0: the mock's tail fraction per bin is printed beside his and the model's. No line: the mock's masses are not
  his, so equality is not expected; a miss above 0.01 in any bin at >= 2 kAU is reported as a caution.
- MUTATE: the same member counts with bound-like v~ (another bound pair's, same bin). Must read DOES NOT MOVE OURS
  and NO STEP; if it does not, the words are not shown to be the population's doing.
- Lean: the P2, P4 and primary inequalities on integer twins, exit 0; planted-false twin, exit 1.

## 6. Information rows (no word)

- I1: sigma_v at both ends of its Delta chi2 = 1 range (K and f0 refitted), seed 3101: T_o, C_4, T_h.
- I2: a flat separation law (w_b proportional to hi_b - lo_b) refitted, seed 3101: fit chi2, T_o, C_4, T_h.
- I3: the population's share of each wide bin, and its implied bound counts.
- I4: sigma_v in units of v_c at 20 kAU, and the expected members of such a population are NOT estimated from
  Galactic structure here: whether the fitted K is physically reasonable is outside this lane.

## 7. What EBM3 does not do

- A population that reproduces the readings does not show the sky is Newtonian: it shows a concrete non-orbital
  population, fixed by the tail alone, would look like this. A population that fails does not show a boost.
- It does not say such pairs exist in that number; it does not touch the registered 7,416 pairs; it tests his
  published binned statistic, not his alpha_grav.
- Three free numbers fitted to ten counts is a weak constraint; the fit's range is carried in row I1.

## 8. By-hand guesses, written before any number

- sigma_v 0.25 to 0.35 km/s; the population is 8 to 15 % of the widest bin.
- P1: C_4 between 1.04 and 1.09 (PART OF THE STEP or PREDICTS THE STEP). P3: INNER BINS STAY FLAT. P4: T_h 1.02 to
  1.04, HIS READING KEPT. P2: T_o 1.06 to 1.12, CARRIES PART (REPRODUCES possible on alt). Primary: ACCOUNTS FOR PART.
- I do not know whether the tail fit will be acceptable.
