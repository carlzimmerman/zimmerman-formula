# LCK1 to LCK4 FROZEN CRITERIA: does "dark energy over a0^2 locks" say anything the record does not?

2026-12-21. Committed alone, before any script or number of these lanes. Information only; no gate word moves; adopts nothing. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical (a0 = kappa c sqrt(G rho_Lambda), 9.3603e-11 at kappa = 1/2) and alt (critical density at H0 = 67.4, 1.1312e-10) are never pooled. Rule 6 stays ADOPTED.
Lane ids LCK1 to LCK4 checked against `ls` and `git log` (no earlier LCK lane). SHO33 belongs to another session: read only, never edited, its ids not reused.

The reading under test: kappa is a measured coupling, and the lock (the ratio r = rho_DE / a0^2, or r = 8 pi / kappa^2 in units 8 pi G = c = 1, held constant by cosmic history) is the prediction.

## 0. Known before this file (not blind)
- SHO33 (local e317df41af): NO-SELECTION. T2 (`background_blind`, `every_kappa_same_history`): if the law term is a^2 G2(A/a), the law's size s enters nowhere else and the background is homogeneous (A = 0), one history solves the theory for every kappa. T1 (`rescaling_reaches_all`). Escapes need s to appear a second time, or A not zero; each tested escape brought its own coefficient; "every escape does so" is NOT proved. Delay models (F6, G2): forgetting the start by today makes a0 follow its target (there H), against the allowed drift.
- AZT1 (12-03): in the adopted action a0 and Lambda are constant coefficients; an evolving a0 belongs to the law with rho_DE(z) put in by hand, not to form B.
- The record's reading since 2026-10-06: a0(z) = kappa c sqrt(G rho_DE(z)), flat only if w = -1.
- A0ZB5 (12-08): "does a0 track rho_DE?" UNPOWERED on both footings for every sample in hand (S1 MUSE-DARK per galaxy, S2 MUSE-DARK bins, S3 RC100, S4 MSA-3D; S5, S6 unpowered by record or construction). Templates: CPL rho_DE, DES5 (w0 -0.752, wa -0.86) primary, Pan (-0.838, -0.62), Uni (-0.667, -1.09). DES5 tracking signal in log10 a0: +0.025 (z 0.5), +0.004 (1), -0.029 (1.5), -0.065 (2), -0.13 (3).
- A0ZB3 (12-07): MUSE-DARK slope b_ii = -0.239 [-0.657, +0.206] in log10 a0 per unit z; flat and rho_DE(z) NOT EXCLUDED in all 11 rows; a0 ~ E(z) (+0.258) EXCLUDED in the primary but NOT EXCLUDED in five rows (row-dependent).
- kappa values seen in the record before this file: SHO15 0.533 +- 0.039 +- 0.078 / 0.441 +- 0.032 +- 0.065; SHO23 0.494 +- 0.042 +- 0.081 / 0.409 +- 0.035 +- 0.067, gas-dominated 0.522 / 0.432 at 30 %; SHO36 Milky Way L2 canonical 0.545 (68 % 0.462-0.639, five-row envelope 0.430-0.701), alt 0.453 (0.383-0.529, 0.356-0.581); BTFR K406 0.465 +- 0.076 (H0 73) and K558-A 0.450 +- 0.073 (67.4); lensing K636 (W4-06, KiDS-1000 isolated blue lenses) 0.520 +- 0.091 +- 0.235 / 0.430 +- 0.075 +- 0.195; SHO32 cluster ceiling kappa < 1.4 to 2.1 / 1.2 to 1.7.
- Hand expectation, written now: LCK1 THEOREM-IN-CLASS for escapes with a free coefficient; LCK2 NOT SEPARABLE on canonical with every datum in hand; LCK3 CONSISTENT on both footings; synthesis LOCK-ADDS-NOTHING.

## 1. LCK1: the lock itself
1. For the adopted action and for each SHO33 case that forgets its start and is not killed as unhealthy (D1, D2, D3, D5, D6, D8, E3, E6, E8, F6, G1, G2, G3), state from SHO33's files: the condition for the attractor, its basin, how fast the ratio locks, and what the locked value depends on. Where SHO33 prints no rate, LCK1 derives the linearised rate from the stated action by hand or sympy (small, single, nice'd process). Nothing of SHO33 is rerun except to check a quoted number.
2. Theorem attempt (Lean, standard axioms only), written as premises then conclusion:
   - **L1 (free-coefficient escape).** The background depends on s only through c_i s^(p_i), i = 1..n, p_i not zero, each c_i a free coupling; r scales as s^-2 at fixed background. Conclusion: along (lambda s, lambda^(-p_i) c_i) the background is unchanged and r is multiplied by lambda^-2; the set of locked r is all of (0, inf); r is not constant over the class. Sharpness: a counter-model with the c_i held fixed has a constant r, so a pure-number lock needs a coefficient fixed from outside history.
   - **L2 (forgetting against lag).** y' = -Gamma (y - y*(t)), y*(t) = y*_0 + v t: exact solution; late-time lag exactly v / Gamma; if the start's memory at t0 is at most m (0 < m < 1), the lag is at most |v| t0 / ln(1/m). So a lock that has forgotten its start follows its target, and the observable is the target's history.
   - The step from an action to the premises is not in Lean; it is stated in words for each case.
3. Word: **THEOREM-IN-CLASS** if L1 compiles and its premises are shown (in words) to hold for every SHO33 escape that carries a free coefficient; **FOUND-ONLY** if not. Cases not covered are listed.

## 2. LCK2: what the lock predicts that a fixed Lambda does not
1. a0(z)/a0(0) at z = 0.5, 1, 1.5, 2, 2.5, 3 and the least-squares slope of log10 a0 against z over each datum's redshift range, for:
   - canonical lock: Lambda (flat); DES5, Pan, Uni CPL (sqrt(rho_DE(z)/rho_DE(0)));
   - alt lock (the critical density locked to a0^2): a0 ~ H(z)/H0, with Lambda (Omega_m 0.3153) and with the DES5 CPL dark energy (Omega_m 0.3153 unless the record holds the fit's own value, used then and named);
   - fixed-Lambda law (form B as adopted): flat on both footings.
2. Data, read only, already in the record: A0ZB3 b_ii and its interval; A0ZB5's sigma_tot per sample and its signal S; RCR1 / RC100 slope if the record prints one with an error (caveats copied). No new data, no new search, no download.
3. Rule per (pair of cases, datum): **SEPARABLE** if the difference of predicted slopes over the datum's range is >= 2 sigma_tot (statistical and systematic as the record gives them); else **NOT SEPARABLE**. If the record gives only stat, the word is computed and marked stat-only, information.
4. Word per footing: **EXISTING DATA SEPARATE** if any pair (Lambda against an evolving case on the same footing) is SEPARABLE by some datum; else **EXISTING DATA DO NOT SEPARATE**. The footing contrast (canonical lock against alt lock) is printed as information with the same rule.

## 3. LCK3: one coupling, several measurements
1. Sweep, read only: the kappa register, SHO15, SHO23, SHO36, the BTFR rows, every lensing and Milky Way determination of kappa or of a0 at z ~ 0 with a stated error. Each row: value per footing, stat, sys, sample, what it assumes (law, mass-to-light, distances and H0, geometry, kernel), source file.
2. Conversion: kappa = a0 / (c sqrt(G rho)), rho_Lambda (canonical) or rho_crit (alt) at H0 = 67.4, Omega_L 0.6847. Values quoted at H0 = 73 are listed as recorded, H0 noted.
3. Groups by data set: SPARC (all SPARC-based values; representative = SHO15, the record's value to quote); Milky Way (representative SHO36 L2, the action's own field; error = facing side of the five-row envelope; central-baryon 68 % as information); weak lensing (representative = the lensing value with the smallest total error that states a systematic and has a committed script); clusters (SHO32 ceiling, one-sided). Any other independent data set found with a total error enters by the same smallest-total-error rule.
4. Test T-A, per footing, groups only: sigma = sqrt(stat^2 + sys^2), facing side for asymmetric errors; inverse-variance mean; chi^2 with N-1 degrees of freedom. **CONSISTENT** if p >= 0.05; **TENSION** if 0.0027 <= p < 0.05; **INCONSISTENT** if p < 0.0027. The pair with the largest |k_i - k_j| / sqrt(sigma_i^2 + sigma_j^2) is named. Cluster: mean + 2 sigma below the lowest ceiling = CONSISTENT WITH CEILING.
5. Information, no word: T-A with stat only; T-A with each SPARC alternative (SHO23 full, SHO23 gas-dominated, K558-A, SHO15 at 21.5 %) as representative; T-B within SPARC pairwise at correlation 0 and 0.8; T-C the record's internal splits of one data set as printed (SHO23 inner / outer, SHO36 inside / outside 12 kpc, SHO15 ladder / flow) with their pair z.
6. Stated now: agreement does not tell the coupling reading from "kappa = 1/2 fitted"; both need one a0 everywhere at z ~ 0.

## 4. LCK4: wording (information only, applies nothing)
1. Draft two or three sentences that would replace "kappa = 1/2, fitted, not derived" under the coupling reading.
2. List every place in README.md, STANDING.md and the flagship (`deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex`) where a derivation of kappa is promised (PROMISE) or implied (IMPLIES), with file and line. Places that state "fitted" correctly are counted, not listed.

## 5. Synthesis word
- **LOCK-PREDICTS-NEW** if LCK1 or LCK2 yields a prediction that (a) differs from the fixed-Lambda law's for some datum by more than that datum's stated error would need to see it at 2 sigma, or for a named future datum, and (b) is not already in the record (README, STANDING, A0ZB1-5, AZT1, SHO33, the 2026-10-06 reading, L273 / L274, CFG689). The prediction and the datum that would test it are named.
- **LOCK-ADDS-NOTHING** if every prediction of the lock reading equals the fixed-Lambda law's for all data, or is already in the record.
- **NOT EVALUABLE** if the lock cannot be stated precisely in the record's classes, or a needed record number cannot be found or reproduced.
LCK3's word goes beside it and does not set it.

## 6. Checks
- K1: the DES5 template reproduces A0ZB5's five values to 0.002 dex. K2: kappa = 1/2 returns 9.3603e-11 and 1.1312e-10 (rel. 1e-4); the canonical / alt ratio is sqrt(0.6847). K3: T-A returns p = 1 for equal values and p = 0.0027 +- 0.0002 for a planted 3-sigma pair.
- Mutations (separate outputs, `_MUTATE`): wa sign flipped (K1 must fail); rho_crit used on canonical (K2 must fail); errors halved in T-A (the planted pair check must fail).
- Lean: L1, L2, and the words on the read values (`decide` on integers); every false twin must fail to compile.
- Audit: one independent Opus agent rereads the code and the sweep before the result is committed.
