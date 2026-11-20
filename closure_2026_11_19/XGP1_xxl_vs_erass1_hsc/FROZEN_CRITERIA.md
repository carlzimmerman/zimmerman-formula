# XGP1 frozen criteria: why does form B read +0.02 on XXL's gas-rich half but +0.21 on eRASS1 x HSC at similar gas mass?

Written 2026-11-19 before any cause's effect was computed. Known before freezing (not blind): CAG2's results (XXL x HSC S4 sum ratio
+0.082 to +0.108; high-gas half +0.016, low-gas half +0.349; A4: ESH1's 62 eRASS1 clusters per cluster +0.206 +- 0.028, gas over lensing
mass 0.082), ESH1's stacked +0.225 to +0.252 (central +0.239), CAG4, CAG1 (gas cross-calibration 1.091, K18 stars +0.073). Looked at
before freezing: column headers of the XXL / eRASS1 tables, the sky position of XXL-N (l 170.5, b -59.4, i.e. outside the eROSITA-DE
half, l > 180; one eRASS1 primary source lies in the XXL-N box). kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field
component, never a particle. Not theory closed. No scorecard row, no `project_apeiron`, nothing committed.

## Statistic (the same for both samples)
L_S = log10(sum M_lens / sum M_pred) at the aperture, form B = the record's predictor through CAG2's code (read only; `formb_M` of
`cag2_d1.py` and `formb` of `cag2_grade.py`), central cell canonical / f* 0.034 / h 0.672; all four cells (f* {0.034, 0.0615} x h
{0.672, 0.686}) and the alt footing (a0 1.132e-10; canonical 9.3603e-11) reported. Bootstrap sigma (2000 draws, seed 11).
- XXL (X): CAG2's S4 (42 clusters, Eckert 2016 M_gas,500 at r500,MT; Umetsu 2020 HSC NFW M200c, c200c -> M3D(< r500,MT)).
  X_hi / X_lo = halves split at the median M_gas as in CAG2.
- eRASS1 (E): CAG2 A4 = ESH1's 62 gas-bearing association clusters, Okabe 2025 M500WL at r500,WL, catalogue MGAS500 x 10^0.005
  moved from R500,cat to r500,WL with the record's gas shape.

## The difference to explain
- **Primary D_hi = L_E - L_X_hi** (the stated puzzle). Secondary D_all = L_E - L_X (all 42), and D_stack = ESH1 stacked level (+0.239
  central) - L_X_hi. sigma_D = quadrature of the two bootstrap sigmas (independent clusters, independent lensing).
- Identity reported for every sample: L_S = log10(sum M_lens / sum M_gas,ap) - log10(sum M_pred / sum M_gas,ap) ("gas/lens" data term
  and form B "multiplier" term), so the difference is split into a data part and a model part.

## Frozen cause list (effect Delta in dex = how much of D_hi the cause removes; Delta > 0 shrinks the gap)
| id | cause | how it is computed | counted in the central sum? |
|---|---|---|---|
| a1 | gas method, direct: same clusters in both samples | cross-match XXL (Umetsu 2020 coords) to eRASS1 primary v3.2 (2 arcmin, dz < 0.03); compare gas at the same radius | yes if >= 3 matches, else NOT EVALUABLE (0) |
| a2 | gas method, same-cluster calibration of eRASS1 MGAS500 against deep pointed X-ray | E's gas x k: central k = 1.091 (record's ACCEPT + X-COP same-cluster set, as CAG1 G1), bracket [1.00 (CAG2 D1 bright LoCuSS/CCCP, median +0.004 dex), 1.236 (X-COP alone)]; Delta = L_E - L_E(k) | yes (central), bracket in sigma |
| a3 | gas-mass scale at fixed X-ray temperature (descriptive) | median log M_gas at fixed T, eRASS1 (KT with rel. error < 0.3) vs XXL (Eckert T, 105 clusters), common T range, power law fitted to XXL | no (descriptive; eROSITA vs XMM T calibration unknown here) |
| b1 | aperture: eRASS1 read at its X-ray R500,cat (XXL's convention: X-ray-defined radius) | NFW(M200WL, c200WL) -> M3D(< R500,cat), gas at R500,cat unmoved; Delta = L_E - L_E(b1) | yes |
| b2 | aperture: XXL read at r500 from its own HSC M500 (the WL convention) | gas moved from r500,MT to r500,HSC by the record's shape; Delta = L_X_hi(b2) - L_X_hi | reported only (b1 is the counted harmonisation) |
| c1 | stack vs per cluster (eRASS1) | ESH1 stacked level minus L_E (stored ESH1 value) | relates D_stack to D_hi; not in the sum for D_hi |
| c2 | per-cluster lensing noise / prior (Eddington) in XXL | XXL with Umetsu's bias-corrected WL-calibrated M500,MT at r500,MT (no per-cluster noise) vs NFW posterior; Delta = L_X_hi(c2) - L_X_hi | reported; see "scaling-relation pair" |
| c2E | the same on eRASS1 | catalogue M500,cat (count-rate relation calibrated on HSC/DES/KiDS shear) at R500,cat; scaling-relation pair D_scal = L_E(c2E) - L_X_hi(c2) | D_scal reported as an alternative difference, own word line |
| c3 | XXL S/N cut (bracket) and posterior median M200Med instead of mean | L_X_hi with SN >= 2; with M200Med / c200Med | bracket only |
| c4 | weighting | inverse-variance mean of L_i, both samples | reported only |
| d1 | selection: XXL class C1 only | Delta = L_X_hi(C1) - L_X_hi | yes |
| d2 | selection: eRASS1 lensing-side filter (12 poor-fit clusters excluded by Okabe) | E with poor-fit added (those with gas and M500WL); Delta = L_E - L_E(+poorfit) | yes |
| d3 | richness (eRASS1) | L_E above vs below the median lambda | reported only |
| e1 | mass and redshift distributions | match each E cluster to its 3 nearest X clusters in (log10 M_gas,500, z), each axis scaled by X's std, with replacement; Delta = L_X(matched) - L_X_hi | yes |
| e2 | the reverse: E restricted to X_hi's ranges (M_gas and z inside X_hi's 5-95 % range) | Delta = L_E - L_E(restricted) | reported only |
| f1 | stellar term, chain | same f* cells both sides | 0 by construction (checked) |
| f2 | stellar term, one measured prescription for both | Kravtsov 2018 M*_500(M500) at the X-ray M500 (E: M500,cat; X: M500,MT from r500,MT), f* = M*/M_gas; Delta = [L_E - L_E(f2)] - [L_X_hi - L_X_hi(f2)] | yes |
| g | statistics | Z of D_hi, D_all, D_scal; residual Z | the gate below |
| h | lensing pipeline (HSC S16A, Umetsu 2020, vs HSC S19A, Okabe 2025: photo-z, dilution, c priors) | not computable here; bracket +-0.035 dex (CAG1 D1: Okabe Pz vs CC masses) | bracket only |

Combining (frozen): Delta_tot = a1 (if evaluable) + a2 + b1 + d1 + d2 + e1 + f2, each computed as a single change from the base (not
cumulative); also one JOINT run where all counted changes are applied together (reported; the word uses the joint run when it exists).
Residual R = D_hi - Delta_joint. sigma_R = quadrature of sigma_D and the half-ranges of the a2 and h brackets.

## Words (frozen)
- **NO VERDICT**: sigma_D > 0.12 (no power), or the known-answer checks fail.
- **RECONCILED**: |R| <= 2 sigma_R and |R| <= 0.06 dex.
- **PARTLY**: not RECONCILED, and Delta_joint / D_hi >= 1/3.
- **UNEXPLAINED**: not RECONCILED, Delta_joint / D_hi < 1/3, and |R| > 2 sigma_R.
- If the raw difference is itself below 2 sigma_D, that is stated next to the word ("the raw difference is not significant").
- **FRAGILE**: any bracket end (a2 1.00 / 1.236; c3; h +-0.035; f* and h cells; footings) flips the word.
- Same word lines applied to D_all and D_scal (reported, D_hi carries the lane's word).

## Hand estimate (before computing)
a1 NOT EVALUABLE (XXL-N is in the eROSITA-RU half). a2 +0.04. b1 within +-0.03. c1 +0.03 (stack above per cluster). c2 +0.0 to +0.05.
d1 ~0, d2 -0.01 (adding poor-fit raises L_E). e1 +0.05 to +0.10 (XXL L rises steeply as gas falls; matching to E's z and gas pulls
toward the low half). f2 +0.03 (eRASS1 is gas-poor, so a common stellar mass adds more to E). Data term: E's gas/lens 0.082 vs X_hi
~ 0.11 -> about 0.13 dex of the 0.19 is the gas/lens ratio. D_hi ~ +0.19 +- 0.07 (Z ~ 2.7). Expected word: PARTLY.

## Known-answer checks (frozen; failure -> NO VERDICT)
- KA1: this lane's XXL statistic reproduces CAG2 S4 L_S in all four cells within 0.005 dex (+0.082 to +0.108), and the halves +0.016 /
  +0.349 within 0.005.
- KA2: this lane's eRASS1 per-cluster statistic reproduces CAG2 A4 +0.206 within 0.005.
- KA3: ESH1's stacked level re-run in-process (ESH1's grader exec'd read-only up to its read-out) gives the H-Z combined central
  L_out within 0.005 of ESH1's stored +0.239 (four cells +0.225 to +0.252).
- KA4: footings: alt equals canonical (max |difference| < 1e-6 dex) on X and E.
- KA5: f1 check: the chain's f* enters both samples identically (same function, same cells).
- **MUTATE (must bite)**: XXL's (M_gas, r500,MT) pairs permuted across XXL clusters (seed 7) before the halves and the matching are
  formed. It bites if L_X_hi moves by >= 0.05 dex AND e1's Delta moves by >= 0.05 dex. If it does not bite, the e1 and halves reading
  is NOT EVALUABLE.

## Data budget
No new download expected (all inputs are on disk from CAG2 / ESH1 / the record's eRASS1 catalogue). At most 30 MB into
`_external_data/xgp1/` if needed.
