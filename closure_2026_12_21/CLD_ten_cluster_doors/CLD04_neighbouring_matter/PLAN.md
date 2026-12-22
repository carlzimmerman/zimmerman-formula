# CLD04 plan: matter in neighbouring structures (written before any graded number of this lane)

Lane text: `../FROZEN_CRITERIA.md`, CLD04. kappa = 1/2, 5.41 and L* FITTED; footings printed side by side, never pooled; cold dark energy, never a particle. Information only: adopts nothing, moves no gate word.

**Not blind.** Known beforehand: JCF1's 17 rows; RT20's size of the term if left out (-0.006 to -0.045 dex, outer band); DR6's keys with the exclusion (heavy third moves by +0.002 dex, the wrong way, one light key by the other sign); the rival's own share (0.023 dex).
So I expect: summed as the rival sums it, the term helps the outer rows by 0.01 to 0.045 dex; with the exclusion it does close to nothing. The word is therefore expected to hang on the treatment, and the treatment is the thing to judge.

## 1. The term (primary)
- Function: ESH1's `ds_lin(R, z)` (linear matter, flat 0.3, sigma8 0.81, n 0.96, H0 = 100 h, as JCF1's rival at the same h) x Tinker 2010 bias, `200m`. One module, `cld04_term.py`, serves HSC, KiDS and the rival; ESH1's source text is executed, not retyped.
- Mass: M200m solved on form B's own total cumulative profile (baryons + cold share) of that cluster, mean density 200 x rho_m(z) of the same cosmology.
- HSC: added to form B's Delta Sigma at R = q r before the factor q and before 1 / (1 - Lz q Sigma); Sigma stays the halo's own, as in the rival. All three redshift bins, both bands, ESH1's weights and grader. Base rows: GLC3's M1 path (the one JCF1 uses).
- KiDS: added inside the record's grader (LSC1's driver, calibrated shear) at the grader's own bin centres, before its reduced-shear factor and weight. No miscentring of the term. 15 keys, both h, both footings. M1 gas for the seven joint-fit rows.
- Gate cell G-OUT-M3, six readings of LSC1's table: stars 0.034 + A4 gas, measured stars + catalogue gas, stars 0.034 + catalogue gas, each with the record's shear and the calibrated shear. The term changes the prediction only.

## 2. The bracket
DR6's C3 with this lane's bias and spectrum: beyond R200, extra density max(0, rho_mean (1 + b xi) - rho_form B) inside turnaround and b rho_mean xi outside it, put in as mass and projected by the same code (radii to 30 Mpc). The same rule for the rival: max(NFW, rho_mean (1 + b xi)).

## 3. Which is closer to right (judged by a rule fixed now)
Reference: haloes in simulations. (a) The published recipe for the halo-matter correlation: Hayashi and White 2008 (one abstract to be read). (b) Diemer and Kravtsov 2014 as coded in colossus: inner profile with its steepening + mean density + outer power law, colossus's own example values (norm 1.0, slope 1.5 at 5 R200m);
sweeps norm 0.7 and 1.5, slope 1.3 and 1.7, and the bias x correlation function as outer term. For the median clusters of the three KiDS gas thirds and the three HSC redshift bins, at the same M200m, z and c: band Delta Sigma (0.5-1.4 and 1.42-3.05 Mpc) of
NFW alone, NFW + term (sum), NFW with the exclusion, over the reference. The treatment with the smaller |lg ratio| in the outer band, averaged over the six, is called CLOSER; if the two differ by less than 0.01 dex, UNDECIDED. Form B's own profile is set beside the same reference at the same M200m (density at 1.5, 2, 3, 5 R200 and band Delta Sigma).

## 4. Double counting, like for like
Ratio of halo density to rho_mean (1 + b xi) at 1.5, 2, 3, 5 R200 for form B and for the rival's NFW (third medians; DR6's stored list is a second known answer), and the share of the linear term's band signal that comes from inside the radius where the halo is already denser. Joint fits printed for both models in three equal treatments: no term, sum, exclusion.

## 5. Samples quoted as masses
Pointed, X-COP, XXL, eFEDS: from the lanes' recorded fitting ranges, the change of a fitted NFW M500 when neighbours are in the shear and not in the fitted model (both treatments; typical mass and redshift of each sample). A row is touched only if the paper's mass carries no simulation calibration and no neighbour term AND the change is above 0.02 dex. Otherwise left alone, size printed.

## 6. Uncertainty and shifts
- shifts.json: form B's HSC and KiDS rows, d = primary, both h; standard cosmology none (it has the term). Extra error e = sqrt[(half of primary minus bracket)^2 + (0.10 x primary)^2]; the 0.10 is for bias and spectrum.
- These errors are common to the rows; the tool takes only independent ones. Printed beside it: the joint fit with one common vector instead, and with e = 0.
- shifts_bracket.json: the exclusion for both models. If section 3 finds the exclusion CLOSER, the first lines of RESULT.md say so and ask the lead to run both files; the frozen primary stays in shifts.json.

## 7. Words
- BREAKS A KEY: any of the 15 keys (measured stars, catalogue gas, calibrated shear; either h, either footing) or a gate-cell reading goes from |Z| <= 2 to |Z| > 2 with the primary.
- MATTERS: the tool's chi-square for form B falls by >= 4 at both h, or a row of the joint fit on its lensing error alone, or a gate-cell reading, crosses 2 at both h (one h only: add [ONE h]).
- SMALL otherwise. The primary sets the word; if the exclusion gives another word, add [HANGS ON THE TREATMENT].

## 8. Checks
KA1 term for the heavy third (lg M200 14.44, z 0.30) at 1.42, 2, 3 Mpc against DR6 1.29 / 1.44 / 1.60, RT20 1.26 / 1.40 / 1.54, CAG4 1.30 / 1.45 / 1.59: each within 10 %. KA2 term off: GLC3's HSC rows (M1) and LSC1's 15 keys returned to 1e-6; the rival's stored HSC rows returned by my copy of `shear` to 1e-6. KA3 DR6's density ratios at 2, 3, 5 R200 within 15 %.
MUTATE term x 5 must take a KiDS key from inside 2 to outside. If it does not, that is reported and the lane does not enter.
SECOND ROUTE own code, no colossus and no ESH1 text: Eisenstein-Hu spectrum, sigma(M), Tinker 2010 formula, J2 integral, own projection and stacking from stored per-cluster profiles; HSC outer and KiDS outer heavy shifts within 0.003 dex.
Sweeps (printed): sigma8 0.826; DR6's peak-background bias; bin average for bin centre; record gas for M1.

Order: checks with the term off, then the term, then sections 3 to 6. Scripts: cld04_term.py, cld04_kids.py, cld04_hsc.py, cld04_check.py, cld04_read.py. Anything changed later goes to DEPARTURES.md with before / after.
