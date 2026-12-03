# DR4FR1 frozen criteria: is there a magnitude-dependent proper-motion frame term in the Gaia DR4 wide-binary pairs?

**POST HOC, information only.** Written and committed alone before any signed proper-motion difference of any pair is formed or
averaged. No registered word changes in either direction: the registered DR4 wide-binary labels (250 pc) and DR4CS1's registered
word stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED (the project's constant; "the fit's normalisation" below is the
wide-binary pipeline's nuisance factor, a different quantity). Canonical (a0 = 9.36e-11) and alt (a0 = 1.13e-10) footings are never
pooled. Rule 6 stays ADOPTED. Nothing is adopted. No line of this lane may say that data confirm, support, rule out or close anything.
No network, no new data. Read-only outside this folder.

## 0. Disclosure of what was seen before these criteria

Seen (results files of earlier lanes): DR4OF1 (best single description: an added relative velocity of about 0.10 km/s per axis in
a subset of pairs; one fixed proper-motion systematic on all pairs fits poorly), DR4SC1 and DR4EST1 (the fit's normalisation is
5-7 sigma high in the faintest third and the farthest slices; the shell is about 6 % high everywhere), DR4BF1 (brightest
apparent-magnitude third near Newton, middle third far higher: +0.27 in gamma-hat within 250 pc, +0.16 in the shell), DR4TR1
(no companion model reproduces the middle-third pattern), DR4RV1 (pairs with two radial velocities show almost no sky-plane
excess), DR4SX1 and DR4UX1 pools (close +0.0377 / +0.0606, mid +0.0545 / +0.1071 for U / V).
Before freezing, only the COUNTS of pairs per magnitude class were formed (sample V 27,418 pairs, sample U 23,524 pairs;
X13 = 9,408 / 8,995 pairs; X11 = 2,809 / 5,461; X16 = 8,671 / 7,938). No proper motion of any star of these pairs was read
for this lane before this file was committed.

## 1. PROVISIONAL statements (from memory, not checked against the literature in this lane)

- PROVISIONAL: Gaia DR2 bright stars (G below about 13) carried a proper-motion reference frame rotating relative to the faint
  frame by up to about 0.1 mas/yr (Lindegren et al. 2018; Brandt 2018). EDR3 / DR3 corrected most of it in the pipeline, and a
  residual spin of a few tens of microarcsec/yr for G below about 13 was reported (Cantat-Gaudin and Brandt 2021).
- PROVISIONAL: the on-board window class changes near G = 13 and G = 16, and gating is used for stars brighter than about G = 12-13;
  calibration discontinuities near G = 11-13 and 16 were seen in earlier releases.
- Whether Gaia DR4 carries such a term is unknown; that is the question of this lane.

## 2. Samples (fixed)

- **U** = DR4SX1's sample U (within 250 pc, 0.3-100 kAU; `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv`,
  read-only; 23,524 pairs); stars from `real_research/data/widebinaries/dr4_extract/stage_A.npz`.
- **V** = DR4UX1's sample V (250-500 pc, 0.3-100 kAU, 27,418 pairs). It exists only in a session scratch folder; it is copied into
  this lane's git-ignored work folder and accepted only if its sha256 equals the one DR4UX1 committed in `ux1_build.json`
  (f1e214a6aaa8221a...). If not, it is rebuilt with `ux1_build.py --fallback` and the departure written down. Stars from the shell
  extract's `stage_A.npz`.
- **Registered catalogues** (for gamma-hat): the 7,416-pair 250 pc catalogue and the 13,111-pair DR4CS1 shell catalogue, loaded by
  DR4UG1's `ug1_common.load` / `load_vel` (read-only).
- Pairs at 0.3-30 kAU are used for the coherence fits (the 30-100 kAU pairs lack the chance-alignment cut in V); the
  rotation fits are also repeated on 0.3-100 kAU as information.

## 3. Signed differences (fixed)

For each pair, B = the star with the smaller phot_g_mean_mag (brighter), F = the other. Delta_mu = mu(B) - mu(F) in (mu_alpha*,
mu_delta), mas/yr. Perspective terms (the barycentre's own motion seen from two directions): the pair's common space velocity
is built from the mean proper motion of the two stars, the catalogue distance d_pc, and the radial velocity (the mean of the
measured ones if either star has one, otherwise the velocity model's mean, DR4CS1's VSUN and V_ASYM with no dispersion); each
star's predicted proper motion at its own sky position and the common distance is formed, and their difference (B minus F) is
subtracted. The depth term (unknown line-of-sight separation) is not subtracted (no measurement; zero mean for bright-minus-faint
ordering). Error per axis: sqrt(e_B^2 + e_F^2) from the catalogue errors. Check K1: |Delta_mu raw| x 4.74047 x d_pc / 1000 equals
the catalogue's v_perp_kms (relative 1e-6) for every pair, else stop.

Weights (efficiency only; validity comes from the sandwich errors and the sign flips): w = 1 / (e^2 + s_orb^2) per axis with
s_orb = 0.6 x sqrt(G M_tot / s) / (4.74047 x d_pc / 1000) mas/yr (catalogue masses and projected separation).

## 4. Classes (fixed before any difference is averaged)

Magnitude intervals: I0 G < 11, I1 11 <= G < 13, I2 13 <= G < 16, I3 16 <= G (< 17 by the sample cut).
- Same-side classes (controls): SS0, SS1, SS2, SS3 = both stars in I0, I1, I2, I3.
- Boundary classes (overlapping; the word classes): X11 = G_B < 11 <= G_F; X13 = G_B < 13 <= G_F; X16 = G_B < 16 <= G_F.
- STRADDLE = any pair whose two stars lie in different intervals; SAME = the union of SS0-SS3.
- Information: the six exclusive interval combinations (Ii, Ij), i < j; the boundary scan B = 12.00, 12.25, ..., 14.00
  (class G_B < B <= G_F, rotation fit only; no word).

## 5. Fits (fixed)

(a) constant: Delta_mu = (c_a, c_d) (2 parameters). (b) rigid rotation: the difference field of a spin omega of F's frame
relative to B's frame (both observed against the same sky): Delta_mu(B - F) = -(omega x r_hat) projected on (e_alpha, e_delta),
i.e. Delta_mu_alpha* = -( -omega_x sin(dec) cos(ra) - omega_y sin(dec) sin(ra) + omega_z cos(dec) ),
Delta_mu_delta = -( omega_x sin(ra) - omega_y cos(ra) ) (3 parameters, ICRS axes, mas/yr; positive omega = F's frame spins
positively about that axis relative to B's). Information: rotation + glide (6 parameters, vector spherical harmonics of degree 1).
Weighted least squares with the weights of section 3; covariance = the sandwich (HC0) estimator from the pairs' residuals.
Null: 200 random sign flips of whole Delta_mu vectors (seed 20261241); the flip chi2 mean m_f is recorded, and the significance
is the Gaussian two-sided equivalent of chi2_obs / max(1, m_f / k) on k dof (k = 2 constant, 3 rotation), with the empirical
flip p-value printed beside it. Sizes: |omega| in mas/yr, and as a velocity 4.74047 x |omega| x d / 1000 at d = 150 and 375 pc.
Per sample (U, V) and combined (U + V, one fit over both samples' pairs).

## 6. Words (combined U + V, 0.3-30 kAU)

- **FRAME TERM PRESENT**: at least one of X11, X13, X16 shows a coherent term (fit (a) or (b)) at 5 sigma or more, while every
  same-side class SS0-SS3 is under 2 sigma in both fits.
- **FRAME TERM NOT PRESENT**: X11, X13 and X16 all under 2 sigma in both fits, AND the power condition holds: the 1-sigma error of
  each omega component in X13 is at most 0.010 mas/yr (a 0.03 mas/yr term along any axis would be at least 3 sigma). The stated
  power is printed either way.
- Else **UNDECIDED**.
- Only if PRESENT: subtract the fitted term of each boundary class reaching 5 sigma (X13 first, then any other in the order
  X11, X16, each from its own pairs only once) from those pairs' relative motions and recompute (section 8). **EXCESS EXPLAINED BY
  THE FRAME TERM** if at least two-thirds of the flat offset (the combined U + V 0.3-30 kAU r_b excess over Newton, pooled with
  the data weights) is removed; **EXCESS PARTLY EXPLAINED** at least one-third; else **EXCESS NOT EXPLAINED**.
- If NOT PRESENT or UNDECIDED: the impact of the fitted X13 term (whatever its size) is computed anyway as information, no word.

## 7. Where the excess lives (no correction)

For STRADDLE vs SAME, and X13 vs its complement, per sample:
- binned r_b (DR4SX1's 15 bins, DP8's statistic against DR4SX1's extended model population) with Newton references from 64
  conditioned mock skies per sample (DR4SX1's / DR4UX1's machinery, H0 only, subsets = these classes); close (0.3-2 kAU) and
  wide (2-30 kAU) pools with the data weights; errors = DP8 bin errors plus mock scatter / sqrt(64);
- the frozen fit's gamma-hat on the registered catalogues per class, per footing, with the fit's normalisation free (F) and fixed
  (K, at the full catalogue's own fitted value per sample and footing; the mocks fixed at each mock sky's full-catalogue value),
  each against the mean of 64 conditioned Newton mock catalogues of the same class (DR4BF1's realisation recipe, H0 only, new seeds
  20261241000 + k for 250, 20261241500 + k for the shell). Delta = data - mock mean; error = the data's sigma_fit (F) or the K
  fit's sigma, combined with mock scatter / sqrt(64). Difference STRADDLE - SAME with its z.

## 8. Impact (section 6 decides whether it is a word or information)

With Delta_mu corrected (the fitted field removed from the affected pairs only; the sign follows each pair's B-F orientation),
v_perp = 4.74047 |Delta_mu raw - field| d / 1000; then: (i) the flat offset (combined and per sample pools 0.3-30 kAU),
(ii) the rise (mid - close) per sample and combined, (iii) gamma-hat F per footing for both registered catalogues, (iv) DR4BF1's
apparent-magnitude terciles (its edges, its seed 20261203 for the data fit): the middle-minus-bright gamma-hat difference, (v) the
250 pc vs shell difference of the mid pool. Share removed = 1 - corrected / original for each; the Newton references are not
changed (they hold no frame term).

## 9. Twins (mock pairs from the real positions, magnitudes, errors and weights; 20 realisations each, seeds 20261242000 + 100 t + k)

Mock Delta_mu = the real perspective-corrected Delta_mu with its sign flipped at random per pair (removes any coherent term,
keeps the amplitude and error distribution), plus the planted part:
- **TW-ROT** omega = 0.05 mas/yr along (1, -1, 1)/sqrt(3) planted on every pair with G_B < 13 <= G_F (all samples): bites if the
  mean recovered X13 vector over 20 is within 2 standard errors of the planted one in every component and the median |omega_hat|
  is within 0.035-0.065 mas/yr.
- **TW-0** nothing planted: bites if no realisation reads FRAME TERM PRESENT and X13's rotation is under 2 sigma in >= 17 of 20.
- **TW-ISO** the companion recipe: on a random half of all pairs an isotropic added relative velocity, 0.10 km/s per axis
  (Gaussian, random direction), converted at each pair's d: bites if no realisation reads PRESENT and X13's rotation is under 2
  sigma in >= 17 of 20.
- **TW-MUT** mutated class: omega = 0.05 mas/yr (same direction) planted on X13 AND on SS2 (a same-side class): bites if the word
  is not FRAME TERM PRESENT in >= 17 of 20 (the control catches the mutation).
A twin that does not bite prints NO WORD for the frame word (the rule alone is printed beside it).

## 10. Second path

The rotation fit is repeated by an independent route: unit vectors and the 3D cross product in ICRS Cartesian coordinates, the
tangent-plane residual minimised by scipy.optimize.least_squares (no closed-form normal equations), errors from a 200-sample
pair bootstrap. PASS if every class's omega components agree with the first path within 0.1 of the first path's sigma (point
values) and the bootstrap sigmas within 25 %.

## 11. Files

FROZEN_CRITERIA.md (this file, committed alone first); DEPARTURES.md (append-only); code fr1_*.py; compact outputs *.out / *.json;
large arrays only in the git-ignored work folder; RESULT.md leads with the words and a plain-language paragraph.
