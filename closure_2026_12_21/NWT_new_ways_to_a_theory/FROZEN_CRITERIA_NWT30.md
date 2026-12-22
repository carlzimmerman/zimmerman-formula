# NWT30 FROZEN CRITERIA: why do two stacks of the same KiDS-1000 lensing disagree, and which one is right?

Committed alone, before any script or number of this lane. Information only: adopts nothing, moves no gate word, G11a stays FAILS whatever comes out; a change of its data would be
Carl's decision. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. The lane rules of `FROZEN_CRITERIA.md` section 4 apply in full.

## 1. The question

G11a is graded on the published isolated-lens profiles of Brouwer et al. 2021 (KRR harness). RAW11 rebuilt them from the raw shear of the same catalogue. Known before this freeze:
RAW11 (9 December) saw the level differ per lens bin and wrote that the source is not identified, and that the published n(z)-based critical density and the calibration per redshift bin were not reproduced.
NWT29 (unreviewed): published over rebuilt is 1.01, 1.00, 0.80, 0.86 in the four mass bins; shapes differ by up to 4.4 published errors in the heavy bins; the published errors are 0.6 of the
rebuilt ones; swapping the data moves the graded chi-squares by 37 to 72. Which is right decides how far G11a's numbers, and every lane built on either stack, can be trusted.

## 2. Work, in this order

**A. Counting, before anything else.** From the raw catalogue: for each lens bin and ring, the shape-noise error from the number of lens-source pairs, the weights and the ellipticity scatter. Compare with the published
errors and with RAW11's jackknife. State which set is consistent with shape noise plus a reasonable large-scale part, and which is not.

**B. The estimator as published.** Read the method in the paper (arXiv 2106.11677; web pages may be read, nothing downloaded) and rebuild it step by step from the raw catalogue, starting from RAW11's estimator and changing ONE thing at a time, in the order written in
CANDIDATES.md before any number: critical density from the calibrated n(z) behind each lens instead of point Z_B; multiplicative calibration per redshift bin; source cut; lens redshift and cosmology conventions (physical or comoving, h);
the isolated-lens list and the stellar-mass bins; ring edges and mean radius; random-point subtraction; boost; pair weights.

**C. Regrade, information.** With the estimator that agrees best with the published profiles, and with the best justified one if different: form B, the law alone, the law plus DCS1's halo, on 48 points with that estimator's own covariance.

## 3. Words

Agreement means: all four levels within 5 per cent or 2 sigma (independent parts only) of 1, and shape chi-square p >= 0.01 with noise correlated as measured between the two estimators.
- CAUSE FOUND: one named change, or two together, brings agreement. Say which stack is the faulty one, or that both are legitimate choices.
- PARTLY: the levels agree and the shapes do not, or the other way round, or fewer than all four bins.
- NOT FOUND: no tried change does it. List what was excluded and by how much each moved the levels.
Second word, on the errors: PUBLISHED ERRORS TOO SMALL / REBUILT ERRORS TOO LARGE / BOTH FAIR (different estimators), from part A.

Known answers: RAW11's stored rebuilt profile is returned first, to 1e-6; an injected shear signal is recovered within its error; a cross shear consistent with zero. MUTATE: scale the raw ellipticities by 1.2; the levels must follow and the word change; exit 1.
Lean only if something exact is claimed.

## 4. Fairness

The answer may make form B's fail milder or worse. Hand estimate before any number: CAUSE FOUND 40 per cent, PARTLY 40; the likeliest cause is the critical density for the two far lens bins, where a point redshift per source is worst; second, the lens list.
No choice may be preferred because of what it does to form B, and part C is computed only after the words of section 3 are written down and committed.
