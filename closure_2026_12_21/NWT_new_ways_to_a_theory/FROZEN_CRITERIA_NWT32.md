# NWT32 FROZEN CRITERIA: is the light bending seen around random points real, and how high is the lensing data without it?

Committed alone, before any script or number of this lane. Information only: adopts nothing, moves no gate word; G11a stays FAILS and any change of its data is Carl's decision. kappa = 1/2, 5.41 and
L* FITTED. Footings never pooled. The lane rules of `FROZEN_CRITERIA.md` section 4 apply in full.

## 1. The question

NWT30 (unreviewed): the published isolated-lens profiles and the rebuild from the raw shear agree to 1 to 5 per cent only when random points are NOT subtracted. Many random points over the whole footprint show +0.14 and
+0.18 Msun/pc^2 at 1.9 and 2.6 Mpc (3.1 and 5.4 sigma; lenses about 1.04). Subtracting them puts the published levels 5 to 16 per cent above ours. The paper quotes a far smaller random signal, about 1.85 per cent of the
lenses' (PROVISIONAL). KSY1 found none at 0.5 to 1.1 Mpc within +- 0.167, too coarse to see this one. NWT30's regrade (known): with footprint randoms subtracted the law alone reads 65.5 / 59.3 with jackknife errors and 80.4 / 69.6 with
shape noise, form B 114.7 / 119.1 and 97.0 / 95.3, line 73.68; without randoms subtracted 93.4 / 69.5 and 155.5 / 154.0. So the answer decides how the galaxy law itself reads on this row.

## 2. Part A: an independent stack

Own code, no import from NWT30 or RAW11 (their written descriptions may be read; their numbers are known). Lens list V8's rule rebuilt from its description, calibrated n(z) behind each lens, KiDS DR4.1 catalogue. Give the lens
profile without randoms and its ratio to the published one per bin. Agreement with NWT30 means each level within 3 per cent.

## 3. Part B: the random signal

Same estimator around random points, split the ways that tell causes apart:
1. uniform over the true footprint with masks handled two ways (a point counts if sources lie near it; a point counts only if the source density in a ring around it is normal);
2. by sky: the two hemispheres, near field edges and away from them, by pointing position (distance from the pointing's centre);
3. by source redshift bin, and with the mean ellipticity removed per pointing and bin;
4. random points kept away from bright-sample galaxies, and random points drawn with the bright sample's own density (their own lensing must not be mistaken for a fault);
5. cross shear and rotated ellipticities beside each;
6. the same with the KiDS-Legacy shear if it is on disk.
Errors from the sky (patches of at least 5 deg^2), never from shape noise alone. At least 20 random points per lens in the deciding rows.

Word: SYSTEMATIC, SUBTRACT IT (at least 3 sigma at 1.3 to 3 Mpc in both hemispheres or both catalogues, not removed by a better choice of points) / FAULT OF THE POINTS (a stated better choice of points brings it below 2 sigma) /
REAL MASS (it follows galaxies: gone when points avoid them, present when they do not) / NOT SETTLED.

## 4. Part C, only after the word of part B is committed: the row, as information

With the profile the word calls for (subtracted or not), own covariance from the sky and shape noise beside it: form B, the law alone, the law plus DCS1's halo on 48 points; model neighbours recounted for this lens list. Also the law alone's
level and slope at 0.5 to 1.1 and 1.3 to 2.7 Mpc against the data. State plainly whether the law alone stands on this row or not, per footing, and what it hangs on.

## 5. Controls and MUTATE

A planted shear returns within its error; rotated ellipticities scatter as counted; a planted additive ellipticity of 5e-4 in one hemisphere is seen by part B. MUTATE: raw ellipticities x 1.2, levels follow and the word of part A changes; exit 1.

Hand estimate before any number: part A agrees 85 per cent; part B FAULT OF THE POINTS 35, SYSTEMATIC 30, NOT SETTLED 30.
