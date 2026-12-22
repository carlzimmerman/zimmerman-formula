# NWT29 CANDIDATES. Committed alone, before any number of this lane

Criteria `../FROZEN_CRITERIA_NWT28_29.md` (24c1d30b0c), part NWT29, header and Controls; lane rules `../FROZEN_CRITERIA.md` section 4. Reading B: the
law's extra pull is sourced by baryons only; cold dark energy (a gravitating field component) adds its own weight as Newton says. Information
only; adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

**Record check.** Not done before. NWT14 says itself that no joint fit to both stacks was made; a search of the lane folders for a fit to both
stacks finds only it and the frozen text. SYN1 grades the law, form B, two caps and a light halo on Li et al.; none of those is repeated here.

**Not blind.** Known: every number of NWT14, NWT12R, DCS1, RAW11 and the frozen text's disclosures.

## 1. A correction to the brief, found by reading the graders, before any number

The task and the frozen text treat the problem as convex. It is convex for KRR, not for RAW11. RAW11's D7 grade (`grade_S`, 44 degrees of
freedom) first fits **one free level per lens bin**, L_b = m.d / m.m on 0.08 to 0.45 Mpc, and grades d against L_b m. So
chi2_RAW11(m) = h |d - L(m) m|^2, with h the Hartlap factor 0.7487 (200 patches, 48 points). KRR has no free level and no Hartlap factor.
What follows, fixed now:

- For **fixed** levels L (four numbers) the problem is convex and duality works.
- **Certificate.** chi2_RAW11(m) >= h |d - L m|^2 at L = L(m). For a box of levels, any y and any theta in [0, 1],
  max(e1, e2) >= theta e1 + (1 - theta) e2 >= the dual value, where the gain y.(L m) is linear in m and in L separately, so its largest value over class and box sits
  at a corner of each. The box of all levels the class can have (from certified bounds on m.d and m.m) is cut into pieces until each piece
  has a floor. The smallest is the certified floor. This relaxes "L is the inner fit" to "L is any level in the box", which only lowers it.
- **Upper value.** Local descent on the true max(e1, e2), levels fitted as the grader does, from the relaxed solution and ten random starts.

e1 = chi2_KRR - 73.68, e2 = chi2_RAW11 - 68.71. "The smallest maximum" is min over the class of max(e1, e2).

## 2. The class

NWT14's strict smooth set P0 unchanged: M_c/M_b = f(r/r_ta, lg M_b), even in ln r inside bins of 0.30 or 0.15 dex from 0.06 r_ta to r_ta, straight in lg M_b between nodes 0.5
dex apart from 9 to 12, every step >= 0, at most 5.41 M_b per node, nothing beyond r_ta. The 0.15 set contains the 0.30 set.

## 3. Masses, and how a profile is carried to Li et al.

The profile is a function of M_b and r/r_ta(M_b). KiDS stacks: the harness's masses (KiDS + 0.095 dex to GAMA's scale, early types +0.15). Li et al.: DESI masses on GAMA's scale
(-0.010 dex), early types +0.15 (NWT12R case A). Both are therefore on **one mass scale**, and the function is used as it is, at each lens's own M_b, with the same r_ta(M_b)
(harness layout, z 0.3, as LIP1 uses). Mass-scale errors that differ between the surveys are carried by NWT12R's cases A1, A2, A3 and B (its quoted range). Li et al.'s
model is LIP1's: lens + 0.013 x host, no neighbours; its 15 bins and Hartlap factor. Li et al.'s ratio is LIP1's group amplitude at 0.5 to 1.1 Mpc.

The minimiser may not be unique. The word uses the one the solver returns. As information: the best chi-square Li et al. can reach over the profiles
whose two KiDS excesses are at or below the smallest maximum (or 0, if that is under 0) plus 0.05.

## 4. Words, per footing

As frozen. Two gaps filled now: if the floor at 0.15 dex is at or below 0 and no profile at or below 0 is found, the word is **NOT EVALUABLE**.
"Smallest maximum at or below 0" needs a found profile graded by the graders themselves, not by the matrix.

## 5. The smallest share limit

The cap 5.41 becomes s, the same for every mass. Smallest s with the found maximum at or below 0, by bisection to 2 per cent between 0 and 100 M_b, at 0.30 and 0.15 dex, with a
certified floor above 0 at a stated smaller s. Then the same profile on Li et al. If none passes up to 100, say so.

## 6. How far the two stacks differ

Same catalogue, same lenses, same cut of 0.2 in photo-z, so most noise is shared. Per bin and radius (48 points): D = d_KRR - d_RAW11 as graded, in units of
sigma_KRR and of sigma_RAW11; then the same after one free level per lens bin (generalised least squares on all 12 radii), since the RAW11 line does not see the level. Two allowances:

- **generous**: the two noises are independent, C = C_KRR + C_RAW11 (an upper limit on what noise allows);
- **shared**: the jackknife covariance of the difference between RAW11's own cell and its own cell with the source cut 0.3 (and 0.1) in place of 0.2. Those share less than the two stacks
  should, so this is still on the loose side for shape noise; it says nothing about calibration.

chi-square of D under each, with levels free (44) and fixed (48). p < 0.01 under the generous one: DISAGREE BEYOND ANY NOISE. p < 0.01 under the shared one for both cuts only: DISAGREE BEYOND
SHARED NOISE. Else AGREE. Either of the first two means that neither line can be trusted at the level of the miss, and RESULT.md says so near the top. Also printed: how much each
chi-square moves when one stack's data are swapped for the other's (levels matched) with the model held.

## 7. Controls and MUTATE

- C1: law alone KRR 127.03 / 95.08, RAW11 84.61 / 85.09; DCS1's halo KRR 130.68 / 149.11, RAW11 70.56 / 70.39, through the matrix (0.01).
- C2: the matrix copy against the harness itself on the law, DCS1's halo and the final profiles, both stacks (chi-square to 0.01).
- C3: Li et al. through my path: form B 1.206 / 1.196 (NWT12R case A) to 0.001. C4: NWT14's four strict B values on KRR and RAW11 (0.05), from its tables.
- C5: plant. Data replaced by law + a known allowed 0.30 dex profile: smallest maximum must be at or below -60.
- C6: separate code recomputes every certificate and throws random members of the class at each.
- **MUTATE** (data halved, as frozen). Halving RAW11's data does not move its shape (the level absorbs it), so only KRR bites. If a footing's word is already NONE EXISTS
  the halved data cannot change it; there the plant of C5 is used instead (NWT14's rule). Exit 1, and the word must change on both footings.
- Lean: the maximum's dual bound, the corner rule for the levels, the comparison of the printed floors with 0. A twin that must fail.

## 8. Expected

Canonical NONE EXISTS 0.75 (KRR's own floor, 78.61, already gives 4.9 at 0.15 dex). Alt: BETWEEN 0.35, NONE 0.35, BOTH STACKS NOT LI 0.15, ALL 0.15. Stacks: DISAGREE BEYOND SHARED NOISE 0.7.

Termination line: NWT29; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
