# SLS2 FROZEN CRITERIA: RULE G tested on the hosted lenses it was not built on (2026-11-20)

SCRATCH lane, untracked (commit freeze holds). Owner: "Yes, test it". Written before any SLS2 script, pair count or
amplitude. sha256 printed by every graded script before any statistic. Footings canonical (a0 9.3603e-11) / alt
(1.1312e-10) graded separately, never pooled. kappa = 1/2 FITTED. Adopts nothing. Cold component = cold dark energy,
never a particle. Never "the data favour the framework".

## Seen before freezing (disclosed)
All of SLS1 (host-free numbers, run outputs), the lead's relay (zero-SF minus rest +0.34 +- 0.26 N vs +1.56 +- 0.27 S;
ordinary early 1.82 N vs 1.33 S), NFS1 RESULT.md (s = -0.20; observed rich / poor needs s = 0.82 +- 0.15), ILC1
RESULT.md's W10 lines (W10 law-vs-LCDM Delta chi2 +93 to +287, host-carried outer signal per KO1). No amplitude, shape
or neighbour term of any HOSTED lens (W10 minus host-free) has been computed or seen by me.

## RULE G (as relayed; nothing fitted)
Every catalogued galaxy carries its own law halo set by its own baryons with the one constant a0; halos add linearly as
mass; the mean is removed (background from sky positions of other lenses, as SLS1). Three readings on the same stacks:
- L: the lens's own law halo only (ILC1 law cells).
- G: L + bracket (a): each excess neighbour's point M_b + its law halo, offset by s, summed linearly (SLS1's bracket (a)),
  computed PER LENS from its own pairs (real minus the mean of two background draws). Primary: W 230, uncorrected.
- T: L + b + s_T (a - b), s_T = -0.20 (NFS1), b = SLS1's summed-field bracket (law on lens M_b plus deprojected excess
  baryons, c = 0.544, sign-symmetric), computed per group of (type, log M_b 0.2, z 0.1, class cell).
Pool, masses, gas formula, pair window (s <= R_h, |dchi| < W), background construction (2 draws of same-type lenses with
|dchi| > 500 Mpc at the lens's chi and distance) exactly as SLS1.

## Samples
W10 = lr_lenses (181,477). Host scan reproduced from the pairs: host = pool galaxy with log M* >= log M*_lens + 0.3,
s <= R_h, |dchi| < 230, not the lens. Hosted = at least one host; the count must equal 140,810 and the host-free count
40,667, else NO VERDICT. Primary graded classes: hosted early (u-r > 2.0), hosted late. Reference classes: host-free
early / late. Subclasses (reported, graded only through the s table): host-to-lens M* ratio of the most massive host
(tertiles), projected distance of that host in units of R_h (tertiles), number of hosts (1, 2+), KiDS-N (dec > -15) / S;
each subclass reweighted to its parent hosted class's joint histogram of (log M_b 0.2) x (z 0.05) x (u-r 0.3). N / S
is also run for the host-free reference classes.

## Statistic (as SLS1)
D_k = 4 G sum(w WG) / sum(w WW), model M_k = sum(w WW cell) / sum(w WW); bins 1-14 primary; 50-patch delete-one
jackknife, Hartlap (50-14-2)/49. Every jackknife sigma is read x1.25 (SLS1's halves nulls) and every chi2 is divided by
1.5625 before a p-value is taken (raw chi2 also printed). Differences and s use the joint jackknife (each realisation
refit, A_ref recomputed in the same realisation).
- A_X (X = L, G, T): one free amplitude per class.
- A_ref,X = A_X of the host-free class of the same type.
- s per class: data = A_ref,G [L + b + s (a - b)], s fitted by GLS with A_ref,G fixed (from the same jackknife
  realisation); weighted mean over classes with 1 / sigma^2 (primary: the two primary classes).
- chi2 at fixed A_ref for L, G, T (A_ref of each reading from its own host-free class), and their differences.

## RULE G's frozen predictions
(i) level: A_G(hosted class) - A_G(host-free same type) consistent with 0 (pass |z| < 2, fail |z| > 3; sigma x1.25).
(ii) shape: G with free amplitude, bins 1-14, p (chi2 / 1.5625, 13 dof) >= 0.01 passes, < 0.001 fails; also reported:
     outer bins 1-6 (the host-dominated range) chi2 and p (6 dof) at the fitted amplitude.
(iii) s: within 2 sigma of 1 passes; more than 3 sigma from 1 fails; also reported against 0 and -0.20.

## Verdict per footing
- NO VERDICT: host counts not reproduced, a known answer fails, or a mutation arm fails.
- NO POWER: sigma of the weighted-mean s > 0.5 AND both level sigmas > 0.25.
- RULE G HOLDS ON HOSTED LENSES: (i), (ii), (iii) all pass for both primary classes (s: weighted mean).
- RULE G FAILS: any primary class with level |z| > 3, or shape p < 0.001, or weighted-mean s more than 3 sigma from 1.
- PARTLY: otherwise (state what passes).

## Mutation arms and known answers
- MU-SWAP: per-lens neighbour terms (a) permuted among all W10 lenses of the same type inside cells of (log M_b 0.2) x
  (z 0.05) x (u-r 0.3), 10 permutations. Statistic: Delta = chi2_G - chi2_L at fixed A_ref, summed over the two primary
  hosted classes (A_ref recomputed from the swapped host-free classes). Passes if the real Delta is below every swapped
  Delta (G loses its advantage under the swap); if the real Delta is not negative, the arm is reported as NOT
  APPLICABLE (G has no advantage to lose) and does not by itself void the verdict.
- MU-PLANT: WG replaced by WW x A_ref,G [L + b + s_p (a - b)] / (4 G) plus the real residual about the class's best G
  fit, s_p = 0.5, both primary classes; recovered s within 2 sigma (x1.25) of 0.5.
- KA1 table interpolation of the offset law object against direct quadrature at 1,000 random (rho, s, M): median
  relative error < 1e-3, 99th percentile < 1e-2 of the cell contribution. KA2 reproduce SLS1's host-free early A_G at
  W 230 (group-level 1.500 / 1.367) within 0.05 (per-lens vs group-level construction). KA3 host counts (above).

## Brackets and traps (each reported as a side row; none changes a label)
W 460; flux-limit-corrected (a) (SLS1's F_a; known to be shape-excluded on host-free lenses); neighbours' halos
truncated in 3D at the lens's projected distance s (the next galaxy) instead of infinite; primary classes reweighted to
the host-free class's (M_b, z, u-r) histogram. Stated, not corrected: selecting on the neighbour field (the host) biases
the shape, which G models and L does not; photo-z scatter moves true neighbours out of the window; Sigma_crit of lens and
neighbour taken equal; hosts brighter than the catalogue's bright limit or beyond the footprint edge are missing;
neighbours beyond R_h ignored.

## Honesty lines
Any each-galaxy-carries-its-own-halo picture would pass this test in kind; what is specific to the framework is that
the halo is fixed by the baryons with one constant and nothing fitted.
