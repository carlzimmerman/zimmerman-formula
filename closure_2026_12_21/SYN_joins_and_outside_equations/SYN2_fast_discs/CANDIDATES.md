# SYN2 candidates, inclusion rules, mass scale, controls (2026-12-21). Committed alone, before this lane's first number

Under `../FROZEN_CRITERIA.md` (99b687b7d8) and `../ADDENDUM_A1.md`. Words and lines are unchanged. Adopts nothing; kappa = 1/2 FITTED; footings never pooled.

**Not blind.** CFG40 / CFG56 / CFG89 (Ogle's super spirals, about +0.105 in log speed), CFG41 / CFG97 (Di Teodoro+2023, +0.048 raw, -0.028 corrected) and FLP1 were read before this file was written.
Doubled, those are about +0.21 and +0.10 in log pull. All choices below were made knowing them.

## Question and quantity
D = log10(g_obs / g_law), log PULL, at the last measured radius. g_law = g_N / 2 + sqrt(g_N^2 / 4 + a0 g_N). Law speed = (G M_b a0)^(1/4), M_b = all stars + cold gas. a0 9.3603e-11 / 1.1312e-10.

## Sources, and what each supplies
| set | source | speed | radius | stars, gas | role |
|---|---|---|---|---|---|
| S | SPARC (on disk), FLP1's loader and cuts | last kept point | same | 0.5 / 0.7 at 3.6 micron, HI | word |
| H | Di Teodoro+2023, arXiv:2207.02906, 15 HI curves (on disk) | last point of the recovered curve | same | W1 with 0.6; 1.36 M_HI | word |
| A | Ogle+2019, arXiv:1909.09080 (on disk), only galaxies re-measured by Di Teodoro+2021, arXiv:2109.03828 Table 1 (typed from the page) | Di Teodoro+2021 V_flat | Ogle's radius of the speed maximum (no last radius is tabulated by either) | W1 with 0.6; Ogle's gas estimate from star formation; R_d and bulge share from Simard+2011 (on disk) | word |
| N | NGC 1961, Anderson+2016, arXiv:1508.01514 sec. 1 and 5 (340 km/s at 43 kpc, L_K 5.6e11 x 0.6); HI 4.7e10 from Combes+2009 Table 2 / Bogdan+2013 | as said | 43 kpc | as said | word |
| X | hot-halo spirals with no published radius: NGC 6753 (Bogdan+2013, arXiv:1212.0541); NGC 5908, 550, 669, UGCA 145, ESO142-G019 (Li+2016, 2017, arXiv:1608.02033, 1710.07355; Li+2025, arXiv:2510.16441) | HyperLeda maximum | NONE | K band | listed apart, never in the word |
| E | QX18's 7 X-ray ellipticals, Kroupa stars, outermost point 8 R_e | | | | comparison only |
| L | FLP1's 20 groups at R2500, its primary star share | | | | comparison only |

## Inclusion
- Law speed > 240 km/s on the footing being graded. The law speed is a baryon mass, so this is not a cut on observed speed.
- One galaxy once: UGC 2885 is taken from SPARC (tabulated curve); its Di Teodoro+2023 entry is a cross-check.
- Super spirals that Di Teodoro+2021 did not re-measure are left out (OGC 0139 and OGC 1304 were dropped there as unreliable; J09394584 is not in their table). The 23 galaxies of that table without a published radius
  cannot enter the word; they get only the radius-free number 2 log10(V_flat / law speed), an upper value for a point mass on a flat curve.
- UGC 12591 stays in although its HI is barely detected; the word without it (and without NGC 1961, which has had a collision) is reported.

## Mass scale, fixed now
W1 and K stars as published with M/L 0.6, which lies between SPARC's 0.5 (disc) and 0.7 (bulge) and is a Kroupa/Chabrier-like scale. Masses published on another K-band scale are multiplied by 0.6 / (their M/L).
The word under a common -0.1 and +0.1 dex of star mass is printed beside it. Also: 0.5 + 0.2 x bulge share for set A, 0.5 for all.
Geometry: set S from the measured disc; set A exponential disc (Freeman) with Simard's R_d and the bulge share as a central mass; sets H and N point mass. Variants: all point mass; H and N as a disc with R_d 8 kpc.
Hot gas inside the radius: a variant, from the published beta model (UGC 12591) or the published ceiling (NGC 1961).

## Errors and words
Error of the mean = scatter / sqrt(n), galaxy to galaxy. The common star-mass error is NOT in it, because the frozen text asks for the 0.1 dex change beside the word. "3 errors below the groups": groups' value
minus mean, over the two errors in quadrature (0.056 / 0.055). A second word with common errors added (star mass 0.1 dex, inclination 0.03) is printed and marked.
- LEAVE and KEEP are read exactly as frozen; everything else UNDECIDED; fewer than 8 galaxies, or fewer than 4 above 270 km/s: NOT EVALUABLE.

## Selection, treated alike
- Set H was cut on speed (over 300 km/s): biased high. CFG41's correction, 0.076 +- 0.030 in log speed = 0.152 +- 0.060 in D, is a variant and is applied to set H only.
- Set A was cut on luminosity and size. A cut on baryon mass with noisy masses keeps galaxies whose mass is overestimated: biased LOW in D. Estimated with a Schechter function, 0.1 and 0.2 dex noise.
- Leave out one galaxy at a time, one set at a time.

## Reported beside the word
D against law speed (slope); D along the HI curves point by point; D against gas temperature; fast discs against X-ray ellipticals at the same law speed; one table (`JOINT_TABLE.tsv`) with name, class, law speed, D, radius, both footings.
Speeds: Ogle's are flux-weighted slit maxima; Di Teodoro+2021 fits the full spectrum with resolution included and finds some lower. The word with Ogle's speeds is a variant.

## Controls
KA1 SPARC through this code, 200 to 240 km/s: +0.017 / -0.012 dex to 0.001 (FLP1). KA2 groups' median +0.322 / +0.294. KA3 the law solves g^2 / (a0 + g) = g_N to 1e-12. KA4 Freeman disc reaches the point mass at 50 R_d to 1 %.
KA5 CFG41's raw mean and CFG40's mean are met within 0.03 in log speed by this law (their interpolation differs). MUTATE: every fast disc's speed is lowered by one common factor so that the mean D is 0; the word must become DISCS KEEP THE LAW, exit 1.

## Expected
DISCS LEAVE IT TOO 0.55, UNDECIDED 0.40, KEEP 0.03, NOT EVALUABLE 0.02. The highest law speed reached will be near 300 km/s, so 300 to 400 stays empty.
