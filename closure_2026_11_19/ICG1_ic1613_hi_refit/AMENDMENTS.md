# ICG1 amendments (the frozen file is unchanged; see FROZEN_CRITERIA.sha256)

**A1 (before any tilted-ring fit or law comparison; after stage 1 had produced the velocity fields, whose values were not
looked at).** A chi2 profile over i is only meaningful on a fixed data set with fixed weights. If ring membership, the
minor-axis wedge and the |cos theta| weights follow the trial geometry, the number of pixels and their weights change
with i and chi2(i) is not comparable. So: the pixel set, the minor-axis wedge (+-20 deg) and the |cos theta| weights are
fixed at a reference geometry (Oh 2015's: centre, PA, i 48); ring edges (20" wide, from 10" to the last ring with >= 40 %
filling at that geometry) are fixed in arcsec; under a trial geometry each pixel is assigned to the ring containing its
trial radius, with pixels beyond the outer edge assigned to the last ring and pixels inside 10" to the first. The
reported curves use the same assignment. Everything else in Section 3 is unchanged.

**A2 (lead note relayed from sibling ICL1, 15:35 EST; frozen before any tilted-ring fit or law comparison was run).**
(a) LGLBS (Koch et al. 2025; VLA C+D + GBT, public v1.0 on CANFAR) has an IC 1613 cube. Its products are at 33" / 30"
and 120 pc resolution, coarser than LITTLE THINGS (13" x 11"), so LITTLE THINGS stays primary (it is the only one with
beam-scale kinematics for a 2.7 kpc curve). Added as reported brackets: the LGLBS 30" "strict" moment-1 (with its emom1
errors) resampled (nearest) onto the 6" grid, fitted by the same tilted-ring code with pixels-per-beam 1.1331 x 30^2 / 36;
its chi2(i) interval counts in the "permitted" union only if KA1-type mocks are not needed beyond the LT ones (it is
reported and enters the union; disclosed). The LGLBS moment-0 gives a second HI-morphology inclination (reported).
The 30" cube itself (1.04 GB) is not downloaded (beam 2.3x coarser; the 3D fit uses the LT cube).
(b) Oh 2015's table lists i 48.0 +- 0.0 while its Fig. A.56 draws ~35 deg. KA2 is run at i 48 (frozen) and also at
i 35 (same centre, PA, Vsys); the report states which inclination reproduces Oh's VizieR curve better (chi2 / N) and, if
it is 35, flags that LGJ1's i-48 rescaling is off by sin 48 / sin 35. The KA2 pass rule is unchanged (either inclination
reported; the pass is read at 48 as frozen, with the 35 result disclosed).
(c) Stars: V_c of the primary free-i curve (AD corrected) at 1.4 and 2.0 kpc (at 759 kpc for Kirby's 18.7 +1.7 -1.6 and
at 731 for MUSE 15 +- 2) is compared with the stellar inclination-free values; "consistent" iff within 2 combined sigma.
Reported, not graded.

**A3 (3D implementation, before any 3D fit or law comparison).** pyBBarolo did not install (pip build fails: no FFTW /
cfitsio). The own cube model is evaluated on the 6" data grid, not a 3" grid (runtime: about 0.3 s per evaluation; the
velocity gradient across a 6" pixel is < 0.5 km/s outside 100"). Surface brightness enters only through the local
normalisation plus the azimuthal moment-0 profile at the trial geometry. Each free fit is capped at 60 function
evaluations of a trust-region least squares (24 parameters: Vrot and sigma at 12 nodes, 30-690"); the law-constrained
fits (sigma free) at 40. Law-constrained 3D fits are run for B canonical, B alt, Newton and MOND. KA3 uses i in
{20, 25, 30, 35, 40, 45}.

**A4 (grading details, before any law comparison).** Rings whose AD-corrected V_c^2 <= 0.25 (km/s)^2 are dropped
(counted in the output); e_Vc = |V_rot| / V_c x e_V,total with a floor of 0.1 km/s; the 3D bracket curves borrow the 2D
per-ring error terms (stat, A_nc, half the side difference) interpolated to the nodes; the AD sigma for a 2D curve at
inclination i is the 3D free fit's sigma at the nearest grid inclination (only if KA3 passes; else the observed
single-Gaussian map). The "i = 2-sigma low / high edge" brackets use the ring curve refitted at the nearest 1-deg grid i.
The bootstrap also records, per draw, the chi2 gain of the free-i fit over the same draw with i fixed at the full-data
best (a diagnostic, reported; the frozen union rule is unchanged).

**A5 (optimizer, after the first 2D run, before any law comparison).** The first full 2D run showed the Nelder-Mead
global fits stop in local minima: the robust moment-1 fit F reported i 43.4 while its own chi2(i) profile found a
lower chi2 at 25 deg, and the halves scatter from 11 to 65 deg. Fix (no rule change): at every profile inclination the
fit is started from the previous-i solution, from fit F and from the reference geometry, and the lowest chi2 is kept;
if the profile minimum is below fit F, F is restarted from it (and the profile recomputed). The first run's numbers are
kept in icg1_2d_run1.log for the record. The bootstrap is unchanged (one start at F, as frozen).

**A6 (reported check, added after A5 showed the free kinematic centre wandering 150" from the optical / HI centre;
before any law comparison).** icg1_fixc.py repeats the chi2(i) profile and a 100-draw block bootstrap (multi-start at
i_best, 25 and 60) with the centre fixed at Oh 2015's position, PA and Vsys free, for every velocity field. Reported
beside the frozen numbers; it does not enter the frozen "permitted" union or the brackets.
A3 addendum (runtime measured before any 3D fit: 0.37 s per evaluation, 316k voxels): free fits capped at 15 and
law-constrained fits at 10 trust-region iterations (each with a finite-difference Jacobian); the MOND law-constrained 3D
fit is dropped (MOND tracks form B within 0.05 dex in LGJ1).

**A7 (reported diagnostic; added after the 3D free grid, before any law comparison was read).** Fit F's restarted
geometry (A5) has PA 50 and a centre 160" from the optical one; the 3D grid run at that geometry prefers i 20. icg1_3d_oh.py
repeats the 3D free fit at Oh 2015's centre / PA / Vsys at i 20, 30, 40, 48, 55 to show how much of the 3D inclination
preference is set by the adopted centre and PA. A6's centre-fixed 2D check is cut to the GH, NA and LGLBS fields and 50
bootstrap draws (runtime). Both reported only.
