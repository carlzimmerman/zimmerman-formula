# DR4TIA2 inventory: the pair-velocity-free observables and their real values (nothing fitted)

**POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings** (canonical 1.1375,
fit error 0.0475, total 0.0629; alt 1.1575, 0.0487, 0.0572; 7,416 pairs) whatever this lane reads. kappa = 1/2 and 5.41
FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Written before any criteria, any fit and any companion simulation whose output was read. Numbers from `tia2v_inventory.py`
(`tia2v_inventory.out` / `.json`), which reads per-star columns only (position, parallax and its error, G, BP-RP, RUWE,
ipd_frac_multi_peak, NSS table membership with solution type, and DR4PMA1's per-star motion-change significance S with its
kscale and DR3 covariance terms) plus the pair index arrays a, b of the SF1 stage F. No pair's relative motion, relative
velocity, scaled velocity, r_b or gamma is formed or read. No network.

## The candidate set, rebuilt without any motion

The frozen cuts 1-6 (|b| > 15, G < 17 both, d < 250 pc, parallax S/N >= 40 both, parallax consistency, 2 < s < 30 kAU) use
positions, parallaxes and G only. Rebuilt from the extract's per-star columns on the SF1 stage F pairs they give
268,288 / 124,347 / 104,007 / 94,624 / 82,920 / **13,141**, the registered build's numbers exactly. The mass range then leaves
**13,131 pairs (26,262 stars)**. Halves, fixed here before any fit: sha256 of the decimal text of the smaller source id of the
pair, last hex digit parity; fit half 6,650 pairs, held-out half 6,481.

- Angle to the partner: 8.08 arcsec at least; 738 of 26,262 stars have the partner closer than 10 arcsec; none closer than
  4 arcsec. DR4RW1's core and blend are NOT REPRODUCED below 3 arcsec: **no candidate star is in that range**, so that failure
  excludes no pair. The RUWE-distribution observables below use only stars whose partner is >= 10 arcsec away (DR4RW1's wide
  pairs agree there; its close-pair core offset at 4-10 arcsec is +0.005 to +0.011), which leaves out 738 stars.
- NSS listing: all 26,262 component ids are among the 45,944 ids queried at G5, so "not listed" is a real non-listing.
  Astrometric listing (nss_two_body_orbit and its supp with an astrometric solution type, nss_acceleration_astro and supp,
  nss_multiple_orbits and supp with an orbital type): 2,811 stars. Spectroscopic-only listings 263; any table 3,171;
  resolved-pair tables 115 (information).
- Missing RUWE: 74.4 % of the astrometrically listed components lack a RUWE (DR4RW1 found 68 % inside 250 pc); 0.48 % of the
  unlisted ones do. A missing RUWE in this set is almost entirely an astrometric binary of DR4's own NSS processing (see the
  re-labelling section: prescribed by the data model).
- DR4PMA1's S is present for 26,187 of 26,262 stars. S > 3: 2,430 stars (0.0928); noise alone (S^2 is chi-square with 2
  degrees of freedom after DR4PMA1's median scaling) gives exp(-4.5) = 0.0111, about 291 stars. S > 5: 1,605 (noise 0.10).
  These counts are before the RUWE, ipd and NSS cuts; DR4TS1's 240 wide pairs were counted after them on another sample.

## The observables (each a share; error = binomial on the real count; same function for real and mock data)

G bins: G0 = G < 12.5, G1 = 12.5-14.5, G2 = 14.5-17.

| observable | definition | full | fit half | held-out half |
|---|---|---|---|---|
| miss_G0 / G1 / G2 | share of stars with no RUWE (= single-star astrometry replaced) | 0.1346 / 0.0829 / 0.0456 | 0.1376 / 0.0817 / 0.0461 | 0.1317 / 0.0841 / 0.0450 |
| t1.15_G0 / G1 / G2 | share with RUWE >= 1.15 (finite RUWE, partner >= 10") | 0.0733 / 0.0954 / 0.0660 | 0.0782 / 0.0951 / 0.0715 | 0.0685 / 0.0958 / 0.0604 |
| t1.4_G0 / G1 / G2 | RUWE >= 1.4 (same stars) | 0.0533 / 0.0717 / 0.0420 | 0.0571 / 0.0703 / 0.0465 | 0.0496 / 0.0731 / 0.0374 |
| t2.5_G0 / G1 / G2 | RUWE >= 2.5 (same stars) | 0.0281 / 0.0421 / 0.0184 | 0.0277 / 0.0403 / 0.0219 | 0.0285 / 0.0440 / 0.0148 |
| ipd2_G0 / G1 / G2 | ipd_frac_multi_peak > 2 among finite RUWE < 1.4 | 0.0113 / 0.0057 / 0.0052 | 0.0129 / 0.0060 / 0.0054 | 0.0096 / 0.0053 / 0.0050 |
| astro_G0 / G1 / G2 | astrometrically listed share | 0.1788 / 0.1065 / 0.0523 | 0.1815 / 0.1076 / 0.0536 | 0.1761 / 0.1054 / 0.0510 |
| S3 / S5 | share with S > 3 / S > 5 (stars with S) | 0.0928 / 0.0613 | 0.0938 / 0.0617 | 0.0918 / 0.0609 |
| R35 / R75 | share >= 0.35 / >= 0.75 mag above the single-star ridge (BP-RP 0.5-3.5) | 0.2172 / 0.0958 | 0.2122 / 0.0955 | 0.2287 / 0.1001 |

Counts per cell are in `tia2v_inventory.out` (from 2,432 to 26,187 stars per share).

The ridge: half-sample mode of the star's own absolute G per 0.1 mag of BP-RP, width from the faint side (stars fainter than
the ridge are rarely lifted by a companion), running median of three bins; built on each half's own stars. Widths 0.17-0.53
mag (the faint-side width includes metallicity and age spread).

### The registered cut flow, stage by stage (pair level; checked in stage 2, not fitted)

| stage | real, full set | fit half | held-out half | registered build (read only) |
|---|---|---|---|---|
| pairs with a star lacking RUWE | 2,071 / 13,131 = 0.1577 | 0.1594 | 0.1560 | 2,071 of the 3,178 cut-7 removals (DR4TIA1 D2) |
| RUWE >= 1.4, pairs with both RUWE | 1,103 / 11,060 = 0.0997 | 0.1052 | 0.0941 | |
| ipd > 2 after the RUWE cut | 0.0142 (of 9,957) | 0.0164 | 0.0119 | 141 / 9,963 |
| astrometric listing after the ipd cut | 0.0400 (of 9,816) | 0.0390 | 0.0411 | NSS screen (A17 union, all tables) 592 / 9,543 |
| RV screen | not an observable here | | | 273 / 9,816 |
| triple search | not an observable here | | | 19 / 8,951 |

Two registered stages are not observables of this lane, by design: the RV screen compares the two stars' radial velocities,
which is a pair velocity; the triple search compares a third star's motion with the primary's. Their real counts are
information only (stage 3 runs them inside the registered pipeline's copy as DR4TIA1 did).

## What these observables can see (orientation, before any simulation was read)

- RUWE tails and the astrometric listing: orbits that move the photocentre within DR4's 5.5 years, roughly periods of months
  to a few decades.
- S (DR3 to DR4 motion change): periods of a few years to about a century.
- ipd_frac_multi_peak: companions at 0.15-1.2 arcsec under the record's H4 rule, a rule DR4RW1 could NOT calibrate below
  1.5 arcsec (its chance-pair purity there is 0.02-0.31).
- The ridge: unresolved companions bright enough to lift the system, at any period below the resolution limit.
- Nothing here sees a faint companion with a period of centuries to millennia that is too slow for S and RUWE, too faint
  for the ridge and unresolved, or a companion seen only through the uncalibrated ipd rule. Stage 1 measures that range.

## Re-labelling under the DR4 data model (added before the criteria, on the coordinator's correction; no number changes)

The DR4 data model, quoted on release day in `closure_2026_12_02/DR4WBA_wide_binary_chain_audit/AUDIT.md` lines 73-86 (see
also `closure_2026_12_05/DR4RW1_ruwe_model_recalibrated_on_dr4/ERRATUM_2026-12-05.md`), prescribes that `ruwe` in the main
source table is null when a star's astrometry is not the single-star (AGIS) solution: two-parameter solutions, the environment
and crowded-field solutions, nss_two_body_orbit, nss_vim_fl, nss_multiple_orbits and the non-jerk solutions of
nss_acceleration_astro; and that `ipd_frac_multi_peak` is zero by rule for such stars. A missing RUWE is therefore a
**replacement of the single-star solution**, not a noise statistic crossing a threshold. This re-labels:

- **miss_G0-2**: the share of stars whose DR4 astrometry was replaced (binary, crowded-field, environment or two-parameter
  solution). Not a RUWE measurement.
- **pair_miss**: 2,071 of the registered "RUWE < 1.4 both" stage's 3,178 removals are replacements; the "RUWE" stage of the
  registered flow removes every star with non-single-star or crowded-field astrometry before the "NSS screen" stage.
- **t1.15 / t1.4 / t2.5**, **ipd2**, **pair_ruwe14_finite**, **pair_ipd2_after_ruwe**, **pair_astro_after_ipd**: statistics of
  stars that KEPT single-star astrometry only. The later screens (ipd, NSS) see only those stars; the astrometric listings
  that survive to the NSS stage are those whose solution did not replace the single-star one (mostly JerkColour, some
  OrbitalAlternative).
- **astro_G0-2**: the share of stars with an astrometric NSS solution of any kind (replacing or not).
- The 74.4 % / 0.48 % split is the data model at work, measured on this extract.

Measured share lacking a RUWE by listed solution type (all candidate components; a star can sit in several tables):
Orbital 0.966 (1,531), OrbitalAlternative 0.729 (1,680), AstroSpectroSB1 1.000 (491), nss_multiple_orbits types 1.000 (217),
JerkColour 0.174 (270), SB1 0.471 (556; many also hold an astrometric solution), SB2 0.126 (87), EclipsingBinary 0.158 (19).

## Not on disk (nothing fetched)

Orbital columns of the NSS tables (period, eccentricity, mass function); gaia_source astrometric_params_solved,
visibility_periods_used, astrometric_excess_noise, ipd_frac_odd_win, ipd_gof_harmonic_amplitude; DR4 RV variability columns;
epoch astrometry and epoch RV.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
