# SLS1 FROZEN CRITERIA: which property of a galaxy carries the early-type lensing excess? (2026-11-19)

SCRATCH lane, untracked (owner's commit freeze holds). Written before any SLS1 lensing statistic or neighbour count. The
sha256 of this file is printed by every graded script before any statistic. Footings canonical (a0 = 9.3603e-11) and alt
(1.1312e-10) are graded separately, never pooled. kappa = 1/2 FITTED. Adopts nothing, relabels nothing. Owner direction:
the law is assumed right in galaxies; a fail here is a design constraint on a second law, not a verdict on the theory.
The cold component is "the cold component" / cold dark energy, never a particle.

## Seen before freezing (disclosed)
ILC1 / LTP1 outputs as committed in the LTP1 evidence folder: per-type amplitudes on bins 0-14, 1-14, 4-14
(`ltp1_bins.out`), `RESULT.md`, `HGE1_RESULT.md`, KO1 E8 (neighbours as Newtonian points of (1+X) M_b add ~1 % of the
law's level), SRH1R (neighbours in a settled layout: 26 % of the model in bin 0, 4 % in bin 12, all types). Non-graded
counts from `sls1_prep.py`: host-free late 10,282 / early 30,385; early log M_b tertile edges 10.86 / 10.95 (range 9.68
to 11.05); median z 0.375 / 0.314; SDSS spectra match 715 host-free lenses (663 early). No SLS1 split, neighbour term or
amplitude had been computed.

## Fixed inputs (as ILC1 / LTP1)
Lenses: host-free set (KO1 rebuild, `hostfree.npz`, dmin >= 230; must be 40,667, else NO VERDICT). Late typ 0 (u-r <= 2.0),
early typ 1. Per-lens sums WG, WW (`cfg110_perlens.npz`), patches (`cfg96_stack.npz`), law cells as ILC1's `law_cells`
(exact projection of the law around M_b as a point). Statistic: D_k = 4 G sum(w WG) / sum(w WW), model
M_k = sum(w WW cell) / sum(w WW) with per-lens weights w; one-parameter amplitude A over PRIMARY bins 1-14 with the
14 x 14 delete-one-patch jackknife covariance and Hartlap (50 - 14 - 2) / 49. Errors on differences and slopes: joint
jackknife (each delete-one realisation refit with the full-sample inverse covariance). Shape: per-bin data / (A model)
and chi2 (13 dof) reported for every graded stack. Reproduction gate R0: A on bins 1-14 must reproduce LTP1
(late 1.270 / 1.161, early 1.766 / 1.611) to 0.001, else NO VERDICT for the lane.

## Matching rule for splits
A variable V is split into halves by the median of V inside cells of (log M_b width 0.2 dex) x (z width 0.05) x
(u-r width 0.15, except when V is colour), within one type; cells with fewer than 2 lenses are dropped. Tertiles in
log M_b (H2) are cut on the type's own log M_b and each tertile is reweighted to the type's z histogram (bins 0.05).
Tertiles in z (H4) are reweighted to the type's log M_b histogram (bins 0.1).

## H1 NEIGHBOURS (the law around all catalogued baryons; no new law)
Pool: KiDS-bright r < 20, 0.02 <= z <= 0.8, finite log M* > 7 (M* = MASS_MED + 0.15), M_b = M* (1 + 10^(-0.69 log M* + 6.63)),
the lens itself excluded. Pairs: projected separation s <= R_h (the lens's outermost measured radius, as KO1), at the
lens's angular-diameter distance, |chi_j - chi_l| < W, W = 230 Mpc (primary) and 460 Mpc (photo-z completeness bracket).
Background: the same count at the sky positions of 2 other lenses of the same type whose chi differs from the lens's by
more than 500 Mpc, at the lens's own chi and distance (keeps n(z), footprint and edges); excess = real - mean(background).
Stacked excess is accumulated per group (type x log M_b,lens 0.1 dex x z 0.05) in a histogram of (s, log M_b,j) and turned
into the excess projected mass inside radius rho around the lens, mu_nb(rho); a lens's cell value in an annulus
[R1, R2] is 4 G [mu(R1) - mu(R2) + 2 int_R1^R2 mu(rho) / rho drho] / (pi (R2^2 - R1^2)) (exact for any mass layout;
a central point mass returns 4 G M 2 ln(R2/R1) / (pi (R2^2 - R1^2)), KO1's kernel).
Brackets, per footing:
- (a) LINEAR: each excess neighbour carries its own law object (point M_b,j + its law halo, universal in r / r_M,j),
  offset by s; mu from a universal 2D table of the offset law object's cylinder mass.
- (b) SUMMED FIELD: the law applied to the lens's M_b plus the excess neighbour baryons as a spherical mean mass
  M_nb,3D(<r) = c M_nb,2D(<r) with c = 0.544 (power-law deprojection, gamma = 1.8; cylinder c = 1 reported as an upper
  edge), constant beyond R_h; projected numerically; minus the lens-only law with the same numerics.
- Flux-limit correction: mass-completeness limit M_lim(z) = 90th percentile of log M* of pool objects with 19.8 < r < 20
  in z bins of 0.02; missing neighbours below M_lim added by a factor F(z) on the neighbour term, F_a with sqrt(M_b)
  weights for (a), F_b with M_b weights for (b), from the GAMA double-Schechter stellar mass function (Baldry et al. 2012:
  log M* 10.66, phi1 3.96e-3, alpha1 -0.35, phi2 0.79e-3, alpha2 -1.47) with the same gas formula, integrated down to
  log M* = 7; brackets: uncorrected (lower) and corrected (upper). Assumes missing faint neighbours cluster like the
  detected ones (generous).
Statistics: A_tot (data against lens law + neighbour term) per type, bracket, W, correction; carried fraction
f_c = (A_lens / A_tot - 1) / (A_lens - 1) for early types (joint-jackknife error); type ratio A_tot,E / A_tot,L.
Environment split (also H4): per-lens env = raw sum of pool M_b with s <= 1 Mpc physical and |dchi| < 230 Mpc (no
background); halves by the matching rule; H1 predicts A_lens,rich / A_lens,poor = (1 + d_rich) / (1 + d_poor) with
d the model ratio of the neighbour term to the law in each half (bracket (a), corrected, W 230).
Label per footing (early types; the generous bracket = largest f_c over brackets and W):
- NO POWER: joint-jackknife sigma of f_c (generous bracket) > 0.5.
- CARRIES THE EXCESS: f_c >= 0.8 in the generous bracket AND A_tot,E within 2 sigma of 1 AND A_tot,E / A_tot,L within
  2 sigma of 1.
- CARRIES PART (state the range of f_c over brackets): f_c (generous) in [0.2, 0.8), or >= 0.8 failing the other two.
- DOES NOT CARRY IT: f_c (generous) < 0.2.

## H2 SPEED AT FORMATION (rule 6 read at assembly; one fitted constant, z_form, since no age is on disk)
Predicted pattern: inside early types A rises with M_b (a step where V_law = (G M_b a0)^(1/4) crosses v*(z_form)); late
types flat. Statistic: A in the three z-reweighted log M_b tertiles per type; slope S = weighted LS slope of A against
the tertile's mean log M_b (joint jackknife); half-carry slope S_half = 0.5 (A_E - 1) / (spread of tertile means).
Label per footing:
- CARRIES THE EXCESS: S_E > 0 at >= 2 sigma AND the bottom early tertile within 2 sigma of the late-type A (bins 1-14).
- CARRIES PART: S_E > 0 at >= 2 sigma, bottom tertile above late A by > 2 sigma; fraction (A_E3 - A_E1) / (A_E3 - 1).
- DOES NOT CARRY IT: S_E + 2 sigma < S_half.
- NO POWER: otherwise.

## H3 HOTNESS at fixed mass
On disk there is no velocity dispersion, Sersic index or size for KiDS lenses (columns checked; SDSS specObj on disk
has z only, 663 host-free early types matched). Dispersion arm: FEASIBILITY GATE (report file, source, power).
Proxy arm (graded as a proxy): LePhare sSFR = SFR_BEST - MASS_BEST, halves within early types by the matching rule
(cells include u-r). H3 predicts A(low sSFR) > A(high sSFR). Label: CARRIES PART if Delta A = A_low - A_high > 0 at
>= 2 sigma (fraction Delta A / (2 (A_E - 1)), the share a perfect proxy would show), NO POWER otherwise (a null on a
weak proxy cannot exclude hotness); the overall H3 word is NO POWER unless the proxy shows >= 2 sigma.

## H4 TYPE ONLY
Within early types (and late, reported): log M_b tertile slope (H2's), z tertile slope (M_b-reweighted), environment
halves Delta A (H1's split), colour halves Delta A (u-r, M_b and z matched). H4 predicts all four consistent with 0.
Label per footing: CARRIES THE EXCESS if no within-early statistic deviates from 0 by >= 2.5 sigma AND the M_b slope
excludes S_half at 2 sigma; CARRIES PART if exactly one deviates (the type split carries what that variable does not);
DOES NOT CARRY IT if two or more deviate; NO POWER if none deviates but S_half is not excluded.

## H5 post hoc
Anything else is labelled POST HOC, ungraded.

## Mutation arms and known answers (any failure -> that hypothesis NO VERDICT)
- MU1 shuffled-label null: each split variable (env, colour, sSFR, M_b tertile label, z tertile label) shuffled inside
  its matching cells, 40 shuffles; pass if mean of Delta/sigma within +-0.5 and its standard deviation in [0.6, 1.5].
- MU2 planted signal: add (p - 1) A_base WW cell / (4 G) to WG of (i) the rich env half, (ii) the low-sSFR half,
  (iii) the top early M_b tertile, with p = 1.3; recovered Delta A must be within 2 sigma of the planted (p - 1) A_base.
- KA1 offset law table: zero offset reproduces the law's own cylinder mass to 1e-3; a Monte Carlo of an offset law object
  agrees to 2e-2 at three (rho, s). KA2 bracket-(b) projection of the lens alone reproduces the law cell values to 1e-3.
  KA3 the annulus formula on a central point mass reproduces KO1's kernel to 1e-9. KA4 background-only (real positions
  replaced by the background positions of a third draw) gives a neighbour term consistent with 0 (|mean| < 3 sigma).

## Assumptions leaned on (to be listed per result)
Photo-z (ANNz2) and the W windows; LePhare masses + 0.15 dex; the u-r 2.0 type cut; the gas formula; Baldry mass function
for the correction; flat Om 0.3 / H0 70 distances (record's convention for these catalogues); neighbours' law halos as
infinite law objects; neighbours beyond R_h ignored.
