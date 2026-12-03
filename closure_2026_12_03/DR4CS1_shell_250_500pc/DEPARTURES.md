# DR4CS1: departures and readings of ambiguous text (append only; dated)

Each entry states the text, the ambiguity, and the reading the code implements. None changes a threshold, a cut, a statistic or a
word of `FROZEN_CRITERIA.md`; each is a reading made before any shell star exists. The owner may overrule any of them before S8.
kappa = 1/2 FITTED; footings never pooled; adopts nothing.

## 2026-12-02 (prediction / twin / scoring machinery, before any shell data)

**D-CS1-01 (fit's bootstrap stream).** Criteria section 1 fixes the frozen pipeline's default seed for the fit of the data, but the
fit of a mock catalogue has no prescribed bootstrap stream. The frozen fit depends on it: on the 250 pc catalogue eight independent
bootstrap seeds give 1.1375-1.1500 canonical and 1.1525-1.1575 alt (`cs1_harness_k0.out`). Reading: (i) the harness's K0 replays
`main()`'s own rng stream through the GATE, spread check, ecc bracket and the canonical anisotropy split, and reproduces the printed
1.1375 +- 0.0475 / 1.1575 +- 0.0487 exactly; (ii) every mock and twin fit uses the harness's fast mode with a fixed seed per
realisation (`FIT_SEED0 = 20261203500 + k`); (iii) the measured x of the real shell catalogue is the frozen CLI's own output (the
scoring script runs `wide_binary_pipeline.py --catalog`), so x carries `main()`'s stream as on 12-02.

**D-CS1-02 (what the seal covers).** Section 7 seals "every column carrying a proper motion, relative velocity, radial velocity or
vtilde of a pair component". Reading: measured values are sealed (`v_perp_kms`, any pmra / pmdec / radial_velocity / vtilde value
column); error columns (parallax_error, pmra_error, pmdec_error, radial_velocity_error, the three correlations) carry no velocity
and stay open, because section 1 requires "each shell pair's own ... covariance" for the mocks. The builder's sigma(vtilde)
(`vt_error_mc`) is computed from the measured motions and grows with vtilde (DR4NZ1: Spearman 0.27), so a sigma(vtilde) column is
sealed. Parallaxes are open (non-velocity).

**D-CS1-03 (perspective terms without measured velocities).** Section 1 requires the perspective terms (draft 2 item 2). DR4NZ1 D3
built them from star 1's measured proper motion and the pair's measured radial velocities, which are sealed in the shell.
Reading: the mocks draw each pair's barycentric motion from a fixed Galactic velocity model, chosen here before any shell star:
heliocentric (U, V, W) Gaussian, mean (-11.1, -12.24 - 8.0, -7.25) km/s (Schoenrich, Binney & Dehnen 2010 solar motion plus an
8 km/s asymmetric drift), dispersions (37, 24, 19) km/s, projected at the pair's (l, b, d). The terms are then exactly D3's
(systemic proper motion seen at two distances; v_r seen from two directions). Validated on the 250 pc sample against DR4NZ1's
measured-velocity D3 numbers (`cs1_mocks_250.out`). Not changed after this commit.

**D-CS1-04 (seeds the criteria do not fix).** Mock seeds are the criteria's 20261203000 + k. The orbit pool is DR4NZ1's (4,000,000
orbits, seed 20261202) so the 250 pc validation compares like with like; the fits' bootstrap seeds are 20261203500 + k; the
velocity-model normals are drawn from the realisation's own stream after DR4NZ1's draws (orbits, two noise triples, the unused
mass-scatter pair), so with DR4NZ1's seeds the observables are bit-identical to DR4NZ1's (checked).

**D-CS1-05 (SD_mock in sigma_tot).** Section 2 has one sigma_tot per footing per statistic but compares x with two predicted values
(gamma_N and T'_f), each with its own realisation SD. Reading: SD_mock = the larger of the two SDs (SD(gamma_N), SD(T'_f)); the
term (SD_mock / 8) is small (about 0.005 on gamma) either way.

**D-CS1-06 (sigma_noise).** Reading of draft 2 item 3: sigma_noise = |gamma_N(f = 1.3) - gamma_N(f = 1.0)| (difference of the two
64-realisation means, same realisations, so paired), with f = 1.5 replacing 1.3 if the shell's parallax-pair z width (DR4NZ1 D2,
1.4826 x MAD) exceeds 1.15; the same for r_b with rb_N.

**D-CS1-07 (rb_N weighting).** Criteria: rb_N(f) is "the mean over the 64 realisations of ... weighted r_b". Reading (literal):
each mock's inverse-variance weighted mean uses that mock's own DP8 bin errors; the mean over realisations is rb_N. The same
prediction with the data's own bin weights applied to the mean predicted bins is printed by the scoring script as information.

**D-CS1-08 (sigma_sys recipes on the shell).** (b) is computed exactly as `dp3_sigma_sys.py` does with the DP7 seed-mean NSS-off
entry: max(0.020, 1/2 x full spread of {base, V1, V2, NSS-off seed-mean entry}) per footing, i.e. 1/2 x spread of
{0, shift_V1, shift_V2, shift_NSS}. (b'): each rung's shift s_k is reduced in quadrature by its H0 realisation SD from the shell's
per-pair mocks, s'_k = sign(s_k) sqrt(max(0, s_k^2 - SD_k^2)), and (b') = max(0.020, 1/2 x full spread of {0, s'_V1, s'_V2, s'_NSS}).
The NSS-off rung's realisation SD needs per-pair mocks of the shell's NSS-off catalogue (`cs1_mocks.nss_off_shift_sd`, a hook,
exercised on the 250 pc rung as information); if it is not supplied at S8 the NSS-off shift enters (b') unreduced (the larger,
conservative value) and the output says so.

**D-CS1-09 (sigma_sys for r_b, the 0.020 floor).** Draft 4.1: "For r_b, sigma_sys is the same recipe applied to the weighted mean
r_b". The floor 0.020 is the frozen gamma allowance (a); on r_b (whose Newton-to-T distance is about 0.04) it would decide every r_b
word. Reading: the r_b recipes are the same spreads on the rungs' weighted-r_b shifts, **without** the 0.020 floor (both (b) and
(b')); the literal-floor variant (floor 0.020 on r_b) is printed beside as information. The r_b word is a registered secondary and
never changes the primary word. **Flagged for the owner.**

**D-CS1-10 (caps and gate replacements).** Section 6 caps "every word ... at UNDECIDED (reason) unless it already is UNDECIDED".
Reading: a cap replaces REPLICATED and NOT REPLICATED (and in C1 / C2 every row other than UNDECIDED, NO VERDICT and FAULT);
NO VERDICT (guard zone) and PIPELINE OR SAMPLE FAULT stand, with the cap reason printed beside them. G-pos failure ("every word reads
UNDECIDED (control failed)") and G-twin-B failure ("every word is replaced by UNDECIDED (no power)") replace every word of every
sample and statistic as written, with the rule's own word printed beside it.

**D-CS1-11 (G-twin-N counting).** Section 5: "REPLICATED in at most 1 of 16; FAULT in at most 1 of 16", with sigma_sys fixed for (b)
and (b'). Reading: counted separately for recipe (b), recipe (b') and the combined word (recipe disagreement -> UNDECIDED
(sigma_sys recipe)); the gate passes only if every one of the three counts meets both marks (strictest reading).

**D-CS1-12 (G-twin-B).** "mean x within 1 sigma_fit of T'_f": each twin's T'_f is its own per-pair prediction (as S7 computes it);
the gate compares the mean over the 16 twins of (x - T'_f) with the mean sigma_fit of the 16 fits. NOT REPLICATED is counted as in
D-CS1-11 (each recipe and the combined word; pass only if every count is at most 1).

**D-CS1-13 (draft 4.2 row order, C1 / C2).** In the draft's table order, BELOW THE SMALL BOOST ("H1b - x >= 3 sigma_tot, but not
NEWTONIAN IN THE SHELL") is satisfied by every case of SMALL BOOST, SMALLER THAN THE 250 PC SIZE, which would then be unreachable.
Reading: guard -> fault -> NEWTONIAN IN THE SHELL -> (if x - (H0 + H4) >= 3 sigma) THE 250 PC SIZE REPLICATED, SMALL BOOST, SMALLER
THAN THE 250 PC SIZE, BARE-LAW SIZE, else ABOVE NEWTON -> BELOW THE SMALL BOOST -> UNDECIDED. So BELOW THE SMALL BOOST applies when
x is not 3 sigma above H0 + H4. sigma_comp (half of H4) enters only the sigma of comparisons with H0 + H4 ("Newton side only").

**D-CS1-14 (H2).** "H2 (bare law, ARA5's code)": the per-pair mocks use ARA5's mu-averaged Arm A force boost `B_M1(..., avg=True)`
at each mock orbit's true 3-D separation (ARA5's pipeline-population route and DR4BT1's `law_boost`), not the angle-resolved table.

**D-CS1-15 (the mock shell population, S4-type planning).** Draft 3.1: "the generic DR4 error table scaled by the 0.92 real/table
ratio of DR4NZ1". The 0.92 was measured for proper motions; reading (literal): both the proper-motion and the parallax tables are
multiplied by 0.92 (the measured 250 pc parallax ratio is printed as information). True distances are drawn uniform in volume over
225-540 pc and cut 3 (250 <= d < 500) is applied to the builder distance d = (1000/p1 + 1000/p2)/2 of the noisy parallaxes, so
scatter across both edges is modelled. Sky positions are isotropic with |b| > 15 deg; PA is the orbit's own projected angle;
R_chance (for the V1 rung) is drawn from the 250 pc catalogue's own values. Cuts not modelled (RUWE, ipd, RV screen, NSS, triples,
R_chance < 0.01, A_V) only lower counts. The draft's second planning population (the 7,416 pairs moved by 1/Vmax weights) is not
built: these are planning numbers, and S7's per-pair predictions on the real shell catalogue replace them (criteria section 8).

**D-CS1-16 (G-pos sigma).** "read weighted r_b above rb_N by at least 2 sigma": sigma = sqrt(DP8 weighted-mean error of the subset^2
+ (SD of the subset's rb_N / 8)^2). rb_N of the top-RUWE third comes from the shell's per-pair mocks on that subset; rb_N of the
pairs removed by cut 11/12 from per-pair mocks of those pairs (both are S7 predictions; the scoring script reads them from the
predictions JSON and fails the gate closed if either is missing).

**D-CS1-17 (DD paired error).** C1 and C2 are subsets of R, so the error of x(R) - x(C) is taken as sqrt(|sigma_fit(C)^2 -
sigma_fit(R)^2|) (nested-sample difference); information only.

**D-CS1-18 (H4).** The companion template (H4) is a separate S7 item and is not computed by this lane. The scoring script reads H4
(and its validation flag) from the predictions JSON; absent or not validated -> H4 = 0 and section 3's rule (UNDECIDED (companion
template not validated) for every C1 / C2 word placing x above Newton).

**D-CS1-19 (mass-matched information row).** Draft 1.4: "a mass-matched reweighting of the shell to the 250 pc catalogue's (M_tot, s)
distribution". The frozen fit takes no weights. Reading: a rejection subsample of the shell's R sample (no duplicates), each pair kept
with probability w / max(w), w = 250 pc cell fraction / shell cell fraction on 5 x 5 quantile cells of the 250 pc catalogue's
(M_tot, s), fixed seed 20261203; fitted by the harness's fast mode and DP8 if at least 500 pairs remain; information only. (A
weighted resample with replacement was tried on a mock and rejected before any data: the shell's heavier pairs give extreme weights
and an effective N near 700, and the duplicated pairs break the frozen fit's bootstrap.)

**D-CS1-20 (r_b of a ladder rung).** The rung V2 (3-20 kAU) empties DP8's 2-3 and 20-30 kAU bins on the data; in a mock, parallax
noise scatters a few of the rung's pairs into them (n of 1-5, bootstrap SD near 0), which would dominate an inverse-variance mean.
Reading: in every rung r_b shift (data and mocks) the weighted mean leaves out bins with fewer than 20 pairs (DR4BT1's NMIN), for the
rung and for its base alike. The registered statistic itself (R, C1, C2) keeps DP8's seven bins unchanged.

**D-CS1-21 (gate consequences the criteria leave open).** (i) G-twin-B is evaluated per footing (each footing has its own T_f twin)
and its failure replaces every word of that footing only; footings are never pooled. (ii) G-twin-N is a gate "before any word"
with no replacement word given; reading: a footing whose G-twin-N fails prints **NO WORD (G-twin-N failed)** beside its numbers.
(iii) G-veto twin: its outcome is printed; the criteria attach no word change to it, so none is applied. (iv) G-pos inputs that are
missing count as a failed control (fail closed). (v) G-count outside the factor-2 band stops the run before unsealing (exit 7).

**D-CS1-22 (ladder rung inputs at S8).** The gamma-hat shifts of the rungs are passed in (a dp3_sigma_sys.py output with the DP7
seed-mean NSS-off entry is accepted directly for R; C1 / C2 rungs in the same JSON layout). The r_b shifts of V1 and V2 are computed
by the scoring script itself from the unsealed catalogue (DP8's function, D-CS1-20); the NSS-off r_b shift must be passed in (it
needs the NSS-off builds). Any missing rung of a statistic caps that statistic's decisive words at UNDECIDED (sigma_sys incomplete)
(section 6).

**D-CS1-23 (G-twin sigma terms).** In the twins, sigma_noise and SD_mock come from each twin catalogue's own per-pair predictions,
as S7 would compute them; sigma_sys is fixed as section 5 says. The r_b words of the twins are information only and use
sigma_sys = 0 (the criteria fix no r_b ladder value for the twins).

**D-CS1-24 (information for the owner, no change: cut 5 truncates the shell's parallax-pair z width).** Cut 5 keeps
|d1 - d2| < min(4 sigma_d, 8 pc). At 400 pc a G = 16 pair has sigma_d about 6 pc, so the 8 pc cap cuts near 1.4 sigma and the
surviving pairs' parallax differences are truncated: the mock shell catalogues read a z width near 0.92 with exact errors (the
250 pc catalogue: 1.073). The draft's rule (sigma_noise with f = 1.5 if the z width exceeds 1.15) is applied as written; in the
shell the same error underestimate would show as a smaller z width than at 250 pc, so the rule is less sensitive there. The
per-pair mocks redraw parallax noise without that truncation (as DR4NZ1 did); the G-twin-N offset (mean x - gamma_N over the
H0 twins, printed in cs1_twins.out) measures what this and the other unmodelled selections (the vtilde-error cut) do to the
reference.

## 2026-12-02 (field tables, q_R, companion template H4, G-veto twin, G-pos hook; before any shell data)

Files: `cs1_field.py`, `cs1_field_250pc_tables.npz`, `cs1_qR.json` / `.out`, `cs1_h4.py`, `cs1_h4_calib.json` / `.out`,
`cs1_h4_validation.json`, `cs1_h4.json`, `cs1_h4_run250.out`, `cs1_h4_runshell.out`, `cs1_vetotwin.py` / `.out` / `.json` (and
`_MUTATE`), `cs1_gpos.py` / `.out`. No pair with d >= 250 pc had a velocity, vtilde, r_b or gamma formed; field stars were used
inside 250 pc only.

**D-CS1-F01 ("cut-6 survivors", the field's exclusion list).** Draft 1.3: the field excludes every component of "any candidate
pair (cut-6 survivors)". Reading: the builder's stage-F candidates passing cuts 1, 2, 4, 5, 6 cumulatively with cut 3 DROPPED (any
distance in the extract), so a star in a cut-6 survivor of either the 250 pc flow or the shell flow is excluded at both edges
(16,599 pairs, 33,198 stars in the 250 pc extract; 13,141 pairs with cut 3 = d < 250). Stars removed before stage F (crowding,
stage-D triples and clusters) are not candidates and can be field stars. The catalogue's components are excluded explicitly too.
No velocity enters cuts 1-6.

**D-CS1-F02 (a star's distance in the cells).** Each star's own 1000 / parallax, for field and sample stars alike, clipped into the
sample's distance range (a component can sit a few pc outside the pair's builder distance).

**D-CS1-F03 (cell merging).** "Merged with the nearest cell in distance first, then colour": within each (G, colour) column the
25 pc bins are grouped outward from the inner edge, a group closing at >= 200 field stars, a short remainder joining the previous
group (its nearest neighbour in distance); a column whose total is below 200 joins its more populated adjacent colour column (tie:
bluer) and the distance grouping is redone on the merged column; NaN colour is its own column, or joins the G row's most populated
column. Not in the criteria, last resort: a whole G row below 200 joins its more populated adjacent G row (4 such merges at the
bright end inside 250 pc). Grid: G 2-17 (0.5), BP-RP -0.5 to 5.0 (0.25), values outside clipped. Q3's cells are built by the same
rule on the field stars that have S. 250 pc: 531 Q1/Q2 cells and 532 Q3 cells, none below 200.

**D-CS1-F04 (Q2 details).** HEALPix level 2 = nside 4 in ICRS (RA, Dec), nested; the distance bin is the raw 25 pc bin; the ridge is
the plain median M_G (own parallax) of field stars in the 0.1-mag colour bin. A ridge bin needs >= 20 field stars (DR4HC1's 20);
otherwise HEALPix level 1, level 0, all sky at the same distance bin, then all distances, are used in that order. A star with no
ridge (or no colour) fails Q2. 250 pc catalogue stars by level used: 11,726 / 2,378 / 547 / 178 / 3; none without a ridge.

**D-CS1-F05 (Q3 and Q4 details).** Q3: DR4PMA1's S with its frame term and k computed on FIELD stars only and applied to every
matched star; DR3 match as DR4PMA1 step 1 (same id verified by propagated position < 50 mas and |dG| < 0.3, plus positional matches
for changed ids). A star with no DR3 match fails Q3 (28 catalogue stars). Q4: V1 = R1, V2 = the three-condition rule from
all_source_rvs; null never vetoes; a star with no VET1 row is not vetoed (VET1 section 3, R-d). The VET1 counts are reproduced
(398 / 222).

**D-CS1-F06 (q_R objective).** "Reproduces the pair-max RUWE edge 1.0127 as closely as possible": minimise the number of 250 pc
pairs whose Q1 selection (both stars RUWE <= their cell's field quantile q) differs from the target set (pair-max RUWE <= the
unrounded tercile edge 1.012740, 2,472 pairs, as DR4HC1 / DR4BT1 computed it), over q = 0.005 ... 0.995 in steps of 0.005.
Result **q_R = 0.595** (633 pairs differ, Jaccard 0.781; Q1 passes 2,687 pairs). The level matching the count would be 0.570.

**D-CS1-F07 (H4: what "reflex velocities" means).** Draft 3.4 keeps "the surviving companions' reflex velocities". Reading: the
velocity Gaia would report, i.e. the DR4-fitted proper motion of the photocentre over the 66-month baseline (unresolved:
(beta - B) x relative orbit; resolved: -B, the star's own reflex), masses unchanged. A variant H4+ adds each companion's mass to the
wide orbit's true mass and the blend to the builder's photometric mass; it is printed as information only and enters no word.

**D-CS1-F08 (H4 detector model, all PROVISIONAL).** The source distribution is the criteria's (unchanged). Everything else is this
lane's model, fixed now and not to be changed after the shell data: companion fraction evaluated at the visible star's photometric
mass; e = 0 below 12 d, else U(0, 0.9); an inner companion only if a_rel < s / 3 (stability); light from the builder's mass-luminosity
relation, extended below 0.232 Msun as M_G = 11.1 + 4.8 ln(0.232 / M), dark below 0.075 Msun (from memory); resolution at 1.2
arcsec; cut 8 = 0.15-1.2 arcsec with Delta G < 4; cut 13 = resolved with G_comp < 20; 70 epochs uniform over 66 months with random
scan angles, a 4-parameter along-scan fit (parallax not fitted), DR3 window 34 months; RUWE^2 = RUWE_0^2 + var / sigma_eff^2 with
sigma_eff = c_R x sigma_mu,DR4(G) x 5.5 yr; S built from the DR4-minus-DR3 fitted motion with the field's k and DR3 errors; the
over-luminosity offset delta_0 Gaussian per colour bin from the field's faint-side quantiles; RUWE_0 Gaussian per G bin from the
field's 5 % and 25 % quantiles; Q4 a random star veto at the 250 pc rate (4.09 %). The cuts not modelled (RV screen, chance
alignment, A_V, vtilde error) are treated as independent of companions.

**D-CS1-F09 (calibration of the RUWE response and of the multiple-star cut).** The brief allowed calibrating the proportionality
on known multiples or the literature. Reading: the two constants are calibrated on non-velocity 250 pc data: c_R per G band
(0-6-8-10-12-14-16-17) so that the template reproduces the field's fraction of RUWE >= 1.4 in each band (one constant missed the G
dependence: too high at G 8-12, too low beyond G 14); D_N so that the template reproduces the fraction (3.02 %) of candidate-pair
components (cuts 1, 2, 4, 7, 8 by themselves) listed in DR4's ASTROMETRIC multiple-star tables (two-body orbit, acceleration,
multiple orbits, masses and their supplements, bh, vim_fl). The nss_ids files hold only the 45,944-star superset that was fetched,
so a field-wide fraction does not exist; the any-table fraction (4.97 %) is printed as information. c_R and D_N stay fixed at S7
(Gaia's response to a wobble does not depend on distance); only the field tables are replaced by the shell's.

**D-CS1-F10 (template checks that are not met; information, not tuned).** On the 250 pc candidate components the template gives
RUWE >= 1.4 for 7.4 % against 4.3 % observed, and P(S > 3 | detected) 0.75 against DR4PMA1's 0.49; its predicted excess on the
250 pc R sample (r_b +0.081) is about twice the measured +0.041, and on C1 (+0.056) well above the measured strict-set +0.010. As
fixed, the template likely overstates the companions that survive the cuts in wide-binary components. The frozen rule forbids
tuning it to amplitudes; this is reported, not acted on.

**D-CS1-F11 (H4 validation, "reproduce in sign").** Reading: the realisation mean (R = 64) of the predicted difference is positive by
at least 2 standard errors of the mean, for both DR4BT1's RUWE ordering (top minus bottom third of the template's own R sample by
mock pair-max RUWE) and DR4HC1's positive control (template-detected multiple-star pairs that pass every other modelled cut, minus
R). The template's sets are forward-modelled: pairs whose drawn companions fail a modelled cut leave the set.

**D-CS1-F12 (H4 excess definition).** Excess = statistic(H0 + H4) - statistic(H0) on the same mock pairs, the same noise and
perspective draws (cs1_mocks' seeds 20261203000 + k), the same bootstrap seed; companions from 20261203300 + k. r_b is footing-free;
gamma-hat per footing through the harness's fit. Shell rows now: one draw of cs1_shell_popmocks' planning population (18,000
pairs) with the 250 pc field tables, distance bin clipped (a stand-in until the shell's own tables exist); S7 reruns `--catalog`
on the real shell catalogue's non-velocity columns with the shell's tables.

**D-CS1-F13 (G-veto twin reading).** "Cut by Q1-Q3 at the injection-predicted rate within 2 sigma": the rate of any of Q1-Q3 AND of
each cut separately, every |z| < 2 (binomial sigmas of both sides), in two rows: real 250 pc field stars at their own distances,
and the same stars moved to 250-500 pc (250 pc tables, distance bin clipped). The unplanted 90 % carry no companion. Observed
side through the scoring code (cs1_field.query_cuts and ridge_lookup on catalogue-like rows); predicted side through the template's
own threshold logic on an independent sample. Twin that bites: dropping the companions' RUWE response in the scoring path fails the
gate (Q1 z -7.3 / -5.5).

**D-CS1-F14 (G-pos hook).** "Pairs removed by cut 11/12" = pairs of the shell's NSS-off rung absent from the shell catalogue
(DR4HC1's H4 definition; on 250 pc data 560 pairs, and 67 catalogue pairs are absent from the rung, as DR4HC1 found); top RUWE third =
pair-max RUWE above the catalogue's 2/3 quantile (2,472 pairs above 1.038572 on 250 pc data). The hook reads source ids and RUWE only.

**D-CS1-25 (mock skies conditioned on the builder's cuts; found by the twins, fixed before any shell data).** Criteria section 1
and draft 2 item 1 ask for per-pair mocks with "observables computed as the builder computes them". DR4NZ1's mocks redraw every
pair's orbit and noise without asking whether the mock pair would pass the builder's cuts. In the shell that matters: cut 5's 8 pc
cap truncates the parallax noise (D-CS1-24) and the vtilde-error cut (cut 15) removes about 8 % of candidates, preferentially
noisy pairs with large vtilde (the builder's sigma(vtilde) grows with vtilde). A first G-twin run with DR4NZ1-style mocks (stopped
after 4 complete draws; `cs1_twins_literal.out`, information) showed the per-pair reference too high: mean x - gamma_N -0.034 /
-0.032 on the H0 twins and mean x - T'_f -0.030 / -0.026 on the T twins (canonical / alt), against a mean sigma_fit of 0.024: G-twin-B
FAILS on its mean criterion for both footings. With the conditioned skies (16 draws, `cs1_twins_R32.out`) the offsets are
+0.007 / +0.008 (H0) and +0.010 / +0.011 (T), and every gate passes.
A diagnostic on three H0 twins gave x 0.9717 against per-pair gamma_N 1.0033 (unconditioned) and 0.9809 (conditioned).
Reading adopted: each mock sky is drawn conditional on every pair passing the builder's cuts that act on noise or velocity
(cut 3 distance window on the noisy distance, 4 parallax S/N, 5 parallax consistency, 6 separation window, 9 mass range, and
15 the vtilde-error cut with the builder's vt_error_mc maths and each star's full covariance), by rejection: a failing pair's
orbit, noise and barycentre motion are redrawn, at most 25 rounds (the few pairs still failing keep their last draw and are
counted). The vtilde-error decision uses 24 trials for pairs far from the threshold (sigma <= 0.6x or >= 1.6x it) and the builder's
212 trials otherwise. `cs1_mocks.py --no-select` keeps DR4NZ1's unconditioned skies. The 250 pc validation against DR4NZ1 uses
the unconditioned skies (like with like); the conditioned 250 pc reference is printed beside it as information. **Flagged for the
owner: this changes gamma_N, T'_f, rb_N and rb_T,f by about -0.02 in the shell.**

**D-CS1-26 (twins' per-pair R).** For wall time the committed G-twin run computes each twin catalogue's per-pair predictions with
R = 32 realisations (sigma_tot then uses SD_mock / sqrt(32)); the S8 predictions use the criteria's R = 64. `cs1_twins.py --R 64`
reruns the gates at R = 64 (checkpointed).

**D-CS1-27 (information for the owner, no change: the gamma-hat fault row and the grid floor).** The frozen GRID starts at 0.900.
In the shell gamma_N is about 0.98-0.99 (planning and conditioned per-pair mocks), so the fault row x <= gamma_N - 3 sigma_tot needs
sigma_tot <= about 0.028 to be reachable at all: a sub-Newton gamma-hat sits on the floor 0.900 and reads NOT REPLICATED under
recipe (b) (sigma_tot about 0.045). The r_b fault row has no floor and catches such a sample (`cs1_score_twins.out`, case fault).

## 2026-12-03 (fetch-and-build lane, `fetch_build/`; before any shell row entered a build stage)

**D-CS1-FB-01 (W1-shell is a patched copy).** `fetch_build/make_w1s.py` writes `w1s_extract.py` and `w1s_tests.py` from W1's
files (unedited; diffs `w1s_extract.diff`, `w1s_tests.diff`): parallax > 1.75 mas (GO DR4CS1 FETCH), a new output folder
(`real_research/data/widebinaries/dr4cs1_shell/`), per-product cap 250 GB inside the GO line's 300 GB total, memory guard 3 GB, and
four extra phase-2 columns kept in separate files (`corr_extract.npz`: parallax_pmra_corr, parallax_pmdec_corr; `vet1_gs_extract.npz`:
rv_nb_transits, rv_renormalised_gof), never in the 16-column chunks. B4 on a footer: the two correlations are float (= archive);
rv_nb_transits is int32 in bulk (short in the archive list), kept as int32 with its NULL mask (no cast), like W1's D1 column.

**D-CS1-FB-02 (stage E per realisation).** `cs1fb_stage_e.py`: the builder's `_e` loop with one file per realisation and the same
sequential mask draws; gate E-stageE on 12-02: 30 of 30 realisations array-for-array identical (`fetch_build/e_stage_e_gate.json`).

**D-CS1-FB-03 (stage F route and its gate).** `sf1s_stage_f.py` (patched copy of DR4SF1's `sf1_stage_f.py`): (1) the needed set
with the shell's distance line; (2) the candidate density on the needed rows only (bit-equal on 13,131 of 13,131 on 12-02); (3) the
chance density summed over the 30 realisation chunks; plus Sigma_18 evaluated once per distinct primary star (features bit-equal in
30 of 30 realisations). The gate as first worded (decision 2026-12-03 item 2) FAILED: identical R < 0.01 verdicts for 13,131, but 159
pairs beyond |dR|/R = 1e-3, all with reference R <= 3.95e-6 (`e_kde_gate.json`, `e_kde_gate_breakdown.json`). The owner re-worded it
(prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-03b_DR4CS1_MOCKS_RB_FLOOR_KDE_GATE.md, item 3, "Re-word the test (Rec.)"): (i)
|dR|/R < 1e-3 for every needed pair with reference R >= 1e-4 and (ii) identical verdicts for all 13,131 at R < 0.01 and R < 0.001.
Evaluated on the existing outputs: (i) 6,605 pairs, max 5.2e-4; (ii) 13,131 and 13,131 identical: PASSES
(`e_kde_gate_reworded.json`). Stage F on the shell uses the chunked route.

**D-CS1-FB-04 (stage-G correlations from the bulk extract).** The shell's `stage_G_corr_primary.npz` is written from
`corr_extract.npz` (float32, the archive's type) for every needed star of stage F (a superset of every star the error cut can
reach), so the driver's sync path finds every id cached and makes no query. Checked against the 12-02 archive caches for every star
in them (`shell_corr_cache.json`).

**D-CS1-FB-05 (multiple-star ids from bulk, W2).** `w2s_nss_ids.py` reads the id columns (and solution_type, acceleration_flag where
selected on 12-02) of every row of the 19 tables from the bulk files and filters locally with fetch_nss_dr4's matching (source_id,
plus source_id_secondary for two-source tables; union; identical rows once). The sample filtered to is the needed stars of stage F:
every pair that can reach cut 12 passes the cuts that define the needed set, so the A17 flags of every such pair are those a
complete table would give. Transport check: the bulk rows filtered to the 12-02 superset (45,944 ids) against the 19 archive id
files of 12-02 (`w2s_check1202.json`).

**D-CS1-FB-06 (E0 inputs).** E0 ran on a side root holding links to the live stage A and A_V files, a copy of the correlation cache
as the G8 run read it (`release_2026_12_02/stage_G_corr_primary_before_G11S_prefetch.npz`), the SF1 side stage F, and the 12-02
cones; twins on the same inputs reproduce the NSS-off rung and the seed k = 1 base and rung builds of G11S.

**D-CS1-FB-07 (a pool hang, resumed).** The first E-KDE run stalled in a process pool after chunk 24 (one worker lost, the main
process waiting at 0 % CPU); it was killed and resumed from its checkpoints with BLAS threads set to 1 (`e_kde_gate_run1_HUNG.out`).
Long shell runs use the same environment and are watched for a stall.

**D-CS1-L01 (lead; owner decision 2026-12-03b, before any shell row was scored).** D-CS1-25 (mocks conditioned on the
builder's cuts) is ADOPTED by the owner ("Condition on cuts (Rec.)"); the unconditioned DR4NZ1-style references are
printed beside as information. D-CS1-09 is REPLACED: both r_b sigma_sys recipes, (b) and (b'), are floored per footing at
0.020 x (rb_T - rb_N) / (T'_f - gamma_N) of that footing's conditioned mocks ("Scaled floor ~0.007 (Rec.)");
`cs1_score.py` applies it in the words loop and prints the no-floor values beside; the literal 0.020 variant stays printed
as information. Score twins re-run after the edit: 11 of 11 caught. The E-KDE gate is re-worded by the same decision (item
3); the fetch lane records its evaluation.

## 2026-12-03 (post_build lane: the S5-S8 driver `post_build/cs1_post_build.py`; before any shell row was scored)

Written before the shell catalogue existed; tested end to end on MOCK shells only (`post_build/cs1_mockshell.py`, both injected
truths). None changes a threshold, a cut, a statistic or a word of the criteria. kappa = 1/2 FITTED; footings never pooled;
adopts nothing.

**D-CS1-PB01 (recorded change to `cs1_score.py`: the ladder is fitted inside the one scoring run).** Criteria section 2 computes
sigma_sys on the shell's own ladder "exactly as dp3_sigma_sys.py and DP7 compute them on 12-02"; section 7 allows one unsealing,
inside one scoring run. D-CS1-22 had the gamma-hat rung shifts passed in, which needs velocities before that run. Change:
`cs1_score.py` takes `--ladder-inputs` in place of `--rungs`: the NSS-off rung (k = 0) and the seed builds base_k / rung_k
(k = 1..50), each an open file (with the S5 flags) and its sealed velocity file, all pinned (an unpinned ladder file fails G-hash
before anything is unsealed; K other than 50 is refused unless the file says it is a mock dry run). After the catalogue is
unsealed, in the same run: per sample, the frozen pipeline CLI at seed 20261216 on every base_k and every rung_k (s < 30 kAU),
i.e. DP7's fit path `pipeline` with `seed_sweep.fit_via_pipeline_cli`'s argv; Delta_bar = mean over k = 1..50 of
(rung_k - base_k) per footing, written in DP7's layout; then `dp3_sigma_sys.py`'s own CLI (`--base` the sample, `--nss-off` the
sample's k = 0 rung, `--nss-off-seed-mean` the seed mean) for V1, V2 and the seed-mean NSS-off entry, read by the existing
`load_rungs` logic. A seed whose fit fails, or fewer than 50 seeds, leaves that NSS-off entry NOT BUILT, so the section 6 cap
(UNDECIDED (sigma_sys incomplete)) applies. The `--rungs` path is unchanged. Score twins re-run after the change: 11 of 11 caught.

**D-CS1-PB02 (the r_b NSS-off entry).** "For r_b, sigma_sys is the same recipe applied to the weighted mean r_b": the r_b NSS-off
entry is the same seed mean, of DP8's weighted r_b (rung_k with s < 30 kAU minus base_k), with bins of fewer than 20 pairs left
out (D-CS1-20). The V1 / V2 r_b shifts are computed by `cs1_score.py` from the unsealed catalogue, as before.

**D-CS1-PB03 (the C1 / C2 ladders and the NSS-off realisation SD).** Draft 4.1's "computed on the shell sample" is read per
sample: V1 and V2 are post-filters of the sample; the k = 0 NSS-off rung and every seed build are restricted to their own pairs
that pass the sample's cleanliness cuts, with the flags computed at S5 for every pair of every build from the shell's field tables
(non-velocity). The NSS-off rung's H0 realisation SD for (b') is the hook's definition (D-CS1-08, `cs1_mocks.nss_off_shift_sd`) on
the k = 0 rung (s < 30 kAU): the SD over 64 conditioned H0 realisations of gamma(union) - gamma(base), base = rung pairs also in
the catalogue, per sample by the same flags; r_b with bins of fewer than 20 pairs left out.

**D-CS1-PB04 (C2 inputs).** Q3 needs DR3 proper motions (`--dr3-pm`: an npz or a table with source_id or dr3_source_id, ra, dec,
pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, phot_g_mean_mag, matched as DR4PMA1 step 1 by `cs1_field.match_dr3`); Q4
needs the VET1 columns of all_source_rvs and spurious_signal (`--vet1-csv`, the layout of `vet1_columns_dr4.csv`). Without
either file C2 is NOT BUILT with the reason (criteria section 6) and is left out of S7 and S8; stars without a VET1 row are not
vetoed (VET1 R-d).

**D-CS1-PB05 (H4 when Q3 is not built).** `cs1_h4.py`'s detector model reads the DR3 error table and k from the field tables. If
Q3 is not built, `cs1_h4.py --catalog` runs on the shell tables plus the 250 pc tables' Q3 block (DR3 errors, k, Q3 cells: the
same cell-map shape). Those enter only the template's Q3, hence only C2, which is then NOT BUILT; the R and C1 excesses are
unaffected. With the DR3 file the shell's own tables are used unchanged.

**D-CS1-PB06 (H4 realisations).** `cs1_h4.py --catalog` runs with R = 64 (criteria section 1, "R = 64 realisations"), not its
default 32. Its scorer block is merged into the predictions JSON as `H4` (the layout `cs1_score.py` reads).

**D-CS1-PB07 (unconditioned references, owner decision 2026-12-03b item 1).** The DR4NZ1-style unconditioned per-pair
references of the R sample (H0 f = 1.0 and T_f, R = 64) are computed at S7, stored in the predictions JSON as
`unconditioned_information` and printed beside the S8 words; they enter no word.

**D-CS1-PB08 (start, commit point and the S8 refusal).** S5 starts only when the fetch lane's driver reports DONE (the seed builds
come last; `--force-incomplete` overrides and a missing ladder file then caps the words). S7 writes `manifest_S5_S7.json` (every
S5-S7 output with its sha256, every open / flagged pair file with its sha256, every sealed file's sha256) and prints the git
command; S8 refuses unless the working `manifest_S5_S7.json` equals `git show HEAD:` of it, the predictions' sha256 equals the
committed one, every S5-S7 output and every open / flagged pair file hashes as committed, and every sealed file hashes as the
fetch lane's seal record and as at the commit point. The only operation on a sealed file before S8 is hashing it.

**D-CS1-PB09 (information row: the parallax zero-point bracket; the lead's request, decided before any shell data).** Lane OCR1
found DR4 parallaxes about 0.044 mas below DR3's (12,088 Cepheids: p_DR4 = 0.991 p_DR3 - 0.044 mas;
`closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/RESULT.md`); at 250-500 pc that is a 1-2 % distance scale. The frozen
chain applies no zero-point correction and is not changed. On the MOCK shell only (`post_build/cs1_mockshell.py bracket`:
cs1_shell_popmocks' population, 115,000 draws, the T_f truth and the Newton truth, no contamination) every star's observed
parallax is shifted by +0.044 mas and by -0.044 mas before d, s, the masses from absolute magnitude, v_perp, vtilde and the
modelled builder cuts are formed (G < 17, S/N >= 40, 250 <= d < 500, cut 5, 2 < s < 30 kAU, mass range, and the vtilde-error cut
with the same random numbers for every shift); the frozen pipeline CLI (its default seed, so the same bootstrap stream) and DP8's
weighted r_b are run on each catalogue; delta = shifted minus unshifted, per footing (`post_build/cs1_plx_bracket.json` / `.out`),
with the analytic scale beside it (vtilde ~ d^1.25, y ~ d^-1.5). The driver prints these deltas beside the S8 result as an
information row, never in a word; the file's sha256 is recorded in `manifest_S5_S7.json`.

**D-CS1-FB-08 (the Q3 field sample for the DR3 proper-motion request; the lead's rule, message of 2026-12-03 about 03:05 UTC,
before any shell row was read).** Q3 is calibrated as "S <= the field median of S in its cell", so field stars need DR3 proper
motions too; all 20-40 M are not obtainable by archive in-list queries. Rule: 300,000 stars drawn uniformly at random,
`numpy.random.default_rng(20261203).choice(field_indices, 300000, replace=False)` (sorted), from the shell base extract's field as
`cs1_field.py` defines it (250 <= 1000/parallax < 500; cuts 1, 2, 4, 7, 8 passed alone, `cs1_field.star_cuts`; not a component of
any stage-F pair surviving cuts 1, 2, 4, 5, 6 at any distance, `cs1_field.candidate_cut_flow(dist_range=None)`, nor of a shell
cut-6 survivor). They are mapped to DR3 ids by the same bulk dr3_neighbourhood read as the components and written into the same
id file with a second column `role` (component / field): `real_research/data/widebinaries/dr4cs1_shell/ids/cs1_dr3_ids_for_pm.csv`.
cs1_field.py's cell-merging rule handles cells that come out thin. Q4 (VET1) uses ESA's fixed thresholds, so VET1 columns are read
for the components only.

**D-CS1-L02 (lead, 2026-12-03 about 03:10 UTC; no change).** Relayed by the coordinating session: to the question "Do you
accept the DR4CS1 chance-alignment check as matching within tolerance (same verdict for all 13,131 pairs), so the
replication can run unattended?" the owner also answered "Yes, accept it". The gate was already settled by decision
2026-12-03b (re-worded test, which passes); this answer agrees with it and changes nothing.

**D-CS1-L03 (lead; owner decision 2026-12-03d, before unsealing).** DP10 stopped on one main-catalogue source missing from
the bulk cone file. Identified (`fetch_build/dp10_identify.py` / `.json`): source 2284298873439076864 at 0.99992 of pair
5444's cone radius (9 mas inside the edge; present in the cone file under another pair), parallax 2.572 mas against the
pair's about 3.63 mas, so it cannot change cut 13. Owner: "Identify it; else drop its pair" -> explained, cones used, no pair
dropped. The driver's DP10 step is marked done by the lead with this record; DP10's own output is unchanged.

**D-CS1-L04 (lead, 2026-12-03 about 12:35 UTC, before unsealing).** S7b (per-pair conditioned mocks of the 655 pairs removed
by cut 11/12, the G-pos control set) crashed: in some realisation the frozen fit found no grid point inside its
Delta-chi2 <= 1 band for so few pairs (`wide_binary_pipeline.fit_gamma`, ValueError on an empty selection). `cs1_mocks.py`
now records gamma as NaN for a subset the frozen fit cannot fit (`_gamma_or_nan`); subsets that fit are unchanged. The
removed set's gamma feeds no word: G-pos reads its weighted r_b only. No rule, threshold or prediction method changes.
