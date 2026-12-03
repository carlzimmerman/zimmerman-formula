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
distribution". The frozen fit takes no weights. Reading: a weighted resample with replacement of the shell's R sample (N equal to
R's), weights = 250 pc cell fraction / shell cell fraction on 5 x 5 quantile cells of the 250 pc catalogue's (M_tot, s), fixed seed
20261203; fitted by the harness's fast mode and DP8; information only.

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
