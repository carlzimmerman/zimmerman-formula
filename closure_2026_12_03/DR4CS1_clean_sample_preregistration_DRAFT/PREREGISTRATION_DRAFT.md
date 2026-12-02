# DR4CS1: a clean, disjoint Gaia DR4 wide-binary sample beyond 250 pc -- PRE-REGISTRATION DRAFT

**DRAFT. NOT IN FORCE until the owner approves it in words.** Nothing here is adopted. Nothing here edits a frozen file
(`PREREGISTRATION_DR4.md`, its 22 amendments, the frozen pipeline, the builder, the outcome map, any lane's criteria).
No data were fetched for this draft, no network connection was opened, and no star beyond 250 pc was read. The only
computation (`cs1_power.py`, output `cs1_power.out` / `cs1_power.json`) moves the 7,416 already-analysed pairs to larger
distances to estimate counts and errors; it fits nothing. kappa = 1/2 FITTED; footings never pooled; not theory closed.
No sentence here says the 2026-12-02 data confirm, support or rule out a theory.

---

## Plain-words summary for the owner (one page)

1. On 2 December the registered DR4 test read UNDECIDED (gamma-hat 1.1375 / 1.1575). Tonight's post hoc lanes found
   that the binned excess r_b sits mostly in astrometrically disturbed pairs; the cleanest RUWE third reads gamma
   1.065 / 1.078 and r_b +0.010 +- 0.015. Every further split of those 7,416 pairs is post hoc. Deciding needs new pairs.
2. Proposal: pairs between 250 pc and an outer limit (recommended 500 pc), same 2-30 kAU window, same frozen cuts, plus
   four cleanliness cuts written now: low RUWE, not over-luminous, quiet DR3-to-DR4 proper-motion change, VET1 vetoes.
3. Every cleanliness threshold is a quantile of FIELD stars at the same magnitude, colour and distance, never of the
   sample, so it means the same thing at 300 pc as at 480 pc.
4. Two statistics, fixed now: the frozen pipeline's gamma-hat and the registered binned excess r_b, each against a
   Newton + per-pair-noise + perspective prediction computed from mocks before the data arrive. Footings never pooled.
5. The predictions for Newton, the "small boost" (declared shape at 1.10 and 1.137) and the bare law are computed on a
   mock population of the shell before any fetch, and committed with a hash.
6. Honest power: in a clean sample, gamma-hat cannot separate Newton from 1.10 at 3 total sigma at any outer limit up
   to 700 pc (best: about 1.8 sigma at 700 pc). r_b in the clean sample at 500 pc separates Newton from 1.137 at about
   3.5 sigma and from 1.10 at about 2.5 sigma (statistical only). It separates Newton from the bare law easily.
7. So the likely outcome for the small-boost question is UNDECIDED again, unless DR4 epoch astrometry, radial
   velocities or DR5 clean the sample better. The draft says so in advance, and words for every outcome are fixed.
8. A farther shell has a real cost: companions are harder to see at larger distance (RUWE and proper-motion change
   both scale as 1/d for a fixed companion), so "clean" at 450 pc lets in more companions than at 180 pc. The draft
   handles this with an injection-calibrated companion template, predicted before the data, not by tuning cuts.
9. The data need a new GO line (the 12-02c bulk decision covers registered queries only): roughly 90-150 GB of bulk
   reads for the base extract, 30-80 GB for cones, plus small id-list fetches; a few hours in all.
10. Owner decisions (section 8): outer limit (recommend 500 pc), which cleanliness cuts (recommend C1 primary, C2 as a
    registered secondary), whether the 250 pc cleanest third may be quoted beside the result (recommend: yes, labelled
    post hoc, never pooled into the decision).

---

## 0. Status and order of steps

| step | what | who / gate |
|---|---|---|
| S0 | this draft | owner reads |
| S1 | owner's words on the section 8 decisions; the criteria file (this text with blanks filled) committed alone | owner |
| S2 | leak audit (section 1.5) committed | lead |
| S3 | field-calibration tables (section 1.3) built from field stars only, committed with hashes | lane, no pair velocity read |
| S4 | mock predictions for every hypothesis (section 3) committed with hashes | lane, no shell pair read |
| S5 | twins and positive controls on DR3 and mocks (section 4.4) pass | lane |
| S6 | owner's GO line (section 6) | owner |
| S7 | fetch; build the catalogue with the velocity column sealed (section 4.5) | lane |
| S8 | velocity-free checks (counts, cut flow, clean fractions vs prediction), then unseal, score once, print every word | lane |

---

## 1. The sample

### 1.1 Disjointness

The new sample is the pairs whose builder distance d = (1000/p1 + 1000/p2)/2 satisfies **250 <= d < D_out** (D_out
chosen by the owner, section 8). The registered sample used d < 250, so the two are disjoint by construction: no pair
can be in both. The separation window stays 2 < s < 30 kAU (s at the primary's distance, as frozen).

### 1.2 Cuts: registered, unchanged

The builder's `frozen_cuts` (`prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py`) in the same order, with the
DR4 cut 12 as decided on 12-02 ("A, every table": every DR4 multiple-star table) and the DR4 cut 13 (`catalog_builder_dr4/cut13.py`):

| # | cut | threshold | change |
|---|---|---|---|
| 1 | Galactic latitude | \|b\| > 15 deg | none |
| 2 | magnitude | G < 17 both | none |
| 3 | distance | **250 <= d < D_out** | replaces d < 250 (the only edited registered cut) |
| 4 | parallax S/N | >= 40 both | none (it bites harder with distance; this is accepted, not loosened) |
| 5 | parallax consistency | \|d1 - d2\| < min(4 sigma_d, 8 pc) | none (8 pc is a tighter physical cut at larger d; kept as frozen) |
| 6 | separation | 2-30 kAU | none |
| 7 | RUWE | < 1.4 both | none |
| 8 | ipd_frac_multi_peak | <= 2 both | none |
| 9 | mass range | 0.464 < M_tot < 4.31 | none |
| 10 | RV screen | as frozen | none |
| 11 | NSS screen (cut 12) | every DR4 multiple-star table | none |
| 12 | triple search (cut 13) | as frozen (G < 20, 30 kAU) | none |
| 13 | chance alignment | R_chance < 0.01 | none |
| 14 | extinction | A_V(SFD98) < 0.5 | none (SFD is the full column; it does not grow with d) |
| 15 | vtilde error | sigma(vtilde) <= 0.1 max(1, vtilde/2) | none |

Call the set passing 1-15 the **R sample** (registered cuts only, shell distances).

### 1.3 Cuts: NEW cleanliness cuts, fixed here from tonight's findings

Each cut is applied per star; a pair passes only if both stars pass. Every threshold is a **quantile of the field
distribution**, where "field" means every star of the base extract in the same cell that is NOT a component of any
candidate pair (cut-6 survivors) and passes cuts 1, 2, 4, 7, 8 by itself. Cells: G (0.5 mag), BP-RP (0.25 mag), and
distance (25 pc bins across the shell). Cells with fewer than 200 field stars are merged with the nearest cell in
distance first, then colour. The quantile levels are fixed now; the threshold values are computed from field stars at
step S3, before any pair velocity exists.

| id | cut | rule | origin of the level | why |
|---|---|---|---|---|
| Q1 | RUWE | RUWE <= field quantile q_R of its cell | q_R chosen so that, applied to the 250 pc catalogue's stars with the 250 pc field, it reproduces the pair-max edge 1.0127 (DR4HC1/DR4BT1 cleanest third) as closely as possible; computed at S3 from field stars inside 250 pc and the catalogue's RUWE values only (no velocity) | the excess grows with RUWE at fixed acceleration (DR4BT1 b_Q +4.6 sigma) |
| Q2 | over-luminosity | M_G >= ridge - 0.35 mag, ridge = median M_G of FIELD stars of the same colour bin (0.1 mag) in the same distance bin and the same sky cell (HEALPix level 2) | the 0.35 mag of DR4HC1 H1 | over-luminous low-mass stars carry the excess (DR4HC1 X1); the field ridge at the same d and sky cell carries the same extinction, so no dereddening model is needed |
| Q3 | DR3-to-DR4 proper-motion change | S <= field median of S in its cell (DR4PMA1's S, its frame term and k-calibration rebuilt on the shell's field stars) | DR4PMA1 "both quiet" | r_b follows S (+3.02 sigma, a threshold result) |
| Q4 | VET1 vetoes | V1 reading R1 (`astro_scanangle_sig35 > 3.7` vetoes a star), V2 as frozen in VET1 | owner decision 12-02p | registered-style vetoes, fixed by ESA's thresholds |

Clean sets: **C1 = R + Q1 + Q2**; **C2 = C1 + Q3 + Q4**. The owner chooses which is primary (section 8).

### 1.4 How each threshold scales with distance and magnitude, and the fix

- Astrometric errors grow with d (at fixed G) and with G. RUWE is normalised to unit median at each G and colour, but
  its tail depends on G and on crowding. A fixed RUWE number (1.0127) means a different false-positive and detection
  rate at G 12 and G 16.5; a field quantile per cell keeps the false-positive rate fixed.
- **Companion detection falls with distance and cannot be fixed by a quantile.** A companion of fixed mass and orbit
  makes a photocentre wobble proportional to 1/d, and a proper-motion change proportional to 1/d. At 450 pc the same
  companion moves RUWE and S about 2.5 times less than at 180 pc. The quantile cuts keep the false-positive rate
  fixed; they do not keep the detection rate fixed. The draft therefore does not claim that C1/C2 at 450 pc are as
  clean as the cleanest third at 180 pc. It handles the residual with the companion template of section 3.4, whose
  amplitude in the shell is predicted by injection (section 3.4), not fitted.
- Over-luminosity is in absolute magnitude, so its companion sensitivity does not fall with d; its noise (parallax
  error) grows slowly. The field ridge per distance bin absorbs extinction.
- Two optional stratifications are registered as information rows only: the result in two distance halves of the
  shell (near / far), and a mass-matched reweighting of the shell to the 250 pc catalogue's (M_tot, s) distribution
  (weights from the 250 pc catalogue's masses and separations only).

### 1.5 Leak audit (step S2, before the criteria commit)

On disk today: the base extract (W1, parallax > 3.5 mas, so it reaches 286 pc), the stage-F file of the builder
(307,244 candidates, some between 250 and 286 pc), and DR4PMA1's 3.8 million matched field stars. The audit must state,
with a grep of every lane since 12-02: (a) whether any lane computed a velocity, vtilde, r_b or gamma for a pair with
d >= 250 pc; (b) whether anyone looked at a figure containing such pairs. If (a) or (b) is yes for any pair, the shell
starts at the largest d any such pair reached, or the owner decides. The cut flow of G8 (`G8_primary_build.json`)
shows only counts (124,347 -> 104,007 at cut 3); counts carry no velocity.

---

## 2. The statistics (both registered in advance; footings never pooled)

**(a) gamma-hat**, the frozen pipeline (`wide_binary_pipeline.py`, sha256 checked at every run, T0 of VET1) run on the
shell catalogue CSV unchanged, canonical and alt footings, its own sigma_fit.

**(b) r_b**, the registered binned excess (DP8's `dp8_sepbins.py`, read-only), seven bins 2-3-5-7-10-15-20-30 kAU, and its
inverse-variance weighted mean over the seven bins (the number the decision uses, as DR4NZ1/DR4BT1 used it).

**The comparison "measured minus (Newton + noise)"** is frozen as follows (the pipeline's generic noise table is not
enough at larger d: the median sigma(vtilde) from proper-motion errors rises from 0.024 at 250 pc to about 0.042 in a
250-500 pc shell, and the fraction of pairs with sigma(vtilde) > 0.05 from 9 % to about 39 %; `cs1_power.out`):

1. Per-pair mocks, DR4NZ1's machinery imported unchanged: each shell pair's own s, d, masses, PA, G magnitudes, each
   star's 3x3 covariance (parallax, pmra, pmdec and correlations), DR4NZ1's conditional orbit sampler, observables
   computed as the builder computes them. R = 64 realisations, seeds fixed in the criteria. The mocks use no measured
   velocity, only geometry and errors, so they can be built after unsealing the catalogue's non-velocity columns and
   before unsealing v_perp (section 4.5).
2. **Perspective terms** (DR4NZ1 D3, missing from the pipeline and the builder): the systemic proper motion seen at two
   distances (each mock orbit's line-of-sight offset), and the radial velocity seen from two directions (v_r x angular
   separation, v_r the mean available RV, 0 otherwise). Included in the frozen prediction.
3. **Error-scale systematic**: DR4NZ1 D2 found the stated parallax errors about 7 % too small; proper-motion errors were
   not checked. The prediction is computed at proper-motion error inflation f = 1.0 (central) and f = 1.3; the
   difference is a systematic term sigma_noise in quadrature (on r_b and on gamma-hat). The shell's parallax-pair z
   width (DR4NZ1 D2) is printed as a check; if it exceeds 1.15, sigma_noise uses f = 1.5 instead (rule fixed now).
4. The Newton + noise + perspective prediction is subtracted from the measurement for r_b; for gamma-hat the Newton
   reference is gamma_N = the frozen fit of the Newton + noise + perspective mocks (not 1.000).

---

## 3. Hypotheses and their predicted numbers (computed from laws and mocks, never from shell pairs)

### 3.1 How the predictions are made before any shell pair exists

A **mock shell population**: the frozen pipeline's `make_population` as mirrored in ARA5 (`make_population_x`, K0
bit-identical), with the distance draw changed from uniform-in-volume 25-250 pc to uniform-in-volume 250-D_out, G < 17,
and the generic DR4 error table scaled by the 0.92 real/table ratio of DR4NZ1; plus a second population that moves the
7,416 catalogue pairs' masses and separations into the shell by 1/Vmax weights (the route of `cs1_power.py`). Each
hypothesis's velocity factor is applied through ARA5's code (`vboost`, `pop_vboost`, `rb_pred`, `pipe_gamma`), giving
the predicted gamma-hat (through the frozen fit) and r_b (seven bins and weighted mean) for each footing. The two
populations must agree within their realisation spread, or both are printed and the larger distance from each
hypothesis is used. The prediction lane commits its outputs before S6.

### 3.2 The hypotheses

| id | hypothesis | gamma-hat predicted (250 pc value for scale; shell value from S4) | weighted r_b predicted, shell 250-500 pc (estimate here; S4 replaces it) |
|---|---|---|---|
| H0 | Newton + noise + perspective | gamma_N about 1.00-1.02 (250 pc: 1.004 + 0.012 perspective) | about +0.004 (250 pc: +0.0042) |
| H1a | small boost, pipeline's declared shape, gamma_inf 1.10 | 1.10 (the fit recovers its declared shape; ARA5 T2b) | about +0.033 |
| H1b | declared shape, gamma_inf 1.137 | 1.137 | about +0.045 (250 pc: +0.054) |
| H2 | bare law, registered kernel (ARA5 M1, Arm A, QUMOND nu) | 250 pc: 1.166 canonical / 1.204 alt; shell value from S4 | about +0.076 canonical / +0.094 alt (250 pc: +0.093 / +0.115) |
| H3 | sharp-kernel bare law at gamma 1.05-1.07 | only if the theory session commits a kernel file before S1; otherwise the row is absent | from S4 |
| H4 | companion template (section 3.4) on top of H0 | from S4 | from S4 |

The shell r_b estimates scale ARA5's 250 pc catalogue-route values by the pair-weighted declared-shape boost in each
shell (`cs1_power.out`); they fall with distance because the shell's pairs are heavier (median M_tot 1.25 -> 1.68) and
so sit at higher acceleration. They are planning numbers; S4's numbers replace them.

### 3.3 What "tonight's 1.14" means in the new sample

Tonight's 1.1375 / 1.1575 was measured on the registered cuts. Its counterpart in the shell is gamma-hat on the
**R sample**, against H1b. The cleanest-third value 1.065 / 1.078 is post hoc; its counterpart is gamma-hat on the
primary clean set.

### 3.4 Companion template, predicted by injection

Draw companions for the mock shell population from a fixed literature distribution (log-normal periods, flat mass
ratio, multiplicity fraction by primary mass; the source table is named at S1 and not changed after), compute each
companion's photocentre wobble, its RUWE and S effect at the star's distance and G with the DR4 scan law approximated
as in DR4PMA1's calibration, apply Q1-Q3, and keep the surviving companions' reflex velocities. The resulting r_b and
gamma-hat on top of H0 are H4. The injection is validated on the 250 pc sample before S6: it must reproduce DR4BT1's
RUWE-tercile ordering (top > bottom) and DR4HC1's H4 positive control in sign; it is not tuned to tonight's amplitudes.

---

## 4. Decision rule (every outcome has a word decided now)

### 4.1 Total errors

For each footing and each statistic: sigma_tot = sqrt(sigma_fit^2 + sigma_sys^2 + sigma_noise^2 + sigma_comp^2), with

- sigma_fit: the pipeline's own (gamma-hat) or DP8's bin errors (r_b);
- sigma_sys: the registered recipe (b) unchanged (half the largest shift of the ladder rungs R_chance < 0.001, 3-20
  kAU, NSS-off seed mean, computed on the shell sample), **and** the proposed (b'), the same with each rung's shift
  reduced in quadrature by that rung's realisation SD under H0 mocks (DR4BT1 B6 found SDs of 0.03-0.04 at N = 7,416,
  so (b) is largely realisation noise), floored at 0.020. Both are printed; the word is computed with each; **if the
  two words differ, the word is UNDECIDED (sigma_sys recipe)**. For r_b, sigma_sys is the same recipe applied to the
  weighted mean r_b;
- sigma_noise: section 2 item 3;
- sigma_comp: half the H4 prediction (companions surviving the clean cuts), always added on the Newton side only
  (contamination can only raise the ratio): the Newton reference used for "above Newton" is H0 + H4, while the
  reference for "below a boost" is the boost itself.

### 4.2 Words per footing, per statistic (primary sample chosen in section 8; the R sample is always scored as well)

Order of evaluation, as in the registered map: guard zone (gamma-hat > 1.23: NO VERDICT, never survival) -> sub-Newton
(<= gamma_N - 3 sigma_tot: PIPELINE OR SAMPLE FAULT, NO VERDICT) -> the rows below. "x" is the measured statistic.

| word | condition |
|---|---|
| NEWTONIAN IN THE SHELL | x - (H0 + H4) < 2 sigma_tot **and** H1a - x >= 3 sigma_tot |
| BELOW THE SMALL BOOST | H1b - x >= 3 sigma_tot, but not NEWTONIAN IN THE SHELL |
| ABOVE NEWTON | x - (H0 + H4) >= 3 sigma_tot, and none of the next three rows |
| TONIGHT'S SIZE REPLICATED | x - (H0 + H4) >= 3 sigma_tot **and** \|x - H1b\| < 2 sigma_tot **and** H2 - x >= 3 sigma_tot |
| SMALL BOOST, SMALLER THAN TONIGHT'S | x - (H0 + H4) >= 3 sigma_tot **and** H1b - x >= 3 sigma_tot |
| BARE-LAW SIZE | x - (H0 + H4) >= 3 sigma_tot **and** \|x - H2\| < 2 sigma_tot **and** x - H1b >= 3 sigma_tot |
| UNDECIDED | every other case, with x, every sigma and every distance printed |

Overall word for a footing: the two statistics' words if they agree; **STATISTICS DISAGREE: UNDECIDED** if one says
NEWTONIAN IN THE SHELL and the other ABOVE NEWTON (or any replication row). Footings: one word each; if they differ,
both are printed and no combined word exists. The R-sample words are printed beside the clean-sample words; the
clean-sample word is the decision (if the owner chooses it as primary).

"Replication of tonight's 1.14" = TONIGHT'S SIZE REPLICATED on the R sample. "Failure to replicate" = BELOW THE SMALL
BOOST or NEWTONIAN IN THE SHELL on the R sample. Anything else on the R sample = "replication UNDECIDED".

### 4.3 What reads as contamination

Printed always, no verdict weight: R-sample x minus primary-clean x (DD, with its paired error), and its prediction under
H4 and under H1b. A DD above 3 sigma with the clean set reading NEWTONIAN IN THE SHELL is reported as "the R-sample
excess follows the cleanliness cuts"; that sentence says nothing about gravity.

### 4.4 Gates that must pass before any word is printed (S5 and S8)

- **G-twin-N**: a Newtonian mock of the shell (H0, R = 16) through the full chain (builder observables, both statistics)
  reads NEWTONIAN IN THE SHELL or UNDECIDED in at least 15 of 16, never ABOVE NEWTON in more than 1.
- **G-twin-B**: an H1b mock reads x within 1 sigma_fit of 1.137 on average and is not NEWTONIAN IN THE SHELL in more
  than 1 of 16 (shows the rule can see the boost if the errors allow it; if the errors do not allow it, the twin fails
  and the decision word is replaced by **UNDECIDED (no power)**, printed beside the numbers).
- **G-pos (positive control)**: the shell's pairs removed by cut 11 (multiple-star tables) and the shell's top-RUWE
  third must read r_b above H0 by at least 2 sigma. If not, the clean cuts' meaning is in doubt: the word becomes
  **UNDECIDED (control failed)**.
- **G-veto twin**: a planted companion population on 10 % of a mock is cut by Q1-Q3 at the injection-predicted rate
  within 2 sigma.
- **G-hash**: pipeline, DP8 code, criteria, predictions and field tables carry the committed sha256 values.
- **G-count**: the clean fractions and the shell count lie within the ranges predicted at S3/S4 (a factor of 2 either
  way); outside, the run stops before unsealing and reports (a transport or selection fault, not a result).

### 4.5 Sealing

The builder writes the catalogue; a wrapper moves `v_perp_kms` into a sealed file (sha256 printed) before anyone opens
the CSV. Counts, cut flow, clean fractions, mocks (they need no velocity) and G-count run on the sealed catalogue.
Unsealing happens once, by the scoring script, which prints every word in one run. A second scoring run is allowed only
for a crash, and prints that it is the second.

---

## 5. Power (from the 250 pc sample by volume scaling; no pair beyond 250 pc counted)

Method (`cs1_power.py`): each of the 7,416 pairs is moved to every distance 25-700 pc; at each distance the registered
cuts that depend on distance are applied with the pipeline's DR4 error tables (G < 17 both, parallax S/N >= 40 both,
the proper-motion term of the vtilde-error cut with the pair's own vtilde); counts follow from 1/Vmax weights. Check:
99.4 % of pairs pass at their own distance. Counts are **upper bounds**: chance-alignment losses, extinction, crowding
and close-pair resolution at larger d are not modelled; assume 10-30 % fewer. sigma_fit scales with the number of
low-acceleration pairs (gN < 2.37 a0, DR4BT1's lowest third; 2,476 in the 250 pc sample, anchor 0.0475); the weighted r_b
error scales with N (anchor 0.0092). Clean fractions: C1 0.26 (DR4BT1's "strict" set, 1,926 / 7,416), C2 0.10
(C1 x 0.39 both-quiet x 0.94 VET1-type vetoes, independence assumed). The anchor scaling is somewhat pessimistic for
clean sets (the cleanest third measured sigma_fit 0.065 against 0.082 from scaling). Canonical footing; alt is similar.

| shell (pc) | set | N pairs | N low-acc | sigma_fit | sigma_tot (sys 0.020) | sigma_tot (sys 0.041) | z(1.10) gamma | z(1.137) gamma | sigma r_b | r_b 1.10 | r_b 1.137 | z(1.10) r_b | z(1.137) r_b |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250-350 | R | 6,476 | 1,831 | 0.055 | 0.059 | 0.069 | 1.7 | 2.3 | 0.0098 | +0.035 | +0.048 | 3.1 | 4.5 |
| 250-350 | C1 | 1,684 | 476 | 0.108 | 0.110 | 0.116 | 0.9 | 1.2 | 0.0193 | +0.035 | +0.048 | 1.6 | 2.3 |
| 250-350 | C2 | 648 | 183 | 0.175 | 0.176 | 0.179 | 0.6 | 0.8 | 0.0311 | +0.035 | +0.048 | 1.0 | 1.4 |
| 250-400 | R | 10,146 | 2,740 | 0.045 | 0.049 | 0.061 | 2.0 | 2.8 | 0.0079 | +0.034 | +0.047 | 3.8 | 5.4 |
| 250-400 | C1 | 2,638 | 712 | 0.089 | 0.091 | 0.098 | 1.1 | 1.5 | 0.0154 | +0.034 | +0.047 | 2.0 | 2.8 |
| 250-400 | C2 | 1,015 | 274 | 0.143 | 0.144 | 0.149 | 0.7 | 1.0 | 0.0249 | +0.034 | +0.047 | 1.2 | 1.7 |
| 250-500 | R | 18,202 | 4,544 | 0.035 | 0.040 | 0.054 | 2.5 | 3.4 | 0.0059 | +0.033 | +0.045 | 4.9 | 6.9 |
| 250-500 | C1 | 4,733 | 1,182 | 0.069 | 0.072 | 0.080 | 1.4 | 1.9 | 0.0115 | +0.033 | +0.045 | 2.5 | 3.5 |
| 250-500 | C2 | 1,820 | 454 | 0.111 | 0.113 | 0.118 | 0.9 | 1.2 | 0.0186 | +0.033 | +0.045 | 1.5 | 2.2 |
| 250-700 (info) | R | 35,857 | 8,002 | 0.026 | 0.033 | 0.049 | 3.0 | 4.1 | 0.0042 | +0.030 | +0.041 | 6.3 | 9.0 |
| 250-700 (info) | C1 | 9,323 | 2,081 | 0.052 | 0.056 | 0.066 | 1.8 | 2.5 | 0.0082 | +0.030 | +0.041 | 3.2 | 4.6 |

z = (hypothesis - Newton) / sigma, statistical plus the stated sys only; sigma_noise and sigma_comp (section 4.1) come
on top and are not yet known. For comparison the 250 pc sample by the same scaling: R z(1.10) gamma 1.9, r_b 3.9.

**Plain reading.**
- In a clean sample, **no outer limit up to 700 pc lets gamma-hat separate Newton from 1.10 at 3 total sigma**, nor
  from 1.137 (best: 2.5 sigma at 700 pc, C1).
- **r_b on C1** separates Newton from 1.137 at about 3.5 sigma (500 pc) and from 1.10 at about 2.5 sigma (500 pc) or
  3.2 sigma (700 pc, statistical only). sigma_noise and sigma_comp will lower these.
- r_b on the R sample separates easily, but tonight's lanes showed the R-sample r_b is shaped by disturbed pairs, so
  that power answers "is there an excess", not "is it gravity".
- The bare law's r_b (about +0.076 canonical in a 250-500 shell) is 6 sigma or more from Newton even in C1; the shell
  can test the bare law's level cleanly. It cannot decide a 10 % boost.
- **What would decide a 10 % boost:** (i) **DR4 epoch astrometry**: fit each star's epoch positions for acceleration /
  orbital terms and drop stars with a significant signal; this cleans pairs without throwing away two thirds of them,
  so the cleanliness cost falls toward the R-sample errors (z(1.10) r_b about 4.9 at 500 pc, gamma about 2.5). A
  separate pre-registration, with its own fetch (all_source_astrometry / epoch tables, large). (ii) **Radial velocities**
  of both components at 50-100 m/s precision for a few hundred low-acceleration pairs (ground spectroscopy; 3-D
  velocities and a direct companion screen). (iii) **Gaia DR5** (10.5-year baseline: proper-motion errors about a third
  of DR4's and companion detection far deeper). (iv) A small disjoint add-on inside 250 pc: the 10-15 deg latitude band
  (the W1 extract already reaches \|b\| > 10), about 11 % more pairs, offered as an owner option, not proposed.

---

## 6. Data request and the GO line

Sizes are scaled from tonight's measured runs (DR4BLK1 W1: full scan of 2,813 `gaia_source` files, 87.87 GB in 28.6 min
on 4 workers for parallax > 3.5 mas; W3 cones: modelled 32-38 GB for the 250 pc candidates; DR4SF1: 979 s on 4
processes for 13,131 needed pairs and 37.6 million chance pairs). For D_out = 500 pc the base extract needs parallax
> 1.75 mas (the same 14 % margin W1 used), about 8 times W1's rows (about 40 million).

| item | route | estimate |
|---|---|---|
| base extract, same 18 columns and WHERE as W1 with `parallax > 1.75` | ESA bulk `gaia_source` Parquet, W1 reader unchanged apart from the threshold (its B1-B6 checks and twins rerun) | 90-145 GB read (W1's worst case 143 GB), 0.5-1.5 h; 3-5 GB on disk |
| chance-alignment scores R for needed pairs only | DR4SF1 route (builder's own calls, partial stage F), chunked by sky region | chance pairs grow roughly 10-60 x; 2-8 h on 4 processes; memory to be checked by a DR3 pilot first |
| multiple-star tables (cut 11), source_id columns of all 19 DR4 tables | bulk Parquet | under 5 GB |
| neighbour cones for cut 12 | DR4BLK1 W3 route | 30-80 GB, 1-4 h |
| stage-G correlations (vtilde error) | as G8 | small |
| VET1 columns (`astro_scanangle_sig35`; `rv_nb_transits`, `rv_renormalised_gof`, `rv_chisq_pvalue`) for cut-6 survivors and the field-calibration sample | bulk (all_source_astrometry row-group reads by source_id) or archive id-list upload | under 10 GB |
| DR3 proper motions (Q3 detector) for shell candidates and a random field sample of about 2 million stars in the shell | archive id-list queries on `gaiadr3.gaia_source` (DR3 bulk files are compressed CSV, no column reads) | under 1 GB returned; queue-limited, hours |

Total: roughly 130-240 GB of reads, 5-15 hours of wall time across steps, under 20 GB on disk. Anonymous HTTPS only, at
most 8 connections, transfer cap 300 GB counted across sessions, stop and report at the cap.

**The exact line for the owner to approve (only after S1-S5):**

> GO DR4CS1 FETCH: base extract for 250 <= d < [D_out] pc (WHERE as W1 with parallax > [1000 / (1.143 D_out)] mas) from
> ESA's bulk files; chance-alignment scores by the DR4SF1 needed-pairs route; all 19 multiple-star tables; neighbour cones
> by the W3 route; VET1 columns and DR3 proper motions for the shell's candidate components and field-calibration stars;
> cap 300 GB; the catalogue's velocity column stays sealed until the S8 checks pass.

---

## 7. Not allowed after the data arrive, and what must be reported

**Not allowed:** changing any threshold or quantile level; changing a field cell definition; adding, removing or
reordering a cut; adding a split and reading it as a result; moving D_out or 250 pc; replacing a statistic or a
sigma recipe; re-running the scoring for a better seed; changing the companion template after S4; pooling footings;
pooling the shell with the 250 pc sample in any word.

**Must be reported, whatever the result:** both statistics on both footings for R, C1 and C2 (the primary flagged); every
sigma term; every distance to every hypothesis; every gate's outcome, failed or passed; the cut flow; the clean
fractions against their predictions; the near / far and mass-matched information rows; the contamination DD; the
leak-audit result; every departure, dated; the sealed file's hash and the time of unsealing.

---

## 8. Decisions only the owner can make (with recommendations)

| # | decision | options | recommendation and reason |
|---|---|---|---|
| O1 | outer limit D_out | 350 / 400 / 500 pc (700 as information) | **500 pc.** It nearly doubles the C1 pairs over 400 pc and brings clean r_b to about 3.5 sigma for 1.137; beyond 500 pc companion detection weakens further and extinction grows, for modest gain |
| O2 | primary clean set | C1 (RUWE + over-luminosity), C2 (+ PM change + VET1), R | **C1 primary, C2 a registered secondary, R always printed.** C2 halves the sample again for a cut (Q3) whose detector misses long-period companions (DR4PMA1's failed control) |
| O3 | may the 250 pc cleanest third be quoted beside the result? | no / yes, labelled post hoc, never pooled | **Yes, labelled post hoc and never in a word.** Hiding it would hide why the shell was built |
| O4 | sigma_sys recipe | registered (b) only / (b) and (b') with UNDECIDED if they differ | **Both, UNDECIDED if they differ.** (b) is mostly realisation noise (DR4BT1 B6), but replacing it alone would be a change after tonight |
| O5 | H3 (sharp kernel) | include only if a kernel file is committed before S1 / omit | **Include only if committed before S1** |
| O6 | the 10-15 deg latitude add-on inside 250 pc | no / as a separate registered row | **No for now**; small, and its stars sit nearer the plane |
| O7 | whether to pursue DR4 epoch astrometry as the next registration instead of, or beside, this one | | **Beside it.** This draft is cheap and decides the bare law's level; epoch astrometry is what could decide a 10 % boost |

---

Files in this folder: `PREREGISTRATION_DRAFT.md` (this), `cs1_power.py`, `cs1_power.out`, `cs1_power.json`.
