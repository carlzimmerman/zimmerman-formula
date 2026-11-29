# RGK1 FROZEN CRITERIA: the two KiDS stack rows (12 and 13) re-graded with the adopted rule 6

Committed alone, 2026-11-29, before any script or number of this lane exists. Never edited; any change is a new dated
amendment file. TEST lane, not blind (section 8 says what I had seen). Adopts nothing, relabels nothing, changes no
scorecard word. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10), reported side by side, never pooled.
Kappa = 1/2 and the share 5.41 are FITTED. Cold dark energy is a gravitating field component, never a particle. Nothing
here says the data favour the framework or the standard model.

## 1. The question

Scorecard row 12 (KiDS lenses by type, neighbours modelled; lane KO2) and row 13 (KiDS host-free lenses; lane ONE1) hold
NOT GRADED FOR THIS FORM, and RSC1 classed both N: no lane ran the third-caustic layout through KO2's or ONE1's stack with
the neighbours carrying it. For each row and footing: what does the lane's own statistic, gate and word rule read when every
galaxy that the lane gives a cold halo gets the adopted layout, and does the reading change?

## 2. The adopted layout (layout A)

- For a galaxy of baryonic mass M and redshift z, on footing ft: XJ1's `profile_E(ft, log M, z, "k3")`, the prefix of
  `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lens3.py` (AMENDMENT A5 form, the form RSC1 used; A7's
  leftover term is not included, as in XJ1's graded G4). Inside R_3 the law's halo min(M_ph, X) unscaled; outside,
  C_in + t [C_R(r) - C_R(R_3)] with t = (X - C_in) / (X - C_R(R_3)), C_R FRZ1's galaxy-regime NFW reference with
  M_ta = X M / (1 - f_b); total cold mass X M by r_ta; X = PD1's share as stored in ONE1's `one1.json` (59.486 / 59.503).
- **Faster than v*(z):** JNT2's boundary as XJ1 used it, v_L(M, z) (`jnt2_common.vL_kms`) against
  `jnt2_common.vstar_kms(ft, z, "main")`; above it the reference layout (profile_E with f = 0) at every radius.
- **Tabulation.** The layout's parameters are computed exactly at the nodes of XJ1's own lens grid (log M 7.0 to 13.0 by
  0.05; z 0 to 0.85 by 0.05) by one builder (`rgk1_layout.py`), saved to a small file, and used by both chains. A galaxy's
  layout quantity (enclosed mass, DeltaSigma, kernel) is interpolated across nodes at fixed r / r_M, as XJ1 interpolates its
  lens table. Neighbour kernels use a coarser node grid in (log M, z), linear in both; its spacing is set by known answer KA-N
  below and may be refined, before any graded number exists, until KA-N passes (each refinement logged in RESULT.md).
- **Who gets it.** Every lens, and every neighbour wherever the lane's neighbour treatment places a halo layout. Both
  lanes do (ONE1: every catalogued neighbour carries its counted-once halo; KO2 A3: every pool neighbour carries form B's
  halo), so **neighbours get layout A in both chains**, at their own mass and their own (photometric) redshift. Everything
  else about neighbours and hosts stays as the lane had it: pool, reach, window, shuffles, host-free vetoes, placement at
  the lens's distance, k (ONE1: one fitted factor for lens and neighbours alike; KO2 A3: catalogued masses).
- **Counted and stated:** how many lenses (and pool objects) are faster than v*(z) and keep the reference.

## 3. Row 13: ONE1's chain

- **Chain.** A copy of XJ1's `xj1_lens3.py` pattern: SRH1's `srh1_lens.py` executed read-only to its "runs, checkpointed"
  marker (which executes ONE1's `one1_kids.py` to its "primary" marker: data side, estimator, fit, jackknife, masks, ONE1's
  own known answers KA2, KA3, KA4, KA6, KA7). Own-lens table from layout A on XJ1's grid, entered through SRH1's `cells_S`.
  Neighbours: ONE1's tiered pair scan and annulus kernel H(rho, delta), copied, with the unit-mass halo of each neighbour
  taken from layout A (baryon point f_b = 1 / (1 + X), cold part X on the layout's projected profile, edge at r_ta), on
  ONE1's 9-node lambda grid (XJ1's `lams9`), the neighbour's mass k M_b,j as in ONE1, five shuffles subtracted.
- **Gate and label: ONE1's, unchanged** (FROZEN_CRITERIA section 3 and AMENDMENT A2), at 1.6 R_h: G-K1 |R_s,data -
  R_s,model| <= 2 sigma for all, late and early; G-K2 profile chi^2 <= 9.49; G-K3 type difference <= 2 sigma. Label per
  footing: **KiDS host-free: PASSES** if all hold; **FAILS**, naming the lines, otherwise; **NO VERDICT** if a known answer
  feeding the row fails (ONE1's KA2 to KA7 as recomputed by the prefix, or this lane's KA-O1, KA-O2, KA-N, KA-L1, KA-L2).
- **Committed reading:** PASSES / PASSES. Word: **READING UNCHANGED** if the label equals it, **READING CHANGED** otherwise.
- **Brackets (each re-graded with the full gate; FRAGILE if any flips the status):** R_3 taken at M_b lower and higher by
  0.2 dex (section 5); ONE1's KO1R tie rule (the masks ONE1 built); k = 1 (ONE1's bracket: catalogued masses, neighbours at
  k = 1, the three G-K1 lines with the data-only sigma, as ONE1 reported it). Not run, because each needs new tables and
  full neighbour scans: ONE1's share brackets (X = 53.64, 80, 10.82, 5.41). Also reported: the own-lens-only reading
  (layout A for the lens, ONE1's neighbours: XJ1's Ec3), to separate what the neighbours change.

## 4. Row 12: KO2's chain

- **What KO2's label is.** KO2's frozen label (NO VERDICT / NO VERDICT for both types, KA-3b failed) is a label of the
  data's own outer field and has no layout in it. It is reproduced (KA-K0) and stays as it is. Form B enters KO2 only through
  AMENDMENT A3's reported comparison, which is the reading row 12 carries. That comparison is re-run with layout A.
- **Chain.** (i) A copy of `ko2.py` with only its output file names changed, run to rebuild the caches (main kernel tables,
  per-lens neighbour columns X230) outside the repo. (ii) A copy of `ko2_formB.py` with one switch, the layout:
  PD1 (as A3 ran it) or A. Under A: each lens's own cells are the cell averages of G M_A(<R) / R^2 (PD1's lensing convention,
  which A3 used and which KO2 writes the law in), M_A = M_b (1 + M3_A(r)), at the lens's catalogued Mgal and its z; each pool
  neighbour's kernels come from J tables of layout A's projected profile in the same convention, by A3's off-centre
  definition, node-interpolated in (log M, z), with A3's centre point (all projected mass inside x_13). Planted sums fitted
  with KO2's main normal matrix and jackknife; primary, secondary and untied (B3) designs; noiseless and with WX noise.
- **Statistic and reading rule** (A3's comparison made into a word; applied identically to PD1 and to A), per type and
  footing, primary design: R_A the noiseless recovered R_ext, R_data and s_tot = sqrt(s_jk^2 + 0.05^2) from KO2's data fit,
  d = (R_data - R_A) / s_tot:
  - **LAYOUT CONSISTENT** if |d| <= 2; **LAYOUT MISSES (data above)** if d > 2; **LAYOUT MISSES (data below)** if d < -2;
  - plus the flag **NOT SEPARATED FROM THE LAW** if |R_A - floor| < 2 s_tot (A3's "the data cannot tell them apart"), floor
    KO2's law floor for that design.
- **Committed reading:** the same rule on A3's PD1 prediction, as reproduced by KA-K1. Word: **READING UNCHANGED** if the
  word and the flag both equal the committed ones, **READING CHANGED** otherwise.
- **Brackets (FRAGILE if any flips the word):** R_3 at M_b -0.2 / +0.2 dex (section 5); the untied design B3 (KO2's own
  bracket, with its own R_data and s_tot). Reported, not bracketing: the secondary design R_own and the plants with WX
  noise. Not run: KO2's B1 (115 Mpc window, needs its own neighbour columns) and B2 (a data-side closure of the law's far
  band).

## 5. The M_b bracket

Lower and higher by 0.2 dex in the radius of the third caustic only: R_3 is read from the shell runs at M_b x 10^(-0.2) and
x 10^(+0.2), while the law's halo, the share, the reference layout, r_ta and the v* class stay at the galaxy's own mass. A
full shift of M_b would be absorbed by ONE1's fitted k and is A3's catalogue-mass convention in KO2; the caustic radius is
the one quantity of the adopted rule that is a lane's construction (FLD1's shells). R_3 is capped at r_ta as in profile_E.

## 6. Known answers (all must pass; else that row's label is NO VERDICT and no word is printed)

- **KA-L1** (layout; RSC1's KA1): Milky Way, log M_b 10.825, z = 0: R_3 = 99 +- 1 kpc and R_fold = 186 +- 1 kpc, both footings.
- **KA-L2** (layout): at every grid node the evaluator's M3 equals XJ1's `profile_E` M3 at 50 radii to 1e-9 relative, and the
  cold mass at r_ta equals X to 1e-9 (both kinds, both footings).
- **KA-O1 (ONE1, the layout set back):** the chain run with ONE1's counted-once halo for the lens and, through this lane's
  generalised neighbour kernel, for the neighbours reproduces ONE1's stored primary at 1.6 R_h (`one1_kids.json`):
  model R_s all / late / early within 0.005 and z within 0.05 (SRH1's KA-G4c tolerances), and the same gate status.
- **KA-O2 (ONE1, own lens only):** layout A for the lens with ONE1's own neighbour function reproduces XJ1's stored Ec3 row
  (`xj1_lens3.json`: z all / late / early, type difference, chi^2) to 1e-6.
- **KA-N (neighbour kernels, both chains):** the node-interpolated layout-A kernel against a direct evaluation with the exact
  layout at the neighbour's own (M, z), at 300 random configurations per footing (masses 10^8 to 10^12.3, z 0.02 to 0.8):
  ONE1 chain, |table - direct| <= 1e-3 |direct| + 1e-4 max|direct| (KA7's scale); KO2 chain, KO2's KA-2b tolerance
  0.01 |direct| + 0.003 max|direct|.
- **KA-K0 (KO2, rerun):** the rerun's `R` and `s` values for every design and type equal `ko2.json`'s to 1e-9, and its check
  list equals the committed one (KA-3b failing as committed, the rest passing).
- **KA-K1 (KO2, the layout set back):** the form-B copy in PD1 mode reproduces every `R` and `s` of `ko2_formB.json` (every
  design, tag and type, both footings) to 1e-6 and passes its own checks KA-B1, KA-B1b, KA-B2a, KA-B2b, KA-B3, KA-B4, KA-B5.
- **KA-K2 (KO2, layout A):** KA-B4 (the law planted everywhere returns R = 1) and KA-B5 (the rebuilt normal matrix returns
  ko2.json's data readings) on the layout-A run.

## 7. Wrong twin

`--mutate` builds the layout with R_fold (the first caustic) in place of R_3 and writes every output with the suffix
`_MUTATE`. KA-L1 must fail on it; the chains, run on the twin's layout file, must stop at KA-L1 and print no label or word.
If the twin passes KA-L1, the lane prints no label.

## 8. What I had seen before writing this (disclosure)

Everything in INVENTORY.md, including ONE1's committed gate numbers, XJ1's Ec3 G4 numbers (layout A for the lens only,
ONE1's neighbours: PASS / PASS, z all / late / early +0.108 / -1.135 / +0.567 canonical and +0.624 / -1.027 / +1.041 alt),
KO2's data readings and A3's form-B predictions and distances (late consistent with PD1's form B at 1.3 / 1.5 s_tot, early
6.4 / 6.9 s_tot above it). No number of layout A in KO2's stack, and no number of layout A on ONE1's neighbours, exists or
has been seen.

## 9. Priors (mine, before any run)

- **Row 13:** KiDS host-free PASSES / PASSES, 80 % / 85 %; so READING UNCHANGED at about 80 %. The neighbours' term moves
  R_s by about 0.1 in ONE1; layout A moves neighbour mass inward from about 60 r_M to R_3 and r_ta, so I expect the model
  R_s to move by under 0.05 and every z by under 0.5. FRAGILE in at least one bracket: 35 % (the k = 1 early line on alt sat
  at +1.96 in ONE1).
- **Row 12:** layout A's primary R_ext between PD1's form B and the law, 0.2 to 0.6 for both types. Late: LAYOUT CONSISTENT
  75 %. Early: LAYOUT CONSISTENT 45 %, LAYOUT MISSES (data above) 40 %, MISSES (data below) 15 %; so READING CHANGED for early
  types about 50 %, for late types about 25 %. NOT SEPARATED FROM THE LAW: late 30 %, early 5 %. FRAGILE (B3 or R_3
  bracket): late 70 % (B3 put PD1's form B 4.5 s_tot from late data), early 40 %.

## 10. Compute and outputs

`nice -n 19 python3 -I -B`, one heavy process at a time, peak under 2.5 GB, no downloads. Caches outside the repo.
Checkpoints per configuration. Outputs `rgk1_*.json` / `.out` (twin: `_MUTATE`). RESULT.md: the words first, then numbers
per footing, checks, limits, compute; anything decided after seeing a number is marked POST HOC and kept apart.

Kappa = 1/2 and 5.41 FITTED. Rule 6 is a rule, not a solution of the action. Adopts nothing, relabels nothing.
