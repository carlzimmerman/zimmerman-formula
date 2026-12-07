# KO3 FROZEN CRITERIA: repair KO2's instrument and give row 12 (KiDS by type) a word under form B

Lane KO3, opened 2026-12-07 as N3 of CLX1's closure plan (`closure_2026_12_07/CLX1_closure_ledger/README.md`, section
"N3, KO3"; STEP_MAP step 27). Committed alone, before any script of this lane exists and before any number of this lane
is computed. The id KO3 is free: `fable52_push/KO3F_spec_veto_power_forecast` is a different id (an ungraded forecast).
TEST lane. Adopts nothing, relabels nothing, changes no scorecard word: a word for row 12 is placed only by the owner's
dated decision. Footings canonical (a0 9.3603e-11) and alt (a0 1.1312e-10), never pooled. Kappa = 1/2 and 5.41 FITTED.
Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

## 1. The question

Row 12 (SWA1, `closure_2026_11_29/SWA1_scorecard_words_adopted_form/DRAFT_WORDS.md`) is NO POWER for form B only because
KO2's instrument (`closure_2026_11_09/KO2_kids_own_field_by_type/ko2.py`) has never passed its own known answers: KO2's
KA-3b failed, and K3B1 (`closure_2026_11_30/K3B1_ko2_instrument_known_answer/`) read NO VERDICT through its KA-K5a.
SWA1 section 7: "If rule 5 is dropped for this row, FAILS is the word." KO3 repairs the instrument, requires it to pass
re-specified known answers before the graded lensing sums (WG) are fitted, and grades row 12 by type and footing against
form B's adopted layout (rule 6, layout A of RGK1 / RKB1) and, like for like, against LCDM's predicted halo.

## 2. What has been seen before freezing (disclosure)

- In full as text: KO2 FROZEN_CRITERIA (sections read), AMENDMENT_A1-A4 (titles), RESULT.md; RGK1 RESULT.md; RKB1
  RESULT.md (head); K3B1 CRITERIA.md, AMENDMENTS.md, RESULT.md, the tail of `k3b1_columns.out` and `k3b1_posthoc_p3.out`;
  SWA1 DRAFT_WORDS rows 12-13 and section 7; CLX1 README section N3; KRR1 FROZEN_CRITERIA section 2 and `krr1.py`'s LCDM
  functions (lines 123-142).
- Every number in those files, in particular:
  - Data readings (KO2, unrepaired columns): R_ext primary late 0.2769 +- 0.183 (s_tot), early 0.4867 +- 0.071; B1 late
    0.5711, early 0.5653 (s_jk 0.0574). Untied B3 late 1.071, early 0.739.
  - Layout A's predicted R (RKB1 / K3B1, unrepaired columns): primary 0.1388 / 0.1387, B1 0.2810 / 0.2820 (early,
    canonical / alt); late primary 0.140, B1 about 0.27-0.28.
  - d = (R_data - R_A) / s_tot: early +4.92 primary, +3.73 / +3.72 B1; late +0.75 primary, +1.66 B1 (RGK1 / RKB1). K3B1's
    d_cal early +4.81 / +3.56; late +0.75 / +1.66.
  - KO2's KA-3b: max pull 3.1067 (giant ext) among 15 cross-shear amplitudes; K3B1 C4: 4.6 % of sign-flip realisations
    reach it; 99th percentile 3.506.
  - K3B1 (ii-b): 155 of 13,000 entries (230 Mpc) and 173 (115 Mpc) outside KO2's kernel line on 40 lenses (rng 7301);
    the cause is KO2's bilinear interpolation of J(r, delta) when the neighbour sits near a band edge (delta 0.97-1.07 l)
    and the lens cell radius is small (up to 5.7e-2 of a pair's band maximum). P3: the exact kernel moves R_ext(early) by
    +0.0001 +- 0.0002 (primary) and -0.0001 +- 0.0002 (B1); R_ext(late) by -0.0009 +- 0.0006 and -0.0010 +- 0.0005.
  - K3B1 KA-K5a: the independent (reference) kernel at delta = 1e-4 deviates from the concentric form by 1.1e-4; the
    deviation scales exactly with delta (1.1e-5, 1.1e-6 at delta 1e-5, 1e-6; a scratch scan, stated in its RESULT).
- **No LCDM prediction exists in KO2's chain**; none has been computed. No number of this lane has been computed. KO2's
  and RKB1's caches (outside the repo) no longer exist; every column is rebuilt here.

**Consequence.** The data side of every reading is known to about 1e-3 before this lane, and so is layout A's prediction.
The word for form B is therefore expected (section 9), not discovered; what this lane adds is a passing, checked
instrument, the B1 fragility under that instrument, and the LCDM rival in the same chain.

## 3. The faults and the one repair

| | fault | type | repair here |
|---|---|---|---|
| F1 | KO2's neighbour kernel J_B(r, delta) is tabulated on a uniform ln-delta grid (1,681 nodes, step 0.0066) and interpolated bilinearly; near a band edge x_e the kink radius \|x_e - delta\| moves by a large fraction between delta nodes, so the lens's inner cells are wrong (K3B1 ii-b) | **instrument** | **the one change (section 4)** |
| F2 | KO2's KA-3b put 15 null amplitudes (the fit of the cross-shear WX) at 3 sigma each: a multiple-comparison test, and it cannot test the columns (the fit is linear) | known answer mis-specified | KA-R3 (section 5) |
| F3 | K3B1's KA-K5a set a 1e-4 line at delta = 1e-4 for the reference kernel's off-centre offset, which is O(delta) physically | known answer mis-specified (tests the reference kernel, not KO2's instrument) | KA-R5 (section 5) |

F2 and F3 are specification faults of known answers, not of the instrument. Re-specifying them after they failed is
post hoc with respect to KO2 and K3B1, and is declared here as such. CLX1 asked for a wrong twin "with the unrepaired
instrument, which must fail KA-K5a"; KA-K5a does not involve KO2's instrument, so no twin of it can fail it. The
unrepaired-instrument twin is graded on KA-R2 (the column test it is known to fail) instead (section 7, TW1).

## 4. The repaired instrument (rung 1)

- KO2's `ko2.py`, copied (not imported), with exactly one change: the delta nodes of the J tables are KO2's 1,681 uniform
  ln-delta nodes on [1e-3, 60] **merged with graded nodes about each finite band edge** x_e in {XE[13], XE[7], XE[4],
  XE[0]} (units l = sqrt(G M / e0)): delta = x_e (1 - eps_k) and x_e (1 + eps_k), eps_k = 0.2 x 1.02^-k, k = 0, 1, ...
  while eps_k >= 1e-4 (384 per side per edge). The merged node set is sorted and de-duplicated (nodes closer than 1e-12
  in ln delta are merged). Lookup: bilinear in (ln r, ln delta) on the merged grid (searchsorted on delta), r grid as KO2
  (2,401 uniform ln-r nodes). Table construction per delta node as KO2's `build_tables` (unchanged m_band, cumulative
  trapezoid).
- Everything else unchanged: pool, cuts, tie rule and classes, pair search (230 Mpc window, 115 Mpc bracket B1, reach
  R_h + 2 Mpc, 5 kpc guard, self exclusion), five shuffles default_rng(52 + s), own columns, centre point, designs
  (primary, B1, untied B3 reported), normal matrix, 50-patch jackknife, ratio statistic R_ext = weighted a[ext] /
  a[inner], s_tot = sqrt(s_jk^2 + 0.05^2), and the class weights.
- **Ladder (model-only, decided before WG is fitted with any repaired column).** If KA-R2 fails on rung 1: rung 2 =
  ratio 1.01, eps from 0.3 down to 1e-5. No further rung. If rung 2 fails: the instrument label is **NOT REPAIRED** and
  row 12 keeps NO POWER (nothing is graded).

## 5. Known answers (all must pass before the repaired columns meet WG; any failure: label NO VERDICT, no word)

- **KA-R0 (copy).** The copied build with KO2's own table (unrepaired) reproduces `ko2.json`'s data readings: primary
  and "B1 window 115", R and s_jk of both types, both footings, to 1e-6 absolute; the 230 Mpc pair counts equal
  12,818,695 real and 13,123,491.0 per shuffle; the 115 Mpc real count 6,405,419. (This reads WG only on the unrepaired,
  already published build.)
- **KA-R1 (tables).** On the repaired grid, the table values at KO2's uniform nodes equal KO2's own table to 1e-12
  relative of the column maximum (the graded nodes add points, they do not move KO2's).
- **KA-R2 (columns, the repair's test).** K3B1's route (ii-b) independent build (`k3b1_columns.py`'s pair search and
  kernel, copied, unchanged) compared with the repaired columns of the same 40 lenses (default_rng(7301)), every (bin,
  class, band) entry, both windows, both footings: **zero entries outside |X_indep - X_rep| <= 0.01 S + 0.003 max_b S**
  (K3B1's line, KO2's KA-2b carried to sums). The same on 40 fresh lenses, default_rng(7303), drawn as K3B1 drew them
  (20 late, 20 early, none of the first 40).
- **KA-R3 (KA-3b re-specified).** Plants through the repaired primary design, each with the measured cross-shear sums WX
  added as noise: P+ the law everywhere (every base column at amplitude 1); P- centre and inner at 1, ext at -0.5 for
  every class (own and neighbour), so planted R_ext = -0.5; PA layout A's plant (section 6). Gates for each plant and
  footing: (a) **max over the 15 amplitudes of |a_rec - a_pl| / s_k <= 3.745** (Sidak line for 15 tests at familywise
  0.0027, two-sided); (b) |R_rec - R_pl| <= 2 s_jk(R_rec) for both types; (c) the sign of R_rec equals the sign planted
  (P+ positive, P- negative) for both types. Known in advance: the fit is linear, so the pulls equal the WX fit's pulls
  (3.11 on the unrepaired columns).
- **KA-R4.** The law planted everywhere, noiseless, returns R = 1 to 1e-6 for both types, primary and B1, both footings.
- **KA-R5 (KA-K5a re-specified).** K3B1's reference kernel (copied) at delta = 1e-4, 1e-5, 1e-6, each finite band's
  cells against the concentric closed form (as KA-K5a): dev(1e-4) / dev(1e-5) and dev(1e-5) / dev(1e-6) each in [7, 13]
  (the offset is O(delta)), and dev(1e-6) <= 1e-4 of the band's largest cell.
- **KA-R6 (plant copy).** Layout A's plant through the **unrepaired** columns reproduces RKB1's noiseless R_A: early and
  late, primary and B1, both footings, to 1e-4 (RKB1's `rkb1_ko2B_A_c.json`), and RKB1's KA-N for layout A passes (0 of
  300 outside KO2's line).
- **KA-R7 (LCDM layout).** (a) The copied Moster 2013 inversion round-trips M* to 1e-6 dex on 50 masses at z 0.1-0.6;
  (b) at log M* 10.5, z 0.2 the halo mass, c and R200 equal `krr1.py`'s functions (copied) to 1e-9 relative; (c) the
  layout evaluator's cold mass in mode 0 with the LCDM parameters equals M200 m_nfw(min(r, R200) / r_s) / m_nfw(c) to
  1e-10 relative at 200 radii; (d) KA-N for the LCDM neighbour kernels (node-interpolated in log M and z against direct
  quadrature with the exact layout at the neighbour's own (M, z), RKB1's KA-N procedure and seeds): 0 of 300 outside
  KO2's line, both footings.

## 6. The predictions (each zero parameters fitted to KiDS)

- **Form B (graded):** layout A_c, the adopted rule 6, exactly as RGK1 / RKB1 built it (`rgk1_layout.npz`, variant c),
  on every lens and pool neighbour (own cells by quadrature, neighbour kernels node-interpolated, five shuffles), planted
  sums fitted through the **repaired** columns. Convention as A3: 4 G DeltaSigma = G M(<R) / R^2.
- **LCDM (like-for-like rival, graded with the same rule, reported word):** KRR1's comparator, copied: M200c from Moster
  2013 (inverted at the galaxy's z), c from Duffy 2008 (200c, full sample), NFW truncated at R200c, H0 70, Om 0.315.
  Written into the same layout interface (mode 0: X = M200 / M_gal, x_s = r_s / r_M, x_ta = R200 / r_M, m_t = m_nfw(c),
  per footing because r_M is) at every node of XJ1's grid (log M_gal 7-13 by 0.05, z 0-0.85 by 0.05); M* from M_gal by
  inverting the record's gas formula (`krr1.py`'s mstar_of_mgal, floor log M* 7). The baryon point is M_gal, as for
  every other model in this chain (KRR1 used M*; the difference is the gas, about 1 % of M200, declared). Fitted to the
  same data: nothing. Calibrated elsewhere: the SHMR (abundance matching) and c(M) (N-body).

## 7. Words (per footing; KO2's and RGK1's thresholds unchanged)

d_X,D = (R_data,D - R_X,D) / s_tot,D, with s_tot,D = sqrt(s_jk,D^2 + 0.05^2) of the data, X in {B (form B), L (LCDM)},
D in {primary, B1}; all R through the repaired instrument.

- **Row 12 word for form B, per type:** from the primary design: |d_B| <= 2 **PASSES**; d_B > 2 **FAILS (data above)**;
  d_B < -2 **FAILS (data below)**. Suffix **FRAGILE (B1)** if B1's word differs. Against the record (SWA1 NO POWER;
  RGK1 reading early MISSES (data above), late CONSISTENT): WORD AS EXPECTED or WORD CHANGED.
- **Rival word, per type:** the same rule on d_L.
- **Like for like, per type (primary):** Delta = d_B^2 - d_L^2: Delta <= -4 **FORM B CLOSER**; Delta >= +4 **LCDM
  CLOSER**; else **LEVEL**. Flag **NOT SEPARATED** if |R_A - R_L| < 2 s_tot (the test cannot tell the two predictions
  apart); B1's comparison printed beside it.
- **Instrument label:** NOT REPAIRED (section 4) > NO VERDICT (a known answer fails) > REPAIRED (all pass). Only under
  REPAIRED is a word printed.
- Reported, not graded: the untied design B3; d with K3B1's calibration factors (kappa_D, b_D as K3B1 computed them);
  the shift of R_data and R_A from unrepaired to repaired columns.

## 8. Controls and wrong twins (each must behave as stated; separate `_MUTATE` outputs; a twin that does not bite: exit 1)

- **TW1 (unrepaired instrument):** KA-R2 run on KO2's own table columns must FAIL (more than 0 entries outside).
- **MUTATE M1 (word flip):** the data WG replaced by layout A's plant + the WX noise: form B's primary word must read
  PASSES for both types on both footings.
- **MUTATE M2 (word flip):** WG replaced by the law-everywhere plant + WX: form B's word must read FAILS (data above)
  for both types on both footings. Whatever the true word, one of M1 / M2 flips it.
- **TW3 (rival):** the LCDM layout with c x 0.5 and M200 x 0.3 must move R_L by more than 1 s_tot for early types (the
  rival's prediction responds to its parameters), canonical.

## 9. By-hand expectations (before any number)

- The repair moves R_data by at most 0.002 and R_A by at most 0.002 (K3B1 P3). Early types: d_B about +4.8 primary,
  +3.6 B1, both footings: **FAILS (data above), not fragile** (90 %). Late types: d_B about +0.7 primary, +1.6 B1:
  **PASSES** (80 %), FRAGILE (B1) 15 %.
- LCDM: the NFW ends at R200 (about 0.2-0.45 Mpc for these lenses) while layout A's cold mass spreads to r_ta (about
  1.3 Mpc), so the halo is more point-like across bins 0-6: R_L about 0.10 (0.03-0.25). Early: rival FAILS (data above)
  (85 %); like for like LEVEL (55 %), FORM B CLOSER (35 %), LCDM CLOSER (10 %). Late: rival PASSES (70 %); LEVEL (80 %).
  NOT SEPARATED for late types (60 %), for early types (40 %).
- Known answers: KA-R2 passes on rung 1 (65 %), on rung 2 (20 % more); KA-R3 passes (90 %; the pulls are the WX fit's,
  3.11 < 3.745).

## 10. Lean

`KO3.lean`: the word rule and the like-for-like rule as decidable functions; every printed d as a conservatively
rounded rational, with `decide` on the lines (+-2, +-4 on Delta); the Sidak line 3.745 against the largest printed pull;
the KA counts (0 outside). `KO3_MUTATE.lean` states the wrong words and must fail to compile (exit 1).

## 11. Inputs, compute, rules

- Staged, git-ignored public inputs as KO2 (`real_research/data/lensing_rar/`: `lr_lenses.npz`, `cfg110_perlens.npz`,
  `cfg116_perlens.npz`, `cfg96_stack.npz`, the KiDS DR4 bright sample and its LePhare file). Layout A from RGK1's
  `rgk1_layout.npz`. No download.
- Caches (tables and columns, about 3 GB) in the session scratchpad, outside the repo; not committed. One heavy process at
  a time, nice 15, macOS malloc settings as KO2. Free disk checked before each build.
- Outputs in this folder: scripts, `.json` / `.out`, `_MUTATE` twins, `RESULT.md`, Lean files and compile logs. Any change
  after this file is committed goes into `AMENDMENTS.md`, dated, saying what had been seen.

Kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
