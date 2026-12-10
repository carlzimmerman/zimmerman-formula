# VG13 frozen criteria: verify the claimed G13a flip (the at_bins floor and the (e2) pass)

2026-12-10. Carl's decision (2026-12-10): check DeepSeek's work for clues and keep going. **Committed alone, before
any VG13 script, run or number.** Information only: adopts nothing, changes no gate word. kappa = 1/2 and 5.41
FITTED. Footings (canonical a0 9.3603e-11 <-> h 0.672, alt a0 1.1312e-10 <-> h 0.686) never pooled. Cold dark energy
is a gravitating field component. No network. Peak RSS under 4 GB; one thread.

## 0. The claim under test (read, not adopted)

`deepseek_push/LANDING_2026_12_10.md` section 1 and `deepseek_push/AGENTS_2026_12_10/G13A_CONV/` claim:
1. The record's `at_bins` (F1 `f1_cluster_cores.py` line 145, `exp(interp(log RC, log RF, log(max(ds, 1e-30))))`)
   floors negative DeltaSigma samples; this is a 2.4 % artifact of the outer response.
2. With signed DeltaSigma and JLS1's (e2) at shape key T (x1, x2, xc) = (0.1, 0.3, 1.0) and A = 0.390 canonical /
   0.350 alt, G-OUT-M3 reads Z_out +1.81 / +1.80 (exact shell) or +1.98 / +1.95 (signed full machinery): PASSES.
3. Feasibility A_max 0.524 / 0.515 after continuing the stored S1 profile past its cut with an r^-2 tail.
4. LANDING calls this an adoption and a card of 11/4/2.

Read before freezing (record only): JLS1 `FROZEN_CRITERIA.md` section (e2) and `jls1_grade.out`; ZN4
`zn4_results.json` cells; F1 kernels (`project`, `offset`, `dsig_from_sig`, `at_bins`); X2 kernels (`project_floor`,
`offset_floor`, `gas`); GTL1 `LEDGER.md` rows G13/G13a; ZN1 `zn1_grade.py` `cells`/`line` (15-key rule). DeepSeek
files read for the claim only: G13A_CONV `FROZEN_CRITERIA.md`, `RESULT.md`, `DEPARTURES.md`, `g13aconv.py`,
`g13aconv_feas.py`; G11R2 `FROZEN_CRITERIA.md` section 2; MULTICOMB `REPORT.md` section 4.2.

Facts already seen in reading (they are not results of this lane; they shape the checks):
- F1. A = 0.390 / 0.350 is MULTICOMB's |Z| = 2 crossing on the record (floored) route; the shape (0.1, 0.3, 1.0) was
  picked from MULTICOMB's 5-shape key-T list as the one that closes. Its xc / x2 = 3.33 is **not** on JLS1's frozen
  key-T grid (xc / x2 in {1.5, 2, 3}).
- F2. JLS1's frozen cluster feasibility is "S1's cold density (5.41 x baryons) plus the mean cold density": the
  stored S1 profile. G13A_CONV re-froze the feasibility with an r^-2 continuation after G11R2 had seen the stored
  reading (0.052) make A infeasible.
- F3. S1 (`baryons_lane(i, hk, 3.0)`) is cut at r = 3 Mpc (the code compares `RG` in Mpc with `rcut = 3.0`), with an
  r^-3 slope beyond 2.2 R500. The record's uncut profile (`baryons_record`, which defines M_b and r_ta) has the GC2
  outer slope 2.777 beyond R500.
- F4. ZN4's class line counts 15 keys; at +0.005 gas three fail: G-OUT-M3 (+4.41 / +4.07), G-OUT-Mall
  (+3.36 / +3.64), G-MID-T3 (+2.17 / +2.54). The record's G13a word is carried on G-OUT-M3 (GTL1).
- F5. JLS1's side rule: G10a is NOT GRADED for an (e2) key-T shape whose lobe x1 r_ta(M_b = 1e8 Msun) is inside
  100 kpc.

## 1. Own code (independence)

`vg13.py` written in this folder. It re-uses only record data files (X2 `x2_replay_percluster.npz`, X7
`x7_measure_percluster.npz`, ZN4 `zn4_results.json`, the LFX1 r_ta cache read by the record harness) and record
grader definitions (F1 and X2 kernel text, executed read-only: distances, grids, `project`, `project_floor`,
`offset_floor`, `dsig_from_sig`, `at_bins`, `gas`/`gas_shape` recipe). It re-implements, in its own code, the S1
baseline, r_ta / M_b, the (e2) shells, the band statistic and Z. It does **not** import any `deepseek_push` module.
DeepSeek's scripts are run only as the K1 control (their committed outputs read, or re-run in a scratch copy).

Projection routes for the (e2) unit response U = DeltaSigma[lobe] - DeltaSigma[deficit] at the eight band radii:
- **R-floor**: the record kernels with `at_bins` as committed (the floor).
- **R-signed**: the record kernels with `at_bins` replaced by signed linear interpolation in log R.
- **R-own-mis** (**deciding**): my own projection. Sigma of each uniform shell analytic; miscentering by my own
  azimuthal average of Sigma about each cluster's offset d (Gauss-Legendre in phi, 256 nodes), on my own radial
  grid (4000 log nodes 1e-4 to 40 Mpc); DeltaSigma = 2/R^2 int_0^R Sigma R' dR' - Sigma, signed, evaluated directly at
  RC (no interpolation). This is the like-for-like route: the base S1 response o0 in the record carries the same
  miscentering, so numerator and denominator are treated alike.
- **R-own-exact**: the analytic shell DeltaSigma at RC with no miscentering (G13A_CONV's "definition" route).
  **Information only**: it compares an un-miscentered numerator with a miscentered S1 denominator and ZN4 pred.

Statistic (the record's, as JLS1 / MUT2 / MULTICOMB): per footing and key, band bins J, cluster set S, weights
W = 1/E^2 from X7 (column by h), rel = sum_{S,J} W U / sum_{S,J} W S1, Z(A) = (meas - pred (1 + A rel)) / s with
(meas, pred, s) the ZN4 cell (+0.005 gas, f* 0.034). Pass line |Z| <= 2.

## 2. Checks (a) to (e)

(a) **Floor.** Print min DeltaSigma over the RF grid and at the bins straddling RC for: form B's S1 (A = 0), each
(e2) shell component and U at the claimed A, and an NFW (c 4, M200 = M_b x 6.41) per cluster. The floor bias in
Z_out is R-floor minus R-signed at the same A. Data side: count negative per-cluster measured outer bins in the X2 /
X7 stores and state whether any floor touches them in the record's band amplitude.
- Word **FLOOR ARTIFACT CONFIRMED** iff R-floor and R-signed differ in Z_out by > 0.01 at the claimed A on either
  footing AND negative samples exist in the floored arrays. Also state whether the floor touches the record's
  **own** G13a word (A = 0): it does iff |R-floor - R-signed| > 1e-6 at A = 0.

(b) **Signed regrade.** Z_out at A = 0 and at A_dec on both footings, all four routes; A at |Z| = 2 per route.

(c) **Feasibility.** A_max (min over the 109 M3 clusters of the cold density in [x2, xc] r_ta x shell volume /
(5.41 M_b)), for these continuations of the baryon profile, each with and without the cosmic mean cold density
5.41 rho_b (at z = 0 and at the cluster z):
- C0 stored S1 as is (JLS1's frozen rule; **deciding**);
- C1 r^-3 continuation (the stored profile's own slope beyond 2.2 R500);
- C2 the record's uncut `baryons_record` profile (GC2 slope 2.777), the one that defines M_b and r_ta;
- C3 r^-2 continuation (G13A_CONV's choice).
A is **feasible** iff A_dec <= A_max under C0; the C1/C2 rows decide whether "the truncation is the only obstacle".

(d) **Side effects at A_dec**: G-OUT-Mall (all clusters, outer band, own code), G-OUT-M1/M2 (printed), G-MID-T3
(PROXY: the M3 mid-band response applied to the T3 cell; T3's own sample is not rebuilt here, stated), G-OUT-all
(PROXY: the Mall outer response on the G-OUT-all cell). G11a: READ from G11R2 `g11r2.json` (sha256 printed), not
re-run; compared with G11R1's corrected base. G14 / CMB: READ from G13A_CONV / G11R2, plus my own order-of-magnitude
eps_lin from the mass-weighted Fourier response of the shells at k = 0.05 / Mpc. G10a: count SPARC-like masses with
x1 r_ta < 100 kpc (F5 rule).

(e) **Fit count.** Count every number chosen on G13a or after seeing it: A (per footing), shape (x1, x2, xc), the
feasibility continuation. Look-elsewhere: the number of (shape, A) points MULTICOMB / JLS1 searched; report what
fraction of JLS1's frozen key-T grid shapes close G13a on R-own-mis inside C0 feasibility.

## 3. Words

- **FLOOR ARTIFACT CONFIRMED / NOT CONFIRMED** (rule in (a)), with its sign, size, and whether it touches the record's
  A = 0 word.
- G13a:
  - **PASSES WITH e2 (verified, A counted as a fit)** iff R-own-mis |Z_out| <= 2 on both footings at A_dec, A_dec
    feasible under C0, and the shape on JLS1's frozen grid;
  - **FRAGILE** iff R-own-mis passes but any of: margin < 0.1, infeasible under C0 but feasible under C3 only, shape
    off-grid, or R-signed / R-own-mis words differ;
  - **DOES NOT PASS** iff R-own-mis |Z_out| > 2 on either footing at A_dec.
- The card that would follow, stated for Carl's decision only. No gate word changes here.

## 4. Controls

- **K0**: my code at A = 0 reproduces ZN4's G-OUT-M3 Z +4.408134 / +4.073681 (|d| <= 1e-6); my R-floor reproduces
  JLS1's e2 key-L (0.2, 0.75, 2.75) Z_out +2.225 canonical (A 0.1539) / +1.995 alt (A 0.1577) to 0.002.
- **K1**: my R-floor / R-signed / R-own-exact reproduce DeepSeek's +2.040 / +1.998, +1.983 / +1.945, +1.812 / +1.802
  to 0.002.
- **K2**: a planted signed DeltaSigma: an analytic uniform shell (r1, r2) = (1.0, 3.0) Mpc. R-own (offset 0) must
  match the analytic DeltaSigma at RC to 1e-4 relative (including its negative band); R-signed to 2 %; R-floor must
  return a value >= 0 where the truth is negative (the floor bites). Plus an analytic SIS (positive) on which all
  routes agree to 1 %.
- **MUTATE**: (M1) put the floor into R-own-mis (max(ds, 1e-30) then log-interp from my grid): Z_out must move
  toward R-floor; (M2) flip U's sign: every Z_out must exceed 2; (M3) set A to 0: Z must return to ZN4's +4.41/+4.07.
- **Lean**: the tally and words as rationals, `decide`; a mutant file with one flag flipped must fail.

## 5. By-hand guess (before any VG13 number)

- (a) The floor is real in the (e2) path: the deficit shell [0.3, 1] r_ta (r_ta ~ 5-7 Mpc for M3) has negative
  DeltaSigma at R < 0.3 r_ta, which covers both outer bins; flooring it drops a positive contribution to U, so the
  floor biases Z_out **high** (against the e2) by ~0.05. **FLOOR ARTIFACT CONFIRMED** for the e2 path. At A = 0 the
  S1 and NFW DeltaSigma are positive at every bin: the floor does **not** touch the record's +4.41 / +4.07. Data not
  floored.
- (b) R-own-mis ~ R-signed ~ +1.98 / +1.95: inside the line by 0.02 / 0.05. R-own-exact ~ +1.81 / +1.80.
- (c) C0 A_max ~ 0.05 (A infeasible by ~7x); C1 r^-3 ~ 0.15-0.3, C2 ~ 0.2-0.35 (infeasible); C3 r^-2 ~ 0.52.
- (d) G-OUT-Mall stays above 2 (~ +2.5 to +3.2): lower-mass clusters have smaller r_ta. G-MID-T3 proxy moves up
  slightly. G11a fails (~6.7 sigma). CMB fine. G10a NOT GRADED by F5.
- (e) Fits: A (2 values), shape (3 numbers from a search), feasibility continuation (1 choice): >= 3 chosen after
  seeing G13a. The margin (0.02 / 0.05) is smaller than the floor shift it relies on.
- Words: FLOOR ARTIFACT CONFIRMED (e2 path only; not the record word); G13a **FRAGILE** at best, **DOES NOT PASS**
  under JLS1's frozen feasibility; card stays 10/5/2 unless Carl decides otherwise.

## 6. Files

`FROZEN_CRITERIA.md` (alone first) -> `vg13.py` -> `vg13.json` / `vg13.out`; `DEPARTURES.md`; `RESULT.md`;
`ERRATUM_PROPOSAL.md`; `VG13.lean`, `VG13_MUTATE.lean`, `*_lean.out`. No raw data, no home paths, no names.
