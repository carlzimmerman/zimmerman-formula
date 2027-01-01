# BHZ1 frozen criteria: blind harnesses, fixed before their deciding data exist, for gates G11a (cell D11a-S), G12 and G13a

Committed alone, before any program of this lane is written and before any number of this lane is seen. A line changed
later goes into DEPARTURES.md, marked POST_HOC, and cannot turn a word.

Information only. No harness moves a gate word until real data arrive, pass their arrival check and Carl dates a
decision. Card today (STANDING.md item 21): 9 PASS / 5 FAILS (G0b, G2, G10c, G11a, G12) / 3 NOT DECIDED (G13a, G15,
G16) on each footing. kappa = 1/2, the cold share 5.41 and L* = 25 pc are FITTED. Canonical a0 = 9.3603e-11 m/s^2
and alt a0 = 1.1312e-10 m/s^2 are printed separately and never pooled. The cold component of form B is cold dark
energy, a gravitating field component, never a particle.

**No data peeking.** Every harness is tested on synthetic inputs (mocks) only. Inputs that are already on the record
and already graded (LIP1's model stack, KLC1's KiDS-Legacy cluster set, the published G12 votes) are used only to
check that a harness reproduces a committed output (controls named K0); they are never graded again as data.

## 0. Common to every harness

1. One frozen script per harness, its sha256 printed in RESULT.md. A README per harness says which data file is fed
   and how. The script reads a declared input format, runs an arrival check, runs its controls, prints the word on
   each footing, and exits non-zero if a control fails.
2. Words that a harness can print: the gate's own words as PRX1 (fb44915e6e) and its addenda, STANDING items 14-21
   and the decision files name them, plus **NOT EVALUABLE** (a control or the arrival check failed; the would-be word is
   printed beside it).
3. Every mock has a known answer written below. A known answer that does not come out is a harness failure, reported
   as such. Noisy mocks (seeded draws from the mock covariance) are information: the share of seeds giving each word is
   reported as the seed sensitivity; no line.
4. Each harness has at least one sabotage that must turn the word.

## 1. Harness H11: G11a, second cell D11a-S (PRX1 addendum A3, 6d0c36c56c)

**Input directory (declared format).**
- `arrival.json`: dataset name and reference; shear survey (one of KiDS, DES, DECADE, HSC, UNIONS, Euclid or a named
  successor); `team_includes_survey_members` (bool); isolation: neighbour mass ratio (<= 0.5), projected radius in Mpc
  (>= 1.0) and velocity window in km/s (>= 1000), spectroscopic redshifts (bool); `lens_population`: "published" or
  "reproduced"; covariance kind ("jackknife" or "simulation") and `n_realisations`; units statement (physical Mpc,
  Msun/pc^2, H0 = 70).
- `profile.csv`: columns R_Mpc, DeltaSigma, DeltaSigma_cross.
- `cov.npy`, `cov_cross.npy`: full covariances of the two columns.
- `lenses.csv`: log_mstar, quiescent (0/1), z, optional weight (default equal).
- optional `SHA256SUMS` over the other files.

**Arrival check (else NOT EVALUABLE).** Every field above present and inside the lines of A3 (a'); the dataset is not
Li et al. arXiv:2612.18036 / Zenodo 25262072 (excluded as a grade by A3); n_realisations >= 50.

**Model, form B.** LIP1's frozen code path (lip1.py, 41ab703cf1) unchanged in substance: per lens M_b from the record's
gas formula with the CENTRAL shifts (+0.095 dex all, +0.15 dex more when quiescent), the rule-6 lens term (KRR1 / ISO1
harness) on a 0.01 dex mass grid, plus 0.013 times the host term on a 0.1 dex grid; no neighbour or two-halo term. Node
variants c, m, p; both footings.
**Model, LCDM (like for like, A3 (b')).** Same code path, same shifts and host fraction, with KRR1's `M3_lcdm`
(Moster 2013 stellar-to-halo mass, Duffy 2008 concentration, NFW cut at R200c) on the stellar mass recovered from M_b by
the record's inverse gas formula, at the weighted median lens redshift (KRR1 uses one redshift per bin). It has no node
variant and does not depend on a0; it is printed on both footings.

**Grade (LIP1 section 3, unchanged).** Radius groups by bin centre: G100 0.08-0.13, G200 0.15-0.25, G300 0.28-0.45,
G1M 0.5-1.1, G3M 1.3-2.7 Mpc. Per group the GLS amplitude A and its sigma; a group passes at |A - 1| <= 2 sigma.
chi^2 over 0.08-2.7 Mpc with the Hartlap factor (N_real - p - 2)/(N_real - 1), passes at p >= 0.01. D-ABS: data as
given. D-SHAPE: data divided by the GLS amplitude of the model over G100 + G200; G300, G1M, G3M and their chi^2 graded.
Per variant: PASSES ON THE PROFILE if both forms pass; FAILS ON THE PROFILE if a group fails on both forms or chi^2 fails
on both; SPLIT otherwise. One guard added here (LIP1 never met it): if the D-SHAPE anchor is not finite or not above
zero, D-SHAPE fails every group and its chi^2 (p = 0).

**Words (A3 (b')).** Form B: **PASSES** if PASSES ON THE PROFILE in every variant c, m, p; **FAILS** if FAILS in every
variant; **CANNOT BE DECIDED** otherwise. LCDM: PASSES / FAILS as its single reading; SPLIT reads CANNOT BE DECIDED.
Like for like by PRX1 section 6 (c): BOTH PASS / LCDM ONLY / FORM B ONLY / SHARED FAIL; form B CANNOT BE DECIDED gives
CANNOT BE DECIDED. Not written in PRX1, fixed here and flagged as a gap: LCDM CANNOT BE DECIDED with form B PASSES or
FAILS gives CANNOT BE DECIDED. How D11a and D11a-S combine (A3 (c')) is printed as text; the harness grades D11a-S only.

**Controls (A3: as LIP1; else NOT EVALUABLE).** K1 data integrity: SHA256SUMS verify if given; both covariances
symmetric and positive definite; every radius group holds at least one bin. K2 cross shear: chi^2 of DeltaSigma_cross
against zero over 0.08-2.7 Mpc, with Hartlap, p >= 0.01. K3 model reproduction, two parts: (a) the harness's form B stack
over LIP1's rebuilt lens population reproduces `lip1.json` info.model_clean1 at LIP1's radii, variant c, both footings,
to 1e-9 relative; (b) the harness's LCDM lens term reproduces KRR1 `components("L", canonical, 3, "central")` base for
the HF230 bin 3 to 1e-8 relative. MUTATE: the form B model times 10^-0.185 at G1M must fail that group on both forms,
both footings, on the data given.

**Mocks (seeded, synthetic).** Lens population: 20,000 lenses, seed 11; log M* normal (10.75, 0.35) cut to
[9.0, 11.8]; quiescent with probability 1/(1 + exp(-(log M* - 10.6)/0.2)); z uniform 0.10-0.30; equal weights.
Radii: 20 bin centres geometric from 0.056 to 4.46 Mpc. Covariance: sigma_i = 0.08 DeltaSigma_B(R_i) + 0.15 Msun/pc^2
(DeltaSigma_B the canonical form B variant c stack), correlation exp(-|ln(R_i/R_j)|/0.3), N_real 100; the cross
covariance equal to it; cross column zero.

| mock | data | known answer |
|---|---|---|
| T_B | form B canonical variant c stack, no noise | canonical variant c reads PASSES ON THE PROFILE; all controls pass |
| T_L | LCDM stack, no noise | LCDM PASSES on both footings |
| NULL | DeltaSigma = 0 | form B FAILS (every variant) and LCDM FAILS, both footings |
| S1 sabotage | T_B with the G1M bins times 10^+0.185 | form B FAILS on canonical (the word turns from T_B's) |
| S2 sabotage | T_B with a covariance given one negative eigenvalue | NOT EVALUABLE |
| S3 sabotage | T_B with cross column 0.3 DeltaSigma_B | NOT EVALUABLE (K2) |
| S4 sabotage | T_B with n_realisations 40 | NOT EVALUABLE (arrival) |
| S5 sabotage | T_B with arrival naming arXiv:2612.18036 | NOT EVALUABLE (excluded) |

Printed as information (power): form B's words on T_L and LCDM's on T_B; all words on 20 noisy draws each of T_B, T_L
and NULL (seeds 1001-1020).

## 2. Harness H12: G12, a new published Gaia DR4 Milky Way curve with its covariance

**Rule applied, unedited.** Carl's decision (b) of 21 December (425ad577a1; STANDING item 16) through `g12_rule.py`
(MGR1 folder), and the density row of decision 26 December (STANDING item 21) as `g12_density.py` applies it: the
density can add a vote against form B, never one for it. The harness imports `g12_rule.py` unedited, pins its sha256 and
those of `mgr1_core.py` and `g12_density.py`, and rebuilds today's list as `g12_density.py` does: `g12_rule.published()`
plus Brooks et al. cuts 1-3 (SWP1 files) plus the density of Khoperskov et al. (DR4LIT7 file, row P3).

**Input (declared format).** One or more JSON files in MWB1's format with a `g12` block, exactly as `g12_rule.py`
reads them (curve: R, V, sigma_stat, norm_frac, R_stretch_frac; R0_kpc; gaia_release; published; ref; g12: ours,
correlation, common errors, optional cov in (km/s)^2 without the common error). Optional density files:
{"id", "gaia_release", "published", "ref", "ours", "density": {"value", "sigma_stat", "sigma_sys"}} in Msun/pc^3.

**Arrival check (per file; a failing file is left out and named, NOT EVALUABLE for that file).** gaia_release is DR4;
"ours" is a bool (a file of ours is kept but has no vote, by the rule); a given cov is square, matches R, symmetric,
positive definite; sigma_stat > 0.

**Word per footing.** FAILS if some row has every cast vote against form B; PASSES if no vote is against and a whole
curve votes; NOT DECIDED otherwise. A density meeting form B never counts for it.

**Controls.** K0: today's list alone reads FAILS on both footings, against rows ["density near the Sun"] on canonical
and ["P5_V50"] on alt, density distances 3.61 / 2.34 sigma (g12_density.out). K0b: the three pinned hashes match.

**Mocks.** Radii 6 to 27 kpc in steps of 1 kpc, R0 8.122 kpc. Covariance: 2 % of V per point, correlation
exp(-|R_i - R_j|/3 kpc), common error (norm_frac) 0.5 %, correlation "covariance". Form B curve: `S.curve("RMv", f,
R)[100]`; halo curve: `H.curve(str(i), f, R)[100]` with i = 3 on canonical and 0 on alt (as g12_rule.py's plants).

| mock | input | known answer |
|---|---|---|
| M1 | form B curve of that footing, alone | PASSES on that footing |
| M1 + today | M1 with today's list | FAILS on both footings (the single papers stand) |
| M2 | halo curve, alone | FAILS on that footing, the whole curve against |
| M3 | form B curve with a 3 % common error | NOT DECIDED alone (the curve could not have failed: no whole-curve vote) |
| M4 | M1 + today + a density at the middle of form B's RMv band, error as Khoperskov's | canonical NOT DECIDED, alt FAILS |
| M5 | that density alone | NOT DECIDED on both (a density never makes a pass) |
| S1 sabotage | M2 marked ours | the word turns from FAILS to NOT DECIDED |
| S2 sabotage | M2 with correlation null and no cov | the word turns from FAILS to NOT DECIDED |
| S3 sabotage | M2 with a cov given one negative eigenvalue | file rejected (NOT EVALUABLE for it) |
| S4 sabotage | M2 with gaia_release DR3 | file rejected |

Information: words of M1 and M2 alone on 20 noisy draws each (seeds 2001-2020) from the mock covariance.

## 3. Harness H13: G13a, survey-team cluster shear with an independent outer gas profile, under rule 5 as written

**Reading.** ZN4's G-OUT-M3 statistic (109 heaviest of 326 eRASS1 clusters, shear at 1.42-3 Mpc), Z = (meas - pred)/s,
f* 0.034 primary, h cells 0.672 and 0.686, computed by the frozen driver of G13A_LEGACY_RAWGAS (`grade.py`, the text of
ZN1's `zn1_grade.py` with ZN4's substitutions, the KLC1 shim redirecting the shear files), executed with its cache and
temporary paths moved into this lane, gas (F per tercile, outer slope s) taken from the input. Under rule 5 as written
(Carl's decision 2026-12-21, STANDING item 14) form B's held-baryon prediction is a floor: a cluster row reads
**FAILS** if the data lie below it by more than 2 sigma, else **NOT FALSIFIED (ONE-SIDED)**, never PASS. Here: form B
FAILS if Z < -2 in at least one h cell (ZN4's line fails a row on either cell); else NOT FALSIFIED (ONE-SIDED). The G13a
gate word is then FAILS or NOT DECIDED. ZN4's two-sided reading (|Z| <= 2 in both cells) is printed beside as
information only. A two-sided reading needs a new registered reading of G13a (decision of 21 December, last section);
the harness does not provide one.

**Input (declared format).**
- `arrival.json`: shear source, survey, producing team, `team_produced` (bool; A4 records the departure when false),
  statement that the set holds the ZN4 326 eRASS1 clusters, count of G-OUT-M3 clusters measured.
- `set/`: a directory in KLC1's set schema (x7_measure_percluster.npz, x2_replay_percluster.npz,
  x7_analysis_results.json, x7_psf_regression_results.json, set_info.json), built from the team's per-cluster profiles
  by KLC1's `klc1_x7.py build` / `analysis` chain.
- `gas.json`: {"F": [F1, F2, F3], "s": s, "source", "independent": bool}: the independent outer gas profile reduced to
  RAW13b's convention (F multiplies the catalogue gas template per Mgas500 tercile, s the outer slope). Default: A4's
  RAW13b APEC values F = [1.406047524129914, 1.2941958414499861, 1.241652307592411], s = 2.825.
- optional `lcdm.json`: {"route": "L1", "omb": [central, low, high]} (hydrostatic (1 - b), RC convention of HSB1) or
  {"route": "L2", "q": [central, low, high]}. Without it (today: no D13-L1 or D13-L2) the LCDM side is run at the
  record-only L1 values 0.925 / 0.85 / 0.95 as information and the like-for-like word is PRX1's "today" word,
  CANNOT BE DECIDED.

**Arrival check (else NOT EVALUABLE).** The shear source is neither KiDS-1000 nor KiDS-Legacy (both graded); at least 100
of the 109 G-OUT-M3 clusters measured; 0.5 <= F_i <= 2 and 1.5 <= s <= 4.5.

**LCDM (PRX1 section 1 (b)).** LFX1's harness through HSB1's texts (as `klc1_lcdm.py` drives them, paths moved into
this lane), GS4's measured gas as in LFX1, the same shear set; Z at the central value and both ends; LCDM PASSES if
|Z| <= 2 in both h cells at all three, FAILS if it fails at all three, CANNOT BE DECIDED otherwise. Like for like, from
PRX1 section 1 (c) with rule 5 read in (gap flagged): form B FAILS with LCDM FAILS / PASSES / CANNOT BE DECIDED gives
SHARED FAIL / FORM B ONLY / CANNOT BE DECIDED; form B NOT FALSIFIED gives ONE SIDE NOT DECIDED when LCDM reads PASSES or
FAILS and SHARED NOT DECIDED when LCDM reads CANNOT BE DECIDED.

**Controls (else NOT EVALUABLE).** K0: KLC1's set_LEGACY with A4 gas reproduces G13A_LEGACY_RAWGAS MAIN, f* 0.034,
canonical Z +1.256 / +1.546 to 1e-3. K0L: LCDM at (1 - b) 0.925 RC on set_LEGACY reproduces KLC1's -2.809 / -1.678
(canonical, f* 0.034) to 1e-3. Guard: s not finite or not above zero, or Z not finite, in a cell: NOT EVALUABLE.

**Mocks.** Built from set_LEGACY with leakP set to 0 (as KLC1's plants) and the column D of both npz files scaled, per
h cell, by a factor k_h (h index 1 for h 0.672, 2 for h 0.686, index 0 with the h 0.672 factor). First the unscaled
leak-free set L0 is run, giving meas0_h, pred_B,h (form B) and, in the LCDM job at the central value, meas0L_h and
pred_L,h. K-lin: the set scaled by 0.5 gives meas = 0.5 meas0 to 1e-6 relative, both footings and cells; if it fails,
every scaled mock reads NOT EVALUABLE.

| mock | k_h | known answer |
|---|---|---|
| FLOOR | pred_B,h / meas0_h (canonical) | form B Z within 0.01 of 0 on canonical; NOT FALSIFIED (ONE-SIDED) on both footings |
| LTRUE | pred_L,h / meas0L_h (central, canonical) | LCDM Z within 0.01 of 0 at the central value, canonical; form B NOT FALSIFIED on both |
| BELOW (sabotage) | 0.75 x FLOOR's k_h | form B FAILS on both footings (turns from FLOOR's word) |
| NULL | 0 | NOT EVALUABLE (the frozen grader's error scales with the measured amplitude, so a zero signal has no error) |
| S2 sabotage | FLOOR's set, arrival naming KiDS-1000 | NOT EVALUABLE |
| GAS-REC | FLOOR's set with the record gas (F = 1.0115794542598986 each, s = 2.7774425603108597) | form B Z > 0 on canonical, still NOT FALSIFIED: no gas choice lifts the one-sided reading to a pass |

Deterministic; no seeds. Noisy realisations are not run in this pass (cost); stated as a gap.

## 4. Part 5.1: the DESI DR1 groups lead (DGA1) and the relative-velocity trapping condition

Information only: DGA1's audited numbers (dispersion slope with quiescent satellite fraction +0.025 to +0.058 dex per
standard deviation, 13,226 groups) are already seen. Before any mock, the condition |v - u_k|^2/2 + s H_k < P_k
(LBL1 FROZEN_CRITERIA rule 1) is stated for DESI groups, and each quantity is checked for whether the record fixes it
without a free choice: (i) what the condition labels (bits of cold charge, or galaxies); (ii) the link from the label to
a satellite's quiescence; (iii) P_k of a group under rule 5 as written (5.41 times the baryons that fell in, not
measured); (iv) u_k, the frame the push carries, for a group; (v) whether the rule itself has a word on the record.
If any needs a free choice, this part stops as **NOT EVALUABLE**, names the choice and what would fix it, and no mock
and no LCDM control is run (a head-to-head needs both sides).

## 5. Part 5.4: audit of sealed prediction tables for Euclid calibrated shear (June 2027) and Gaia DR5

Read-only. Every table on record that predicts a number for these data is listed with: zero tunable parameters or
not (and whether it names kappa, 5.41 and L* as FITTED); both footings printed separately at full precision or not;
seed sensitivity reported where the value depends on random draws; a hash seal. Gaps are listed. No sealed table is
edited.

## 6. Lean

`BHZ1.lean` encodes the three outcome-to-word maps (H11's variant rule, H12's rule with the density row, H13's
one-sided rule and its like-for-like map) as finite decidable tables and checks the known answers above at the level
of words; compiled with RCL1's checker (exit 0, no sorry, standard axioms only). `BHZ1_MUTATE.lean` flips one entry
and must fail.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing; no gate word moves.
