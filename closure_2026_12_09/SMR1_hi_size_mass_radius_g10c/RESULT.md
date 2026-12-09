# SMR1 RESULT: G10c at each HUD's own HI size-mass radius (2026-12-09)

**Lane word (frozen primary, route P): G10c PASSES, ROBUST on both footings at R_out = 3 R_HI, with R_HI from each
galaxy's own HI mass (Wang+2016, raw, no calibration, no fitted k).** Canonical: 3,043 feasible band-pass points,
300/300 scatter draws pass, 199/300 with the full q errors. Alt: 2,934 feasible, 300/300, 195/300.

**Main caveat, found by the frozen like-for-like check (route L): the pass depends on grading the 105 at 3 R_HI while
SPARC is graded at 0.92 R_HI.** Grade the 105 at the same multiple of R_HI as SPARC and G10c FAILS on both footings
(0 feasible, 0/300 draws). So the size-mass radius does not settle G10c by itself. The verdict turns on the radius
convention, and the record has never derived that convention.

Information only. The record's G10c word stays FAILS (changing it is Carl's decision). kappa = 1/2 and 5.41 FITTED.
Footings never pooled. No network, no fetch. Criteria frozen before the read: `FROZEN_CRITERIA.md`, commit 834b1aa056.

## 1. Numbers

| route | R_out | R_out median | k = R_out/rh | q(105) median | footing | feasible | f_R (radius scatter) | f_Q (+ all q errors) | f_F (fixed params) | word |
|---|---|---|---|---|---|---|---|---|---|---|
| K1 record | 3 rh | 9.00 kpc | 3.00 | 1.729 | can / alt | 0 / 0 | n/a | n/a | n/a | control: FAIL reproduced |
| **P size-mass, raw** | **3 R_HI,W16** | **26.1 kpc** | **8.70** | **0.210** | can | **3,043** | **1.000** | **0.663** | 0.215 | **PASSES, ROBUST** |
| | | | | | alt | **2,934** | **1.000** | **0.650** | 0.210 | **PASSES, ROBUST** |
| S1 size-mass, FRIDA-calibrated | 3 R_HI,W16/0.869 | 30.1 kpc | 10.02 | 0.158 | can | 3,915 | 1.000 | 0.813 | 0.261 | PASSES, ROBUST |
| | | | | | alt | 3,794 | 1.000 | 0.807 | 0.256 | PASSES, ROBUST |
| **L like-for-like** | **0.923 R_HI,W16** | **8.0 kpc** | **2.68** | **2.219** | can | **0** | **0.000** | 0.000 | 0.000 | **FAILS** |
| | | | | | alt | **0** | **0.000** | 0.000 | 0.000 | **FAILS** |

f_R: share of 300 draws with >= 1 feasible point after an independent N(0, 0.06 dex) shift of every HUD's R_HI, full
re-scan. f_Q: the same plus each row's committed q error on both the HUDs and SPARC. f_F: RHI_MEASURE's fixed-parameter
MC at the canonical band-pass (q2 = 1e6, n = 32, q1 bisected), with 2 x 0.06 dex added in quadrature to the HUD q error.
f_F is low (~0.21) for the same reason as in RHI_MEASURE (0.34 there): one fixed sharp edge sits inside a spread of q
values. The frozen word uses f_R and f_Q.

Best-loss fits, route P: canonical 105 -0.026, faint -0.007, gas-rich +0.044, all +0.011, rms 0.0325 <= W3 0.0344;
alt 105 -0.010, faint -0.033, gas-rich +0.016, all +0.006, rms 0.0711. The alt rms is above W3, but other grid points
are feasible (2,934). Route L's best 105 median with the SPARC words held is -0.601 (canonical) and -0.643 (alt),
far below the -0.10 line.

## 2. The convention, stated explicitly

- Size-mass radius: `R_HI = 0.5 * 10^(0.506 logMHI - 3.293) kpc`, i.e. half of Wang+2016's diameter at the
  Sigma_HI = 1 Msun pc^-2 isophote. SPARC's RHI and FRIDA's R_HI use the same isophote.
- The grader's q: `q = (y_3rh/0.015) * (3 rh / R_out)^2`. D, the residual, stays the committed value measured at 3 rh.
  Only q moves with R_out.
- The record grades at R_out = 3 rh. RHI_MEASURE's own numbers give 3 rh = 1.03 R_HI.
- The Wave 7 brief's convention is R_out = 3 R_HI (route P). This lane adopted it as the frozen primary and did not
  derive it.
- **SPARC is graded at the mean of its outer three tabulated radii. Against SPARC's own RHI this is
  c_S = 0.923 R_HI (median; 16-84: 0.72-1.31; n = 149).** On that scale the record's 3 rh (1.03 R_HI) is already close
  to like-for-like. Route P grades the 105 about 3.3 times further out, in units of R_HI, than SPARC. That lowers every
  HUD q by (3/0.923)^2 = 10.6, and the pass follows from that factor (proved in `SMR1.lean`, `like_for_like_factor`).

## 3. Checks on the radius itself (the relation is good; the convention is the open item)

- **K5, Wang+2016 on SPARC (independent, same isophote):** median log10(R_W16/RHI) = **+0.000 dex**, rms 0.070,
  MAD-sigma 0.049 (n = 149). The committed 0.06 dex scatter is confirmed on data, and the raw zero point is exact on
  SPARC.
- **K4, FRIDA:** W16/measured = 0.869 (scatter 0.024 dex, n = 12). The relation runs 13 % small on these UDGs. Route S1
  applies that correction; route P (raw) does not, and passes anyway.
- **Known-answer controls:** K1 record 3 rh: 0 feasible, best 105 -0.5661, AUC 0.7137. K2 calibrated: 3,915 feasible,
  AUC 1.000, rms 0.02657. K3 raw: 3,043. K4 ratio 0.8687 / 0.0237. All reproduce RHI_MEASURE exactly.
- **MUTATE** (`--mutate` plants R_out = 3 rh into route P): route P becomes FAILS on both footings (0 feasible,
  0/300), and the script exits 1. The mutant bites. In mutant mode K3 is exempt by construction, because route P is the
  planted path.

## 4. The 8 resolved HUDs (MP2019 VLA/WSRT)

**No per-object measured R_HI for any of the 8 is on disk.** MP2019's Table 1 has no HI radius. The paper gives only
"HI extends to ~8-18 kpc" for its six kinematic galaxies, five of which are in the 105. Per-object radii (Gault et al.;
Mancera Pina+2020) would need a fetch, which needs Carl's typed GO. This leg is therefore a range check.

| HUD | rh | logMHI | R_HI,W16 | R_HI,cal | MP2019 | in 8-18 kpc |
|---|---|---|---|---|---|---|
| AGC 122966 | 7.4 | 9.00 | 9.12 | 10.50 | kinematic | yes |
| AGC 219533 | 3.7 | 9.22 | 11.78 | 13.57 | kinematic | yes |
| AGC 248945 | 2.9 | 9.01 | 9.23 | 10.62 | kinematic | yes |
| AGC 334315 | 4.2 | 9.15 | 10.86 | 12.50 | kinematic | yes |
| AGC 749290 | 3.3 | 8.95 | 8.60 | 9.90 | kinematic | yes |
| AGC 238764 | 4.3 | 9.07 | 9.89 | 11.39 | excluded | yes |
| AGC 749251 | 3.3 | 9.04 | 9.55 | 11.00 | excluded | yes |
| AGC 748738 | 1.9 | 8.61 | 5.79 | 6.66 | excluded | no (no claim) |

- **Agreement (range check): AGREE, 5/5 kinematic HUDs inside 8-18 kpc.** Conversion: MP2019's outermost contour is
  0.88e20 cm^-2 = 0.70 Msun pc^-2, so the quoted extent sits at or slightly beyond the 1 Msun pc^-2 radius. This is
  consistent with the relation, but it is not a per-object test.
- **Grade on the 8 alone (n = 8, information only), route P:** canonical 2,578 feasible (best 105-line median +0.035);
  alt 2,475.
- **The 5 kinematic HUDs at the bracket ends**, R_out = 3 x 8 kpc: canonical 1,791 / alt 1,774 feasible.
  R_out = 3 x 18 kpc: 7,048 / 6,851. Both ends pass at 3 R_HI.
- At the like-for-like radius the 8 would sit near q ~ 2, as in route L. That was not run separately for the 8.

## 5. What a word change would need (Carl's decision)

The size-mass radius is solid: zero offset and 0.05-0.07 dex scatter on SPARC, consistent with the resolved HUDs. The
G10c verdict now turns on a single choice: **at what multiple of R_HI is the self-gravity q of a HUD compared with
SPARC's?**

1. If the band-pass's q is to be read at the same isophote-scaled radius for both samples (a like-for-like reading),
   G10c **FAILS** at the size-mass radius (route L). The size-mass radius does not dissolve the anomaly.
2. If 3 R_HI is the right radius for the 105, the same rule has to be applied to SPARC: re-grade SPARC's q at
   3 RHI too (point-mass g_self from committed SPARC masses, D unchanged), and freeze it before the read. That symmetric
   re-grade was **not** frozen here and was **not** run. It is the one computation that would let route P stand. If
   SPARC's q also drops by ~10x at 3 RHI, the separation in route P may vanish.
3. Per-object resolved R_HI for the 8 (Gault et al. / MP2020 tables) would turn section 4 into a per-object test.
   That needs Carl's GO for a fetch, and the convention question in (1)-(2) would remain.

Until (2) is done, the honest word is: **size-mass radius at the brief's 3 R_HI: PASSES, robust; at the radius where
SPARC is graded: FAILS. The record's G10c word FAILS should stand.**

## 6. Files

`FROZEN_CRITERIA.md` (834b1aa056); `smr1.py`; `smr1.out` (the run log; `*.log` is gitignored), `numbers.json`, `rows.csv` (105 rows: R_HI,
k, q per route, D both footings); mutant `smr1_MUTATE.out`, `numbers_MUTATE.json`; Lean
`SMR1.lean` (radius arithmetic, the 10.6x like-for-like factor, the word logic on the printed integers; compiles, 0
proof-term sorry, axioms propext / Classical.choice / Quot.sound only), `SMR1_MUTATE.lean` (claims route P canonical
FAILS; fails to compile, exit 1), `run_lean.sh`, `SMR1_lean.out`, `SMR1_MUTATE_lean.out`.

Departures: none from the frozen rules. One note: the first launch was started twice by accident and both copies were
killed before either finished. The logs here come from one clean run.

## 7. Part S (added after Carl's GO)

The symmetric re-grade (both samples at 3 R_HI) was frozen and run: SPARC still passes at 3 RHI, and **G10c FAILS on both footings** (0 feasible, 0/300). See `RESULT_S.md`. The route P pass above comes from grading the two samples at different multiples of R_HI.
