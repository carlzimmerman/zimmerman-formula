# QW6_D15_PROTOCOL — the epoch-veto + radial/tangential anisotropy estimator on DR4-like mocks: NOT REACHABLE

Lane QW6_D15_PROTOCOL, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md` (committed alone
first, `c019682a9b`, 233 lines, no script or mock output in this folder at that commit). Information only:
**adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* are FITTED; footings never pooled:
canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. No network. No DR4/D15 data are unblinded by this
lane; the stored registered DR4 catalogue supplies only the mock sample frame (N and pair marginals).
**Every number below is a MOCK**, printed by a rerunnable script in this folder.

## Words

| item | word | the numbers that carry it |
|---|---|---|
| **the frozen question** | **NOT REACHABLE** | E1 total sigma_b = 0.0370 canonical / 0.0342 alt at the DR4-like N with 5% residual triples; target 0.020 |
| **the proposed estimator E1** | **BIASED, NOT PRECISE** | Newton 5% bias -0.0053 / -0.0074; MOND bias -0.0060 / -0.0141; sigma_b 0.0370 / 0.0342 |
| **the anisotropy term** | **SCALE-BLIND AND NOISE-DOMINATED** | per-pair A invariant under the registered scalar boost; capped-model shift <= 0.0006 (canonical) / <= 0.0005 (alt) in the fitted bins; measured T_M-T_N difference +-0.01 (noise) |
| **the epoch veto** | **CALIBRATED, BUT BLIND TO THE KICKING TRIPLES** | reproduces DP2 A-D to 0.001-0.004; removes 51.3-51.7% of triples; long-period low-q triples survive (DP2's stated blind spot) |
| **the frozen DR4 control E0** | **UNBIASED AT 5% TRIPLES, STILL sigma_b ~ 0.04** | Newton 5% bias +0.0071 / +0.0041; MOND +0.0012 / -0.0007; sigma_b 0.038-0.047 |
| **achievable floor at N = 7,416** | **sigma_b ~ 0.034-0.048** | best cell: E1 alt Newton 5% 0.0342; E0 0.038-0.047; level-only fallback 0.038 |
| **achievable floor at N = 30,000** | **sigma_b ~ 0.020-0.026 (Newton), 0.022-0.042 (MOND)** | E1 0.0201 / 0.0245 canonical, 0.0179 / 0.0257 alt at f = 0 / 0.05 |
| **the record's (a)=0.020 floor** | **THE TARGET EQUALS THE FLOOR** | registered sigma_b = hypot(sigma_fit, sigma_sys >= 0.020) >= 0.020, equality only at zero statistical error |
| **the protocol** | **NOT FROZEN FOR DR5** | the pass rule fails on both footings; no DR5 unblinding is licensed by this lane |

No gate word is issued or changed. G2 stays FAILS, G15 stays NOT DECIDED.

## 1. What was frozen and what was run

`FROZEN_CRITERIA.md` froze, before any script existed in this folder: the mock generation (the registered
`make_population` arithmetic, matched resampling to the stored registered DR4 pair statistics, N = 7,416
primary and 30,000 secondary, DP2 A-T hidden triples at f = 0 / 0.05 / 0.18, the registered DR4 noise,
the DP2 A-D epoch model); the two estimators (E0 = the frozen DR4 gamma-hat; E1 = 66-month epoch veto +
radial/tangential joint fit); the additive calibration on an independent T_N f=0 ensemble; the pass rule
P1-P5; the blinding rule; the twins T1-T4; the controls C1-C7; and the words.

The run chain, all MOCK, all in this folder:

1. `qw6_model.py` (pool 800,000 selected pairs, master 400,000; `QW6_MODEL.out`, `qw6_model_grid.npz`):
   the matched master and the post-veto model vectors L_b(gamma, f) and A_b(gamma, f) on 61 gamma nodes x
   8 model fractions x 2 footings, plus their finite-MC errors.
2. `qw6_run.py --stage calibration` (K = 20 per footing, seeds 9100+; `blind_calibration.json`).
3. `qw6_run.py --stage primary` (K = 40 per cell, 12 cells; `blind_outputs.json`, sha256 5987527319deac2e).
4. `qw6_run.py --stage secondary` (K = 20 per cell, 8 cells at N = 30,000; `blind_secondary.json`).
5. `qw6_run.py --stage primary --variant no_aniso` (information-only fallback, K = 20 per cell;
   `blind_fallback.json`, `blind_calibration_noaniso.json`).
6. `qw6_compare.py` (run once, `QW6_COMPARE.out`, `QW6_D15_PROTOCOL_results.json`).
7. `qw6_controls.py` (`QW6_CONTROLS.out`) and `qw6_twins.py` (`QW6_TWINS.out`, `twins/`).

The calibration offsets are c = -0.0179 canonical / -0.0124 alt (E1, T_N f=0, K = 20;
sigma_cal = 0.0073 / 0.0066). E0 receives no offset: it is the frozen protocol exactly as registered.

## 2. The primary result, N = 7,416 (the registered DR4 catalogue's own size)

**E1 (frozen joint estimator), bias-corrected.** sigma_fit is the mean per-mock Delta-chi2 = 1 error;
sigma_sys = sqrt(sigma_cal^2 + max(0, sd^2 - sigma_fit^2)); sigma_b = sqrt(sigma_fit^2 + sigma_sys^2).

| footing | truth | f_triple | E1 mean | sd | bias | sigma_fit | sigma_sys | **sigma_b** |
|---|---|---|---|---|---|---|---|---|
| canonical | T_N | 0.00 | 0.9857 | 0.0340 | -0.0143 | 0.0307 | 0.0164 | 0.0348 |
| canonical | T_N | **0.05** | **0.9947** | 0.0363 | **-0.0053** | 0.0322 | 0.0182 | **0.0370** |
| canonical | T_N | 0.18 | 1.0096 | 0.0430 | +0.0096 | 0.0392 | 0.0190 | 0.0436 |
| canonical | T_M | 0.00 | 1.1378 | 0.0454 | -0.0236 | 0.0347 | 0.0302 | 0.0460 |
| canonical | T_M | **0.05** | **1.1554** | 0.0484 | **-0.0060** | 0.0393 | 0.0292 | **0.0490** |
| canonical | T_M | 0.18 | 1.1693 | 0.0542 | +0.0079 | 0.0414 | 0.0357 | 0.0547 |
| alt | T_N | 0.00 | 0.9856 | 0.0332 | -0.0144 | 0.0281 | 0.0188 | 0.0338 |
| alt | T_N | **0.05** | **0.9926** | 0.0336 | **-0.0074** | 0.0307 | 0.0152 | **0.0342** |
| alt | T_N | 0.18 | 0.9956 | 0.0416 | -0.0044 | 0.0396 | 0.0143 | 0.0421 |
| alt | T_M | 0.00 | 1.1623 | 0.0432 | -0.0294 | 0.0350 | 0.0261 | 0.0437 |
| alt | T_M | **0.05** | **1.1776** | 0.0567 | **-0.0141** | 0.0380 | 0.0427 | **0.0571** |
| alt | T_M | 0.18 | 1.2000 | 0.0569 | +0.0083 | 0.0449 | 0.0356 | 0.0573 |

**E0 (frozen DR4 estimator), the control, same mocks, no offset.**

| footing | truth | f_triple | E0 mean | sd | bias | E0 sigma_b |
|---|---|---|---|---|---|---|
| canonical | T_N | 0.00 | 0.9989 | 0.0384 | -0.0011 | 0.0384 |
| canonical | T_N | 0.05 | 1.0071 | 0.0381 | +0.0071 | 0.0381 |
| canonical | T_N | 0.18 | 1.0281 | 0.0454 | +0.0281 | 0.0454 |
| canonical | T_M | 0.00 | 1.1542 | 0.0361 | -0.0072 | 0.0389 |
| canonical | T_M | 0.05 | 1.1626 | 0.0419 | +0.0012 | 0.0419 |
| canonical | T_M | 0.18 | 1.1852 | 0.0367 | +0.0238 | 0.0420 |
| alt | T_N | 0.00 | 0.9980 | 0.0324 | -0.0020 | 0.0330 |
| alt | T_N | 0.05 | 1.0041 | 0.0400 | +0.0041 | 0.0400 |
| alt | T_N | 0.18 | 1.0194 | 0.0406 | +0.0194 | 0.0406 |
| alt | T_M | 0.00 | 1.1795 | 0.0401 | -0.0122 | 0.0401 |
| alt | T_M | 0.05 | 1.1910 | 0.0468 | -0.0007 | 0.0468 |
| alt | T_M | 0.18 | 1.2129 | 0.0327 | +0.0212 | 0.0416 |

Two readings of this table:

- **The registered estimator E0 is better on bias than the proposed E1.** On the matched DR4-like mocks E0
  is Newton-unbiased at f=0 (-0.0011 / -0.0020) and reads the MOND truth at +0.0012 / -0.0007 at 5%
  triples; E1's calibration removes most but not all of its mock offset and leaves -0.0053 / -0.0074
  (Newton 5%) and -0.0060 / -0.0141 (MOND 5%) — outside the frozen +-0.005 in three of four cells.
- **Neither estimator is precise enough at this N.** Every sigma_b in both tables is 0.033-0.057. The best
  cell anywhere is E1 alt Newton 5% at 0.0342; the target is 0.020.

## 3. The pass rule, per footing, at f_triple = 0.05

| test | canonical | alt |
|---|---|---|
| P1 \|bias_Newton\| <= 0.005 | **FAIL** (0.0053) | **FAIL** (0.0074) |
| P2 sigma_b_Newton <= 0.020 | **FAIL** (0.0370) | **FAIL** (0.0342) |
| P3 \|bias_MOND\| <= 0.005 | **FAIL** (0.0060) | **FAIL** (0.0141) |
| P4 (mean_MOND - 1)/sigma_b >= 3 | PASS (3.17) | PASS (3.11) |
| P5 guards (f-hat edges, gamma edges) | **FAIL** (f-edge 25% > 10%) | **FAIL** (f-edge 23% > 10%) |

**Word: NOT REACHABLE.** The protocol is not frozen for DR5. P4 passing is not a rescue: the MOND boost is
large (0.16), so a 3-sigma_b separation survives even a 0.05 sigma_b measurement; the target's content is
P1/P2/P3, and all three fail.

## 4. The secondary row, N = 30,000 (information only, never the pass rule)

| footing | truth | f | mean | sd | bias | sigma_fit | sigma_b |
|---|---|---|---|---|---|---|---|
| canonical | T_N | 0.00 | 1.0079 | 0.0187 | +0.0079 | 0.0167 | 0.0201 |
| canonical | T_N | 0.05 | 1.0135 | 0.0234 | +0.0135 | 0.0170 | 0.0245 |
| canonical | T_M | 0.00 | 1.1677 | 0.0210 | +0.0063 | 0.0161 | 0.0223 |
| canonical | T_M | 0.05 | 1.1621 | 0.0318 | +0.0007 | 0.0184 | 0.0327 |
| alt | T_N | 0.00 | 1.0010 | 0.0167 | +0.0010 | 0.0138 | 0.0179 |
| alt | T_N | 0.05 | 1.0000 | 0.0248 | +0.0000 | 0.0161 | 0.0257 |
| alt | T_M | 0.00 | 1.1857 | 0.0238 | -0.0060 | 0.0189 | 0.0247 |
| alt | T_M | 0.05 | 1.1842 | 0.0415 | -0.0075 | 0.0197 | 0.0420 |

At 4x the DR4-like sample the statistical term falls to 0.014-0.020, and the alt Newton f=0 cell reaches
0.0179 — but the pass cell (f = 0.05) stays at 0.0245-0.0257, above 0.020, and the MOND 5% cells at
0.033-0.042. Tripling the sample further would bring the Newton 5% statistical term to ~0.014-0.015, but
the mock-to-mock excess (sigma_sys 0.010-0.015) would keep sigma_b near or above 0.020. The required
N for the statistical part alone at fixed sigma_sys is 41,222 (alt) / 113,062 (canonical) — an
order-of-magnitude extrapolation from 7,416 that assumes the excess does not shrink, so it is an upper
bound; the honest statement is **N >= 30,000-40,000 and a bias-free level estimator** are jointly needed.

## 5. The blocker, named

**B1. The statistical floor at the DR4-like N is already above the target.** The registered DR4 catalogue
has 7,416 pairs, median separation 4.08 kAU, and only 11.2% at s > 11 kAU (the deep regime where the EFE
boost approaches gamma_inf). The frozen estimator's sigma_fit on these mocks is 0.028-0.045; E1's is
0.028-0.045. No reweighting, veto or anisotropy term can manufacture pairs that the sample does not have:
sigma_b = 0.034-0.057 at N = 7,416 versus the 0.020 target. The target needs at least 2-3x more
deep-regime pairs; the DP2 forecast's DR4 central N (8,039) is not enough either.

**B2. The radial/tangential anisotropy carries no leading-order gamma information.** Under the registered
boost model a pair's 3-D relative velocity is multiplied by gamma(y); both sky components scale together,
so the pair-frame ratio A = (S_par - S_perp)/(S_par + S_perp) is invariant per pair. Control C6 confirms it
at the model level: A(gamma=1.1614) - A(gamma=1.0) is <= 0.0006 (canonical) and <= 0.0005 (alt) in every
fitted bin (bins 1-7). The only non-zero response is in bin 0 (the widest separations), 0.0213 / 0.0100,
an artefact of the frozen vtilde < 6 cap; that bin holds 1-2 mock pairs at N = 7,416 and is dropped by
MINBIN = 80. The measured T_M - T_N difference in the fitted bins is +-0.01, i.e. noise. So the anisotropy
cannot be the systematic-floor breaker: its information about gamma is zero, not merely small.

**B3. The joint (gamma, f) fit inherits a degeneracy and biases gamma.** Because A has no gamma
information, f is constrained only by the weak shape of the triple contamination across the y bins. The
fit lets f float and pays for it in gamma: E1's mock offset is -0.0143 on Newton f=0 (raw -0.032 before
calibration) and -0.0236 to -0.0294 on MOND f=0, versus E0's -0.0011 to -0.0122. The level-only fallback
(no anisotropy term, same veto, own calibration) improves the Newton bias to +0.0019 / -0.0028 at 5%
triples but keeps sigma_b 0.038, so removing the anisotropy does not rescue the precision. f-hat itself
tracks the true fraction only coarsely: mean 0.081-0.104 at f=0, 0.093-0.116 at f=0.05, 0.194-0.214 at
f=0.18, with sd 0.07-0.11 and 23-42% of fits at the f-grid edges (P5 fails).

**B4. The epoch veto removes the wrong half of the triples.** It reproduces the registered DP2 A-D Dphys
model on the mocks (C3: removed fractions 0.0272 / 0.0547 / 0.1054 at f = 0.05 / 0.10 / 0.20 against the
committed 0.026 / 0.051 / 0.102), and removes 51.3-51.7% of the injected triples at every fraction. But
the removal is biased toward short periods: S = alpha(beta a_in plx) for P <= T and
alpha(1 - cos(pi T/P)) for P > T, so a long-period, low-q companion produces no resolved epoch signal
while its baseline-averaged photocentre kick still inflates vtilde. DP2's own audit says this in terms
("removes mostly compact, short-period companions ... the wide, long-period companions that do inflate
vtilde escape detection"). The residual contamination is visible: E1's Newton f=0.18 bias is +0.0096 /
-0.0044, E0's is +0.0281 / +0.0194, and the level-only fallback's +0.0069 / +0.0002. The veto lowers the
slope but does not zero it.

**B5. The pass rule's bias tolerance sits below its own calibration noise.** sigma_cal = 0.0073
(canonical) / 0.0066 (alt) with K_cal = 20 — larger than the 0.005 bias tolerance of P1/P3. Even a
perfectly unbiased estimator would fluctuate by more than 0.005 between the calibration ensemble and the
validation ensemble; the observed E1 Newton f=0 residuals (-0.0143 / -0.0144) are exactly this effect
plus the estimator offset. A pass rule at 0.005 requires a calibration ensemble of order 10x larger
(sigma_cal ~ 0.0023) and an estimator with no f-gamma degeneracy.

**B6. The record's own sigma_b convention cannot go below 0.020.** The registered recipe is
sigma_sys(b) = max(0.020, 0.5 x spread) and sigma_b = hypot(sigma_fit, sigma_sys). The (a) = 0.020 term is
a hard analysis floor: sigma_b > 0.020 for any non-zero statistical error, with equality only in the limit
sigma_fit -> 0. "Break the 0.0412 floor to <= 0.020" is therefore not an estimator task alone; it requires
redefining the (a) term, which is a criteria change and the owner's decision. On the lane's own sigma_b
definition (calibration plus excess scatter, no (a) floor) the question is well posed and the answer is
still B1: 0.034-0.057 at N = 7,416.

## 6. The anisotropy, measured

Per-bin A_b (mean over the 40 mocks, f = 0; NaN where the bin is below MINBIN at this N), canonical:

| | bin 0 | bin 1 | bin 2 | bin 3 | bin 4 | bin 5 | bin 6 | bin 7 |
|---|---|---|---|---|---|---|---|---|
| T_N | - | - | -0.0316 | +0.0015 | -0.0006 | +0.0027 | +0.0007 | -0.0079 |
| T_M | - | - | -0.0195 | -0.0013 | +0.0036 | +0.0021 | -0.0002 | -0.0033 |
| T_M - T_N | - | - | +0.0120 | -0.0028 | +0.0042 | -0.0006 | -0.0009 | +0.0045 |

Alt: T_N [-, -0.0370, -0.0178, +0.0035, -0.0007, +0.0019, -0.0029, -0.0043];
T_M [-, -0.0439, -0.0071, +0.0017, +0.0020, +0.0005, -0.0018, -0.0011];
difference max |d| 0.0106.

The scale-boost invariance is exact per pair; the table's differences are the finite-mock noise (the
per-bin bootstrap error is 0.02-0.04 per mock, so the mean over 40 has SE 0.003-0.006, and the observed
0.012 in bin 2 canonical is a 2-4 sigma draw). It is not a signal: the model itself moves by <= 0.0006 in
those bins (C6 substance). The anisotropy is a contamination diagnostic at best, and at this N its
contamination response is smaller than its noise.

## 7. Twins and controls

**Twins** (`QW6_TWINS.out`, `twins/twins_results.json`; K = 8 per cell, each with its own calibration):
T1 NO-VETO bites on both footings (Newton f=0.18 bias +0.0314 / +0.0252 against the +-0.005 invariant);
T2 NO-ANISO bites on both footings on bias (-0.0097 / -0.0074; f-hat 0.090 / 0.075 stays inside the
+-0.10 f invariant); T3 UNBOUNDED-PRIOR bites on both footings on bias (-0.0117 / -0.0069; no f-hat
above 0.30); T4 SIGN-FLIP **bites on canonical (-0.0102) and DOES NOT BITE on alt (-0.0006)**. The
sign-flip twin's alt non-bite is the honest counterpart of B2: the anisotropy's contribution is so small
that flipping its sign does not move the alt fit beyond the invariant. DEPARTURES.md records it; the
criteria's expectation that the anisotropy is load-bearing is wrong on the alt footing.

**Controls** (`QW6_CONTROLS.out`, `twins/controls_results.json`): C1 known answer PASS (E0 on a pure
generator N = 30,000 T_N sky: mean 1.0006 +- 0.0037 vs CFG943 A0's 1.0037, tol 0.0113); C2 generator
identity PASS (10 frozen fields byte-identical); C3 veto calibration PASS; C4 determinism PASS; C5
stored-sample statistics PASS (s deciles max rel 0.003, M_tot 0.039, d 0.013); C7 degenerate input PASS.
**C6 FAILS its letter**: max |A(gamma=1.1614) - A(gamma=1.0)| = 0.0213 canonical / 0.0100 alt, entirely in
bin 0 (the widest separations, 1-2 data pairs at this N, dropped by MINBIN); in the fitted bins 1-7 the
same quantity is <= 0.0006 / <= 0.0005. The frozen 0.003 tolerance did not anticipate the cap-induced
shift in the widest bin. The lane reports the control failure as a departure; it does not repair it.

## 8. Blinding, departures, files

The blinding rule was followed for the final ensembles: `qw6_run.py --blind` writes per-mock estimates
with no truth label, and `qw6_compare.py` was run once after the blind files existed. One breach is
disclosed in DEPARTURES.md: development runs at K = 2-5 used the same seeds k = 0-4 that are inside the
final ensembles, and their recovered values were inspected while debugging the model grid and the joint
fit. The criteria and pass rule were frozen before those runs; no threshold or estimator definition was
changed after them, and the final K = 40 means agree with the development previews (E1 biased low,
sigma_b ~ 0.03).

Files: `FROZEN_CRITERIA.md`, this `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`; `qw6_common.py`,
`qw6_model.py`, `qw6_run.py`, `qw6_compare.py`, `qw6_twins.py`, `qw6_controls.py`; `qw6_model_grid.npz`;
`QW6_MODEL.out`, `QW6_RUN_*.out`, `QW6_COMPARE.out`, `QW6_TWINS.out`, `QW6_CONTROLS.out`;
`blind_outputs.json`, `blind_calibration.json`, `blind_secondary.json`, `blind_fallback.json`,
`blind_calibration_noaniso.json`, `blind_known.json`; `QW6_D15_PROTOCOL_results.json`; `twins/` (twin and
calibration JSONs, `twins_results.json`, `controls_results.json`); `_scratch/` (pool cache, untracked).

Reproduction order (from this folder, no network):
`python3 -B qw6_model.py --pool 800000 --master 400000` ->
`python3 -B qw6_run.py --stage calibration` -> `--stage primary` -> `--stage secondary` ->
`python3 -B qw6_compare.py` -> `python3 -B qw6_controls.py` -> `python3 -B qw6_twins.py`.
(`qw6_common.load_or_build_pool` caches the 800,000-pair pool and the per-row candidate lists under
`_scratch/`, guarded by the frozen-file hashes; a fresh clone rebuilds them.)

## 9. Remaining open steps, named

1. **A DR5-like sample of at least 30,000-40,000 pairs with the same 2-30 kAU selection**, or a selection
   that raises the deep-regime fraction above the stored catalogue's 11.2% at s > 11 kAU. Only then does
   the statistical term reach the 0.020 neighbourhood (section 4).
2. **An estimator with no f-gamma degeneracy**: the level-only fallback has the smaller bias; the next
   step is a contamination prior from real epoch astrometry or a lower-dimensional nuisance, not a
   free-fraction joint fit.
3. **A calibrated long-period, low-q companion model.** The DP2 A-D epoch model cannot see the triples
   that carry the kick (B4). Real 66-month epoch astrometry or NSS orbital columns for a calibration
   subset are the missing datum; without them the residual triple systematic is a prior, not a
   measurement.
4. **The record's (a) = 0.020 sigma_sys floor** is the owner's criteria question (B6). A target stated
   as "<= 0.020" is the floor itself; a target stated as "< 0.020" needs the floor redefined.
5. **A wider dynamic range for the anisotropy**: the pair-frame A is scale-blind by construction; the only
   anisotropy with a registered signal is the external-field split (Amendment 20/Route A), whose projected
   observable split is 0.04-0.05 and needs N ~ 2e5 for 3 sigma (the record's own power note). It is not a
   floor-breaker at DR4/DR5 sizes either.
6. **The five-mock development disclosure** (section 8): if the owner wants a strictly blind re-run, the
   validation seeds should exclude k = 0-4, which is a new frozen-criteria file.

________________
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
