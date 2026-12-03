# DR4HIS2 FROZEN CRITERIA: every wide-binary prediction of the record, on every DR4 measurement now available

Written 2026-12-03 and committed alone, before any script of this lane exists and before DR4HIS1's scorer is run on any
new input. **POST HOC, information only.** No registered word changes: the 250 pc labels and DR4CS1's registered word stay
UNDECIDED on both footings. A row's word printed on a post hoc input is information and is labelled so beside it. Nothing
here says data confirm, support, rule out or close anything. Nothing is adopted. kappa = 1/2 and 5.41 FITTED. Footings
(canonical a0 9.36e-11, alt 1.13e-10) are never pooled. Rule 6 stays ADOPTED.

The owner's question: "which of my theories is close to the result?" It is answered with the record's own rows and rules
(DR4HIS1, `closure_2026_12_02/DR4HIS1_every_prediction_tested/`), without new rules.

## 0. Disclosure

Every measurement used here was seen before this file was written: the registered 250 pc result, DR4CS1's result, DR4UG1,
DR4BF1, DR4UX1, DR4SR1 and DR4HIS1's own scored rows. The choices below (which number of each lane enters, which reference,
which error) were made knowing those numbers. The lane adds no measurement; it re-reads committed numbers.

## 1. Code used unchanged

DR4HIS1's `wb_score.py` and `wb_h2.py` (commit b7e2489554) and `wb_rows_meta.py`, imported read-only; not edited. The
class A rule functions (`score_P0`, `score_P3`, `score_P4`, `score_armC` for P5 and P8, `score_P6`, `score_S5`) are called
with each input set's numbers in the `FIT` structure they already read (gamma-hat `g`, error `sf`, `kappa`). Class B rows
(P1, P2, S4's gamma part, S7's pooled bracket, S8's pooled band) are computed with the same arithmetic as `wb_score.main`
(difference over the input's error). DR4HIS1's `main` is run only for twin T1, with its output folder redirected in memory
to session scratch (nothing is written into DR4HIS1's folder).

## 2. The four input sets (per footing; never pooled)

| set | source (commit) | gamma used by the rules | error `sf` | kappa |
|---|---|---|---|---|
| M1 registered 250 pc (DR4HIS1's original) | `release_2026_12_02/pipeline_dr4_fitlines.out`, via `wb_rows_dr4.json` (0fb44920e2) | 1.1375 / 1.1575 | sigma_fit 0.0475 / 0.0487 | 0.9932 / 0.9872 |
| M2 shell (DR4CS1 registered R sample, 13,111 pairs) | `DR4CS1_shell_250_500pc/post_build/out/S8/cs1_score.out` and `RESULT.md` (759cafe085) | raw 1.0525 / 1.0450; Newton-referenced rows see below | sigma_fit 0.0300 / 0.0287 | 1.0671 / 1.0688 |
| M3 combined (DR4UG1 headline (iv), all 20,527 pairs) | `DR4UG1_combined_gamma_empirical_error/ug1_result.json` `head` (e6432f718f; RESULT 9f65a55381) | gamma-equivalent 1 + Delta = 1.1087 / 1.1022 | empirical 0.0468 / 0.0372 | not defined (a random-effects mean of 8 fits) |
| M4 brightest third (DR4BF1 combined A_0 headline) | `DR4BF1_bright_versus_faint_pairs/bf1_result.json` `head.comb` (db60621e36; RESULT 6ec67345be) | gamma-equivalent 1 + Delta = 1.0334 / 1.0489 | 0.0396 / 0.0429 | not defined (inverse-variance mean of two fits) |

**M2 and its own Newton reference.** DR4CS1's conditioned Newton reference is gamma_N = 0.9793 / 0.9788. Every class A rule
is run twice on M2: (M2-raw) the raw gamma-hat, and (M2-ref) the gamma-equivalent 1 + (gamma-hat - gamma_N) = 1.0732 /
1.0662, which reads every target as a boost over the shell's own Newton reference. The word reported for rows whose rule
compares with Newton (P0, P5, P8, P1's gated band, S1, S2-screened) is the M2-ref word; for the other rows it is the
M2-raw word. Both are printed. For P0, whose rule mixes Newton and non-Newton hypotheses, the M2-ref call reads every
hypothesis against gamma_N; this is said beside it.

**M3 and M4 are already in Delta space** (gamma-hat minus each subset's conditioned Newton reference). The rules see 1 +
Delta. The rules add their own frozen sigma_sys 0.02 to `sf` where they do; on M3 the empirical error already holds
sub-sample scatter, so this double-counts some systematic (conservative; stated beside the words).

**Stability requirements (section 1.5), where a row's rule calls them.** M1: DR4HIS1's own reading of the O12 / O12r files
(unchanged). M2: the kappa requirement is applied with the shell's kappa (1.067 / 1.069, outside [0.95, 1.05], so any
row that calls the requirements reads "systematic-limited, no verdict"); the shell's ladder file (`s8_ladder.json`) is a
different format and is not read. M3, M4: kappa and ladder are not defined, so the requirements are NOT EVALUABLE and a
'falsified' word cannot complete (the stability object passed carries fail = False and the missing items named). If a
rule on M3 or M4 needs kappa as a value (P3 in band), the row prints NOT EVALUABLE.

**Rows NOT EVALUABLE on M2-M4, with the reason:** P7 (needs the parallel / perpendicular direction split of the frozen
pipeline on that sample); W4 (needs a frozen O15 label, per-bin r_b of that sample on DR4BR1's bins and an NSS-off rung);
P9 / S6's R part (once-only R statistic, needs orbital-phase data of that sample); S4's Q part (needs the per-pair
catalogue in the registered format); S7's binned half and S8's level per bin (taken up in section 3 instead); S2 / S3 / W1
/ W2 / W8 (chain rows, read only on M1, never rescored). Class C and D rows stay as DR4HIS1 classed them. **S12 (gemini38,
owner quarantine) is listed as NOT A REGISTRATION and is not scored or ranked.** The quarantined exercise behind it is not
read.

## 3. Binned profiles against the measured r_b by bin (information, no words)

Profiles (gamma_v(s); the boost multiplies the relative velocity, as in DR4SR1's mocks, so r_b excess ~ gamma - 1):
- **G018t**: G018 table 1.0020, 1.0134, 1.0287, 1.0386, 1.0440, 1.0467 on 1-3-6-10-15-22-30 kAU; 1 below 1 kAU (DR4SR1's
  definition).
- **G018r**: G018's reading paragraph, 1.06 at 1-3 kAU rising linearly in log s (bin centres) to 1.105 at 22-30 kAU
  (DR4SR1's definition).
- **S8lo / S8hi**: falsifier-matrix row 1 plateau 1.047 / 1.11 for s >= 7.4 kAU, 1 below (DR4SR1's definition).
- **E6E7** (deepseek, NOT A REGISTRATION; one information sentence by decision 11-15b Q7): this lane's reading, stated:
  gamma(s) = 1 + 0.047 min(s, 7.435 kAU) / 7.435 kAU (G088's cloud mass grows about linearly in s below the EFE cap,
  scaled to E6's 1.047 top; flat above the cap, E7's break; it gives 1.0019 at 0.3 kAU, E6's 1.002 start).
- N (no rise) printed beside them.

Data, 12 bins 0.3-30 kAU (DR4SX1 edges 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5, 7, 10, 15, 20, 30):
- U (250 pc, 23,524 pairs): Delta and covariance C["H0"] from `DR4SR1_slight_rise_templates/sr1_results.json` `table`
  (0c1a5f2ec3).
- V (250-500 pc, 27,418 pairs): Delta_V from `DR4UX1_union_rise_with_separation/ux1_results.json` (da1be9a19c); covariance
  Cboot_V + diag(max(sigma_V^2 - sig_meas^2, 0)) (the Newton-mock term enters on the diagonal only; UX1 did not commit
  its mock skies).
- Combined: joint fit, one shared amplitude A, one flat offset per sample, block-diagonal covariance (DR4UX1's fit_joint
  form).

Templates: r_b template per bin = mean of gamma(s) - 1 over s log-uniform within the bin (analytic). Fits (DR4SR1 form
(i), generalised least squares): chi2 for N (offset only); chi2 at A = 1 (offset free); A +- sigma_A and chi2 with A free.
No words: DR4SR1's words need calibrated p from mock skies, which this lane does not build. Checks: (K1) the analytic
templates against DR4SR1's mock-forward templates on U (G018t, G018r, S8lo, S8hi) and DR4UX1's G018t on V, max absolute
difference printed; (K2) with DR4SR1's own mock templates and its own C[h], this lane's fitter reproduces DR4SR1's U
amplitudes (G018t 1.17 +- 0.49, G018r 0.27 +- 0.15, S8lo 0.71 +- 0.42, S8hi 0.31 +- 0.18) to 0.01; (K3) with DR4UX1's
mock G018t shapes, the joint fit is printed beside DR4UX1's 1.53 +- 0.31 (difference expected from the diagonal-only mock
term; tolerance 0.15, information).

`deepseek_push/dr4_scorer.py` stays NOT RUN: its RIDGE input is rows of (P_yr, s_kAU, gamma_v) per pair, and no DR4
catalogue of the record carries per-pair orbital periods (the P-s ridge and the E7 break in the period-separation diagram
need them).

## 4. Ranking (one table per footing)

Every prediction with a number (list frozen here; status from DR4HIS1's rows):

| key | value canonical / alt | status |
|---|---|---|
| P0-N, P0-MI, P0-MG, P0-MOND | 1.00; 1.09 (band 1.05-1.10, point used); 1.137; 1.33 | SUPERSEDED (targets) |
| P1-gated | 1.0004-1.0006 | WITHDRAWN |
| P2-a2, P2-RA, P2-MG1, P2-MG2 | 1.0310; 1.1582; 1.2139; 1.2592 (both footings, as DR4HIS1 compares them) | SUPERSEDED |
| P3 Arm A | 1.1614-1.1814 / 1.1917-1.2267 | IN FORCE (row or information, no verdict weight) |
| P4 Arm B | 0.9975-1.0025 | IN FORCE (row or information, no verdict weight) |
| P5 Arm C | 1.000 | IN FORCE as information (DR4OC1 v1.1 lists it retired) |
| P6 chain | 1.000-1.0725 / 1.000-1.0900 | IN FORCE (row or information, no verdict weight) |
| P8 settling | 1.000 | IN FORCE as information |
| S1 v3s screened | 1.0000 | IN FORCE (headline; read only, never rescored) |
| S2 law-first anchor | 1.1614 / 1.1917 | IN FORCE (headline; read only, never rescored) |
| S4 CW1 N, PQ, LOC3, LOC1, E55, HALF | 1.002/1.010, 1.149/1.208, 0.986/0.981, 0.989/0.979, 1.214/1.276, 1.219/1.266 | IN FORCE (information) |
| S5 FN6 points | the seal's gamma_inf per point (3 canonical, 9 alt) | IN FORCE (description, not adopted) |
| S6 CFG740 envelope | 1.000-1.0009 | IN FORCE (scored only through R) |
| S7 G018 bracket at 20 kAU | 1.095-1.111 | IN FORCE (information row) |
| S8 plateau | 1.047-1.11 | IN FORCE (information row) |
| S10 E6 | 1.047 | NOT A REGISTRATION (information sentence) |
| W4 BL | 1.1875-1.1950 / 1.2375-1.2425 | IN FORCE (branch name never a verdict) |
| S12 gemini38 | listed only | NOT A REGISTRATION (owner quarantine): not scored, not ranked |

Distance from each measurement m (M1 to M4): d = (m - p) / sigma_m for a point; for a band, 0 inside, else (m - nearest
edge) / sigma_m. sigma_m is the measurement's own headline error: M1 the registered total sigma_b 0.0629 / 0.0572 (O15);
M2 the registered sigma_tot 0.0365 / 0.0405 (recipe b), with m = the M2-ref gamma-equivalent; M3 0.0468 / 0.0372; M4
0.0396 / 0.0429. Targets are as printed in each row; S4 and S5 values are through-the-pipeline numbers (their Newton is
1.002 / 1.010 and 0.9919 / 0.9794), so their distances carry an offset of up to about 0.02 between conventions; said
beside the table. Rows are ordered by |d| from M3 (combined). Each row carries its rule word on each input where the rule
applies (POST HOC beside every word on M2-M4).

Plain-language lists: (a) rows with |d| <= 1 for all four measurements; (b) rows with |d| >= 3 for at least two; (c) rows
that cannot be told apart: pairs of rows whose distances differ by less than 1 on every measurement, reported as groups.

## 5. Twins and checks

- **T1** DR4HIS1's `main` on its original inputs (outputs redirected to session scratch) gives a `results` and `fit` block
  identical to the committed `wb_rows_dr4.json` (JSON-normalised equality). PASS iff identical.
- **T2** planted inputs through the same rule calls, expected codes fixed here: (i) g 1.25, sf 0.03, kappa 1.00, ladder not
  available: P0 GUARD, P3 GUARD, P4 KILLED, P5 GUARD, P8 GUARD, P6 GUARD. (ii) g 0.90, sf 0.02, kappa 1.00, ladder not
  available: P0 code contains "1:STAB-NOT-EVALUABLE", P3 FALSIFIED, P4 NOT-KILLED, P5 and P8 DISFAVORED-SUB, P6
  CONSISTENT. PASS iff every expected code appears.
- **T3** a mutated rule: `wb_score.TWIN` set True in memory (Arm B's kill inequality reversed); H2 (wb_h2's independent
  rule functions, applied to the same input numbers) must report a disagreement on P4 on M1. PASS iff caught.
- **H2** on every input set (M1, M2-raw, M2-ref, M3, M4, both footings): wb_h2's `_p0`, `_armA`, `_armc`, `_chain`,
  `_fn6` and Arm B's line reproduce every class A code. PASS iff all agree.

## 6. Outputs

`his2_score.py`, `his2_score.out`, `his2_results.json`, then `RESULT.md` leading with the ranking tables and the
plain-language section. Later changes go in `DEPARTURES.md` (append-only). Commits: this file alone; then code and outputs;
then the result. No network; no new data; read-only outside this folder; compute `nice -n 17 python3 -I -B`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
