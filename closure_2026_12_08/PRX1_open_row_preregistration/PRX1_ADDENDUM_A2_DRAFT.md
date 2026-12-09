# PRX1 addendum A2 (DRAFT, NOT ADOPTED): RAW2's raw-astrometry estimator co-registered for D15

**Status: DRAFT. Not adopted. Binds nothing until Carl adopts it by a dated decision.** Written 2026-12-09 on Carl's
words "Freeze DR5 pipeline", before any Gaia DR5 data exist on the record; nothing from DR5 was fetched or looked up
(not even its date). It edits neither PRX1's adopted text (`PREREG_OPEN_ROWS.md`, fb44915e6e; adopted 12-09b,
a070413518) nor addendum A1 (4dc4ae0514) nor the frozen Gaia DR4 pre-registration. Adopts no theory and changes no gate
word. kappa = 1/2 and 5.41 FITTED. Footings never pooled.

## 0. What this does and does not do

- **Does:** freezes RAW2's pipeline (`closure_2026_12_09/RAW2_g2_raw_gaia/`, result cc65903a71) as a **co-registered
  estimator** for D15 (PRX1 section 2 (a): the frozen builder and cuts, 2-30 kAU, |b| > 15 deg, G < 17, the registered
  cut list, applied to the first Gaia release after DR4). Its labels for G15 and G2 are printed **beside** the
  registered estimator's, per footing.
- **Does not:** replace the registered estimator. Under Carl's decision 12-09b item 5 the frozen pipeline (sha256
  7c884e0e...) and `dr4_outcome_map.py` stay primary, with EBM2's tail-clipped version printed beside as the registered
  secondary. Which estimator decides when the two disagree is **Carl's choice** (section 6); until he picks, the
  registered estimator decides (rule ER) and RAW2 is information.
- Unchanged: G2-R (Carl's 12-09b item 2) applies to whichever label decides; the anchors, k, the Newton-side wording
  ("v3s survives", never "confirmed"), and the registered DR4 label (UNDECIDED, frozen, not re-read).

Why now: on DR4 the two estimators read the same registered 7,415 pairs 0.12 apart (registered 1.1375 / 1.1575; RAW2's
F14 1.0190 / 1.0379). A disagreement on D15 is therefore likely, and the rule for it must exist before D15 does.

## 1. Code frozen (commit cc65903a71; folder unchanged at the HEAD this file was written on)

| file | sha256 | git blob |
|---|---|---|
| `raw2_lib.py` | 83831f09616e361ff9a5f9d6d8db3d33f777f64755041995707e7fc9c7599143 | 16a676670719 |
| `raw2_build.py` | 4bd396ab6f8d98483edafc333c3bb5f086de2f2925fe09f54a4b2361423b07c3 | ead4e9cd1bb1 |
| `raw2_fetch.py` | 0c42d1141faf69d1d2cf988932768056347b4de9c1bf557aff682c1a1990bda1 | f0001171a3a8 |
| `raw2_fit.py` | 44257a29e7aee896fca373b201ae9c81911b2f44ba435ee22e899c0f74ba5dcb | 60f7bbf5ff65 |
| `raw2_report.py` | aec0da781ab758f4fe9b598c3d6771ac85a8a377ebc3e5a2165c28c99a651ab6 | 108d03693b9e |
| `run_all.sh` | 1fdfac295045fcb25c88c64b8e560b9fc7c66ad1b20f61a00493adbb87c77d63 | 0e2fdde9885b |
| `FROZEN_CRITERIA.md` | 098741909ff94cd3d41996c250153f6d58e2e6b303d7377e4eeecfe935edbee2 | 160a5c986720 |
| `DEPARTURES.md` (D1-D4) | 94be7c81c419a275b92080998962f9392442c6e0b9732de3dee2c542338535ed | 65abdb7f8aaf |
| `ASSUMPTIONS_LEDGER.md` | b0e01c44c99aafee8caabe5b57c37b11409d2baa40742369e30fd567812d585f | 2316c3efa1e1 |
| R0's query `dr4_push_2026_11_05/.../release_2026_12_02/G3_queries.adql` | aca2be02b7d20bcbe9565dc87af3056b50767f91dbc372a65d411d67d55efc2b | (f1e9d9db8d) |

DR4 outputs these reproduce (section 7): `raw2_build.json` b218e2ed..., `raw2_result.json` 335f3a79...,
`raw2_words.out` 51c5a55c..., `runs/*.json` (78 files, cc65903a71).

What the pinned code fixes, by FROZEN_CRITERIA section (each read exactly as written there, with D1-D4 applied):

- **Star list (2.1):** G < 17, |b| > 15 deg, parallax > 4 mas, parallax / error >= 40, RUWE < 1.4 (NaN out),
  ipd_frac_multi_peak <= 2, not NSS-flagged (D3: ESA's `all_source_flags.non_single_star` > 0).
- **Perspective correction (2.2):** exact 3-D relative velocity at the common distance, projected on the plane normal
  to the pair's mean direction; RV_sys the inverse-variance mean of available RVs, else 0 with sigma_RVsys 40 km/s.
- **Mass-luminosity relation (2.3, EXTERNAL, kept):** Banik+2024 eq. 6 cubic inverse at M_G, no extinction; total
  mass 0.464-4.31 Msun; slope swept beta = +-0.15 (S1, the dominant sigma_sys term on DR4); scale left to kappa.
- **Per-pair noise (2.4):** full 2x2 covariance from pm errors and pmra_pmdec_corr, the distance term from R1's
  parallax-pm correlations, and the RV_sys term for pairs without RV.
- **Pair search (2.5 + D1, D2):** 50 kAU candidate edge, depth-aware parallax test mirrored in the mocks (D1), isolation,
  cluster rule; G2 sample 2-30 kAU, P1 1-2 kAU.
- **Contamination model (2.6, 2.7 + D2):** chance alignments from eight shifted skies (0.5 deg, PA 0-315 by 45; a ninth
  at 22.5 deg for the controls), subtracted inside the likelihood; hidden companions with fraction f_trip FITTED in
  [0, 1], inner periods Raghavan+2010 log P ~ N(5.03, 2.28), removal by resolution (0.7") and by the RUWE wobble
  threshold; eccentricity slope alpha profiled on {0, 0.5, 1, 1.5, 2}; lambda measured from the pairs.
- **Estimator (2.8):** Poisson likelihood on (log y, v~) cells with the registered EDGES per footing; gamma_inf on
  0.85-1.45, kappa free in [0.85, 1.20]; K = 64 mocks per pair; seed 20261209.
- **P1 symmetry row (2.9):** NEWTON-CONSISTENT if |kappa_P1 - 1| <= 3 sigma_P1 + 0.05.
- **sigma_sys (3):** sqrt of the sum over S1, S2, S3, S4, S5, S6, S7, S8, S9, S11 of (half-range of gamma-hat over that
  nuisance's values including the primary)^2; sigma_b = sqrt(sigma_stat^2 + sigma_sys^2). Flips F1-F14 (section 4) are
  run and printed, not in sigma_sys.

## 2. Inputs on D15 and the only substitutions allowed

RAW2 needs no data of its own beyond what the registered D15 build already fetches:

- **R0:** the D15 `gaia_source` extract fetched for the registered builder by `G3_queries.adql` with only the table
  name changed (`gaiadr4.` -> the new release's prefix). Its sha256 is written to the D15 folder at fetch and replaces
  `SHA_R0` in `raw2_build.py`.
- **R1:** parallax-pm correlations for every RAW2 pair star, from the same release's `gaia_source` on ESA's TAP
  (`raw2_fetch.py`, phase "cov"; transport check against R0 unchanged: any relative difference > 1e-9 stops the run).
- **R2:** the same release's `all_source_flags.non_single_star` for every edge star (phase "nss"). If the new release
  publishes no such column, R2 is the registered NSS table placement of decision 2026-12-02 applied to the new
  release's tables, and that is written down before any pair velocity is read.
- **Registered pairs (for the F14 reading, RAW2-R below):** the registered builder's D15 pair list in place of
  `wide_binaries_dr4.csv`.

**Mechanical substitutions, the complete list** (each a one-line edit in a copy of the pinned files in the D15
folder, committed with the copy's sha256 before any DR5 velocity is read):

| # | where | DR4 value | D15 value |
|---|---|---|---|
| M1 | table prefix in `raw2_fetch.py` JOBS and the ADQL | `gaiadr4.` | the new release's prefix |
| M2 | `SHA_R0` in `raw2_build.py` | 2bc0ea72... | D15 R0's sha256 |
| M3 | registered pair list path in `raw2_fit.py` `registered_pairs()` | `wide_binaries_dr4.csv` | the D15 registered pair list |
| M4 | astrometric baseline T in `raw2_lib.py` (companion wobble, line 385; G-table error scale for F2, line 218) | 66 months | the new release's baseline in months, as stated in ESA's release documentation |
| M5 | per-transit error over sigma_parallax in `raw2_lib.py` line 392 | 5.9 | 5.9 x sqrt(T / 66 months) (fixed per-transit error, sigma_parallax proportional to T^-1/2) |
| M6 | paths of R0 and output folders | DR4 folders | D15 folders |

Everything else (cuts, grids, priors, sweeps, flips, K, seeds, anchors, EDGES, the 24-epoch least-squares kernel) is
unchanged. Any further change is a departure, written to the D15 folder's `DEPARTURES.md` with its reason; if it is
made after the first DR5 velocity is read, the frozen version's number stays RAW2's label (RAW2 run rule 8) and the
changed one is printed beside it.

**Two RAW2 readings on D15, per footing:**
- **RAW2-S (RAW2's label):** RAW2's own selection (section 1) on D15's raw rows, the full pipeline.
- **RAW2-R (printed beside, information):** the registered builder's D15 pairs through RAW2's estimator (flip F14),
  which separates selection from estimator.

## 3. Controls re-run on D15 (FROZEN_CRITERIA section 6, unchanged)

Built from D15's own selected pairs, chance pairs from D15's ninth shifted sky:
- **K1** planted Newton (alpha 1.2, f_trip 0.25), **K2** planted Arm A at the anchor, **K4** Newton with no companions
  or chance pairs: each |gamma-hat - truth| <= max(3 sigma_stat, 0.02). **K5** P1 planted kappa 1: |kappa_P1 - 1| <=
  max(3 sigma, 0.02).
- **K3** (alpha 1.8, f_trip 0.5): printed flag only.
- **MUTATE** (K1's mock fitted with companions off) must bite (gamma-hat - 1 >= 3 sigma_stat), else the flag "companion
  term has no bite at f_trip 0.25".
- A footing whose K1, K2, K4 or K5 fails reads **RAW2 NOT EVALUABLE (Kx)** (NE in section 5).
- **Control-offset check (new here, information on DR4, used only by rule EC):** the mean of truth minus recovered over
  K1-K4 is added to gamma-hat and the label recomputed with the same sigma_b. On DR4 this undid RAW2's alt
  LAW_FIRST_EXCLUDED (controls read low by 0.021-0.031 in all eight cells). Under rule EC a RAW2 label whose
  offset-corrected label differs counts as NONE.

## 4. Anchors, k and the label rule

RAW2's own frozen rule (FROZEN_CRITERIA section 5) is **the same** as PRX1 section 2: anchors 1.1614 (canonical) and
1.1917 (alt), **k = 3**. LAW_FIRST_EXCLUDED if anchor - gamma-hat >= 3 sigma_b; SCREENED_EXCLUDED if gamma-hat - 1 >=
3 sigma_b; BOTH_EXCLUDED if both; UNDECIDED otherwise; NO VERDICT if gamma-hat > 1.23 or gamma-hat <= 1 - 3 sigma_b.

Differences from the registered map, kept as frozen (disclosed, not harmonised): RAW2's rule has no sigma_sys(b) gate
(registered: 0.048 / 0.058) and no robustness-definition test ((a), (e), (g2)); RAW2's sigma_sys comes from its own
S-set. Its robustness is instead the per-assumption table (FROZEN_CRITERIA section 7: MOVES THE WORD, CREDIBLE / NOT
CREDIBLE via P1), printed in full, and, under rule EC only, the control-offset check of section 3.

What RAW2 needs on D15 (sigma_sys held at its DR4 value, sigma_stat scaled as N^-1/2 from DR4's 9,625 pairs, an
assumption): a label wherever gamma-hat lands (sigma_b <= (anchor - 1)/6 = 0.0269 / 0.0320) needs about 4.1 x / 1.2 x
DR4's pairs; a label if the truth is Newton or the anchor (sigma_b <= 0.0538 / 0.0639) is met at DR4's size. Unlike the
registered estimator (canonical sigma_sys(b) 0.0412 > 0.0269), RAW2's canonical floor (0.0242) does not forbid closing
the band.

## 5. Outcome table per footing (G15 and G2, form B; both estimators printed side by side)

Sides: **Newton** = LAW_FIRST_EXCLUDED; **boost** = SCREENED_EXCLUDED or BOTH_EXCLUDED; **none** = UNDECIDED, guard,
sub-Newton, gate, robustness; **NE** = RAW2 NOT EVALUABLE. G2 uses Carl's adopted G2-R. Like for like: LCDM predicts
1.000.

| registered label | RAW2-S label | G15 / G2 by registered (in force, ER) | G15 / G2 by RAW2 (beside) | flag |
|---|---|---|---|---|
| Newton | Newton | PASSES / RETIRED (BOTH PASS / RETIRED) | PASSES / RETIRED | |
| Newton | none | PASSES / RETIRED | CBD / FAILS | ESTIMATORS DISAGREE |
| Newton | boost | PASSES / RETIRED | FAILS / FAILS | ESTIMATORS DISAGREE |
| none | Newton | CBD / FAILS (SHARED NOT DECIDED / SHARED FAIL) | PASSES / RETIRED | ESTIMATORS DISAGREE |
| none | none | CBD / FAILS | CBD / FAILS | |
| none | boost | CBD / FAILS | FAILS / FAILS | ESTIMATORS DISAGREE |
| boost | Newton | FAILS / FAILS (SHARED FAIL / SHARED FAIL) | PASSES / RETIRED | ESTIMATORS DISAGREE |
| boost | none | FAILS / FAILS | CBD / FAILS | ESTIMATORS DISAGREE |
| boost | boost | FAILS / FAILS | FAILS / FAILS | |
| any | NE | registered word | RAW2 NOT EVALUABLE (Kx) | RAW2 NOT EVALUABLE |
| no D15 (today) | no D15 | CBD / FAILS | CBD / FAILS | |

CBD = CANNOT BE DECIDED WITH DATA IN HAND. Printed in every row beside these: RAW2-R (section 2), RAW2's P1 word and
anchor check, the per-assumption table, the control offsets, and EBM2's tail-clipped secondary (decision 12-09b).

## 6. When the two estimators disagree: DRAFT RULE, CARL'S CHOICE

Three options, fixed here before D15 exists. **Until Carl picks one, ER holds** (it is PRX1 item 5 as adopted).

- **ER (registered decides; in force):** the registered estimator's label sets G15 and G2; RAW2 is printed beside with
  the flag. RAW2 can change no word.
- **EC (concordance; drafted as the recommended rule):** G15 and G2 take a data word only where both estimators reach
  the same side. If the sides differ, G15 reads CANNOT BE DECIDED (ESTIMATORS DISAGREE) and G2 stays FAILS (G2-R needs
  both on the Newton side). If RAW2 is NOT EVALUABLE, the registered label decides alone with that flag (a failing RAW2
  control cannot veto). A RAW2 label that the control-offset check moves counts as none. EC can only withhold a word
  the registered estimator would give; it can never give one the registered estimator does not.
- **EW (RAW2 decides):** RAW2-S's label sets the words, registered printed beside; RAW2 NOT EVALUABLE falls back to the
  registered label.

Why EC is drafted as the recommendation: the DR4 record shows each estimator carries a known, unresolved bias (the
registered one has no companion or chance model; RAW2's controls read low by 0.02-0.03 and its label moved under
single assumptions). A word both reach is robust to that dispute; a word only one reaches is not, and printing
CANNOT BE DECIDED there is the honest reading. The cost: EC can leave G15 open where ER would close it. Under all three
rules, whenever the estimators agree the word is the same (Lean, theorem 6).

## 7. Reproduction check (run on committed DR4 inputs only, before this file was committed)

Clean copy of the RAW2 folder from `git archive cc65903a71`, with the git-ignored DR4 inputs it reads (R0, the NSS
flags and R1 correlations already fetched); no fetch. See `PRX1_ADDENDUM_A2_REPRO.out`.

**REPRODUCES EXACTLY.** Re-run: `raw2_build.py` (pass 2), then `raw2_fit.py` per footing for primary, F14, K1, K5 and
MUTATE (10 of the 78 runs; the 68 sweep, flip and K2-K4 runs share the same code path and were not re-run). Compared
whole files (run time dropped), all identical:

| | canonical | alt |
|---|---|---|
| build: every configuration's pair counts and all 228 pair-index arrays | identical (G2 9,625, P1 5,969) | same build |
| primary gamma-hat / sigma_stat / kappa_P1 | 1.0682699545 / 0.0237787609 / 1.0403299416 | 1.0757126341 / 0.0239909751 / 1.0419157131 |
| F14 (registered pairs) gamma-hat | 1.0189975237 | 1.0378619128 |
| K1 / K5 / MUTATE | 0.9681724236 / kappa 0.9965166263 / 1.1567979107 (bites) | 0.9785280087 / 0.9932101174 / 1.0799938785 (bites) |

So the freeze points at working code: the pinned files, run on the committed DR4 inputs, give RAW2's committed numbers
to every printed digit.

## 8. Lean certificate

`PRX1_ADDENDUM_A2.lean` encodes sections 5-6 (labels -> sides -> G15 / G2 words under ER, EC, EW, the disagreement
flag, like for like) and proves by `decide`: ER ignores RAW2; EC only withholds; EC retires G2 only on concordance;
EC's G15 word needs agreement; today every rule gives CBD / FAILS; all rules agree on concordance; the DR4-shaped case;
like for like tracks the side. `lean PRX1_ADDENDUM_A2.lean` exit 0, 0 sorry. `PRX1_ADDENDUM_A2_MUTATE.lean` (EC made to
let RAW2's NONE through) exit 1. Bookkeeping only, not numbers or physics.

## 9. Decisions this file leaves to Carl

1. Adopt this addendum (co-register RAW2 for D15 with sections 1-5 as written) or not.
2. The disagreement rule: ER (in force now), EC (drafted recommendation) or EW.
3. Whether the control-offset check (section 3) is part of EC as drafted.

Exact sentence to adopt with the recommended rule: **"Yes, adopt PRX1 addendum A2 with rule EC"** (or "with rule ER"
to co-register RAW2 as information only).

Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy, never a
particle, in form B.
