# KLC1 RESULT: G13a form B on PRX1's D13-B (KiDS-Legacy) FAILS on both footings. Canonical Z +3.663 / +3.379, alt +3.662 / +3.378 (h 0.672 / h 0.686, f* 0.034). KiDS-1000 gave +4.408 / +4.074 and +4.407 / +4.070. Not FRAGILE. This is a RESULT for Carl's decision; it changes no gate word until he dates one.

Written 2026-12-09.
- Criteria: `KLC1_CRITERIA.md`, origin 6a678d06bc, committed alone before any Legacy number around a cluster.
- Code: commit 6d4c9abd00, before any Legacy run around clusters.
- Departures D1-D4 are in `DEPARTURES.md`. D1-D3 were committed alone before any Legacy grade. D4 was written after the
  first Legacy grades were seen, and is disclosed as such.
- Numbers: `klc1.out` and `klc1.json`.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B's cold component is cold dark energy, never a particle.
  Rule 6 and P9 stay ADOPTED. Adopts nothing.

## The row

| G-OUT-M3, f* 0.034 | h 0.672 | h 0.686 | word |
|---|---|---|---|
| canonical, KiDS-Legacy | **+3.663** (A 1.4568, pred 1.0376, s 0.1144) | **+3.379** (A 1.5179, pred 1.0193, s 0.1476) | **FAILS** |
| alt, KiDS-Legacy | **+3.662** (A 1.3356, pred 0.9512, s 0.1049) | **+3.378** (A 1.3914, pred 0.9344, s 0.1353) | **FAILS** |
| canonical, KiDS-1000 (ZN4 / RTG13) | +4.408 | +4.074 | FAILS |
| alt, KiDS-1000 | +4.407 | +4.070 | FAILS |

On the deeper release the miss shrinks by about 0.7 in Z. Two things drive that:
- the measured M3 amplitude falls at h 0.672 (1.4568 against 1.5596);
- the error grows at h 0.686 (s 0.148 against 0.122).

Form B's prediction is nearly unchanged (1.038 against 1.040). The data still sit above form B's predicted outer shear
by about 40 %, which is 3.4 to 3.7 sigma.

**Frozen variants.** None flips the word on either footing, so the row is not FRAGILE. Values are canonical; alt agrees
to 0.002.

| variant | Z (h 0.672 / h 0.686) |
|---|---|
| f* 0.0615 | +3.377 / +3.161 |
| no leakage template | +3.658 / +3.374 |
| no randoms subtraction | +3.926 / +3.520 |
| Z_B > z_l + 0.3 (PZ03) | +3.211 / +3.002 |
| m = -0.03 | +3.846 / +3.518 |
| m = +0.01 | +3.480 / +3.239 |

The smallest miss in any cell is +3.00, in PZ03 at h 0.686.

**Under adopted PRX1, section 1(b) and (c):** the form B side of G13a on D13-B reads FAILS on both footings. That keeps
the current G13a word, FAILS. Like for like stays CANNOT BE DECIDED (form B FAILS, LCDM not decidable; see below).

## Clusters

- 317 of ZN4's 326 clusters pass F1's acceptance on Legacy. The 9 that do not carry zero weight; they are listed in
  `set_LEGACY/set_info.json` and `klc1.out`.
- G-OUT-M3 keeps 108 of its 109 clusters. The one dropped is 1eRASS J090128.8-013837; the frozen line allowed up to 11.
- Tercile membership and edges are ZN4's (7.37e12 and 1.73e13 Msun).
- 155 candidates that Legacy accepts outside the 326 were discarded, as frozen.
- The Z_B > z_l + 0.3 run keeps 315 of the 326.

## Independence

KiDS-Legacy is a deeper re-processing of the same survey. Over KiDS-1000's footprint its sources are mostly the same
galaxies, with re-measured shapes, weights and photometric redshifts. It is **not independent** of KiDS-1000: shape
noise and sample variance are largely shared. PRX1 names it as D13-B, so it sets the form B side under PRX1. A DES, HSC
or Euclid profile would be the independent test; none is on disk.

## Controls

**K0: PASS.**
- KLC1's chain run on the KiDS-1000 catalogue on disk reproduces X7's and X2's committed per-cluster npz in every field,
  with difference 0.
- It reproduces X7's analysis JSON with difference 0.
- Through the redirected grader it reproduces ZN4 / RTG13's G-OUT-M3 Z with |dZ| 0 in all 8 cells.
- The LCDM path (LFX1 / HSB1 texts) reproduces HSB1's RRC and A2C caches with |dZ| 0.

**K1 plant.**
- As coded, it FAILED. The plant was built on X7's C* template, but ZN4's grader measures against a template that is
  1.139 times different (on KiDS-1000 the grader's A is 1.5596 and X7's A_CAL is 1.3695).
- The noise-free plant read Z +1.540 / +1.276. The noisy plants had median |Z| 1.247 / 1.044.
- This is D4a, a coding error in the control. After correcting the scale by the grader's own template ratio:
  - noise-free: Z -0.000 / +0.000 (by construction a linearity check);
  - on 5 rotated-source realisations: Z +0.023 / +0.216, -0.380 / -0.343, +1.688 / +1.385, -2.426 / -1.350,
    -0.772 / -0.303; median |Z| 0.772 / 0.343, **PASS**.
- Carl may instead read the as-coded fail as NOT EVALUABLE under PRX1 section 0 item 2. This lane reads it as a
  control-coding error and says so.

**K2 cross-shear null: PASS.** A_x / s is -0.906 / -0.946 canonical and -0.906 / -0.945 alt. It uses the primary job's
sigma (D4b): the grader's amplitude-scaled sigma is not meaningful when A is near 0.

**MUTATE: BITES.** The 45-degree-rotated shear, read as the data, gives Z -9.97 / -7.85, a move of -13.6 / -11.2.

**Redirect: PASS.** Every Legacy job hit all three shear files. The committed-input job hit none.

**Inherited checks.**
- On Legacy, X7's M1 and analysis K0 fail, as they must on a different catalogue.
- The 1 GB memory lines also fail: extraction E3 at 1.016 GB and measure M6 at 1.228 GB. These are resource notes,
  not data checks (D2, D3).
- Every other inherited data check passes: M2, M3, M4, M5, and analysis K1-K5.

**Lean: PASS.** `KLC1.lean` exits 0. `KLC1_MUTATE.lean`, with the canonical word flipped, exits 1.

## Departures, in short

- **D1, m-bias.** KiDS-Legacy's per-tomographic-bin multiplicative bias is not on disk, and no fetch was allowed.
  ZN4's estimator never uses per-bin m: it applies one constant, m = -0.01 (F1), which is kept as primary. The ±2 %
  bracket (m = -0.03 / +0.01) is the FRAGILE check. It does not flip the word: the smallest Z is +3.480.
- **D2, extraction memory line.** E3 read 1.016 GB against 1 GB; a resource note.
- **D3, inherited checks and coverage.** M6 read 1.228 GB (resource note); M1 and analysis K0 fail by construction;
  coverage is as above.
- **D4, control constructions.** The plant template scale (D4a) and the cross-null / MUTATE sigma (D4b) were wrong as
  coded and are corrected. The primary grade and the variants are not touched.
- **Cleanup.** The LCDM runs twice left an empty `tmp_g13a` folder in LFX1's lane folder, which LFX1's own text
  creates. Both times it was untracked and empty, and it was removed. Nothing in any other lane's folder was edited.

## LCDM beside: information only

HSB1's scripts were run unchanged at their current central values, on the same Legacy stack.

| route | footing | Z (h 0.672 / h 0.686), f* 0.034 / f* 0.0615 | word |
|---|---|---|---|
| L1, (1 - b) 0.925 RC (record-only central) | canonical | -2.809 / -1.678 \| -2.808 / -1.678 | FAILS |
| L1 | alt | -2.808 / -1.678 \| -2.808 / -1.677 | FAILS |
| L2, eRASS1 WL M500, q = 1 | canonical | -3.231 / -2.140 \| -3.230 / -2.140 | FAILS |
| L2 | alt | -3.230 / -2.140 \| -3.229 / -2.139 | FAILS |

On KiDS-1000 the same centrals read -1.93 / -2.10 (L1) and -2.24 / -2.57 (L2). On Legacy both still FAIL, with LCDM
predicting too much, while form B predicts too little.

The LCDM word under PRX1 needs D13-L1 or D13-L2, the range ends, and the measured (1 - b) or q. Those data do not exist,
so **the like-for-like word stays CANNOT BE DECIDED**. Read as information, both sides miss G13a on Legacy, in opposite
directions. LFX1's harness with its injection off reproduces KLC1's form B grade with |dZ| 0.

## What this does not say

- It does not say form B passes.
- It does not say an independent survey has spoken. Legacy shares sources with KiDS-1000.
- It does not move G13a's word. Under PRX1 the form B side on D13-B is FAILS, which equals the current word. The gate
  word changes only by Carl's dated decision.

## Files

- Criteria, departures and result: `KLC1_CRITERIA.md`, `DEPARTURES.md`, this file.
- Code: `klc1_x7.py`, `klc1_grade.py`, `klc1_shim.py`, `klc1_lcdm.py`, `klc1_site/sitecustomize.py`, `klc1_report.py`,
  `klc1_lean.py`.
- Outputs: `klc1.out`, `klc1.json`, `klc1_k0_npz.json`, `cache_jobs/`, `cache_lcdm/`.
- X7 re-runs: `x7_K1000/`, `x7_LEGACY/`, `x7_PZ03/`.
- Sets: `set_LEGACY/` and `set_PZ03/` (the Legacy shear stacks and analysis JSON), `set_K1000/` (analysis JSON only;
  its npz equal the committed ones), and variant / plant definitions as `set_*/variant.json`. The variant and plant
  npz and the 22 MB extras npz can be rebuilt with `klc1_x7.py` and are not committed.
- The KiDS-Legacy catalogue (`real_research/data/lensing_rar/klg1_kids_legacy/`, fetched by KLG1 under Carl's GO) and
  the column caches in session scratch are not committed. No web fetch was made.

The KiDS-Legacy data come from the Kilo-Degree Survey (ESO programmes). Any write-up must carry the survey's
acknowledgement statement and citations, as KLG1's criteria note.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.
