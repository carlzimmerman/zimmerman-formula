# QW5_G2_PATH — departures from FROZEN_CRITERIA.md

All departures are dated 2026-12-12 and are declared here rather than edited into the frozen file. No threshold was
changed after freezing; every departure below is a *selection* or *wording* fix made before a word was issued, or a
record inconsistency reported and not repaired.

## D1 — the by-hand guess for the ARA7 maxima was wrong; the claims were corrected to the measured record values

FROZEN_CRITERIA.md section 9 guessed "the computed G2 draws top out at gamma_v - 1 = +0.119 (1.119)". The first run
read the committed CSV: **+0.0839 canonical / +0.1192 alt**, so +0.119 is the *alt* maximum and the canonical maximum
is 0.0839. The claims table was corrected to the measured values before any word or twin was issued. The guess stays
in the frozen criteria as written; the threshold (a 2e-3 comparison against the claim, then a hard "no G2 death in
band" and "ceiling below the floor") is unchanged.

## D2 — M5 restated to compare the claim against the *parsed* record point

The frozen M5 text compares the record's own (eps, alpha) = (0, 0) against the health predicate. As first written the
check hard-coded (0, 0) in two places, which let twin T4 (a claims point of (1, 1)) be caught only by accident. M5
now parses the record's point from `QW5_HEALTH_SCREEN_results.json`'s `record_placement` string and fails when the
claims point differs from it. Same word, same numbers, no threshold change; the twin now bites on content.

## D3 — the band-width-in-sigma arithmetic is report-side, not a check

G2A2's frozen text compares the band's half-width only to the two committed readings of the bare law. The
sigma-normalised ratios (band width = 0.318 sigma_b / 0.612 sigma_b; half-width = 0.243 / 0.583 sigma_sys(b)) are
printed in the audit capture and the results JSON under `derived`, and are used in REPORT §2.3. They are arithmetic
on already-printed numbers, computed after freezing, and they carry no check and no word.

## D4 — the G2 row's screen length is C6's 24 pc, the adopted completion's is 25 pc (reported, not repaired)

`FREEZE.md` row G2 reads "gamma_v - 1 = 8.1e-6 at 20 kAU (L* 24 pc)". The adopted screen is L* = 25 pc. At 25 pc the
suppression is stronger, so gamma_v - 1 is smaller than 8.1e-6 and the distance to the band is *larger*: the word is
unaffected and the direction is adverse to form B. The row is a frozen record file and is not edited here.

## D5 — ARA7's prose range mixes footings (reported, not repaired)

`engine/RESULT_FULL_RUN.md` says the 312 computed G2 draws "give gamma_v - 1 between -0.001 and +0.119". The +0.119
is the alt maximum; canonical tops out at +0.0839 (D1). Both are below their floors, so no conclusion changes. The
file is another lane's record and is not edited.

## D6 — "R" is read as the rotation-curve row (G10a)

The astra item's "R and G1/G3/G6/G8" is read as R = the record's rotation-curve comparison, following ARA7's own
column label "R (record)" (its content: mu_10 and every Cassini-safe mu_n lose to nu_RAR on SPARC in >= 99.8 % of
paired resamples). Reading R as the RAR relation instead would not change any test here: form B holds both readings,
and no mechanism offered a G2 value to test against either.

## D7 — the "record's own draw" selector was narrowed before any word

G2A4's first draft selected every `simple`-kernel row whose screen label contained a length, which returned 108 rows
across three couplings and nine screen lengths. The record's own draw is the **AQUAL** row at screen `Lstar 22.9 pc`
with content `CDE` (two rows, clock off and clock on); the selector was narrowed to it, and the other couplings are
reported as information only in REPORT §2.1. No threshold changed; no word changed.

## D8 — the retirement recommendation's original file is untracked

`neon_push/CLOSURE_PATH_2026_12_08.md` (line 131, the G2-R recommendation) is on disk but **not tracked by git**, so
it has no commit pin. The retirement sentence is cited from tracked files instead:
`astra_63_push/CLOSURE.md` line 30, `astra_63_push/AUDIT.md` line 23, `astra_63_push/WAVE4_CLOSE.md` line 5, and
`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` §3(c) (the adopted G2-R text itself).

## D9 — no Lean, and no new physics number

This lane states no theorem and fits nothing. Its "PROVED" (IMPOSSIBLE for class C_M) is the arithmetic of REPORT
§4.2, printed by a rerunnable script against committed record values. The frozen criteria's Lean protocol does not
apply because none was frozen.

## D10 — the artifacts are byte-reproducible: the wall clock is not printed

The first committed run wrote `seconds` into `QW5_G2_PATH_results.json` and into the audit capture's summary line,
which made a rerun differ (0.0129 vs 0.0138 s) while every measured value was identical. Both outputs now omit the
wall clock, so `QW5G2_AUDIT.out` and `QW5_G2_PATH_results.json` are byte-identical on every rerun. No measured
number changed; this is a determinism fix, committed separately with only the script and the two artifacts.

________________
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
