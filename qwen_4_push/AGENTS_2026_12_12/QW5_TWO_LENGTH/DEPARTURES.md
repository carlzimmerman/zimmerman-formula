# QW5_TWO_LENGTH · DEPARTURES

Every departure from the frozen text, recorded before the result commit. The criteria
(`FROZEN_CRITERIA.md`, commit `c6be1222b8`) were not edited after freezing; the departures below are
disclosure, not repair. Nothing here moves a threshold or changes a word. Footings never pooled;
kappa = 1/2, 5.41 and L* stay FITTED.

## D1 · The dispatch text's band range is not the record's band

The lane dispatch prints the band above 1.16 as `gamma_v - 1` in `[0.0614, 0.0814]`. The record's frozen
G2 row is `gamma_v` in `1.1614-1.1814` canonical / `1.1917-1.2267` alt, i.e. `gamma_v - 1` in
`[0.1614, 0.1814]` / `[0.1917, 0.2267]`. Read literally, the dispatch numbers would put `gamma_v` at
`1.0614-1.0814`, which is where the ARA7 grammar's own ceiling (`1.0839/1.1192`) sits, not where G2's
row sits. The lane uses the record's numbers in every test; no threshold is moved and no word changes.
The reading is printed in the REPORT section 2 so the discrepancy cannot be mistaken for a result.

## D2 · `6.978 kAU` is a FITTED, post-hoc length, not a derived one

The only fixed length that passes reading R on both footings is SFA1 A1's `ell = 6.978 kAU`
(`0.033830` pc), and its own result says: the grid was placed after the rows were seen; the member is AT
THE EDGE on both footings; the member is one 16-population draw; `ell` is fitted and the kernel chosen.
The lane treats it as **the record's one G2-passing length**, never as a derived scale. MUT1's
`0.05832 pc` alternative is explicitly FITTED as well. Under the brief's rule ("a fitted length is a
control, not a pass") neither length can produce a witness; they are the targets the candidates are
measured against.

## D3 · G6's "two lengths"

The lane uses D10's native-L* floors `21.68` pc (canonical) and `22.85` pc (alt), and the adopted
`L* = 25` pc (FITTED, not rejected). The G2 row itself prints "L* 24 pc" (C6's Cassini length) while the
adopted completion uses 25 pc; QW5_G2_PATH D4 records that 24/25 discrepancy as the owner's to apply. It
is not this lane's to repair, and it changes nothing here: the floors are the thresholds and 25 pc is
printed as FITTED.

## D4 · The Pal 4 environment uses ALT1's class bands, not D10's M/L prior set

The P4 mass band `1.1028e4-4.154e4 Msun` and radius band `13.13-15.88 pc` are ALT1's frozen class inputs
(CFG332 route-2 MF slope 0.60 to SPS prior +1 sigma, L_V 1.838e4). D10's floors come from its own M/L
prior set (P1 SPS `Upsilon_V`, f_b 0.3). The two are record inputs used for different purposes (the
environment vs the threshold) and are not pooled or averaged. `r_h = 23 pc` is printed beside the band,
never substituted into it. The D10 `x_e = g_e/a0` band (`0.0747-0.1346` can / `0.0678-0.1178` alt) is
used only for the EFE radius.

## D5 · C4's G6 word is not a single-branch pass

The graded `N-RE-*` members (FXG2 C2) pass G6, but the pass is carried by their **form-B lo branch at
25 pc** (Pal 4 max S = 0), not by `r_e(P4)`. The family on record is a two-branch construction with one
fixed EFE length and one fitted long length. The REPORT says so explicitly ("NOT A SINGLE-BRANCH PASS").
No claim is made that the `r_e` length alone makes Pal 4 read Newton; that is not graded anywhere on the
record.

## D6 · Two committed values of the same external field at the WB

ALT1/CQ1's primary actual field is `1.9e-10 m/s^2`; G1's printed `g_ext` is `1.778e-10 m/s^2`. Both are
used, per footing-free inputs (the field is not a footing quantity), and both are printed. `r_e` at
1.5 Msun is `6.84313` kAU for the first and `7.07401` kAU for the second — they straddle SFA1's sole
common length `6.978` kAU, one footing each way. This is a consequence of the record's own two values,
not a choice of this lane.

## D7 · The per-pair law boost is not the G2 band

The band is a **pooled** statistic (S4/S4-EXT through reading R), not a per-pair `gamma_v`. At 20 kAU the
law's per-pair boost runs `0.88-2.69` canonical (`0.013-4.42` over the whole 2-30 kAU class), far above
the band's `0.16-0.18`; the pooled bare-law values are `1.147/1.207` (S4) and fail the bins chi2 anyway.
The REPORT prints both so the per-pair numbers cannot be read as the band.

## D8 · Record rows are quoted, not rerun; the lane's own numbers are the lengths

SFA1's, FXG2's, MUT1's, ALT1's and D10's rows are read from their committed captures and quoted with
their files (SOURCES.md). This lane does not rerun those pipelines. Its own numbers are the record-fixed
lengths, ratios, densities, fields and the two-radius algebra computed from record constants and class
inputs, all printed by `two_length.py`. The ARA7 reaudit is a fresh parse of the committed
`ara7_draws.csv` (3,712 rows), not a rerun of ARA7's engine.

## D9 · The single-power-law treatment of the record's inner carrier

The record's `q2 = 0` inner piece is a degree-7 polynomial, `C = c3 u^3 + c5 u^5 + ...`, not an exact
power law. Over the frozen interval `u` in `[3.297e-8, 2.113e-5]` the `u^5` term is smaller than `u^3`
by a factor `u^2 <= 4.5e-8`, so the profile is a single power law to that order; the held cusp is
`(eta^2/2)u^2 + O(u^3)`, the same statement with p = 2. The lemma's scope is exactly this: single-power
profiles (and their record instances) with a monotone screen.

## D10 · The lemma's screen class

The no-go is stated for screens that are **monotone functions of a scale-covariant combination of the
profile and its derivatives**. A non-monotone screen function (a chosen window) is a new function with
its own fitted constants, i.e. it leaves the "parameters fixed by the record" class. The REPORT's scope
sentence says this; the lemma does not exclude a two-length profile with a break (that is the OPEN
ingredient, not the no-go).

## D11 · Check-battery independence

The 63 main checks, the twins and the controls share `two_length_common.py`. The battery is not an
independent reimplementation of the arithmetic; its independence rests on external anchors: FXG2's K2
`r_M(1 Msun) = 7.9605/7.2413 kAU`, ALT1's log10 class bands (`g_int`, `g_ratio`, density, tide),
D10's floors, MUT1's published S4/EXT/chi2/0.05832 pc, and the ARA7 draw count/split/ceiling from the
committed CSV. Each anchor is a check (K30-K34, K25-K29, K12-K14, K19-K22, K63-K65). The results JSON is
also compared deep-equal to a fresh recomputation (K61) and two builds hash-identically (K62).

## D12 · The word is scoped NO-GO with OPEN beside it

The dispatch's menu is TWO-LENGTH WITNESS / NO-GO (scoped, named family) / OPEN (exact missing
ingredient). The run issues **NO-GO (scoped)** for the four named families C1-C4 and the single-power-law
class, and prints **OPEN (exact missing ingredient)** beside it for anything outside those families. That
is not a hedge: the no-go is exact within its scope, and the outside object is named (a G8-healthy shape
at the record-fixed `r_e` whose long length reaches the G6 floor).

## D13 · The 641x number

The record's rounded pair is `21.7 pc / 6.978 kAU = 641.44`. The D10 floor over the same binary length is
`21.68/0.033830 = 640.85` (canonical) and `22.85/0.033830 = 675.43` (alt). All three are printed; the
lane's tests use the D10 numbers because they are the frozen thresholds. The dispatch's "641x" is a
rounding of the record's pair, not a fourth threshold.

## D14 · ARA7's quoted/computed split

The committed CSV has 3,712 rows and 550 first-fails at G2. Of those, 312 carry numeric `gamma_v` pairs
that parse to `[can min, can max] / [alt min, alt max]`; 238 are prose ("QUOTED: ..."). The 232 N-family
and 6 ISO-family entries that QW5_G2_PATH names are inside the 238; this lane's parse can count them but
not separate the two families by field. The totals match exactly (550 = 312 + 238) and the computed
maxima reproduce G2_PATH's ceiling (`1.0839/1.1192`). No word depends on the split.

## D15 · No criteria error fired

Every twin exits 1 on content (5/5) and every control exits 0 (5/5); the check battery is 63/63, the JSON
recomputation equals, and two builds hash-identically. No twin passed, so the criteria were not shown
wrong. The lane has no `_scratch` content (all runs are sub-second) and creates no untracked files.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
