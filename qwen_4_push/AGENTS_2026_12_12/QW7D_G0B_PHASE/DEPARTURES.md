# QW7D_G0B_PHASE — departures (D1..D13)

Every item is a place where this lane's construction, provenance or reading could be
questioned. Numbers are per footing and never pooled.

**D1 — The device scripts are a sibling lane's committed files, copied verbatim.**
`scripts/qw7d_engine.py` and `scripts/qw7d_lib.py` are `QW5_G0B_PHASE`'s
`qw5_ph_engine.py` / `qw5_ph_lib.py` at commit `156e40edbf`, copied with five mechanical
substitutions (lib module name; repo depth four levels; scratch directory; the `lane` tag;
`sys.path.insert` before the lib import). No dynamic line, arm, insertion, threshold or
column changes. Provenance is a **control, not an assumption**: G1/C1 reproduces the
committed CSD1 stored run bit-identically over all 72 columns (max rel dev `0.000e+00`),
and G2/C3 reproduces `QW5_G0B_PHASE`'s committed `D_bar` **exactly** (rel `0.0`) and its
`C_over_Mb_cyclemean` to `6.2e-13`.

**D2 — Two failed launches and one copied-header defect, before any number existed.**
The first driver launch died in the engine's own docstring (the copied header was written
with `'''` instead of `"""`, a SyntaxError); the second died on the lib import (`-I` implies
`-P` in python 3.11+, so the script's directory is off `sys.path`). Both were caught by the
smoke run before any run produced a row; the `.out` captures of those attempts were
overwritten by the successful runs, and no number of this lane depends on them. The five
runs actually used are the ones whose JSONs are in `_scratch/` with the wall times printed
in `qw7d_driver.out` (R1 264 s smoke; R2 495.7 s, R3 507.2 s, R4 446.8 s, R5 341.3 s).

**D3 — Analysis-code defects caught by the lane's own controls, before the report.**
Four were found and fixed while the scripts were being brought up, each by the control that
exists for it: (i) a `dict()` call with a string first argument; (ii) the direct `z = 0.3`
reading interpolated instead of taken at the nearest output — the record's own rule, which
reproduces SURFACE's committed `0.0935316469025393 / 0.004192728874592202` **exactly**;
(iii) the G4 ledger segment (D11); (iv) the twin clause readings (D12). None of them touched
a frozen threshold except where D11/D12/D13 say so.

**D4 — `S2` at the benchmark mass is measured by a new run of the record's device.**
The record stores no `R_3` series at `log10 M_b = 10.75` (`QW5_G0B_POST` D5), so the phase
average at `R_3` at the benchmark mass cannot be read from a committed series. This lane runs
the record's own device (arm `B`: wall and reflection on, all substitutions off) at `10.75`
on both footings, at the device's own `0.02` Gyr cadence, and reads `R_3`, `D_k3` and
`Claw_k3` from its own `nhit` counter exactly as CSD1 does. The direct one-phase `D` at
`z = 0.3` is printed **beside** QW4's interpolated `S1` (`0.085182` vs `0.085697`, `0.9940x`
canonical; `0.078301` vs `0.077701`, `1.0077x` alt) and is **not substituted for it**:
`S1` is the record's number and stays the record's. The difference is an interpolation
property of QW4's bilinear rule, not a regrade.

**D5 — The clause-2 normalization is the record's own cycle-weighted reading, and the
pointwise/profile-scaled readings are printed beside it.**
C1 and C2 are read on the statistic's own weights (`<C_law>` cycle-weighted), because that
is the only reading in which the two clauses are clauses about *one* object. This is the
record's own convention: `QW5_G0B_PHASE`'s charitable clause is `1 - X/<C_law/M_b>` with
exactly these cycle weights, and `QW5_ACTION_TERM`'s `A5` is the same ratio at a single
surface. The declared sensitivities (pointwise `max_t C_law`; profile-scaled `Q_peak/S`;
median; whole-window) are printed with numbers and never substituted. **This is the lane's
largest interpretive choice and the alt footing is where it bites**: the alt's fold surface
averages `C_law = 1.2086 M_b` but touches `31.51 M_b` at its widest excursion, so 141 of
1522 window outputs sit above the share and the profile-scaled reading needs `29.19 M_b`
(`5.396x` over). The alt's `SINGLE-STATISTIC-PASS` is an **average-only** pass; the
canonical's is robust under all frozen readings (no output above the share; profile-scaled
`0.412 M_b` = `0.076x`). Both statements are in the report's decision table, and the word is
decided by the frozen primary reading.

**D6 — The alt fold surface's extreme excursion is observed and not used.**
The alt `Q_peak = 0.6844 M_b` occurs at `R_fold = 266.4 kpc`, outside the record's
`R_3 = 86.53 kpc` (`QW5_G11A_WITNESS` C5). It is printed as an observation; the criteria
froze no window restriction by `R_3` and none is applied after the fact.

**D7 — The word's scope.** `SINGLE-STATISTIC-PASS` is defined in `FROZEN_CRITERIA.md`
section 5 as a statement about **joint satisfiability of the row's two clauses by one
statistic built from the record's own objects**. It is not a gate word, not a delivery
claim, and not a regrade: `G0b`'s gate word is unchanged (`FAILS`), and the report prints the
measured delivery gap (`39.223x / 42.656x` at the fold) in the same section as the word.

**D8 — What is read and what is recomputed.** `S1` is **read** from `QW4_G0B_FLUX`'s
committed JSON and never recomputed (`0.08569697400929531` / `0.07770124482766187`). The
`D_bar` and `C_over_Mb_cyclemean` of `QW5_G0B_PHASE` are used **only as control references**
(G2/C3); the lane's own `S3`, its `<C_law>`, its `A5`, its sensitivities and its `Q_req` are
computed here from the lane's own runs. The record's `A5 = 0.603236` / `0.546476` is quoted
to its printed precision; the recomputed value from the stored `C_law/M_b` is
`0.603237976071522` / `0.5464763037126498`, a `1.6e-8` relative rounding difference printed
in G5/G7.

**D9 — Footings never pooled.** Every gate, statistic, `A5`, `Q_req` and shortfall is
computed and printed per footing. The decision rule requires the pass on **both** footings
separately; no average of the two is formed anywhere.

**D10 — `S2` does not exist, and how that is classified.**
`R_3` is secular over the frozen window: one median crossing, `n_c = 0`, in all six graded
cells (10.45, 10.75, 11.5 on both footings; `R_3` rises monotonically, e.g. `65.28 -> 81.76`
kpc at the benchmark mass). The criteria's `n_c >= 5` clause is `S2`'s own existence
predicate (section 3: "`n_c >= 5` is required for the statistic to exist"), so the lane
reports **NOT CONSTRUCTIBLE** rather than a failed measurement, and prints `S2`'s only
available value (the whole-window mean) as its declared sensitivity. This is a
classification choice and it is disclosed here. **It does not move the word**: on that
whole-window reading `S2` has `A5 = 0.714871 / 0.647148 < 1` at the benchmark mass (and
`0.1725 / 0.1559` at 11.5), so `S2` cannot be the winning statistic under either treatment;
`S1` also fails (`0.603238 / 0.546476`); the only winner is `S3`
(`5.148364 / 4.476384`).

**D11 — The G4 ledger segment, and the one-shell offset the first implementation read.**
The criteria fixed the ledger's threshold (`<= 1e-12`) but not its segment. The first
implementation started at output 0, where `R_fold` is still 0 while one shell is already
inside at the first defined output, and read a one-shell offset (`9103.09 / 22403.55 M_sun`,
`1.9e-7 / 2.3e-7` of the net crossings — a FAIL). The record's own convention
(`QW5_G0B_SURFACE`, `QW5_G0B_POST`) starts the ledger at the **first post-formation output**;
under it the ledger closes at `7.2e-6 .. 8.4e-5 M_sun` absolute, `<= 4.5e-19` of `q_total`
and `<= 1.3e-13` of the net crossings. Both denominators are printed in `qw7d_analyze.out`
so the reader sees both. The offset was a segment error (one cell of the surface's
boundary), not a conservation violation: the label charge closes at `<= 1.65e-16` in every
run.

**D12 — Two twin clause readings, forced by the record's numbers.**
(i) `T2`'s frozen sentence "`max_t D >= 1` while `Dbar < 1`" can only hold on a footing whose
phase maximum reaches 1; the alt's maximum is `0.90857` (`QW5_G0B_SURFACE`), so requiring it
on **both** footings is physically impossible. The twin is executed with the ratio catch on
both (`41.91x / 38.76x`) and the "max `>= 1`" clause on at least one footing.
(ii) `T3` ("`S2` presented as `S3`") is executed on `S2`'s whole-window value because `S2`
does not exist (D10); the catch is `2.343 / 2.295` relative. Both twins still fail on
content by wide margins.

**D13 — AMENDMENT A1 changed gate G6 and nothing else.**
Committed alone at `9a4bf61a67` before the corrected G6 run. Its three defects: the exact
cycle count is 6, not 7 (the boundary crossings are excluded by the frozen complete-cycle
rule); the quadrature-order test cannot use a periodic integrand (the trapezoid of a
sinusoid over complete cycles is exact to roundoff, so the ratio was vacuous); and a
discontinuous piecewise-linear shape is a first-order check, not a `1e-9` one. No statistic,
threshold of the decision, other gate, twin or control was touched. The corrected G6 passes
at `1.59e-16` (sin), `0.0` (switch), `2.10e-03` with halving `2.000` (piecewise) and
quadrature ratio `100.00`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
