# DR4PG4 frozen criteria: DR4PG3's per-pair planted-density estimator with its two named faults fixed, then the data run

Written and committed alone, before any script, sky or fit of this lane. **POST HOC with respect to the data velocities**
(DR4PG1 fitted the same pairs). Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings
whatever this lane reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Order: these criteria alone; then code (before any sky or fit of this lane); then stage A (taper), stage B (table sky count),
stage C (companion-shift refinement, only if needed), each committed with its output before the next; then fresh mock
skies and the calibration, committed with outputs; then at most one data run per cell that passed every line; then
RESULT.md. Any change after this commit goes to an append-only `DEPARTURES.md`, each entry committed alone before use.

## 1. What is carried over unchanged

Everything of DR4PG3 (`closure_2026_12_05/DR4PG3_planted_density_template/`, criteria 40de2a57c0, departures D1-D4, result
bf68ec6381) except the three items of section 2: pairs and configuration; the U+V row; the node grids (TP6: -0.75 to 3.0
step 0.75; BL: -0.6 to 1.8 step 0.6); the Catmull-Rom interpolation in A; the no-companion node densities with D1's form
(taper toward the node mean, exact normalisation) at the scale of section 2(a); D2's per-pair, per-state companion shifts
(DR4PG3's DEL tables, read only) with DR4PG2's companion tables, weights, RUWE-bin conditioning and free f in [0, 2]; the
jitter-matched likelihood, Newton fit and sandwich error, sigma used as reported; the goodness of fit; the second path; every
line and mark of K1-K8, the twins (a)-(d) with their bites (D3: (b) two-sided), the second-path line, the forecast; the data
lines (goodness of fit p >= 0.01, second path within 0.3 sigma, A inside the grid) and the words READ (POST HOC) / NO WORD.
DR4PG3's tables and skies are read in place (its folder is read only for this lane); nothing is written outside this
folder; no network; `dr4ea1/` never read.

## 2. What changes (and only this)

### (a) The taper scale tau, by a rule on mock skies only

Candidate grid, largest first: tau = 0.01, 0.003, 0.001, 0.0003, 0.0001. Selection set: DR4PG2's Newton skies NR 0-99;
verification set: NR 100-199 (both never used to grade this lane). With DR4PG3's 2,048-sky node tables, for each candidate
fit every template at LC. A candidate passes a set when, for EVERY template, |mean A-hat| <= 0.2 sigma-bar (K1's mark) and
SD(A-hat) / sigma-bar lies in [0.8, 1.25] (the reported error has not collapsed; D1's failure). The frozen tau is the
largest candidate that passes the selection set and then the verification set; candidates are taken in order, and one that
passes selection but fails verification is dropped and the next is tried. If none passes both: every cell is NO WORD. The
choice never sees a data velocity. One tau for all four templates; the second path uses the same tau.

### (b) The tabulated A-response of the slight-boost template (TP6): test the sampling-noise guess, then fix the sky count

Test on TP6c, at the tau of (a): node tables built from K = 1,024, 2,048 and 4,096 no-companion skies per node and sample
(DR4PG1's density seeds k = 0..K-1, common to every node; node 0 from DR4PG1's D skies for k < 2,048 and this lane's for
k >= 2,048; the 2,048 version must reproduce DR4PG3's TP6c tables exactly). Fit at LC the planted skies P_TP6c 0-99
(DR4PG2) and K8f_TP6c 0-99 (DR4PG3), the same skies with each table version. Bias b(K) = mean(A-hat) - truth, in units of
the 2,048-version sigma-bar.

"Scales as noise" is read when, on BOTH families, b(1024) > b(2048) > b(4096) and the ratio
(b(1024) - b(2048)) / (b(2048) - b(4096)) lies in [1, 4] (noise ~ 1/K gives 2). Then fit b(K) = b_inf + c / K through the
three points per family and freeze K* = the smallest of 4,096, 8,192, 16,384 with |b_inf + c / K*| <= 0.1 sigma-bar on
both families (half K1's mark). If even 16,384 does not reach it, or b_inf alone exceeds 0.1, TP6 is NO WORD on both
footings. K* is used for TP6c and TP6a (the alt template's tables are rebuilt at K* the same way). If the test does not
read "scales as noise", RESULT.md says what it shows instead and TP6 is NO WORD on both footings; BL proceeds alone. BL keeps
DR4PG3's 2,048-sky tables.

### (c) The companion-state shift, only if (a) and (b) leave K7 failing

Check on the old TC skies (DR4PG2's TC k 0-29 plus DR4PG3's k 30-59; 60 per template; not grading skies): K7's rule
(|mean A-hat - 1| <= 0.5 sigma-bar, coverage of 1 in [0.53, 0.84]) for every template still proceeding. If it passes for all,
D2 stays as it is. Otherwise ONE refinement: the companion-state shifts delta_S, delta_B are multiplied by one factor c
(the same for every template), taken from c = 1.0, 0.75, 0.5, 0.25, 0 in that order: the first c with which every
proceeding template passes K7's rule on those 60 skies. (DR4PG3's diagnostic showed TC reading lower when the companion
shift grows, so the grid runs downward.) If none passes, the failing templates are NO WORD. This is a calibration factor,
said so, not a derivation.

## 3. Fresh grading skies (new seeds; nothing that chose a, b or c grades it)

Seeds: base 43,000,000,000 + family id x 10,000,000 + sample x 1,000,000 + k, srng [seed, 77, 0], crng [seed, 800 + id];
disjoint from every earlier lane. Counts as DR4PG3 (frozen there): NR 200 (TW0), P_<T> 100 (TW0, A = 1), C 60 (central C),
HI 30, LO 30, TC_<T> 60 (central C, A = 1), K8m_<T> and K8f_<T> 100 each (TW0; A = 1.875 / 0.3 and the band floor 2.226,
2.130, 1.0, 1.0). Joint skies pair U sky k with V sky k. The calibration runs template by template, BLc first, then BLa,
TP6c, TP6a (BLc canonical is the cell that must be finished).

## 4. Cells, the data run and the words

A cell is a template on its footing (TP6c, TP6a, BLc, BLa). A cell passes when every line of DR4PG3's section 7 passes for
it on the fresh skies (K1-K8, twins with bites, second-path line); the forecast is printed. For each passing cell, ONE data
run (`pg4_data.py`, carried over from DR4PG3's pg3_data.py; it refuses a cell that did not pass and refuses a second run of
any cell). The data lines and words are DR4PG3's. Reported beside every number: its error, the fitted f and companion share,
the goodness of fit. Two readings at equal strength for any excess (a real boost; contamination the forward model does not
contain). Never called a measurement of gravity; nothing is said to confirm, support, rule out, prove, close or favour.

If the calibration fails again for every cell, RESULT.md says in one line that the per-pair template route has failed its
own calibration in three lanes (DR4PG2, DR4PG3, DR4PG4) and names the single missing input each failure points to.

## 5. Machine rules

At most 2 processes, each at most 2 GB resident (measured on the first chunk of every stage before the rest start; tables
are read as memory maps reopened per block of pairs so that mapped pages do not accumulate; one template at a time). Before
each stage and every few minutes inside it: `memory_pressure | tail -1` >= 35 % free, swap total not rising across two reads
of `sysctl -n vm.swapusage`, free disk >= 158 GB (decimal); otherwise stop cleanly (SIGTERM, resumable chunks), wait,
resume. `work/` under 6 GB; regenerable intermediates removed as the lane goes. Wall budget about 8 hours: if it cannot
hold, sky counts are cut in a departure committed before the affected stage, keeping BLc complete.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
