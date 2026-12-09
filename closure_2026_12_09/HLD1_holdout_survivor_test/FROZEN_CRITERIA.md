# HLD1 frozen criteria: an independent hold-out for SRF2's speed-free correction formulas (and any MUT1 key)

Lane id HLD1 (checked 2026-12-09: `ls closure_2026_12_09` and `git log --oneline --all | grep HLD1` both empty).
Opened from the SRF2 work on Carl's request to push the G10c search until the right mechanism is found.

**Written and committed alone, before any SRF2 or MUT1 survivor list was opened.** Not opened before this commit:
`survivors.csv`, `front_graded.csv`, `srf2_main.*`, `srf2_redteam.*`, `srf2_stage3.*`, anything in MUT1's folder but
its `FROZEN_CRITERIA.md`. Read before this commit, and nothing else of SRF2: its `FROZEN_CRITERIA.md`, its
`DEPARTURES.md` section D1 (the feature set), and the feature, entry and expression-printing code of `srf2_core.py` /
`srf2.py` / `srf2_redteam.py` (to know how a survivor is written down).

**Seen before this commit (no survivor involved):** the hold-out rows below and their form-B residuals with F = 0
(section 2). They fix the baselines K0 checks. No correction formula of any kind has been evaluated on them yet,
including the controls.

Information only. Adopts nothing. Changes no gate word: **G10c stays FAILS / FAILS** whatever this lane finds. kappa =
1/2 and 5.41 FITTED. a0 = c H0 / 5.79 on each footing (canonical 9.3603e-11, alt 1.1312e-10 m/s^2), footings never
pooled. No network. No raw data committed (the rows are derived numbers from committed tables).

## 1. Why a hold-out

SRF2 finds speed-free formulas F(features) that lift the 105 ALFALFA HUDs to the G10c line while SPARC keeps G10a.
The features alone separate HUD from SPARC (AUC 0.98), so a survivor may only have learnt "is a HUD". The test that
tells a law from a label is a set of galaxies **none of the formulas was fitted on**, built with the **same feature
recipe**, whose own measured residual says how much lift (if any) it needs. Constants are used **as SRF2 fitted them**;
nothing is refitted on the hold-out.

## 2. The hold-out sets (frozen: sets, rows, cuts)

Features: SRF2's recipe, `srf2_core.feats_of` imported (not copied): lmb, lms, fg, lrh, lsig, lsigs, lgk, lq, with
M_b = M_star + 1.33 M_HI and lq from Wang+2016's HI size-mass relation. **No proxy is ever used.** A feature a set
cannot build (no half-light radius on disk, or no HI) is NaN, and a formula that reads it is NOT TESTABLE on that set.

Residual D = log10(g_obs / g_law) at the set's own measured radius, with g_law = nu(y) g_N, y = g_N / a0 and g_N the
point-mass Newtonian field of M_b at that radius (Coma: the paper's own g_bar at R_e). The row's (nu, y) feed the
entries. Row error sigma = measurement error (+) 0.10 dex systematic (the record's rotation floor), in quadrature.

| set | rows | source (committed) | D measured at | features buildable | median D canonical / alt [95 % CI] |
|---|---|---|---|---|---|
| **FRIDA** | 9 | FRIDA I UDGs with a Leisman W50 (HIW1's FRN list); disjoint from the 105 (keydata drops I_FR) | 3 r_h, **the HUD rows' own conversion** (route M central chain, point mass, Leisman masses), with FRIDA's measured HI inclination in place of the statistical one | all 8 | -0.346 [-0.622, -0.191] / -0.384 [-0.659, -0.228] |
| **COMA** | 11 | Freundlich+2022 Coma UDGs (stellar dispersions) | R_e, paper's lgbar / lgobs | all but lq (gas-free: fg = 0, lms = lmb) | +0.315 [+0.103, +0.568] / +0.275 [+0.064, +0.528] |
| **TDG** | 6 | Lelli+2015 tidal dwarfs (`tidal_dwarfs/lelli2015_tdg.csv`); M_HI = M_atom / 1.37 | R_out, V_circ | lmb, lms, fg only (no stellar r_h) | -0.629 [-0.948, -0.367] / -0.666 [-0.986, -0.404] |
| **MCQ** | 18 | McQuinn+2022 faint rotators, **minus the 7 that are SPARC galaxies** (NGC3109, NGC3741, UGC04483, DDO154, DDO125 = UGC07577, DDO126 = UGC07559, HoII = UGC04305) | R_max, V_cor | lmb, lms, fg only | -0.238 [-0.428, -0.156] / -0.273 [-0.464, -0.192] |
| FRIDA_REC (diagnostic, never in the word) | 9 | HIW1's FRIDA rows as recorded (R_last, FRD1-scaled law) | R_last | all 8 | -0.395 / -0.433 (= HIW1's record) |

Not used, and why: the Mancera Pina+2019 / Shi+2021 resolved HUDs (all six are among the 105: training galaxies);
AGC 114905 and AGC 198477 (no Leisman row, so not built like the 105); Di Teodoro+2023 massive spirals (no half-light
radius on disk); MSA-3D (z 0.5-1.7, f_DM model-mediated, no HI); SPARC (SRF2 fitted all 175 PD1 galaxies, none is
held out; the 22 without Reff / MHI cannot be featured). Caveats stated now: COMA is a cluster sample (form B has no
external-field term; tides possible); TDG discs are young (less than one orbit) in a host's field; MCQ radii are the
PV-diagram extent. The data say what they say: gas-rich hold-out sets sit below the law, the gas-free diffuse Coma set
sits above it.

## 3. Formulas run

- **Every SRF2 frozen survivor** (`front_graded.csv`, SURVIVES == True), each footing separately, with its own entry
  (E1 / E2 / E3 exactly as `srf2_core.entry_nu`) and its own fitted constants, read from its printed expression.
  SRF2's red-team flag (D2) is printed beside, never used in the word. The D1 diagnostic survivors (DFG, with fg) are
  run and reported in a separate table that never sets this lane's word, as SRF2 itself rules.
- **MUT1:** a member is run only if MUT1's RESULT names it as passing G10c's harness line; it enters as a screen on the
  phantom, nu' = 1 + S(x)(nu - 1), at the row's own radius r and mass M_b (body key B). Field-tide keys (Tf, Gf) need a
  host tide the hold-out rows do not carry: NOT TESTABLE, with the reason. If MUT1 names none: "no MUT1 key to test".
- **Parse control K3:** each SRF2 expression is evaluated from its printed string; on the 105 HUD rows (srdata
  D / nu, keydata features) the HUD median after correction must reproduce SRF2's `hud_after` to 1e-3. A formula that
  fails K3 is reported PARSE-FAILED and excluded.

## 4. Grade of one formula on one set (frozen)

Rows whose used features are not all finite, or whose F is not finite, are dropped. A set is **testable** for a formula
iff at least max(5, 70 % of its rows) remain. Shift s_i = D'_i - D_i = log10 nu - log10 nu' (>= 0: every entry only
weakens the phantom). Bootstrap of the median: 4000 draws, rows resampled and perturbed by sigma, seed 7.

- **needs lift:** the set's F = 0 median D has its 95 % upper bound below 0 (FRIDA, TDG, MCQ do; COMA does not).
- **H1 no harm:** median |D'| <= median |D| + 0.05 dex.
- **H2 direction (row by row):** a row is moved the wrong way if s_i >= 0.05 and D'_i > +sigma_i (lifted past the law by
  more than its own error). At most floor(0.2 n) such rows.
- **H3 gain (needs-lift sets only):** median D' >= 0.5 x median D (closes at least half of the gap) or its 95 %
  bootstrap upper bound reaches 0.
- **Set PASS** iff H1 and H2 and H3.

## 5. Words (per formula, per footing; never pooled)

Word sets: FRIDA, COMA, TDG, MCQ.

- **HOLD-OUT SURVIVOR:** passes every word set on which it is testable, and is testable on at least one needs-lift set.
- **FAILS HOLD-OUT:** fails at least one testable word set.
- **NOT TESTABLE:** testable on no needs-lift set.

Lane word per footing: **HOLD-OUT SURVIVOR FOUND** if at least one SRF2 main-search survivor is a HOLD-OUT SURVIVOR,
**NONE SURVIVES THE HOLD-OUT** if every testable one fails, **NOT TESTABLE** if none is testable, **NO VERDICT** if a
control fails.

## 6. Ranking rule for "the right one" (fixed now)

Among HOLD-OUT SURVIVORS on one footing: (1) more word sets tested first; (2) lower SRF2 complexity (tree size);
(3) lower hold-out score = mean over tested word sets of median |D'|; (4) fewer distinct features. First in this order
is the winner on that footing. An expression that wins on both footings is reported as such; nothing is pooled.

## 7. Physics or label (fixed now; printed for every survivor, the winner's sets the sentence in RESULT)

Computed on the 105 HUDs + the SPARC galaxies with features (SRF2's recipe) and on all tested hold-out rows:

- **LOOKS LIKE A LABEL:** F separates HUD from SPARC with AUC >= 0.95, fewer than 5 % of SPARC galaxies get |F| >= 0.1,
  and the HUD median |F| >= 0.3 (a step that fires on the sample).
- **LOOKS LIKE PHYSICS:** a HOLD-OUT SURVIVOR whose shift ranks the hold-out rows the way their data do (Spearman of
  s_i against -D_i over all tested hold-out rows >= +0.3) and that also acts inside SPARC (>= 5 % of SPARC galaxies with
  |F| >= 0.1).
- **UNCLEAR:** both or neither. The Spearman with lsig and with fg inside SPARC is printed beside.

## 8. Controls (a failed control means NO VERDICT on that footing)

- **K0:** with F = 0 every shift is 0 (max |s| < 1e-12) and each word set's median D reproduces the section 2 table
  to 1e-3; FRIDA_REC reproduces HIW1's -0.395 / -0.433 to 1e-3.
- **K1 planted term:** each set's D is replaced by fake data D_i = -s_true,i + N(0, sigma_i) (seed 11), with
  s_true the E1 shift of F_true = -0.6 / (1 + exp(-(fg - 0.6) / 0.08)). F_true must be a HOLD-OUT SURVIVOR on the
  fake data and F = 0 must FAIL. A second plant on surface density, F_true = -0.5 / (1 + exp(lsig / 0.25)), the same.
- **K2 teeth:** the pure HUD indicator "fg > 0.7 -> F = -0.6 (E1), else 0" must FAIL HOLD-OUT on the real data, on
  both footings. If it does not, the test has no teeth: NO VERDICT. A constant lift F = -0.6 (E1) is printed beside.
- **K3:** section 3.
- **MUTATE** (`--mutate`): the whole chain with a0 x 10; K0 must fail and the run must print NO VERDICT.

## 9. By-hand guess, written before any survivor is seen

**NONE SURVIVES THE HOLD-OUT / NONE SURVIVES THE HOLD-OUT.** SRF2's survivors are fitted to lift the HUDs by about 0.55
dex. FRIDA needs about 0.35 and MCQ about 0.25, so a formula keyed on HUD-ness overshoots and breaks H2 there. Formulas
keyed on low surface density lift the Coma UDGs, which already sit 0.3 dex above the law (H1 fails). Most survivors read
r_h, so TDG and MCQ are NOT TESTABLE for them and the word rests on FRIDA and COMA. If something does survive, it will
be keyed on gas fraction or on a mass-radius combination that leaves Coma alone.

## 10. Lean

If `lean` is on the machine: a file certifying the tally arithmetic (formulas run, survivors per footing) with a false
twin that must fail.

Departures, if any, go in `DEPARTURES.md` with whether any survivor number had been seen.
