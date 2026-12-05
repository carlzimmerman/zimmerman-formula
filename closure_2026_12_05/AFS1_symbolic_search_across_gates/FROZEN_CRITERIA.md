# AFS1 FROZEN CRITERIA: a symbolic search for one layout law across the record's systems, benchmarked on the gates

> Committed ALONE, before any code, any search run and any fit. Changes after this commit go in an append-only
> `DEPARTURES.md`, each entry committed alone before it is used, saying which numbers had been seen.
>
> **Every output of this lane carries these lines in its header:** a hit is a description of data, not a theory; a
> null applies to this grammar, these leaves and this run length only. A closed-form formula cannot be graded on G0,
> G1, G4, G5, G8, G9 or G14: they need an action, a field equation or a Boltzmann run, and read NOT COMPUTABLE FROM A
> FORMULA whatever the formula is. The owner's name for the theory needs every gate to pass with a certificate; no
> regression can deliver that by itself. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
> ADOPTED. The registered Gaia DR4 wide-binary label is UNDECIDED on both footings; this lane does not touch the
> wide-binary pairs. Adopts nothing.

Lane folder F = `closure_2026_12_05/AFS1_symbolic_search_across_gates/`. Inventory: `INVENTORY.md` (dee9670ab0).

## 0. Question

Is there one closed-form rule, built from baryonic quantities only, for how much extra gravity a system shows, that
does better than form B WITH its rules 5 and 6 on systems no engine saw, without turning a gate the incumbent passes
into a fail? The owner's words: "at this point we just need to go back to the [AI Feynman] technique of brute forcing
equations and variables and symbolic regression techniques to find the final theory.. please launch a new lane on this
with opus 5.5 to crank it computationally", and "using the 15 or 16 gates as benchmarks for the flow".

Not blind: the record's verdicts for BF1, SY1, AF1, SR3, CDT1, EFR1 and the gate table are read (INVENTORY.md).

## 1. Data and target (no new data, no fetch, no download; every loader read-only)

Seven classes, one point per system and radius, loaded through the record's own code (imported with bytecode writing
off, or executed up to a stated marker exactly as the record's later lanes do; the sha256 of every source file read is
stored in the data file). `real_research/data/SPARC_table.txt` is a saved 404 page and is never data.

| class | source and loader | points | g_N | g_obs | error used (log10) | M_sys |
|---|---|---|---|---|---|---|
| SPARC | `real_research/data/sparc_data/*_rotmod.dat`; Q and inclination from `rebuild_2026_10_22/SL1_symbolic_law_search/cache/sl1_cache.pkl`; BF1's filter Q < 3, inc >= 30 | every point with r, V, V_bar^2 > 0 | (V_gas\|V_gas\| + 0.5 V_disc^2 + 0.7 V_bul^2)/r (BF1) | V^2/r | 2 eV/(V ln 10) | g_N r^2/G at the galaxy's last point |
| X-COP | BF1's `xcop()` executed from `rebuild_2026_10_22/BF1_exhaustive_law_search/bf1.py` up to its split, as `sy1_data.py` does | x = 0.1, 0.2, 0.3, 0.5, 0.7 R500 where finite | G(M_gas + M_star)/r^2 | G M_HSE/r^2 | 0.05 (stated nominal) | M_gas + M_star at the cluster's largest point |
| LITTLE THINGS | `sl1_cache.pkl` key `lt` (BF1's and SY1's rows) | one per galaxy | G M_b/R^2 | V^2/R | 0.075 (RQ3's sE) | M_b |
| dSph | `rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv`, canonical rows' data columns | one per system, finite sigma and sdMC[Newton] | G (M*/2)/r12^2, r12 = 4/3 r_h (RQ3's rows_dwarfs) | 3 sigma^2/r12 | sdMC[Newton] | M* |
| KiDS | `real_research/data/lensing_rar/brouwer2021_rar/Fig-9_RAR-KiDS-isolated_Massbin-{1..4}.txt` with QX5's `lensing()` convention (g_obs = 4 G ESD/(1+K), M_b = 10^{9.4, 10.45, 10.7, 10.9}), g_obs > 0; one system per mass bin | 15 per bin | g_bar of the file | 4 G ESD_t/(1+K) | error/(g_obs ln 10) | the bin's M_b; r = sqrt(G M_b/g_bar) (PD1) |
| HUD | `closure_2026_11_19/UDP1_udg_population_host_field/udp1.py` executed to its main marker, CDT1's `rowgeom` geometry for kinds `hud` (105) and `ud1` (AGC 114905), with CDT1's HIW1 observed-side shift on HUD rows | one per system | UDP1's g_N | as CDT1 (with the HIW1 shift) | the row's s_meas, else 0.10 | M_star + M_gas |
| ELL | `closure_2026_11_06/QX18_elliptical_gate/qx18.py` executed for `GAL` (Humphrey+2006, 7 galaxies) | r = 2, 4, 8 R_e | G M_*(r, Kroupa Upsilon)/r^2 | G M_obs(r)/r^2 | 0.10 (stated nominal) | Kroupa Upsilon x L_K |

Every class uses the same leaf formulas (section 2). The Gaia DR4 Milky Way curve is one system and is never searched
on: it enters only as gate G12 (held out by construction). The KiDS ESD re-reads (KRR1, KSY1, HFG1) are not search data.

**Targets.** W3 (the law kept, a boost on it): t = log10(g_obs / g_law(g_N; a0)), with g_law the law
g^2/(a0 + g) = g_N; a candidate is E(leaves) and predicts g = g_law 10^E; E = 0 is the bare law. W0 (free, PySR only):
t0 = log10(g_obs / g_N); a candidate F(leaves) predicts g = g_N 10^F. Every search and every read is run per footing,
a0 canonical 9.3603e-11, alt 1.1312e-10 m/s^2, never pooled.

**Loss.** L = mean over the classes present of the class's mean squared residual (each class weighs the same, as SY1).

## 2. Leaves (dimensionless; built by dimensional analysis first; footing's own a0)

From g_N, r, M_sys, the external Newtonian field g_e and the constants G, c, a0, v*(0) (668.5 / 807.9 km/s, form B's
own speed, RTS1 section 5):

| leaf | formula | carried by |
|---|---|---|
| ly | log10(g_N / a0) | all |
| lx | log10(r / r_M), r_M = sqrt(G M_sys / a0) (the law's own radius, rule 6's coordinate) | all |
| lm | log10((G M_sys a0)^(1/4) / v*(0)) (the law's asymptotic speed against form B's hot / slow speed; built from baryons, never from an observed speed) | all |
| lphi | log10(g_N r / c^2) (Newtonian potential depth of the enclosed baryons) | all |
| lrho | log10(rhobar_b / rho_DE), rhobar_b = 3 g_N/(4 pi G r), rho_DE = 4 a0^2/(c^2 G) (from a0 = kappa c sqrt(G rho_DE), kappa = 1/2 FITTED) | all |
| le | log10(max(g_e / a0, 1e-3)); g_e = G M_host/(d_host + 3 kpc)^2 with M_host 6e10 (MW, field) or 1e11 (M31) for dSph rows (RQ3's definition); 1e-3 (floor, "isolated") for every other class | dSph only above the floor |

Stated choices: the gas share f is NOT a leaf (SR3 found it acts as a sample label, and the KiDS and HUD rows carry no
radial gas split); redshift is NOT a leaf (it is non-zero only on KiDS and X-COP and would act as a class flag); the
enclosed baryonic surface density G Sigma/a0 equals y/pi and adds nothing. No leaf is an observed gravity, a fitted
halo quantity, a dispersion or temperature (both encode the observed gravity), or a quantity built with another
framework's simulation-calibrated relations. le is informative only for dSph rows and is reported as such.

## 3. Splits by system (never by point)

Within each class the systems are ordered by sha256("AFS1|" + class + "|" + system name); the first
n_s = max(1, round(0.5 n)) are SEARCH, the next n_v = max(1, round(0.25 n)) VALIDATION, the rest HELD-OUT (at least
one). The builder writes the held-out rows to `work/heldout/` (git-ignored) and records their sha256; no engine loads
them and no person reads them until the single held-out read (section 7). Engines see only SEARCH; VALIDATION is read
only by the real read.

Per gate, SEARCH / VALIDATION / HELD-OUT systems are those of the class the gate grades: G10a SPARC, G10c HUD (HUD and
AGC 114905 rows), G10d ELL, G11a KiDS; G12's Milky Way is held out by construction. A gate's word in the card is its
word on the HELD-OUT systems where its frozen line can be applied to a subset (labelled HELD-OUT SUBSET); the
full-sample word is printed beside it and labelled "searched on".

## 4. Engines (all preemptible; run per footing; F/work and run folders git-ignored, under 3 GB)

**(a) Structure tests (AI Feynman's first steps) on a smooth interpolant.** scikit-learn MLPRegressor (64, 64), tanh,
alpha 1e-4, max_iter 3000, seed 0, fitted to the SEARCH set of the W3 target with each class resampled to 400 points
(seed 20261205); R^2 on VALIDATION reported. Tests: (i) relevance: refit without each leaf, Delta R^2_val; (ii)
additive separability (multiplicative in g / g_law) for the splits {ly, lphi, lrho} | {lx, lm, le}, {ly} | rest,
{lm} | rest, {lx} | rest: S = rms(f(a,b) + f(a',b') - f(a,b') - f(a',b)) / (2 rms(f - mean f)) over 2000 random pairs,
SEPARABLE iff S <= 0.10; (iii) translational symmetry for each leaf pair (i, j): T- = rms(f(x + d e_i + d e_j) - f(x))
/ rms(f(x + d e_i) - f(x)), d = 0.1 (depends on x_i - x_j iff T- <= 0.10), and T+ with -d on j (depends on x_i + x_j
iff T+ <= 0.10); (iv) compositionality: the gradient covariance's eigenvalues, ONE-DIMENSIONAL iff the first carries
>= 0.95. Run on real, scrambled and planted P1 data.

**(b) Exhaustive enumeration (BF1's design, extended).** Leaves: the six of section 2; constants 1, 2, 1/2. Unary
sq(v) = v^2, sw(v) = 1/(1 + 10^-v), sp(v) = log10(1 + 10^v); binary + - * / (- and / in both orders). Nodes: leaf,
constant and operator count one each. L1 = unary(L0) plus binary(L0, L0); L2 = unary(L1) plus binary(L1, L0 and L1),
deduplicated by value on the evaluation set (normalised, 9 digits, as BF1), capped at 15,000 by node count then
lexical order (the cap and every size it cuts are reported); L3 = every binary operation on every pair of the capped
L2, streamed, never stored. Wrapper W3 only. Each expression gets the zero-float loss of E and the one-float loss of
c E with c by class-weighted least squares (counted as one fitted float). Evaluation set: every SEARCH point of the
six non-SPARC classes and 400 SPARC SEARCH points (seed 20261205). Kept: per node count the 200 best by each loss, and
every expression with loss <= 0.8 x the loss of E = 0. Kept expressions are re-scored on the full SEARCH set. Ranking:
description length DL = (N_eff/2) log2(L / 1e-4) + nodes x 4 + 32 x floats bits, N_eff = 50 x number of classes.

**(c) PySR 1.5.9 with its installed Julia, offline** (PYTHON_JULIAPKG_OFFLINE=yes; if it tries to download anything,
the lane stops and reports). Binary + - * /; unary square, sw, sp (as in (b), with overflow guards); constant columns
1, 2, 1/2; maxsize 25; at most 2 fitted floats (a loss penalty of 1000 per extra float, as SY1); class-equal weights;
niterations 600 per search in slices of 20 with a checkpoint after each slice; other settings PySR's defaults;
parallelism serial, deterministic, precision 64. Wrappers W3 and W0; seeds 1, 2, 3.

| engine | real | scrambled | planted |
|---|---|---|---|
| (b) | 2 runs (footings) | 2 runs | 2 runs (P1 noise-free, P1 noisy; canonical) |
| (c) | 12 searches (2 wrappers x 2 footings x 3 seeds) | 12 | 8 (P1, P2 x noise-free, noisy x seeds 1, 2; W3, canonical) |

**Run length, fixed here:** (b) about 6.8e8 L3 expressions per run, 6 runs; (c) 32 searches x 600 iterations.
Expected wall time about 4-6 hours on 6 workers, controls included; the budget is 10 hours. Anything not finished at
10 hours of wall time is recorded as not run (in DEPARTURES.md, before any read uses the rest).

## 5. Controls, run and read BEFORE the real read (the real read refuses to run until the controls' read is committed)

- **Scrambled (look-elsewhere):** the target permuted within each class across points (seed 20261205, one permutation
  per footing and wrapper); same engines and run lengths. The null N(k) = the best scrambled loss among entries of
  complexity <= k, per engine, footing and wrapper.
- **Planted:** P1 (zero float, 5 nodes): E = sw(lm) x sp(lx). P2 (two floats, PySR only): E = 0.6 x sw(2.5 lm) x
  sp(lx). Truth evaluated on every class; noise-free, and noisy with each point's own error (seed 20261206). RECOVERED
  iff an entry of the engine's kept set (b) or of any seed's front (c) has rms(E_found - E_true) <= 1e-3 noise-free,
  <= 0.02 noisy, over SEARCH plus VALIDATION points. An engine whose planted form is not recovered reads NO VERDICT on
  real data.
- **Mutate:** the reader with the null margin set to 1e-6 (section 6, A1) applied to the real and scrambled fronts of
  every engine must return nothing.
- **Structure control:** (a) on scrambled data must read R^2_val <= 0.05; on P1 it must name lm and lx as the only
  relevant leaves (Delta R^2_val >= 0.02 for both, < 0.02 for the rest).
- **Gate-card controls** (before any candidate is graded): the incumbent through the lane's gate machinery reproduces
  its recorded word on every computable gate (known answers in section 8); the twin E = 0.5 sw(4 (ly - 6)) (zero in
  galaxies, a boost at planetary accelerations) must be caught by G3.

## 6. Acceptance of a hit, in order, per footing

- **A1 beats the null:** L_search <= 0.9 x N(k) at the candidate's complexity k (same engine, footing and wrapper).
- **A2 holds on validation:** L_val <= 1.25 x L_search and L_val < the incumbent's L_val.
- **A3 beats the incumbent on held-out systems** (single read): L_heldout < the incumbent's L_heldout, with at most 2
  fitted floats (the incumbent's layout carries the share 5.41 and the caustic k = 3 with its R_3 construction).
- **A4 RQ3:** `rebuild_2026_10_22/RQ3_acceptance_v2/acceptance.py` unedited (executed from its own source with a copy
  in F/work as working directory, as SY1's `sy1_stage3.py`, its CRG1 inputs rebuilt INTO THE COPY by the record's
  `rebuild_2026_10_22/CRG1_clean_room_regrade/spec_tools/extract_inputs.py`) does not read REJECTED (no computed row
  FAILS, SY1 A2 item 9). If the inputs cannot be rebuilt, A4 reads NOT EVALUATED and no candidate can read HIT PASSES
  ACCEPTANCE.
- **A5 gate card:** no gate the incumbent PASSES among the computable ones reads FAILS for the candidate, including the
  Solar-System, wide-binary and outer-globular lines (a formula that boosts gravity at planetary or 25 pc scales is
  rejected whatever its fit).
- **A6 both footings:** the same formula with the same floats, leaves at each footing's own a0, passes A1-A5 on both.

**Words, frozen:** HIT PASSES ACCEPTANCE (A1-A6); HOLDS OUT, FAILS ACCEPTANCE (A1-A3 pass; the step and gate that
stopped it are named); BEATS NULL ONLY (A1 only); NO HIT IN THIS GRAMMAR. Each candidate's summary line is its gate
card, for example "8 computable gates: 5 PASSES / 3 FAILS against the incumbent's 4 / 4 on the same gates; G0, G1, G4,
G5, G8, G9, G14 NOT COMPUTABLE FROM A FORMULA". No candidate is described as passing "the gates" without that count.

## 7. Order of reads

1. Controls' read (`controls_read.py`), committed. 2. Real read (`real_read.py`), once: Pareto fronts, A1, A2 per
engine, wrapper and footing; candidates passing A1 and A2 on either footing (at most 20 by validation loss) are named
in `REAL_READ.md` and committed. 3. Held-out read (`heldout_read.py`), once, refusing until REAL_READ.md is committed:
held-out losses (A3), the gate card (A5), RQ3 (A4) for candidates passing A3, both footings (A6), the incumbent beside.
4. RESULT.md. Ranking in RESULT.md: gate card first (a gate the incumbent passes and the candidate fails counts
against it; a gate the incumbent fails and the candidate passes counts for it), then held-out loss, then size.

Pareto fronts (complexity against SEARCH and VALIDATION loss) are reported per engine, wrapper and footing with the
incumbent's position, and the ten best candidates in plain algebra with their constants.

## 8. The gate card (owner's addition): which gates a closed-form formula can be graded on

Gates and lines as frozen in `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` section 3; form B's
words from `closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md` with G8 by
`closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md` (10 PASSES / 5 FAILS: G0, G2, G10, G11, G13 / 1 NOT
DECIDED: G15). A candidate is form B's action (rules 1-4, its screen L* = 24 pc as the gate numbers were computed)
with the layout of rules 5 and 6 replaced by the formula: inside L* the law is screened and the candidate's g is
g_N 10^E plus the screen's own G M/L*^2 (W3), or g_N 10^F (W0, no screen assumed). The incumbent is E = 0 there.

| gate | for a formula | how computed here | incumbent's known answer to reproduce |
|---|---|---|---|
| G0 action | NOT COMPUTABLE FROM A FORMULA | - | FAILS (recorded) |
| G1 S3 quadrupole | NOT COMPUTABLE FROM A FORMULA (Q2 is a property of the field equation) | - | PASSES (recorded) |
| G2 wide binaries | COMPUTED, a PREDICTED number (mapping not validated against Arm A's own band; stated in every card) | gamma_v = sqrt(10^E (1 + (s/L*)^2)) at s = 20 kAU, M_sys = 1.5 Msun, g_e = 1.778e-10 m/s^2; PASSES iff inside 1.1614-1.1814 (canonical) / 1.1917-1.2267 (alt) | gamma_v - 1 = 8.1e-6: FAILS |
| G3 PPN, planets | S1 NOT COMPUTABLE FROM A FORMULA; S2 COMPUTED; the gate's word is S2's, labelled so | \|g_N (10^E - 1)\| + G M_sun/L*^2 at Mars (1.524 AU) and Saturn (9.537 AU), M_sys = M_sun, g_e = 1.778e-10, against 1.4e-15 and 7.0e-15 m/s^2 | Mars 0.173 of its bound: PASSES |
| G4, G5, G8, G9 | NOT COMPUTABLE FROM A FORMULA | - | PASSES (recorded) |
| G6 outer globulars | COMPUTED as a filter: \|E\| <= 0.01 dex at r_h of NGC 2419, Pal 4 and Pal 14 (CFG332's values, Upsilon_V 1.67, M_sys = L_V x 1.67, g_e from a Hernquist MW of 6e10 Msun, a = 3 kpc, at R_GC) | the incumbent passes by its screen, so the formula must add no layout term there | PASSES |
| G7 no particle | PASSES for every formula (trivially: a formula names no particle) | - | PASSES |
| G10a SPARC | COMPUTED: QX8's statistic (per-galaxy Upsilon on 0.30-1.20, its weights, pooled rms), algebraic, line 0.0660 / 0.0658 (PD1) | `closure_2026_11_06/QX8_sparc_exact_field/qx8.py` `load_sparc`, `fit_one`, `pooled` | the law, algebraic: 0.054087 / 0.053718 within 2e-4: PASSES |
| G10b FG1 tilt | NOT COMPUTABLE FROM A FORMULA (the recorded FAILS is on the exact AQUAL field) | - | FAILS canonical / PASSES alt (recorded) |
| G10c LSB, HUDs | COMPUTED: CDT1's residual D (mean over a row's points of log10(g_obs/g_model)) on the HUD and AGC 114905 rows; FAILS iff \|median HUD D\| > 0.15 or \|D(AGC 114905)\| > 0.15 (line frozen here, the G7 line of G10d; CDT1 has no numeric line) | CDT1's `rowgeom`, the candidate as g_model | R0: HUDs -0.647 / -0.686, AGC 114905 -0.727 / -0.765 within 0.01: FAILS |
| G10d ellipticals | COMPUTED: QX18's `offsets`, line 0.15 | `qx18.offsets(a0, law=...)` | +0.210 / +0.189 within 0.005: FAILS |
| G10 roll-up | FAILS if a computed sub-row FAILS, else PASSES; G10b printed beside | | FAILS |
| G11a KiDS outer | COMPUTED: PD1's frozen statistic, \|log10(g_model / g_law(g_bar))\| <= 0.05 at all KiDS RAR points, r = sqrt(G M_b/g_bar) | the incumbent through KRR1's `M3_formB` (k = 3, S1) | FAILS (word-level known answer; the number printed beside the record's worst -0.635) |
| G11b KiDS stacks with rule 6 | NOT COMPUTED HERE (RGK1's per-lens chain; the owner placed NO POWER) | - | NOT DECIDED |
| G11c lensing = dynamics | COMPUTED only for a formula of g_N alone (V3W's `w3_lensing.py` with `AQ.nu_simple` set to it); otherwise NOT COMPUTABLE FROM A FORMULA | | 1.129 / 1.035 within 0.01: PASSES |
| G11 roll-up | as the table's rule (FAILS if any computed sub-row FAILS) | | FAILS |
| G12 Gaia DR4 MW | COMPUTED: MWB1 rows and LFL1 through a duck-typed `Sealed` curve (V_c on CFG553's P2 and P5 grids at its five baryon scales; g_N from CFG532's McMillan in-plane field as CFG553 executes it); PASSES iff no MWB1 row reads EXCLUDED and LFL1 does not prefer the rival | `closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py`, `closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py`, executed read-only | the record's sealed form-B curve (CFG553, the RAR kernel nu_mono) through the wrapper: chi2 7.72 / 7.01 within 0.01, every MWB1 row NOT DIAGNOSTIC: PASSES. If the McMillan field cannot be executed, G12 reads NOT COMPUTED HERE |
| G13 clusters | NOT COMPUTED HERE: its recorded sub-rows are properties of form B's share machinery (RB1's retained fraction) or need the record's cluster chains (ZN4, the Bullet, the groups' census). RQ3's B1, B17, B23-B25 and B28 are printed beside as information | - | FAILS (recorded) |
| G14 CMB | NOT COMPUTABLE FROM A FORMULA (a Boltzmann run) | - | PASSES (recorded) |
| G15 DR4 label | NOT DECIDED for every formula (the data's registered label is UNDECIDED; it is the same whatever the formula) | - | NOT DECIDED |

A computable gate whose incumbent known answer is not reproduced reads NOT COMPUTED HERE for every candidate (the
fix, if any, goes in DEPARTURES.md before use). The incumbent on the computable set G2, G3, G6, G7, G10, G11, G12:
PASSES G3, G6, G7, G12; FAILS G2, G10, G11 (4 / 3).

**Hard filters inside the search (zero cost to fit, applied before ranking):** an expression is dropped from every
front if it is non-finite on any SEARCH point, or if it fails G3's S2 line or G6's filter, evaluated at the frozen
Solar-System and outer-globular points above (W3 with the screen; W0 without). These two use no target data and leak
nothing. G2 is not a filter (form B fails it).

**The incumbent on the data (for A2, A3).** SPARC, LITTLE THINGS, dSph, ELL: the law (form B equals the law inside
R_3; RTS1 section 7). HUD and AGC 114905: CDT1's model R0, g_N + min(g_B - g_N, G 59.5 M_b/R^2). KiDS: KRR1's
`M3_formB` (k = 3, S1), g = G M3(r)/r^2. X-COP: rule 5 as RB1 implements it, `pd1_system` (share 5.41) and
`pd1_g_sys` executed from `closure_2026_11_09/RB1_form_b_hot_systems/rb1.py` up to its statistics block, M_sys as
section 1; if that execution fails, X-COP's incumbent is the law and this is said.

## 9. Compute (binding)

At most 6 worker processes, each single-threaded (OMP_NUM_THREADS=1, JULIA_NUM_THREADS=1), each at most 2 GB
resident (the first PySR worker is measured before the rest start; fewer workers if it cannot stay under 2 GB), all
under `caffeinate -i nice -n 17`. Every worker checkpoints at short intervals and exits cleanly on SIGTERM, losing at
most one slice. A driver with its own watchdog needs no agent attention: every 60 s it reads
`memory_pressure | tail -1`, `sysctl -n vm.swapusage` and free disk (`df -k .` free blocks x 1024 / 1e9); it starts
or resumes workers only at >= 35 % free memory; if free memory < 20 %, or swap has grown by > 2 GB since the workers
started, or free disk < 157 GB, it sends SIGTERM to every worker, waits until memory has read >= 40 % free for five
minutes (and disk >= 157 GB), and resumes. Every pause is logged. No network at any point. (At this commit free disk
reads about 160 GB, so another lane's disk use can hold this run; that is by design.)

## 10. Commit order

INVENTORY.md; this file ALONE; code with the driver, watchdog and a smoke test on a toy problem; the controls and their
read; the real read (once); the held-out read (once); RESULT.md. Explicit paths only. Nothing is pushed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
