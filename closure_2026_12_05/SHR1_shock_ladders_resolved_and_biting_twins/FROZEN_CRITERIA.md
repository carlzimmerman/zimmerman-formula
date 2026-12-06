# SHR1 (shock ladders resolved, twins that bite) frozen criteria

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is
a gravitating field component, never a particle. **This lane changes no gate word and adopts nothing**: G8b and its
limit L5 stay as the owner recorded them. **Footing-independent**: the harness has no a0, so every word is the same on
both footings and nothing is pooled.

**POST HOC IN DESIGN.** Every detector, tolerance and line below was written after SHK1's numbers were seen
(`closure_2026_12_05/SHK1_blend_post_breaking_shock_capturing/`, RESULT.md at e150fd9c25). SHK1's frozen words stand
as frozen and are not re-graded here. SHK1's own frozen lines are re-read on this lane's rungs and printed beside
this lane's lines, as information only.

Committed alone, before any graded run of this lane. Lane id: an unrelated `closure_2026_11_22/SHK2_shock_plus_cooling`
exists; this lane is always named by its folder `closure_2026_12_05/SHR1_shock_ladders_resolved_and_biting_twins/`.

## 0. Why, and the owner's go

SHK1 read 1-D NOT CONVERGED in all six (row, closure) cells and 2-D NOT DECIDED (TWIN BLIND). The owner was asked
(2026-12-06, about 02:17 UTC) "Want me to launch that shock run on the idle cores?", described to him as a
higher-resolution run with repaired twins that turns those two words into words, which cannot make gate G0 pass and
only sharpens how the failure is worded. His answer, verbatim: **"Yes, launch it"**.

The job: decided words for both closures (A: charge + momentum; B: charge + Bernoulli; SHK1 section 1), without
choosing between them. RMF1 (`closure_2026_12_05/RMF1_junction_conditions_and_moving_front/`) found that the action
fixes neither closure; nothing here changes that.

## 1. Code copied from SHK1 (never edited in SHK1's folder)

Copied at the start of this lane, blob hashes of the SHK1 originals (git ls-files -s):
`shk_core.py` 3b60cf6b, `riemann.py` 1e1addf5, `ka.py` ca42715d, `run1d.py` 0d8559f7, `run2d.py` 174f0190,
`grade.py` 5b9809a1. Changes in the copies:
- `shk_core.py`: EOS kind `zero` (h = F = p = c^2 = 0; closure B's v equation is then inviscid Burgers, used by KA-S1);
  inside theta flux `anti` (twin T-GRID2), closure B now uses its own central flux (charge, Bernoulli). SHK1's line
  used A's momentum flux there for both closures; SHK1 ran T-GRID2 under A only, so none of SHK1's numbers is touched.
  A mutation switch for the known-answer twins (section 6), environment variable `SHR_MUT`, unset in every
  non-twin run.
- `ka.py`, `run1d.py`, `run2d.py`, `grade.py`: unchanged copies; this lane's runners and grader are new files
  (`r1d.py`, `r2d.py`, `kas.py`, `grade_shr.py`); `ka.py` is used for SHK1's KA suite on the copies.

**Development before this freeze (stated, not graded):** `dev_profiles.py` ran the copied 1-D scheme at SHK1's own
rungs dr 2.5e-4 and 1.25e-4 (rows b0.8 A/B, b0.4 A/B, m6 A/B at 2.5e-4; b0.8 A/B, b0.4 A, m6 A at 1.25e-4; SHK1 had
published these rungs' numbers), and small Burgers and near-vacuum Riemann runs (N <= 12800). They shaped the layer
rule, the fit degree and the window below. No run at a rung finer than 1.25e-4, no 2-D run and no twin was made
before this commit.

## 2. Detectors (1-D), frozen (`shr_detect.py`)

**(a) Shock strength by one-sided extrapolation.**
- Locate: SHK1's cluster finder unchanged (d6 = v_{i-3} - v_{i+3} >= 0.005 and d6 >= 0.75 d12, gap <= 2, in
  r in [front, 1.6]). Position r_s = SHK1's d6-weighted centroid.
- Steepest face jf | jf+1 = the largest v_i - v_{i+1} inside the cluster.
- Shock layer: on each side, cells are added while the cell-to-cell |dv| exceeds THETA = 0.003 x the steepest face's
  |dv|, at most KCAP = 6 cells; MARGIN = 2 more cells are skipped.
- Fit window: the next LWIN = 8 cells on each side, restricted to charged cells (Pi > 1e-6 max Pi); least-squares
  polynomial of degree 2 in (r - r_s) for v and for Pi, evaluated at r_s. Fewer than MINW = 4 window cells on a side:
  that side's state is missing and the reading is missing on that rung.
- Strength Delta_v_x = v_in - v_out (in = smaller r).
- Why: the extrapolation reads the states the shock actually separates. A fixed 12-cell difference also carries the
  smooth flank, whose contribution falls only as the flank is resolved.

**(b) Replacement of the Pi ratio: the relative Pi jump dPi = (Pi_in - Pi_out) / (Pi_in + Pi_out)** (extrapolated
states, negative parts set to 0).
- It lies in [-1, 1] and is Lipschitz in both states wherever Pi_in + Pi_out > 0.
- It stays finite as either side goes to vacuum: it tends to +-1 there, where SHK1's ratio max/min diverges.
- It carries the same information as the ratio (ratio = (1 + |dPi|) / (1 - |dPi|)).
- Its numerical error is controlled by the states' errors, not by the smaller state.

**(c) The leading shock, its track, and birth-relative times.**
- At each output (every 1e-4, plus BL3's T_half t1 and t_end t2), every cluster is recorded with r_s, d12,
  Delta_v_x and dPi.
- The leading shock at time t = the cluster with the largest d12 (SHK1's choice of lead; d12 is only used to choose).
- The track: start from the leading shock at t2. Step back one output at a time, taking the cluster nearest the
  current position with |dr| <= 0.003. The track ends at the first output with no such cluster.
- **t_det** = the time of the track's first output: the run's own birth time of the leading shock.
- Readings at **t_det + D, D = 0.005, 0.010, 0.020, 0.040**, wherever t_det + D <= t2. The reading time is the output
  nearest t_det + D (outputs every 1e-4).
- Also read at SHK1's labels t1 (BL3 T_half: 0.06771, 0.04488, 0.22821) and t2 (t_end: 0.15528, 0.11537, 0.33038)
  for continuity.

## 3. Ladder convergence rule (frozen; `shr_detect.conv`)

For a scalar Q on a ladder of ratio 2 (coarse to fine), the last three rungs Q1, Q2, Q3 decide; d12 = Q2 - Q1,
d23 = Q3 - Q2; tol T (absolute, or relative to |Q3|). **Q CONVERGES iff all three exist and either**
- (S) |d23| <= T / 10 (settled well inside the tolerance), **or**
- (R) |d23| < |d12|, d12 d23 > 0 (monotone), observed order p = log2(|d12| / |d23|) >= PMIN = 0.6, and the
  Richardson error E = |d23| / (2^p - 1) (p clipped to [0.6, 3]) <= T.

Q_inf = Q3 + sign(d23) E is the reported (Richardson) value; the orders from every earlier triple are printed.

Why PMIN = 0.6: a generic breaking (cubic-root cusp) puts the numerical birth of a shock a time ~ dr^(2/3) late, so
strengths read at a fixed time after breaking can converge at order 2/3 and no better. A first-order quantity passes
(R) when its last difference is at most T (2^p - 1).

Tolerances: Delta_v_x 5 % (relative); r_s 0.005; dPi 0.02; t_det 1e-3; T_half_w 1 %; C(t_end) 5 % (SHK1's).

## 4. 1-D runs, quantities and words

- Rows, data, domain, scheme, both closures, flags: as SHK1 (b0.8, b0.4, m6; r in [0.6, 2.6]; HLL-MUSCL-minmod, SSP-RK2,
  CFL 0.4).
- **Ladder: dr = 2.5e-4, 1.25e-4, 6.25e-5, 3.125e-5, 1.5625e-5** (N = 8000 ... 128000). The three finest decide (three
  rungs finer than SHK1's finest, 1.25e-4).
- Outputs every 1e-4 plus t1, t2. Runs are restartable from checkpoints written every <= 10 min in `work/`.
- **Graded Q per (row, closure):**
  - t_det;
  - at t1 and at t2: r_s, Delta_v_x, dPi of the leading shock;
  - at t_det + D (each D with t_det + D <= t2 on all three finest rungs): r_s, Delta_v_x of the tracked shock;
  - T_half_w (SHK1's definition, outputs every 1e-4);
  - C(t_end);
  - SHK1's L1 Cauchy line on the t_end profiles of the three finest rungs (e23 <= 0.8 e12 and e23 <= 0.02, Pi and v).
- **Flags** (either of the two finest rungs): non-finite; min Pi < -1e-12 max Pi; charged speed > 5 s0; more than one
  vacuum/charged transition in r in [0.6, 1.6]; CONCENTRATION (C(t_end) rises >= 1.6x at both of the last two
  refinements).
- **Words:** BREAKS DOWN (flag named) / CONVERGED (no flag and every graded Q converges) / NOT CONVERGED (failing Q
  listed).
- **1-D lane word:** BREAKS DOWN if any cell does; else CONVERGED if all six cells do; else NOT CONVERGED (cells
  listed).
- **Closures compared** (per row, per Q, at Richardson values): MATERIALLY DIFFERENT if |Q_inf,A - Q_inf,B| >
  3 (E_A + E_B) and > T; else NOT DISTINGUISHED. The A against B difference in late shock strength is reported as
  (Delta_v_x,inf A - B) / B at t2 (SHK1 read 19-32 %).
- **Information, printed beside:** SHK1's frozen section 6 lines on this lane's three finest rungs: its Delta_v (max
  d12), its Pi ratio, its r_s at t1 / t2, T_half_w and C(t_end), with SHK1's rule (d23 <= tol and (d23 <= 0.8 d12 or
  d23 <= tol/5)). Also t_det against BL2D3's breaking times (m6 0.225545 MOC; the form rows' second, C- breaking,
  single-rung, b0.8 about 0.063, b0.4 about 0.037).

## 5. 2-D runs, decision measure, twins, controls, words

Scheme, data, domain R2, graded region and quantities G_ns, G_F, S_l, K: as SHK1 section 7 (copied run2d logic).
Outputs every 0.0025.

**Ladders** (one rung finer than SHK1's finest in each):
- form rows: radial dr = 1e-3, 5e-4, 2.5e-4 at N_theta 64; angular N_theta = 64, 128, 256 at dr 1e-3;
- m6 (SHK1's D1 grids plus one rung): radial dr = 2e-3, 1e-3, 5e-4 at N_theta 64; angular N_theta = 64, 128, 256 at
  dr 2e-3.

Graded: l1 and l2 at eps 0.1, both closures, all three rows (12 configurations x 5 distinct runs).

**Decision measure** (each run; checked at every output, min Pi at every step):
- F1 non-finite;
- F2 min Pi < -1e-12 max Pi;
- F3 charged speed > 5 s0;
- F4 more than one vacuum/charged transition on any ray in r in [0.6, 1.6];
- F5 (l2 runs only) symmetry guard: |P_1 coefficient of the front| > 1e-6 eps at any output.

**Configuration words:**
- BREAKS DOWN (which flag, which run) if any of F1-F5 fires on either of the two finest rungs of either ladder;
- else BOUNDED AND CONVERGED if G_ns (10 % relative), G_F (0.1) and S_l / eps (0.1) converge by section 3's rule on
  both ladders separately and SHK1's GRID MODE rule (K(256)/K(128) >= 0.8 and K(256) >= 1e-4) does not fire;
- else BOUNDED, NOT CONVERGED (failing Q and ladder);
- NOT DECIDED (LADDER UNFINISHED) if a run of its ladders is missing.

**Twins (planted instabilities), run and graded BEFORE any graded 2-D run.** Configuration b0.8, l2, eps 0.1, both
closures, all five runs of the form-row ladders:
- T-EOS2: h - 2 Pi (elliptic in the bulk), unseeded;
- T-GRID2: theta flux = 2 x central - HLL (anti-diffusion), with the 1e-6 Pi checkerboard seed (-1)^j.

A twin run stops at the first output where any of F1-F4 has fired (or at t_end, or after 40 min wall). F5 is recorded
at every output until then.
- **A twin BITES iff the decision measure fires on all five of its runs, under each closure.**
- The l1 words rest on F1-F4 alone (no guard). They are twin-validated only if each twin also fires through F1-F4
  alone on all five runs under each closure; else the l1 words read NOT DECIDED (TWIN BLIND, l1).

**Controls:**
- C-SEED: graded b0.8 l2 data plus the same seed, HLL, both closures, all five runs;
- C-HOM: SHK1's 2-D homologous expansion (blend b0.8, Pc 0.7, H 0.5, r in [1, 3], exact boundary values, to t 1.5)
  with the seed, both closures, at (2e-3, 64) and (1e-3, 128).

The decision measure must fire on none of the control runs (C-HOM: F1-F4; C-SEED: F1-F5).

A twin that fails to bite, or a control that fires, is replaced before any graded 2-D run by a departure committed
alone (the replacement recorded). If no replacement bites, the 2-D lane word is NOT DECIDED (TWIN BLIND: which).

**2-D lane word:**
- NOT DECIDED (TWIN BLIND / LADDER UNFINISHED: which) if the twins or controls fail as above or a configuration is
  unfinished;
- else BREAKS DOWN if any configuration does;
- else BOUNDED AND CONVERGED if all twelve do;
- else BOUNDED, NOT CONVERGED (listed).

Information beside: SHK1's frozen section 7 lines (its conv rule, its UNBOUNDED rule on G_ns) on this lane's ladders,
and G_ns / K of the twins (to show whether they saturate).

## 6. Known answers (all must hold before any graded run; each check has a mutation twin that must FAIL)

Any check failing: the lane word of the dimension it serves is NOT DECIDED (KNOWN ANSWER). A twin that does not bite
is replaced before grading by a departure committed alone.

**SHK1's suite on the copies** (`ka.py`, SHK1's lines unchanged): KA1, KA2, KA3a, KA3b, KA3c, KA4 (1-D and 2-D), KA5,
2-D sphere = 1-D (six rows x closures). Twins (`SHR_MUT`):
- `eos` (numerical EOS h, F, p, c^2 x 1.02; exact references untouched) must fail KA1 and KA2 (each closure) and KA3b;
- `eosx` (exact EOS also x 1.02) must fail KA3a;
- KA3c's twin reads G at 0.9 t_b in both slots and must fail the 1.4 line;
- `geom` (spherical / axisymmetric area factors replaced by planar ones) must fail KA4 (1-D, both closures; 2-D);
- `cons` (outer face charge flux x (1 + 1e-9)) must fail KA5 (charge);
- `geom2d` (geom mutation in the axisymmetric solver only) must fail 2-D sphere = 1-D.

**New known answers (`kas.py`):**
- **KA-S1 (nascent shock, exact).** Closure B with EOS `zero` is inviscid Burgers for v. Planar periodic [0, 1],
  v0 = 0.05 + 0.1 sin 2 pi x, N = 1600, 3200, 6400, 12800, 25600; exact jump and position from characteristics
  (t_b = 1 / (0.2 pi)). Read at t = t_b (1 + delta), delta = 0.05 and 0.2.
  - Pass: at both delta, Delta_v_x at N 25600 within 1 % of the exact jump; the ladder converges by section 3's rule
    (tol 5 %) with Q_inf within 1 % of exact; r_s within 1e-3 of exact.
  - delta = 0.01: information.
  - Twin: SHK1's Delta_v (max d12) on the same runs must fail.
- **KA-S2 (shock states, exact Riemann).** On SHK1's KA2 problems at N = 3200 and 6400, t = 0.2: R1 (blend, closure A,
  convex-hull exact), R3 (m6, A and B, Lax exact), R4 (blend q >= 1, A and B, Lax exact). The leading compressive
  shock's Delta_v_x within 1 % of the exact jump and dPi within 0.005 of exact at N 6400.
  - Twin: mode `x0` (no layer excluded, window means) must fail.
- **KA-S3 (shock next to near-vacuum, exact).** m6 planar Riemann problem Pi 0.6 | 1e-4, v 0 | -0.4 (closure A: the
  2-shock runs into Pi = 1e-4; closure B: Lax solution), N 800 ... 6400.
  - Pass: dPi converges by section 3's rule (tol 0.02) and is within 0.01 of exact at N 6400; Delta_v_x within 1 %
    of exact at N 6400.
  - Twin: SHK1's Pi ratio on the same runs, graded by section 3's rule with tol 5 % and required within 5 % of exact
    at N 6400, must fail under at least one closure.
- For KA-S1 to KA-S3, a check passes only if it passes under every closure it is run with; its twin bites if it fails
  under at least one.
- **KA-C (the ladder rule).** On synthetic ladders (dr ratio 2, five rungs): Q = 1 + 0.05 (dr/dr0) (first order) and
  Q = 1 + 0.05 (dr/dr0)^(2/3) must CONVERGE (tol 5 %); Q = 1 + 0.02 k (log drift, k = rung), Q = 1 + 0.2 (dr/dr0)^0.3,
  and Q = 1 + 0.08 (-1/2)^k must NOT.
  - Twin: the tolerance-only rule (|d23| <= T) must accept at least one of the three non-convergent ladders, i.e.
    fail KA-C.
- **KA-R (copy reproduces SHK1).** r1d.py in SHK1's output mode (outputs every 5e-4, as SHK1's run1d) at dr 1e-3 for
  all six (row, closure): T_half_w, C(t_end), front at t_end and SHK1's t1 / t2 leading Delta_v equal SHK1's
  `parts_1d.jsonl` values to 1e-12 relative.
  - Twin: the same comparison against SHK1's dr 5e-4 values must fail.

## 7. Machine, budget, files, discipline

- At most 6 processes, each <= 2 GB resident, `nice -n 17`. Before every dispatch (`worker.py`):
  - memory free (last line of `memory_pressure`) >= 40 % for up to 6 running, 30-40 % for up to 2, < 30 % wait;
  - swap not risen by > 256 MB since the last check;
  - free disk >= 156 GB (statvfs bytes / 1e9).

  Any failure: wait 90 s and re-check.
- Jobs are restartable: one JSON line per finished job in a parts file, finished jobs skipped, SIGTERM exits cleanly.
  The 1-D finest rungs checkpoint to `work/`.
- Wall budget: 6 h from the first graded run. If the graded set does not fit, a compute departure, committed alone,
  cuts the finest 2-D rungs first; the known answers and the twins are never cut.
- Commits:
  - this file alone;
  - departures one per commit, each before use;
  - code;
  - known-answer outputs;
  - graded outputs (1-D; twins and controls; 2-D);
  - RESULT.md.

  Explicit paths only, never push.
- Out of scope (stated as not covered): 3-D (m != 0) modes, non-classical or dispersive shock completions, an exact
  closure-B Riemann solution across the band, any new term in the action.
- RESULT.md ends with a PROPOSED wording for limit L5 (at most 6 lines, information, not applied).
