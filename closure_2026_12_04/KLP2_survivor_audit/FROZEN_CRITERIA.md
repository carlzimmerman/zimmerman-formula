# KLP2 -- audit of KLP1's survivor kernels: FROZEN CRITERIA

Committed alone, before any code of this lane exists and before any number of this lane is computed.
Information only. POST HOC with respect to Gaia DR4 wherever the registered slight-boost template TP6 is used.
This lane changes no gate word. kappa = 1/2 and the share 5.41 are FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Form B stays the adopted form. Nothing here is adopted, closed or derived. A Lean result is "certified under the
stated inputs". A survivor is a candidate, not a result.

Scope sentence, printed with every word: single-kernel QUMOND, no screen, no second field, discretised; AQUAL by the
record's solver.

## 0. Inventory (read before this file was written)

- Survivors (closure_2026_12_04/KLP1_kernel_linear_programme/, result 2cafaffa02; klp1_survivors.csv / .json): Question C
  canonical t = 0.10 (S1), Question C canonical t = 0.15 (S2), Question C alt t = 0.15 (S3). Each is tabulated for class B1
  and class B2 (they differ only at y <= 0.01, where B2 fixes nu = y^-1/2); both class columns are audited and carry a word
  each. Controls: the Question B kernels B canonical B1 and B canonical B2.
- KLP1 programme (klp1_lp.py @ d5f20180ee): build(), solve() (column scaling, HiGHS tolerances 1e-10, exact monotone
  projection, D2), the y_e grid for Question C (41 points log-spaced over the band interval), the D3 response coefficients
  (exact band integration) cached in KLP1's cache/resp_d3_<footing>_16_0.pkl. This lane imports klp1_core, klp1_lp, klp1_pipe
  and klp1_audit read-only and writes nothing into KLP1's folder (the response cache is redirected to this lane's cache/).
  KLP1's first-generation (KT7 quadrature) coefficients are never used as an objective or as a row.
- G1 / G3 audit route (klp1_audit.audit, engine conventions: Sun a0 9.3603e-11 / 1.1312e-10): |Q2| / Park by the exact band
  evaluation of the KT7 integral (D3); G3 by CW1's l = 0 monopole plus the tide (2/3)|Q2| R at Mars and Saturn; gamma_v by the
  copied ARA5 pipeline route (klp1_pipe.gamma_v, seed 20261216, 4 realisations).
- AQUAL Q2: ARA2's solver closure_2026_12_03/ARA2_bare_law_relativistic_action/q2_aqual_new.py @ 354225bc75 (Grid, solve,
  quadrupole, q2_si), imported read-only, kernel mapped to AQUAL by x = y nu(y), mu = 1 / nu (as KLP1's aqual_q2). The record's
  grid puts the inner boundary at 0.01 r_M (y = 1e4) and fits the quadrupole on 0.012-0.05 r_M; it assumes mu = 1 inside.
  The survivors have nu - 1 = 0.27-0.42 up to y = 10^5.75, so the record's grid is invalid for them (KLP1 flagged this).
- G6: closure_2026_12_03/ARA3_action_search_all_gates/gateG6_outer_globulars/ @ 017c535938 (G6_CRITERIA.md,
  g6_solver.py, g6_arm_a_globulars.py). The record's row is D10's (doors_push_2026_10_22/D10_native_Lstar/ @ 3ac0573063):
  3 primary clusters (NGC 2419, Pal 4, Pal 14), Plummer, MW field from the kernel's own law on D10's Hernquist baryons,
  P1-P3 x E_lo / E_mid / E_hi (9 cells per footing), binary-aware likelihood (f_b 0.3, E-P), dchi2_rec against the minimum
  over D10's grid (AQUAL simple, 24 L*, Newton) and the kernel itself. The solver takes any kernel through q(x) = 1 - mu(x),
  dq/dx and nu(y). g6_arm_a_globulars.py runs at module level and cannot be imported; this lane copies its data loading,
  tables(), likelihood and word functions into the lane with source path and commit noted, and imports g6_solver read-only.
  The likelihood tables are D10's stored tables (g6's check A2 showed the recomputation equals them to 1e-9).
- G10a: the record's row "rms 0.0563 / 0.0558 dex against a line of 0.0660" is PD1's P2 SPARC
  (closure_2026_11_09/PD1_phantom_is_dust/pd1.py @ 6bd9621320, sparc()): QX8's loader, mask, weights and per-galaxy
  U fit (closure_2026_11_06/QX8_sparc_exact_field/qx8.py @ 3ba7c78ce6; data real_research/data/sparc_data/*_rotmod.dat and
  SPARC_Lelli2016c.mrt; never SPARC_table.txt), the form-B algebraic law plus QX8's exact-field correction T, and the line
  L0 + 0.010 with L0 = form B's untruncated rms: all rms <= 0.066047 canonical / 0.065826 alt, |mean| <= 0.05, massive tail
  (Vflat >= 250) rms <= 0.047514 / 0.042598 and |mean| <= 0.05 (pd1.json). The correction T exists only for form B's AQUAL
  simple kernel (QX8 parts/); the record has no QUMOND disc solver. The record's algebraic mode of the same grader (QX8 KA1,
  = P4 / EM1 / PAPER67) takes any nu(y).
  Resampling comparison: hunt_2026/f25_profiled_kernel_comparison_mu10.py @ 6f9b445e48 (hunt_lib.load_sparc @ f33d4e86a9:
  147 galaxies, equal-galaxy MSE, a0 and global Upsilon_d profiled, 999 paired galaxy resamples, seed 20260904), the source
  of STANDING's "every Solar-System-safe mu_n (n >= 3) loses to nu_RAR on SPARC in >= 99.8 % of resamples".

## 1. Footings and constants (never pooled)

Each survivor is graded on the footing of its programme (S1, S2 canonical a0 = 9.36e-11; S3 alt a0 = 1.13e-10); the
programme's a0 and g_e = 1.778e-10 are used in the programme, the engine conventions in the audit reads, as in KLP1.
Park line 5.2e-27 s^-2; G3 bounds 1.4e-15 m/s^2 at Mars (1.5237 AU), 7.0e-15 m/s^2 at Saturn (9.5826 AU); TP6 1.0725
canonical / 1.0900 alt. The kernel between and beyond KLP1's nodes is KLP1's (piecewise linear in ln y, its tails).

## 2. Gate order per survivor (stop at the first gate failed; later gates are run for information and carry no word)

1. **Margin.** KLP1's Question C programme for the survivor's footing, class and t, re-solved with the G1 line and every
   G3 line (Mars and Saturn, monopole and tide) at 0.9 of the line, same 41-point y_e grid, D3 coefficients, D2 projection
   check. The optimum kernel M is then read in the engine's conventions (klp1_audit route). PASSES iff (a) a verified
   optimum exists at some y_e; (b) M passes G1 (exact band |Q2| <= 1.0 Park) and G3 (each monopole and tide <= its bound) in
   the engine's conventions; (c) M's pipeline gamma_v >= TP6 on its footing. Reported beside: M's lane-convention ratios,
   the max proxy P and its drop from the untightened optimum.
2. **AQUAL Q2.** ARA2's solver (unchanged code) on a grid with the inner boundary moved inward: rin = 1e-4 r_M
   (y = 1e8), rout = 1000, ns = 420 (same radial step as the record's 300 on [0.01, 1000]), nt = 96, lmax 24, fit window
   1.2e-4 to 5e-4 r_M; external field eta = 1.778e-10 / a0 (engine a0). Admissible only if nu - 1 = 0 for every y >= 4e6
   (r <= 5e-4 r_M), else NOT RUN (inner region not Newtonian). PASSES iff |Q2_AQUAL| <= 0.9 Park (the tightened line of
   gate 1); printed also against 1.0.
3. **G6 outer globulars.** The record's 9 cells on the survivor's footing, the record's rule: FAILS iff dchi2_rec > 3.84
   in all 9 cells; PASSES iff dchi2_rec <= 3.84 in all 9; otherwise NOT DECIDED (Upsilon-prior-limited, n of 9 excluded).
   The robustness label of G6_CRITERIA (variants f_b 0, E-V, segregated tracer 0.8 a, f_b 0 and E-V, at the least-excluded
   cell) is printed beside and does not change the word. Kernel in the solver: q(x) = 1 - y(x)/x with y(x) the inverse of
   x = y nu(y) from a dense monotone table (256 points per node segment, linear in ln x - ln y; strictly increasing closure
   x -> x (1 + 1e-12 k / N) where y nu is flat), dq/dx from the same table; nu(y) for the MW field and checks from KLP1's
   interpolation.
4. **G10a SPARC.** The record's grader in its algebraic mode (QX8 KA1: T = 0) with the kernel's nu(g_bar / a0) g_bar, PD1's
   pooled statistics and PD1's line rule (section 0 numbers; all four conditions). PASSES iff all four hold. The exact-field
   row (T for this kernel) is NOT RUN: the record's T is form B's AQUAL simple kernel only, and there is no QUMOND disc
   solver in the record. Beside it, the f25 resampling comparison (a0 and Upsilon_d profiled; footing-free by construction,
   so it is one row per kernel, not per footing): paired MSE(kernel) - MSE(nu_RAR); LOSES TO nu_RAR if the fraction of
   resamples > 0 is >= 0.998; BEATS nu_RAR if <= 0.002; otherwise UNDECIDED. This label does not change the G10a word and is
   printed with it.

Gates 2-4 are run on the margin kernel M when gate 1 yields one, else on the tabulated survivor; the tabulated survivor S
is also run through gates 2-4 as information (no word from those rows).

## 3. Calibration, before any survivor is graded (a grader that misses gives NOT RUN (CALIBRATION) for its gate)

- Gate 1: the programme re-solved at the original lines (multiplier 1.0) reproduces KLP1's tabled max P for S1, S2, S3
  (0.11615, 0.16000, 0.16822) within 1e-4 relative, and klp1_audit on KLP1's tabulated survivors reproduces KLP1's pipeline
  gamma_v (1.0669, 1.0838, 1.0831) within 0.0005.
- AQUAL: the moved grid gives nu_RAR 6.13 / 6.89 x Park (ARA3 calibrate) within 2 % on both footings, from both the closed-form
  kernel and nu_RAR tabulated on KLP1's grid; mu_10 0.19 / 0.50 printed.
- G6: the copied machinery with the closed-form nu_RAR and mu_10 kernels reproduces the record's per-cell dchi2_rec
  (g6_arm_a_globulars_results.json) within 0.01 in all 18 cells each, words FAILS / FAILS (9 of 9); nu_RAR tabulated on KLP1's
  grid through the lane's tabulated-kernel class within 0.10 per cell and the same word.
- G10a: the algebraic mode reproduces QX8 KA1 for the simple law (0.054087 @ U 0.52 canonical, 0.053718 @ 0.44 alt) and EM1's
  Newton row (0.2528 @ U 1.20) within 0.001 on both footings; the copy with QX8's stored T reproduces PD1's untruncated L0
  (0.05605 / 0.05583) within 0.001. Resampling: the copied f25 reproduces f25's tabled equal-galaxy RMS for nu_RAR (0.2015),
  mu_exp (0.2030), mu_10 (0.2087), mu_5 (0.2076) with a0 and Upsilon_d profiled, within 0.001, and fraction > 0 for mu_10 /
  mu_5 of 1.000 / 0.999 within 0.002.

## 4. Lean (Mathlib, exact integers / rationals)

For each footing, KLP1's Question C programme at t = 0.05, class B1 (class B2 is a subset of B1's feasible set, so B1's
infeasibility implies B2's): a Farkas certificate of infeasibility at every one of the 41 y_e grid points if the compile time
allows (budget: about 2 hours of compile in all, one process), otherwise at the grid points nearest feasibility, where
"nearest" is the smallest band half-width t_feas(y_e) at which the programme at that y_e becomes feasible (bisection to 0.001
dex). Construction: Farkas multipliers by linear programming (HiGHS) on the rows of KLP1's programme (A_ub, both signs of A_eq,
the box as rows); rows with zero multiplier are dropped (infeasibility of a subset of the rows implies infeasibility of all of
them); rows scaled by powers of two and rounded to integers at 2^-60 of each row's largest entry, right-hand sides rounded up,
box rows rounded outward (a relaxation); the integer residual cancelled exactly by box rows; Lean checks by
`decide +kernel` that the multipliers are non-negative, the combination of the rows vanishes and the combined right-hand side
is negative, and concludes that no real x satisfies the listed rows. Planted twin (one per footing, at the y_e nearest
feasibility): the same file with the band rows widened to t_feas + 0.01 (a programme the float solver reads feasible) and the
combined right-hand side recomputed honestly; it must fail to compile. Compile exactly as
closure_2026_12_03/KFP1_kappa_half_formula_chain/lean_run.txt shows: `lake env lean <relative path>` from
fable_independent_2026/lean_2026; nothing in that project edited; no `lake update`, no `lake clean`. lean_run.txt carries the
commands, the sha256 of each .lean file and the full output. Certified under the stated inputs: the discretised programme
with KLP1's D3 response coefficients as inputs, at the listed y_e. Not certified: the coefficients, the continuum limit, the
y_e between grid points, the map.

## 5. Twins that must bite

- The Question B controls B canonical B1 and B canonical B2 must FAIL G10a (line rule).
- nu_RAR must FAIL G1 (lane's engine-convention band read) and G6 (9 of 9) in the lane's graders.
- Newton (nu = 1 at every node, through the lane's tabulated-kernel class) must PASS G1, G3 and G6, and FAIL G10a.
A twin that does not bite is reported as such; the grader it tests then gives NOT RUN (TWIN) for its gate.

## 6. Words (per survivor, per class, on its footing)

- **SURVIVES THE AUDIT**: every gate 1-4 reached and passed (with the 10 % margin of gate 1). It stays a candidate: it has
  no action, and RESULT.md lists which gates of the record's G0-G15 it has still not met.
- **DIES AT <gate>**: the first gate failed, with its number.
- **NO WORD**: a gate reached is NOT RUN or reads NOT DECIDED (the audit continues for information).

## 7. Rules

Work only inside closure_2026_12_04/KLP2_survivor_audit/. Order: this file alone, then code, calibration and twins, the
audit, RESULT.md. Departures only in an append-only DEPARTURES.md, each saying which numbers had been seen. No download, no
web, no new data. At most two processes, nice -n 10, checkpoints on disk, more than 50 GB free on /. Wording: data never
confirm, support, rule out, close or prove anything.
