# RPS1 FROZEN CRITERIA: scanning form B's relativistic parameter space against data combinations

Frozen 2026-12-02, committed alone (with PARAMETERS.md, COMBINATIONS.md and the gate table `rps1_gates.json`) before the
scan script runs on the gate table. Every gate number is copied from a committed lane named in COMBINATIONS.md; none is
new data. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, scanned separately, never pooled. kappa = 1/2 and
5.41 FITTED. Rule 6 stays ADOPTED. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.

## 1. The space

The axes are PARAMETERS.md section D. Grids (in `rps1_gates.json`, field `axes`), fixed now:

- kappa: 0.20 to 1.20, 201 points (step 0.005); the D4F1 menu values {1/(2 pi), 1/2, 1} fall on or within 0.005 of it.
- s (a0(z) tracking exponent): -1 to 3, 81 points.
- X (share): 3.0 to 8.0, 101 points.
- log10 mu_K [Mpc^-1]: -2 to 9, 111 points.
- log10 L* [pc]: -4 to 4, 161 points.
- m_v (multiplier on v*(z)): 0.25 to 4, 76 points.
- f_hot (rule-5 hot share): 0 to 8, 81 points.
- eta (slip Psi/Phi on galaxy scales): 0.5 to 1.5, 101 points.
- k (caustic index): {1, 2, 3} (XJ1's E1 radius is read as k = 1, as XJ1 does; WLJ2's fixed radii 0.5 and 0.75 R_fold are
  not on the axis).
- junction: {XJ1_exact, BJ1_charge_conserving, ROF1_smooth}.
- n (blend power): {4, 6, 8}; b: {rho_DE, X}.

Every other axis is held at the adopted value while a block is scanned (`adopted` in the gate table).

## 2. One gate per combination

Each gate in `rps1_gates.json` carries: the axes it depends on, a prediction model (a scaling or a record table), the
observed value, sigma_tot = sqrt(stat^2 + sys^2 [+ model]) as the source lane states it (never changed after the scan; the two readings
wider than their lane states are named in section 4b), the
footing(s) it applies to, and a CONTROL: the comparator's z at the same gate as the record prints it (LCDM's predicted halo for QAC1; the
CMB-fitted reference for row 25), or none where the record has no comparator.

- **Exclusion.** A cell is excluded by a gate when z > z_crit, z = |pred - obs| / sigma_tot (two-sided), or the one-sided
  distance for a bound. z_crit is family-wise 3 sigma (alpha = 0.0027) Bonferroni-corrected over the gates evaluated
  on that footing: z_crit = Phi^-1(1 - 0.0027 / (2 N)). This is the look-elsewhere correction. Record lanes that gave
  their result as a word (PASS / FAIL / EMPTY) enter as pass_fail gates and carry their own lane's threshold.
- **Power (the control).** If the control's z also exceeds z_crit, the gate has NO POWER: it is
  reported and prunes nothing. (Example: a row on which the CMB-fitted reference itself fails is not evidence about
  rule 6's k.)
- **Four scans, printed side by side; only PRIMARY gives the verdict.** Each gate carries flags; a flagged gate is
  reported in every scan but prunes only where the table below says.

  | scan | prunes with | purpose |
  |---|---|---|
  | PRIMARY (the verdict) | frozen, evaluated gates only | form B as adopted: rules 5 and 6 are rules |
  | ACTION_ONLY | PRIMARY + gates flagged `rule6_superseded` | rule 6 is not allowed to override where the action's own dust sits |
  | CONDITIONAL_WB | PRIMARY + gates flagged `not_evaluated` (the DR4 wide-binary row, no registered label on 2026-12-02) | what the unlabelled DR4 number would do; never the verdict |
  | FACE_VALUE | every gate: post hoc readings and rows the owner placed NO POWER included | the record's numbers taken at face value |

  `post_hoc`: the lane marks the reading post hoc, or the lane is a TEST lane written after its first known-answer run.
  `owner_no_power`: the scorecard word was placed NO POWER by the owner's decision (row 12). The control (power) rule
  applies in every scan. z_crit is recomputed per scan and footing from the number of gates that could prune there.

## 3. Words

Per axis, per footing:
- **EMPTY** — no grid value survives in its block.
- **PINNED** — survivors exist, bounded on both sides by gates (neither grid edge survives), and the surviving values
  are at most 25 % of the axis's grid.
- **BOUNDED, NOT PINNED** — bounded on both sides, more than 25 % survives.
- **OPEN** — a grid edge survives (at least one side not bounded by any gate).
- **UNTOUCHED** — no powered, evaluated gate depends on the axis.

For the space, per footing:
- **EMPTY** — some block has no surviving cell: form B, as a relativistic family over these axes, is ruled out by the
  combinations at family-wise 3 sigma.
- **PINNED** — every touched axis is PINNED.
- **OPEN** — anything else (the space survives, with at least one touched axis not pinned).

Also printed: whether the adopted point (kappa 1/2, s 1, X 5.41, k 3, XJ1, m_v 1, f_hot 5.41, eta 1, L* at the record's
bound, n 6, b rho_DE) survives every gate, and which gate kills it if not.

## 4. Checks (all must run before the result is written)

- C1: at the adopted point the engine reproduces each source lane's printed z or word on both footings (`c1_expect` in
  the gate table): within 0.02 where the lane prints two decimals (QAC1 d 3.92 / 3.08; DR4HIS1 wide-binary z_C
  +2.67 / +2.99, tolerance 0.01), within 0.05 where it prints one (V3W W3, +0.6 / +0.2 sigma), the FAIL words exactly.
- C2 (independent SI check, `rps1_si_check.py`, separate code): the law's g at R0 for the QAC1 gate (band edges at
  kappa 1/2 must return the lane's band; at kappa 0.6 recomputed from g_N in SI), the mu_K and L* thresholds
  (log10 of the record's numbers), and v*(0) = a0 / (10 (1 + X) H0) = 668.5 / 807.9 km/s with H0 from the footing's a0
  (read from XJ1's candidate file; reported, not a gate).
- Twin T1: z_crit doubled (`--mutate 1`): must change at least one block's survivor count or the twin is reported as
  not biting.
- Twin T2: one gate's observed value moved by 10 sigma in the gate table copy `rps1_gates_MUTATE2.json`: the adopted
  point must change status in that gate's block.

## 4b. Grids and statistics of the gates

The gate table holds, for each gate, its source file and commit and every conversion made here (KDR4's sigma is the
quadrature of the 68 % half-width at the central stellar mass and half the stellar-mass spread of kappa_best; QAC1 uses
the lane's own band-edge distance with the band moved by the law at kappa; HL3's 0.10 dex band and RB1's half-interval
are read as one sigma, which is wider than the lanes' own statements and so prunes less). Nothing is tuned after the
scan; a departure is written to DEPARTURES.md before it is used.

## 5. Sub-lanes

A combination with no lane in the record is listed in COMBINATIONS.md as MISSING. It enters no gate here. If its data
are public and small, a sub-lane RPS1a, RPS1b, ... is frozen with its own criteria before any fetch; Gaia logged-in
queries go only through DP9 under the owner's words "Yes, use login", one job at a time, after the release chain's
jobs. If a permission check refuses something, the exact command is handed to the owner, not worked around.

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
