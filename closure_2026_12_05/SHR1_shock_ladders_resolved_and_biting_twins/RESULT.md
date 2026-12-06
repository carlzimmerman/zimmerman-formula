# SHR1 result: 1-D NOT CONVERGED (m6 converges under both closures; the form rows' young-shock strength still drifts, and b0.4 A's edge shock breaks out at t_end); 2-D BOUNDED, NOT CONVERGED (10 of 12 BOUNDED AND CONVERGED, twins bite); no breakdown anywhere

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is
a gravitating field component, never a particle. **This lane changes no gate word and adopts nothing**: G8b and limit
L5 stay as the owner recorded them. **Footing-independent**: the harness has no a0, so every reading below is the same
on both footings.

**POST HOC IN DESIGN.** Every detector, tolerance and line was written after SHK1's numbers were seen. SHK1's frozen
words (1-D NOT CONVERGED x 6, 2-D NOT DECIDED (TWIN BLIND)) stand as frozen; nothing here re-grades SHK1.

- Owner's go: "Yes, launch it".
- Criteria: FROZEN_CRITERIA.md (7e83478dc4), committed alone before any graded run.
- Departure D1 (42d90b1ef1): the ladder rule's code carried PMIN 0.75 against the frozen 0.6; the code was brought to the frozen text.

## The words

| cell | closure A (charge + momentum) | closure B (charge + Bernoulli) |
|---|---|---|
| 1-D b0.8 | NOT CONVERGED (young-shock strength at t1, t_det + 0.005, t_det + 0.02; t_det at the output quantum) | NOT CONVERGED (young-shock strength at t1, t_det + 0.005, t_det + 0.01; t_det at the output quantum) |
| 1-D b0.4 | NOT CONVERGED (edge shock breaks out at t_end on the finest rungs: t2 strength missing, birth-relative track changes shock) | NOT CONVERGED (young-shock strength at t1, t_det + 0.005, t_det + 0.01; T_half_w, order 0.45) |
| 1-D m6 | **CONVERGED** | **CONVERGED** (C(t_end) at order 0.62; under the uncorrected 0.75 it read NOT, D1) |
| **1-D lane word** | **NOT CONVERGED** (b0.8 A, b0.8 B, b0.4 A, b0.4 B) | |
| 2-D b0.8 l1 / l2 | BOUNDED AND CONVERGED / BOUNDED, NOT CONVERGED (radial G_F) | BOUNDED AND CONVERGED / BOUNDED AND CONVERGED |
| 2-D b0.4 l1 / l2 | BOUNDED AND CONVERGED / BOUNDED, NOT CONVERGED (radial S_l) | BOUNDED AND CONVERGED / BOUNDED AND CONVERGED |
| 2-D m6 l1 / l2 | BOUNDED AND CONVERGED / BOUNDED AND CONVERGED | BOUNDED AND CONVERGED / BOUNDED AND CONVERGED |
| **2-D lane word** | **BOUNDED, NOT CONVERGED** (b0.8 A l2, b0.4 A l2) | |

**No cell reads BREAKS DOWN.** No flag fires on any graded run, in either dimension or closure:
- 1-D: charged speed at most 0.77 against 5 s0 = 6.5-13.9; one vacuum/charged transition; min Pi >= -1e-22 relative;
  no concentration;
- 2-D: charged speed at most 0.80; one transition on every ray; min Pi -2.8e-22; l = 1 guard at most 3.3e-15 eps
  against 1e-6 eps.

The 2-D NOT DECIDED of SHK1 is now a word: the decision measure is twin-validated and fires nowhere. The two misses
are convergence misses in closure A's l2 runs, both at the moment A's shock reaches the vacuum edge (below).

## 1-D: what converged, to what, with orders

Ladder dr = 2.5e-4 ... 1.5625e-5; the three finest decide. Full ladders, orders and Richardson values are in
`grade_shr.out`.

**Late shock (t_end), Richardson values:**

| row | closure | r_s | Delta_v_x | dPi = (Pi_in - Pi_out)/(Pi_in + Pi_out) | T_half_w | C(t_end) |
|---|---|---|---|---|---|---|
| b0.8 | A | 1.02924 | 0.7234 | -0.885 | 0.08071 | 4.92 |
| b0.8 | B | 1.03636 | 0.5410 | -0.818 | 0.08019 | 6.28 |
| b0.4 | A | (edge shock gone at t_end on the finest rungs) | - | - | 0.05459 | 2.52 |
| b0.4 | B | 1.02080 | 0.3846 | -0.896 | 0.05411 (NOT) | 3.15 |
| m6 | A | 1.08675 | 0.9176 | -0.765 | 0.23568 | 6.86 |
| m6 | B | 1.09656 | 0.7492 | -0.749 | 0.23506 | 6.50 |

- Every late shock position, strength and relative Pi jump that exists converges, mostly by the settled clause (last
  difference under a tenth of the tolerance).
- The relative Pi jump replaces SHK1's ratio. It reads -0.75 to -0.90 next to the vacuum edge. SHK1's ratio read
  5e5 at the same shock.
- L1 Cauchy of Pi and v holds in all six cells.
- m6's shock birth: t_det 0.2256 on the finest two rungs, against BL2D3's MOC 0.225545. The form rows' leading shock
  is born at t_det 0.0578-0.0579 (b0.8) and 0.0369-0.0370 (b0.4 B). BL2D3's single-rung second (C-) breakings were
  0.063 and 0.037.

**What still misses, and by how much** (`info_shr.out`):

1. **The young shock's strength in the form rows** (at t1, and 0.005-0.02 after t_det).
   - Over the three finest rungs it moves by 0.11-0.63 of its 5 % tolerance.
   - It keeps falling or is non-monotone at the finest step. For example, b0.8 A at t_det + 0.005 reads 0.1690,
     0.1660, 0.1638 (order 0.44).
   - The same detector converges at order 1.2-1.9 on the exact Burgers nascent shock (KA-S1). So this is the
     problem's own slow approach, not the detector: a young shock beside a steep smooth flank inside the blend's
     non-convex band.
   - m6's young shock converges (t1, t_det + 0.005 ... 0.04).
2. **b0.8's t_det** reads 0.0579, 0.0579, 0.0578. The last difference equals the 1e-4 output quantum, which is the
   settled line (tol / 10 = 1e-4) to within floating rounding (exceeds it by 3e-18). As frozen it reads NOT. In
   exact arithmetic it would pass. No cell word depends on it.
3. **b0.4 B T_half_w**: 0.05483, 0.05461, 0.05444. The order falls to 0.45 (0.72, 1.12, 0.45). The spread is 0.73 of
   the 1 % tolerance. The Richardson value is 0.0541.
4. **b0.4 A: the edge shock breaks out at t_end.**
   - The leading shock reaches the vacuum edge and stops being detected at t = 0.1145 on the finest rung and at
     0.1152 on the next. On the coarser rungs it is still 4-12 cells outside the front at t_end = 0.11537.
   - So at the finest two rungs the t_end lead is the weak first shock at r 1.088, and the birth-relative track
     follows that shock. t_det reads 0.0369, 0.017, 0.0791.
   - The t2 position "converges" (1.0159, 1.0881, 1.0881) only because the last two rungs read the other shock.
     Verified against the framework: this is not a convergence; the cell reads NOT CONVERGED.
   - This is the breakout that SHK1's D4 saw at about 0.11, now reached before t_end by resolution.

**SHK1's own frozen lines, re-read on this lane's three finest rungs (information, not a re-grade):** every one of
them passes in every cell, including the 12-cell Delta_v at t1 and the Pi ratio at t2. Two notes:
- b0.4 A's t2 lines pass only because the lead changed identity (item 4).
- SHK1's rule (d23 <= tol and shrinking) is looser than this lane's on a slowly drifting young-shock strength.

## Closures compared (Richardson values, finest rungs)

| row | late Delta_v_x: (A - B) / B | t2 position | C(t_end) (A - B)/B | before / at t1 |
|---|---|---|---|---|
| b0.8 | **+33.7 %, MATERIALLY DIFFERENT** | A 0.0071 further in | -21.7 % | NOT DISTINGUISHED (T_half_w 0.7 %, t1 strength 1.8 %) |
| m6 | **+22.5 %, MATERIALLY DIFFERENT** | A 0.0098 further in | +5.6 % | NOT DISTINGUISHED (0.3 %, 0.9 %) |
| b0.4 | not compared (A's edge shock has broken out at t_end) | - | -20.0 % | NOT DISTINGUISHED (0.9 %, 3.5 %) |

SHK1 read 19-32 %; at converged values the late strengths differ by 22.5 % (m6) and 33.7 % (b0.8).

## 2-D

Ladders, one rung finer than SHK1 in each direction:
- form rows: radial dr 1e-3, 5e-4, 2.5e-4 at N_theta 64; angular N_theta 64, 128, 256 at dr 1e-3;
- m6: radial dr 2e-3, 1e-3, 5e-4 at N_theta 64; angular N_theta 64, 128, 256 at dr 2e-3.

Each configuration is l1 or l2 at eps 0.1. The runs SHK1 dropped (T-EOS2 and T-GRID2 at (5e-4, 64) and
(1e-3, 128)) are inside the twins' ladders and were run.

- **In the ten BOUNDED AND CONVERGED configurations:**
  - G_ns 0.77-1.34, the same on both ladders;
  - G_F 0.93-1.01 and S_l / eps 0.97-1.01 where converged;
  - K falls 2.2-3.4x per angular doubling, so no grid mode.
- **b0.8 A l2:**
  - radial G_F reads 1.0058, 0.9964, 0.9798, with the steps growing. The angular ladder converges (1.0058, 1.0018,
    1.0014).
  - Closure B's same configuration is flat at 1.0057.
- **b0.4 A l2:**
  - radial S_l reads 1.0045, 1.0082, 0.9401. On the finest radial rung the mean shock radius drops from 1.040 to
    1.036.
  - This is the same closure-A breakout as in 1-D (item 4). It is now reached on some rays of the deformed front
    before t_end.
  - All the flags stay clear.
- Information: SHK1's frozen section 7 lines on these ladders pass everywhere except b0.4 A l2 radial S_l.

## Twins and controls, in one place

**Known answers** (`kas.out`, `ka.out`): 45 of 45 hold and 32 of 32 mutation twins bite.
- SHK1's full suite on the copies;
- KA-R: the copy reproduces SHK1's dr 1e-3 runs bit for bit;
- KA-S1, exact Burgers nascent shock: the extrapolated strength reaches 0.03 % at delta 0.05. SHK1's 12-cell
  difference reaches 2.4 % (twin fails). At delta 0.2 the twin alone would pass; the check is the conjunction, as
  frozen;
- KA-S2, exact Riemann shock states: within 0.2 %. The twin with no layer excluded is 12-15 % off;
- KA-S3, shock next to a 1e-4 near-vacuum state: dPi converges to exact in both closures. SHK1's ratio fails
  under A (2153, 1911, 1862, 1889 against 1909) and passes under B;
- KA-C, the ladder rule: first order and order 2/3 accepted; log drift, order 0.3 and oscillation rejected. The
  tolerance-only twin accepts log drift.

**2-D twins** (b0.8 l2, both closures, all five ladder runs each; `grade_shr_tw.out`):
- T-EOS2 (h - 2 Pi) fires on 5/5 runs under A and under B, through F4 (vacuum opens inside, at t 0.010-0.080);
- T-GRID2 (anti-diffusive theta flux plus seed) fires on 5/5 under A and B through F2 (Pi < 0, first output).

Both fire through F1-F4 alone, so the l1 words are twin-validated too.

**Controls:**
- C-SEED (seeded, HLL; both closures, 10 runs): no flag; guard at most 5e-9 eps; G_ns 1.30-1.33, equal to graded;
- C-HOM (2-D homologous, seeded; 4 runs): no flag; error against exact 8e-8 to 2e-6.

**Caveat, stated as hard as the reading.** The twins bite through the breakdown flags, not through a growth measure.
- T-GRID2's bite rests on the positivity flag (min Pi < -1e-12 max Pi) at the first output. That line is very
  sensitive; it sees loss of positivity, not slow growth.
- No plant weaker than T-EOS2 / T-GRID2 was tried. A slow, positivity-preserving, single-valued instability growing
  by less than the convergence tolerances by t_end would be invisible to the flags.
- The convergence lines (G_ns 10 %, G_F and S_l 0.1) bound it from the other side.

## Departures

- **D1** (42d90b1ef1, then the code fix 46568fd813): the rule's code carried PMIN 0.75 against the frozen 0.6. Fixed
  to the frozen text. It changes one reading (m6 B C(t_end): NOT under 0.75, converges under 0.6) and with it m6 B's
  cell word. The known-answer grade is unchanged (45/45, 32/32).
- **From the brief:**
  - the 2-D configuration word BOUNDED, NOT CONVERGED was added in the criteria (the brief listed BOUNDED AND
    CONVERGED / BREAKS DOWN / NOT DECIDED), because a finished, flag-free ladder can miss a convergence line. Under
    the brief's three words those two cells have no word;
  - C-HOM was added as a second control;
  - the graded 2-D runs are unseeded, as SHK1's.
- **Machine:**
  - 36 jobs reached 1.5-2.04 GB resident (bytes; at most 1.90 GiB). Four 1-D finest-rung jobs exceeded 2.0e9 bytes by
    at most 1.8 % (2.035e9; the in-memory shock record and checkpoint). Recorded here after the fact; memory free
    stayed at 93-94 % throughout the graded runs;
  - during the known answers, memory fell to 15 % free (another lane) and the worker waited as the rules require;
  - disk 160.6-162.4 GB; swap 6.4-7.2 GB and falling.

## Not covered

- 3-D (m != 0) modes.
- Non-classical, kinetic-relation or dispersive shock completions in the blend's non-convex band.
- An exact closure-B Riemann solution across the band.
- Any new term in the action.
- Also not covered:
  - plants weaker than T-EOS2 / T-GRID2;
  - eps = 0.05 linearity runs (SHK1 has them);
  - times past t_end (SHK1 D4 has them);
  - closure-A khronon vorticity in 2-D;
  - the AC2q rows and b0.2.
- The young-shock strength of the form rows and b0.4 A's breakout are not resolved to the frozen lines at
  dr 1.5625e-5.

## Compute (from every stage log: `work/ka.log`, `work/p1.log`, `work/p2.log`, and the parts files' CPU)

| stage | jobs | process time (wall per job) | elapsed | longest job |
|---|---|---|---|---|
| known answers and their twins | 42 | 0.64 h | 02:45-03:02 UTC | 244 s |
| 1-D graded, 2-D twins and controls | 64 | 10.86 h | 03:02-05:15 UTC | 6213 s (1-D m6 A, dr 1.5625e-5) |
| 2-D graded | 60 | 4.22 h | 04:44-05:35 UTC | 1109 s |

- Total about 15.7 process-hours, at most 6 processes at nice 17.
- CPU from the parts files: 1-D 8.36 h, 2-D graded 4.10 h, twins and controls 2.36 h.
- Graded wall 03:02:51-05:34:43 UTC (2 h 32 min), inside the 6 h budget; nothing was cut.
- Development before the freeze (dev_profiles at SHK1's rungs, small Burgers / vacuum tests) took about 15 min of
  process time and is not graded.
- The committed folder is about 4 MB. work/ (117 MB: profiles, logs, development files) is not committed.

## PROPOSED wording for limit L5 (information; not applied; at most 6 lines)

> L5. Spherical / axisymmetric nonlinear test, PN stiffness-only harness (SHK1, SHR1). Past breaking, conservative
> shock-capturing under either unchosen jump pair stays bounded and single-valued through the switch (no flag on
> ladders to dr 1.6e-5 in 1-D and one rung beyond SHK1 in 2-D; twin-validated). m6 converges in 1-D under both pairs.
> The form rows' young-shock strength (~1 % per rung) and closure A's edge breakout at t_end do not meet the
> convergence lines. 10 of 12 l = 1, 2 configurations converge. Late shock strengths differ by 22-34 % between pairs.
