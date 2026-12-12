# HCK1 departures from FROZEN_CRITERIA.md (origin of the criteria: local 3f5ffc81a2)

- **D1 (finding that changes how the static rows read; grading kept as frozen).** The criteria graded B3, B4 and B9 on
  D3's static Helmholtz solution. D2 then showed that for every source moving relative to the cosmic frame (every
  Fourier mode with k.w != 0) the literal P18 has no solution, and the minimal consistent completion H (holder at rest
  in the cosmic frame, T^H_00 = sigma; H2 adds T^H_0i and finds j = 0) is unique with sigma = -2 m_K2 A_h00: it cancels
  the held clock's linear charge exactly, and the linear field equations are GR (G_N/G = 1, gamma = 1,
  alpha1 = alpha2 = 0 for every m_K2). The Sun moves at about 370 km/s relative to the CMB frame, so the static D3 is
  its w -> 0 idealisation, and the limit is not continuous: at v_z = 0 the literal system is consistent (sigma free,
  sigma = 0 gives Helmholtz); at any v_z != 0 it is not. The frozen words are kept and reported first ("static
  reading"); the completion-H reading is reported beside it as information ("H reading"), not as a replacement word.
- **D2 (B6-B8 under the static reading).** The criteria take |alpha| from D2. Under the literal P18 the moving case has
  no solution (D1), so strictly B6-B8 have no literal value. The frozen rule (D2's completion) gives exactly 0 and
  PASSES; the literal reading would be NOT EVALUABLE. Neither changes a branch word.
- **D3 (K3 tool).** The first K3 run used a central-difference derivative; its O(h^2) error gave 2 mismatches at
  2.7e-6 relative (frozen threshold 1e-6). Replaced by a complex-step derivative (exact to rounding): 0 mismatches,
  worst 2.5e-11. No graded number changed (the graded numbers come from the series / closed form, not from K3).
- **D4 (K2 as frozen).** K2's STF1 half reads FAIL as frozen: HCK1 gets 1.7398e-14 kg/m^3 against STF1's printed
  1.7e-14 (+2.34 %, frozen tolerance 2 %). STF1 prints two significant figures; 1.74e-14 rounds to the printed value.
  The PNX1 half passes (5.5202e-12 against 5.52e-12). Kept as FAIL as frozen; the explanation is the rounding of the
  print. A first draft of the script had widened the tolerance to 3 %; that was removed before any word was written.
- **D5 (K4 added).** The ceiling bisection assumes the items are monotone in mu_K; the held potential oscillates once
  mu r > 1. A dense scan (2,000,001 log points from the ceiling to 1e14 per Mpc, exact f) was added after the first
  run: no mu_K passes all six planetary bounds at once. The ceiling stands; Lean covers the monotone part up to
  mu rMars = 1/10 (about 1.35e10 per Mpc).
- **D6 (Lean placement).** Lean files sit in the lane folder and compile with `lake env lean` (no lakefile block),
  as the criteria said; L4 states D1 / D2's read-off in polynomial form only (the equations are sympy's).

## A2 (criteria FROZEN_CRITERIA_A2.md, origin c95799a505)

- **A2-D1 (S1 as run).** The criteria named a generic Dirac loop; the script writes the chain out (phi1 = p_lam,
  phi2 = tau - tau', phi3 = s p + p', phi4 = lam) and computes each time derivative and the full bracket matrix with
  sympy. Same content, no number depends on the change.
- **A2-D2 (J4 mu values).** J4 (information only) uses each footing's own branch values: constant 8.890e6 / 8.889e6
  per Mpc, CTS1 upper ends 1.00 / 0.765 per Mpc (a first draft used 1/Mpc for both; replaced before any word).
- **A2-D3 (S2 scope).** S2's identities are exact in N, N^i, h^ij and f, but the tau, tau' fields enter through
  their ADM velocities and gradients only; the gravitational constraint algebra itself is GR's (cited, not rederived).
- **A2-D4 (RSS).** Lean `maximum resident set size` 5.81 GB (memory-mapped Mathlib oleans; peak footprint 0.14 GB),
  under the 6 GB cap.

## A3 (criteria FROZEN_CRITERIA_A3.md, origin 771121156b)

- **A3-D1 (series extraction).** The first R1 run read c2 long = 0 because coefficients were taken from an unexpanded
  series; the script now expands first (c2 long = a0^2/(2K(A0 + a0)^2) = J''/2). Fixed before any word.
- **A3-D2 (embedded geometry).** The first draft of the embedded (beside) reader had a sign slip in the summed field;
  rewritten as a vector sum on the Sun-GC axis before the first full run. Beside only; moves no word.
- **A3-D3 (H3 numbers dropped).** A draft printed void growth-rate numbers from a mixed-unit formula; removed before
  any word. H3 keeps the symbolic bounded-growth result (Lean L4b) only.
- **A3-D4 (RSS).** Lean `maximum resident set size` 5.78 GB (mapped oleans; footprint 0.14 GB), under the 6 GB cap.

## A4 (criteria FROZEN_CRITERIA_A4.md, origin e9500a26b7)

- **A4-D1 (R as eta).** The frozen radii R in {10, 100, 1000} are run as the tangential frequency eta, with
  s-hat = s/eta in the frozen window (|(s, eta)| = eta sqrt(1 + |s-hat|^2)). Same zero set; no word depends on it.
- **A4-D2 (junction determinant, first run).** The first full run printed "KL FAILS" from two artifacts, both fixed
  before the word was taken:
  - (i) Nelder-Mead left the frozen window (minima at Re s-hat = 1100 and 4480); the minimiser is now confined to
    Re s-hat in [0.05, 1], Im s-hat in [-1.5, 1.5].
  - (ii) The eigenvector basis collapses where two decaying roots coalesce. The clock's spatial root
    -sqrt(H_l/H_t) eta meets the metric root -sqrt(s^2 + eta^2) at s-hat = sqrt(H_l/H_t - 1) = 1 for H_l = 2, H_t = 1,
    and the determinant went to zero there spuriously. The Lopatinskii determinant is defined on the stable subspace
    E^s, so the script now builds E^s from the linearised pencil by ordered QZ.
  - S1, S2 and S4 are unchanged; the KL answer moved from FAILS to HOLDS; the H3 word (through S1) did not move. The
    first run's output files were overwritten; its numbers are quoted here.
- **A4-D3 (cosmetics and beside).** Q0 declared positive (sympy printed Abs(Q0)); S1 growth printed as ranges;
  S2 (e) (physical size of the rate, beside only) added after the first run.
- **A4-D4 (pressure label).** A draft of S4 and Lean N8 called Q f' - f the clock pressure. For L = f(Q) that is the
  energy density a(Q^2 - 1); the pressure (normal stress) is f = a(Q - 1)^2 = L_K. Corrected before the word; the
  conclusion (Q = 1 needed on Sigma) is the same.
- **A4-D5 (lower order).** Dropped as lower differential order: P0 times the second variation of A, the -u.A0
  pieces inside dA, the multiplier lambda n.P. The P0 != 0 grid rows grow faster than the P0 = 0 formula
  (up to G/k = 1.00 in one state); the class (UNBOUNDED) is the same in every theta = 1, Q < 1 row.
- **A4-D6 (RSS).** Lean `maximum resident set size` 5.80 GB (mapped oleans; footprint 0.14 GB), under the 6 GB cap.

## A5 (criteria FROZEN_CRITERIA_A5.md, origin 77235b51da)

- **A5-D1 (E3 beside run).** As frozen, E3 fails e > 0 on CTS1: at u1 = -1e-5 the clock pressure mu u^2/2 exceeds W
  at x = 0.1. A beside run at u1 = -1e-6 passes every check on both footings. It is not graded and not used for the
  word; the B word rests on E1/E1g and E2.
- **A5-D2 (E3 state offsets).** The first run's residual check (4.5e-6) was limited by roundoff in finite differences
  of N, which is about 1. E3 now integrates the offsets N - N1 and m - m1; the equations are the same. Residual
  8e-8. No other E3 check moved.
- **A5-D3 (Row L bug).** The first two runs gave nan for Row L, which read FAIL:
  - the Legendre scan ran to |A| = 400, past the frozen u_max = 100, where the compensated K0_eps is not convex;
  - then the outer root-finder's rtol was set below scipy's floor.
  
  Both were fixed to the frozen range before the word. The first run's R word was NO REPAIR IN CLASS J (Row L), and
  that came from the bug.
- **A5-D4 (beside rate).** The first run crashed at the beside growth-rate step: the limits were re-parsed from
  strings, which dropped the positive=True assumptions. It now uses the sympy objects. Not graded.
- **A5-D5 (reading of the brief).** The brief asks to keep J uncapped "where Pi < 0". A4's cap sits where Pi > 0, so
  the lane reads it as Pi > 0.
- Lead's check beyond the criteria (no word moved): the junction with the repair at eta up to 5000 for the
  thinnest-margin state. Root counting fails on most of the window above eta = 1000, so it is not settled. This is
  reported in RESULT_A5 as FRAGILE.
