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
