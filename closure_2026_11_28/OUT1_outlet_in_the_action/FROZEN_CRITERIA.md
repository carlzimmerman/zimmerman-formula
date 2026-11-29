# OUT1 FROZEN CRITERIA (frozen before any script or graded number of this lane)

Scratch lane, untracked. Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, side by side, never pooled. kappa = 1/2 FITTED; not theory closed. CANDIDATE
is never a result. Not blind (INVENTORY.md: the deficit numbers were read before freezing). Any later change goes in
AMENDMENTS.md, marked POST HOC.

## 1. Cells and the two lines
Cells: MSE1's six per footing (z 0; k 2, 3; log M_b 9.4, 10.45, 11.5), inputs x_k, x_ta from MSE1/RRG1/HRE1 json.
For each cell, in units G = a0 = M_b = 1 and in SI:
- **Momentum line.** M_need = (1 - 1/Lambda) F_T (total radial force over the edge; per unit area (1 - 1/Lambda) T),
  with F_T and Lambda (sticking) as MSE1. Ratio R_p = (momentum supplied outward to the edge by the construct) / M_need.
- **Energy line.** E_need = P_out = F_T v_k / 2 (MSE1's D at the balancing flux; per unit area T v_k/2). Ratio
  R_E = (energy power carried OUT of the held region by the construct) / E_need. Energy moved into held motion, held
  charge or dust inside R_k does not count as removed (it is the PMX1 f_osc problem, not an outlet).
- **Health.** SLR1 H6, H7, H8, H10, H11, H12 (INVENTORY D). A construct that needs a value outside a row FAILS HEALTH.

## 2. Constructs (each gets R_p and R_E, or a rigorous upper bound, per cell and footing)
- (a) the gamma_L F(Pi) sector and the multiplier lambda: derive lambda by projecting the P equation on n (sympy), in
  both off-shell writings of A (projected h-A and PAPER70's unprojected A); the P+F sector's clock-frame energy flux
  (momentum density) at a moving front (sympy, any F, any front speed); the F sector's stress, energy density and the
  second flux -lambda P/Q at the skin (Pi < 0) and on the law side of R_k (Pi > 0), with Lstar = 21.7 / 22.9 pc.
- (b) non-spherical exchange: (b1) a baryonic quadrupole (disc of scale B = 0.3 r_M, generous bound eps_2 =
  5 (B/x_k)^2 on the l = 2 force fraction at R_k); (b2) spin (lambda_spin = 0.05, generous); (b3) momentum handed to
  the baryons, graded against H8 as an equivalent extra mass at r_M; (b4) the far field by gravitational quadrupole
  radiation, P_GW <= (G/c^5) eps_2^2 M_tot^2 v_k^6 / R_k^2 (timescale R_k/v_k, an upper bound).
- (c) the clock's own modes: (c1) tensor (c_T = c): spherical 0, non-spherical <= b4; (c2) the leaf mode
  omega^2 = 4 pi G Pi f + 2 pi G Pi Lstar^2 k^2 (SV2 with alpha = beta = lambda_kh = 0, F'' = 1 for q >= 1): maximum
  group speed c_L = Lstar sqrt(2 pi G Pi), gap omega_0 >= sqrt(4 pi G Pi), present only where Pi > 0; (c3) the dust
  acoustic branch of mu_K^2 (Q-1)^2: c_s^2 = c^2 (Q-1)/Q (sympy), with the c_s needed to supply M_need as dust
  pressure, c_s,need = v_k sqrt(2 (1 - sigma)/sigma), sigma = 1/Lambda, and c_s > v_k needed to radiate upstream.

## 3. Outcome words (lane)
- **OUTLET FOUND (CANDIDATE)**: at least one construct has R_p >= 1 AND R_E >= 1 in 6/6 cells on BOTH footings and
  passes health.
- **NO OUTLET IN THE ACTION AS WRITTEN**: every construct has R_p < 1 or R_E < 1 (value or rigorous upper bound) in at
  least one cell on each footing, or fails health, and every construct is computed or bounded in every cell.
- **NOT EVALUABLE**: some construct can be neither computed nor bounded below its lines in some cell; say which and why.
- Per construct words: SUPPLIES (both lines met 6/6), SHORT (a line missed; give the largest ratio), FAILS HEALTH.
- Scope of the word: Newtonian order plus the gamma_L terms, the record's cells, the action as written (no new term).
  A NO OUTLET word does not cover terms not in Eq. A.

## 4. Checks (all must pass for the lane word to stand)
- KA1: my own SI computation reproduces MSE1's F_T, Lambda and P_out_W per cell to <= 2e-3 relative.
- KA2: my own SI front speed V = (8/9) R_k / t0 reproduces MDF1's V_over_c (z 0 cells) to <= 2e-3 relative.
- KA3 (sympy): projecting PAPER70's P equation on n gives PAPER70's lambda (residual 0); with that lambda the
  P-sector momentum density from PAPER70's T^P vanishes identically (residual 0).
- MUTATE (separate output files, each must FAIL / BITE):
  - MT1: KA1 rerun with w(s) replaced by s^2/2 (wrong energy) must fail KA1.
  - MT2: sympy with the sign of gamma_L n.dF' in lambda flipped: the momentum density must be nonzero.
  - MT3: construct (a) with gamma_L multiplied by 1e16 (Lstar x 1e8): the grader must return R_p >= 1 in at least one
    cell (shows the grader can say yes).

## 5. Prior probabilities (hand estimate, before any number)
- NO OUTLET IN THE ACTION AS WRITTEN: 85 %. NOT EVALUABLE: 12 %. OUTLET FOUND (CANDIDATE): 3 %.
- (a) SHORT by more than 6 orders in R_p and R_E = 0: 80 %. (b) SHORT: 90 %. (c) SHORT: 85 %; c3 FAILS HEALTH: 60 %.

## 6. Compute
One process, nice 19, < 1 GB, a few minutes. sympy for every lemma. No Lean.
