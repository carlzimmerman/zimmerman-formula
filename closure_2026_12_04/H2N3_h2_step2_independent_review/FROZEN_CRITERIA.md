# H2N3 frozen criteria: independent hostile review of H2N2's "STEP 2 MET" for gate sub-row G8b (H2)

Committed ALONE, before any script or number of this lane. Departures go only in the append-only `DEPARTURES.md`, each
saying which numbers had been seen. kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.36e-11, alt
1.13e-10 m/s^2). Rule 6 and P9 stay ADOPTED. This lane adopts nothing and changes no word in any table. Cold dark
energy is a gravitating field component, never a particle.

## 0. What has been read before this file (not blind)

- H2N2 in full: FROZEN_CRITERIA.md (87be9cbf08), DEPARTURES.md D1-D3, DERIVATION.md, RESULT.md (its words, its c table,
  its N1-N4 numbers), H2N2.lean, H2N2_MUTATE.lean. H2N1: FROZEN_CRITERIA.md, RESULT.md (NOT DECIDED (CONVERGENCE)).
  FBR1 G8B_H2_AT_P9.md and AMENDMENT_A5. ARA2 FROZEN_CRITERIA.md line 60. Gate table rows G8, G8a-G8c. BL3 README.
  V3X `v3x_w4c_health.py` lines 115-175 (the L2s it verifies). H2N1 `h2n1_numeric.py` (background format, the
  discretisation, `domain_profiles`), LSB1 `lsb1_core.py` header (W'(Y) = Y / (1 - |Y|)). AC21 iter_6 `form.json`.
- No number has been computed by this lane. The background arrays have not been opened.

## 1. Review questions (each answered in REVIEW.md with file and line)

- Q1 Elimination: does integrating out dP, then dphi, from V3X's L2s give omega^2 eigenproblem V x = omega^2 A^-1 x with
  V = T^-1 - K L^-1, T^-1 = A_H^-1 + G, with the signs H2N2 states? Checked by an own sympy script: (a) the 5-field
  plane-wave determinant of L2s built from the Lagrangian terms directly; (b) the elimination on exact random rational
  matrices (a discrete div D, SPD H, diagonal G > 0), including the phi step.
- Q2 Where I4 (H >= K) comes from and whether it is proved or sampled on B3, B4, B5, both footings.
- Q3 Whether A_H <= L/K => A_H^-1 >= K L^-1 is legitimate here: self-adjointness, form domains, boundary conditions,
  zero in the spectrum, per l and for the full operator.
- Q4 Whether "for every l" and the sharpness claims (Weyl) hold as stated.
- Q5 What the 22 Lean theorems certify, and whether RESULT.md / DERIVATION.md claim more.
- Q6 The reading: Theta-weighted norm vs plain L2 vs H2N1's frozen measure; the floor c(R) -> 0.
- Q7 What is not covered: BL3's nonlinear sense (scoped, not run); the Jeans branch at P9 and H2's wording; what the
  P9 word rests on.

## 2. Own numerical check (`h2n3_check.py`), pass lines

Own code: no import of any H2N1 / H2N2 / SSG1 / V3X / LSB1 module. Reads only H2N2's copies of the background arrays
`ckpt/bg_B4_<foot>_npd1000.npz`, `ckpt/bg_B5_<foot>_npd1000.npz` (sha256 checked against `bg_copies_sha256.txt`),
AC21 iter_6 `form.json` (f'' evaluated exactly per piece in mpmath at 50 digits), and, for calibration only, H2N1's
stored per-case `ckpt/spec_*_dps30.json` (field V_min).

- Units as H2N1 for B4 / B5: lengths L*, K = 1, gamma_L = 1/2, rho_tau = Z, q = Z / Z_b, M_T = 1/(1 - |Y|),
  M_L = 1/(1 - |Y|)^2. Domains B4 [1e-2, 1e4] L*, B5 [1, 1e6] L*.
- Discretisation (own finite-volume code): log-uniform faces, nd = 16, 32, 64 cells per decade; inner face Neumann,
  outer face Dirichlet (H2N1's). Per l: Lmat = stiffness of -Laplacian; Amat = stiffness of -div H^-1 grad with the
  TRUE position-dependent anisotropic H (radial coefficient 1/M_L at faces, angular 1/M_T at cells), not the constant-M
  brackets H2N1 / H2N2 used; Dmat = Lmat - Amat built directly from the coefficients |Y|(2 - |Y|) and |Y| (no
  cancellation). C = W Amat^-1 Dmat Lmat^-1 W (W = cell volumes), V-form = C + W diag(G). l = 1, 2, 3, 4, 8.
- Quantities: lambda_2 = smallest eigenvalue of (V-form, W) (plain L2); lambda_w = 1 + smallest eigenvalue of
  (C, W G) (Theta-weighted); c_grid = min_i G_i; c_edge = gamma_L f''(q(r_out)) at the outer face; float64 rounding
  scale delta = n * 2.2e-16 * (largest |eigenvalue| of the scaled matrix).
- **Pass lines (each case = background x footing x l x nd):**
  - R1 structure: |Y| < 1 at every face and cell of every grid and at every raw node inside the domain (so Dmat has
    non-negative coefficients and Amat <= Lmat exactly); max |Y| reported.
  - R2 weighted: lambda_w >= 1 - max(1e-9, 10 delta_w).
  - R3 plain L2: lambda_2 > 0 and lambda_2 >= c_grid (1 - 1e-9) - 10 delta_2.
  - R4 the constant: c_edge agrees with H2N2's RESULT.md table (B4 2.727e-12 / 5.691e-13, B5 6.817e-7 / 1.423e-7)
    within 1 % relative.
  - R5 calibration: with the constant lower bracket M_lo = min over the domain's raw mid nodes of 1/(1 - |Y|) (H2N1's
    definition), on H2N1's grid formula, my lambda_2 reproduces H2N1's stored V_min at nd 16 and nd 24, lo bracket,
    l = 1, 2, 3, 4, 8, B4 and B5, within 1e-5 relative. If R5 fails, the numerical part of this lane is NOT EVALUABLE on
    that footing (the analytic review stands on its own).
  - Reported, not graded: lambda_2 and lambda_w - 1 against nd (sharpness / pre-asymptotic behaviour); the true-H
    lambda_2 beside the bracket value.
- **Planted-error twins (must bite, else my check is blind and says so):**
  - TW-H (I4 violated): the coefficients 1/M replaced by M (H = K/M <= K), so Dmat <= 0. Bites iff, on every
    background x footing, at least one case has lambda_w < 1 - 1e-6; lambda_2 < 0 counts reported.
  - TW-G (wrong-sign stiffness): G -> -G. Bites iff lambda_2 < 0 in every case.
- Compute: one process, `caffeinate -i nice -n 17 python3 -I -B`, dense float64, under 2 GB and about 20 min. No network.

## 3. Lean

Recompile H2N2.lean (must exit 0) and H2N2_MUTATE.lean (must exit non-zero) from `fable_independent_2026/lean_2026`
with `lake env lean <relative path>`; nothing in that project edited; no `lake update`, no `lake clean`. Output in
`lean_run.txt` with sha256 of both files. Each of the 22 theorems classified: operator content, or arithmetic /
finite-sum algebra under hypotheses.

## 4. Words (per footing, canonical and alt separately, never pooled)

- **STEP 2 MET STANDS:** Q1-Q4 find no error, the numerical lines R1-R5 hold and both twins bite, Lean is described
  accurately, and the reading of the frozen H2 wording needs no limit.
- **STEP 2 MET STANDS WITH LIMITS:** no error in the mathematics that changes the sign of any graded quantity, but one
  or more limits (of domain, measure, scope, or what the P9 word rests on) must travel with the word; each is listed.
- **STEP 2 MET DOES NOT STAND:** a mathematical error that removes the bound (named, with file and line), a negative
  direction in my check on the true operator, or a frozen pass line of H2N2 shown not met.
- Findings graded MUST FIX (the word or a stated claim is wrong as written), SHOULD FIX (accurate but incomplete or
  overstated), NOTE.
