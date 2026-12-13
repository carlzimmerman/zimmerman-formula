# QW5_CLUSTER_U_DYN · DEPARTURES

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_CLUSTER_U_DYN`, wave 2026-12-12. Frozen criteria `bd27f3caa5`.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

- **D1 — the alpha frontier is evaluated on the frozen grid, and the crossings are interpolated.**
  The criteria fix alpha_req as "the smallest alpha at which G13a's line passes" and alpha_hold as "the largest
  alpha at which all four keys hold", on the family C_alpha. The scan is the six-point grid
  {0, 0.15, 0.30, 0.45, 0.60, 0.75, 0.90, 1}; the words use the grid values (alpha_req 0.75 / 0.60,
  alpha_hold 0.15 / 0.30). The linear-interpolation crossings (row 0.624 / 0.511, X-COP 0.250 / 0.349, G-MID-b
  0.514-0.592 / 0.576-0.669) are printed as information in REPORT §5 and in `frontier.*.crossings`; no word
  depends on them alone. The grid already brackets the conflict on both footings.

- **D2 — the blend family is a diagnostic, not a derived mechanism.**
  C_alpha = (1-alpha) C_rec + alpha U is an interpolation of two charge layouts at fixed budget. It is used to
  measure where each key breaks and where the row passes; it is not claimed to be a formation history. The NO-GO
  does not rest on it: the exact part is FDP1 A1's shellwise bound (matter frame) plus f_need > 1, and the
  numeric part is the frozen 144-run scan of the record's own accretion family.

- **D3 — the 144-run scan was "reproduced" from A5's stored parts plus one independent rerun per footing.**
  K2 recomputes A5's frozen WORDS logic independently from A5's 144 stored run records (144 loaded; the word,
  best lifts, shortfalls and the 0/5 reach agree to 1e-9 with A5's committed `fxg13a5.json`). K2b re-runs the
  median KiDS cluster at mu = 3/Mpc, phi = 1 on both footings through A5's own `run5` and reproduces the stored
  fractions bit-for-bit (d_frac 0.0e+00). The full 144 runs were not re-integrated (the frozen control wording
  allows "at least the frozen scan reproduction"); no number is claimed beyond the stored ones.

- **D4 — the record's local density rises are knots of its piecewise-linear-in-ln r representation and are
  reported, not used.**
  On (r_s, r_ta) the stored cold profile shows d ln rho / d ln r increasing at 16-39% of intervals (charge
  fraction 0.254-0.277 median, max 0.891 for the lowest-mass cluster), with interval log-slopes pinned near -3
  between knots. The obstruction statement uses the boundary slope over [0.85, 1.15] r_s, which is negative in
  every cluster (median -2.81 / -2.55; max -1.34 / -2.16); the local rises are not treated as an inward-push
  budget either way. `u_dyn_profile.py`, `u_dyn_chain.py` (K5_record_density_sign) store both numbers.

- **D5 — the held-state test is the baryon-potential-only reading.**
  FDP1 A1 item 4 gives the held density as rho = rho_0 - (m/K)(Phi - Phi_0). The test fixes rho(r_ta) = 0 (the
  most favourable "all charge inside" normalization) and computes the shape with the baryon potential only (no
  cold self-gravity), which is the most spread-out reading. It fails (b) with C(<r_s)/C(<r_ta) 0.040 / 0.031
  median (max 0.178 / 0.142), and at mu = 198/Mpc its amount is 5.8e4 / 5.6e4 C_rec; matching the amount needs
  mu ~ 0.3-2/Mpc. The self-gravitating reading is not solved here; the record's own result (Helmholtz core
  pi/mu = 15.9 kpc, FXG13 A5, CCC1) is cited beside it and fails criterion (d) instead. No number from the
  nonlinear held solve is claimed.

- **D6 — the attainability alpha uses each run's own per-cluster target.**
  A5's KiDS targets are T = 1 for four quantiles and 0.538 / 0.618 for the fifth; alpha(R) = lift / (T - Rec)
  with the run's own T, not 1 - Rec. The two-sided statistic is the maximum over the 30 KiDS runs of
  min(alpha(1.42), alpha(3.0)); the medians are also printed. The max alpha(1.42) of 1.773 canonical comes from
  the smallest denominator (the fifth cluster, T - Rec = 0.10); it is reported, not used.

- **D7 — A3's numbers were re-derived, not trusted.**
  The BASE and U chain runs were re-executed through OTA1's driver (52-60 s per job) and reproduce A3's four
  U cells and X-COP to 1e-3, ZN4's base to 1e-6, and the IDENT mode to 0. A3's `fxg13a3.json` was read only for
  the cross-check of the U cells.

- **D8 — the pre-registered guess was right on the words and is recorded with one miss.**
  FROZEN_CRITERIA §7 guessed NO-GO (scoped), alpha_req near 0.6, alpha_hold near 0.2 (X-COP first), and the
  record's best lift near +0.10. The words, the ordering and the +0.096 best median all match. The miss: the
  interpolated X-COP crossing came out at 0.250 / 0.349 (the guess said "near 0.2") and G-MID-b's crossing at
  0.51-0.59 canonical, not the guessed 0.6.

- **D9 — no Lean layer.**
  This lane is numeric/algebraic; the two exact identities are verified as literal sympy zeros, not in Lean.
  The obstruction itself is quoted from FDP1 A1's Lean-proved theorems (`bernoulli`, `rel_any_W`, `rel_outward`,
  `shellwise_bound`, `factor_le_one`), not re-proved here. Nothing in the lane claims a Lean certification.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
