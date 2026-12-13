# QW5_B7_LAMBDA — DEPARTURES

Lane folder `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/`. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Before the freeze (as recorded in FROZEN_CRITERIA.md)

A pre-freeze smoke test was run OUTSIDE this folder, in the session scratch area, and produced
nothing that is used here. The two probe files that survive on disk in the lane's `_scratch/`
(`Probe.lean`, `Probe2.lean`) are Lean API probes for `HasDerivAt` of the two terms of `f` and for
`deriv_at_root`; they are untracked, excluded from every commit, and no number or theorem of the
lane depends on them. `_scratch/` remains untracked.

The criteria text says the pre-freeze record was written in `DEPARTURES.md`; no such file survived
the rescue commit `fc15888157`. The facts above are the ones frozen in `FROZEN_CRITERIA.md` itself.

## Continuation (this session)

1. **The rescued module did not compile as found.** `QW5B7_Lambda.lean` at `fc15888157` failed at
   `two_M_from_roots` (line 677): `Unknown identifier 'hM'` and `ring failed` — a `linear_combination`
   term referring to a hypothesis that does not exist in that theorem. Repaired with an explicit
   proof from `cubic_at_root` and `Lam_mul_Q`. No target was dropped: the statement is unchanged.
2. **Auto-bound variable removed.** `kruskal_metric_sds` used `r` without binding it (Lean
   auto-implicit). The binder is now explicit; the statement is unchanged.
3. **Names added to close the frozen list.** The rescued module did not carry compiled statements for:
   the simplicity of each root (`deriv_ne_zero_at_root`), the signs of `f'` at the two roots
   (`deriv_pos_black`, `deriv_neg_cosmo`, i.e. `eps_h = +1`, `eps_c = -1`), `f(3M) > 0` under the
   critical bound (`fL_pos_three_M`), equality in `kappa <= 1/(4M)` only at `r = 2M`
   (`kappa_eq_schwarzschild_iff`), the Nariai value (`nariai_root`, `nariai_deriv_zero`,
   `nariai_kappa_zero`), the non-zero Killing vector on the horizon (`xi_nonzero_on_horizon`), the
   acceleration-zero point (`accel_zero_iff`), and the sample brackets
   (`sample_bracket_black`, `sample_bracket_cosmo`, `sample_root_black_bracket`,
   `sample_root_cosmo_bracket`, `sample_two_roots_tight`, which pins the record's two roots to
   `(2.02, 2.03)` and `(16.2, 16.3)` by IVT plus uniqueness). These are additions, not changes.
4. **The T15 numerical-limit threshold, reported not smoothed.** The frozen wording asks the
   numerical limit at `|r - r_i| = 1e-8, 1e-15, 1e-25` to agree with the closed form to `1e-15`
   relative. The RAW values at finite `delta` differ from the closed form by `O(delta)` — measured
   signed relative differences `-1.029e-8`, `-1.029e-15`, `-1.029e-25` at the black-hole root and
   `-7.566e-10`, `-7.566e-17`, `-7.566e-27` at the cosmological root — because the first Taylor
   coefficient of `Omega` is non-zero (`c1 = -1.02858853...`, `+0.07565810...`). This is the approach
   to the limit, not a disagreement with it. The limit itself is verified two ways: (i) 3-point
   Richardson extrapolation in `delta` agrees with the closed form to `4.2e-20` (root h) and
   `1.1e-24` (root c); (ii) the exact Taylor coefficients `c0..c3` from the sympy series satisfy
   `G - (c0+c1u+c2u^2+c3u^3) = O(u^4)` with residuals `1.68e-17, 1.68e-21, 1.68e-25` (root h) and
   `5.19e-23, 5.19e-27, 5.19e-31` (root c) at `u = 1e-4, 1e-5, 1e-6`. Both are recorded in
   `QW5_B7_LAMBDA_results.out` / `.json` under `Omega_*_rich_*` and `series_*_u4resid_*`.
5. **The ODE cross-check of `w = d_R r` converges slowly.** The theta-substituted RK4 of the
   variational equation converges to `w` only about as `O(1/n)` (a property of that substitution,
   not of the physics); at `n = 16000` it differs from the value used by `5.6e-6` (root sample
   `R = 4`) and `4.0e-6` (`R = 10`). The value used is the implicit derivative of the exact crossing
   time `tau(r,R)`, Richardson-extrapolated over `delta = 1e-4, 1e-5, 1e-6`; the three values agree
   to `1.1e-18` / `2.4e-19`. The ODE difference is REPORTED, not smoothed; the non-stationarity
   threshold `|dg_RR/dtau| > 1e-6` holds by three orders of magnitude either way.
6. **The conformal-factor normalisation is stated.** `Omega_i` is computed with
   `r_* = -(3/Lam)[A_h ln|r-r_h| + A_c ln|r-r_c| + A_3 ln|r-r_3|]` (partial fractions, additive
   constant 0). `Omega_i` is not invariant under rescaling the Kruskal `U, V`; the finite positive
   limit and its closed form are. The `Lam -> 0` reduction to `16 M^2/e` is verified separately with
   the standard Schwarzschild `r_* = r + 2M ln(r/2M - 1)`, exactly (sympy residual `0`).
7. **`M > 0` added where Lean needs it.** `deriv_neg_cosmo` and `deriv_ne_zero_at_root` carry
   `M > 0` in their hypotheses; without it `3M < r` does not imply `r > 0`, so the statements would
   not be true. The frozen scope already says `M > 0`.
8. **Wording of the stationary-point word.** `STATIONARY POINT OF THE ACTION AT EACH ROOT PROVED
   MODULO continuity` cites the record's `BHS1H.A5.stealth_covariant` / `sds_einstein` read-only and
   the QW4_B7_NOVIKRUSAL Reading-A argument extended to the Novikov chart; the Lean statement of the
   Novikov-chart/continuity step is OPEN. Nothing about it is re-proved in this lane.
9. **Housekeeping.** Pathspec commits only; `_scratch/` untracked; no absolute paths in any script
   (all paths derive from `__file__`); no network; no hardware beyond one Lean process at a time.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
