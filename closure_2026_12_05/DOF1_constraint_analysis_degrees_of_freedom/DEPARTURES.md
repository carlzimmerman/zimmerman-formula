# DOF1 DEPARTURES (append-only; each entry committed alone before it is used)

## D1 (compute note, coordinator 2026-12-05 about 15:18 UTC)
Free disk was 165 GB (decimal), attributed to a staged system update, not to a lane. The floor for this lane is 157 GB
free (not 170); work/ stays under 0.5 GB. Checked before every heavy symbolic or Lean step; under 157 GB the lane pauses
and reports. No criterion, case or line changes.

## D2 (scope addition, coordinator 2026-12-05): case (e), form C version 0, information only
Added after the criteria commit, before any computation of it. Form C version 0 as fixed in
`closure_2026_12_05/FMC1_form_c_first_build/FROZEN_CRITERIA.md` section 1 (read only): metric; law-clock tau with the
v3s law sector (P, lambda, W, the Pi^6 screen F), I0 = 0, mu_K = 0.1 per Mpc; a second shift-symmetric clock sigma with
K_s(Q_s) = mu_s^2 (Q_s - 1)^2, mu_s = 1e9 per Mpc (the 5.41 share); barrier S_bar = - Int sqrt(-g) rho_s U(|A|),
rho_s = mu_s^2 (Q_s - 1)/K, U = (v_b^2/2) S(|A|/a_b), S(y) = y^2/(1 + y^2). Questions:
1. constraint structure and count with two clocks, in tau's unitary gauge with sigma dynamical; what changes if aligned;
2. quadratic order about FRW (A = 0) and a static weak-field galaxy (|A| >> a_b plateau; |A| ~ a_b step): mode, ghost,
   gradient instability or tachyon from the barrier; kinetic matrix, dispersion, sign of every eigenvalue;
3. the law-clock's static weak equation with mu_K^2: sign from the action vs the printed div(mu grad Phi) + mu_K^2 Phi =
   4 pi G rho_b; what a Helmholtz sign means beyond 1/mu_K; whether an isolated source's total clock charge is zero at I0 = 0;
4. whether the barrier changes sigma's dust on FRW at linear order (U's first variation about A = 0, and the
   back-reaction on tau's equation).
Twin TW5: S(y) = y (linear in |A|) must show at linear order where y^2/(1 + y^2) does not.
Words: as section 5 of the criteria (counts, spectrum labels); reported under its own heading in RESULT.md, marked
"form C version 0, a construction programme; information only". Priority: cases (a)-(d) first; (e) as far as it gets.

## D3 (ADM check, compute only; before the T1 / T3 rows were produced)
The first T1 run of `dof1_adm.py` (committed version, 6e392b3abc) ran 25 min without finishing, in sympy's 4x4 inverse
of the explicit metric. Changes, none to a line or word: the printed side uses the closed-form ADM inverse metric and
sqrt(-g) = N sqrt(h) instead of a 4x4 inversion; T1's leaf metric is diagonal (three perturbed diagonal entries; every
component, off-diagonal ones included, is still varied in the Euler-Lagrange step); lapse, all three shift components,
all three P_i, lambda and the scalar keep their perturbations. T2 (already printed, all residuals <= 5e-52) is
unchanged. Separately, case (d)'s frozen point B3 failed its own consistency check (FC = 0: spatial diffeomorphisms not
first class, because the frozen background is not a solution); its R1/R2 rows are reported NOT EVALUATED, and (d) is
read from R3 and the decoupled dust calculation in `dof1_formc.py`.

## D4 (after the ADM run printed its word; committed alone before the extra row is computed)
`dof1_adm.py` printed **MISMATCH** (worst 9.2e-3), from one row only: E3 by the Stueckelberg route with tau = t + pert
and P_m taken from T1 unchanged, so that n.P != 0 for the tilted clock (E1 violated). The same check at tau = t (E1
holds) gives ratio -1 exactly (residual 0), and every E1, E2, E4, E5 row on T1-T3 is <= 2.5e-51. The frozen word
stays MISMATCH as printed. Added, as a labelled extra row (not a re-grade): tau = t + pert with P projected onto the
tilted slices (P_m = h_m^n V_n, so E1 holds), to decide whether the printed E3 is an identity on the E1 shell only.
Run with `python3 dof1_adm.py --e3shell` (only the E3 rows are computed).
