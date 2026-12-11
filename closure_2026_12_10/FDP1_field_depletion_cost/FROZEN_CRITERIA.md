# FDP1 FROZEN CRITERIA: can the universe pay Model U's bill? (field depletion, transfer by flux, rows that see the field)

Carl's decision (2026-12-10): push every lane; frozen data tests decide; the answer is what is certified in Lean from
first principles. This file is committed alone, before any FDP1 code or number exists.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings (canonical
a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled. Cold dark energy is a gravitating field component. No network;
every input is already on disk; record harnesses are read or exec'd read-only; no other lane's file is written.

## What is being asked

Model U (FXG11 A2, `closure_2026_12_10/FXG11_g11a_fix/`, module `fxg11_u.py`): a collapsed region holds the law's own
charge out to turnaround, C_U = M_b Mph(min(x, x_ta)), Mph(x) = sqrt(1/4 + x^2) - 1/2, x = r / r_M, in place of the
record's X M_b. Its charge factor f = Mph(x_ta)/X is 2.32 / 1.88 / 1.74 / 1.61 across the KiDS bins (canonical). The
cosmic mean charge stays X (conserved, P9; the CMB fixes it), so the field between regions must lose what the regions
gain. FXG11 A2 found E = 0.217 / 0.305 (extra cold in regions, fraction of the cosmic cold), A = 0.343 (outside them),
field deficit D = E/A = 0.63 / 0.89, and left every row that sees the field NOT EVALUABLE. FDP1 asks: (1) is that bill
right, and when is it run up; (2) does action (A) let the charge be moved at all; (3) do the rows that see the field
pass once it is depleted.

## (1) The budget, re-derived

- **K0 (reproduction).** FXG11 A2's own cell: CFG556's halo model exec'd read-only up to `def U_std():` (Tinker08 mass
  function at z 0, M_ta at Delta_ta 11.81, weights W_M), region accounting M_b = (M_ta/h) / ((1 + 1/5.41) X), f(M) =
  Mph(x_ta1 (M_b / M_b,1)^(-1/6)) / X with X, x_ta1 and lg M_b,1 read from `fxg11_a2.json`, M_min = bin 1's region.
  E, A, D must reproduce `fxg11_a2.json` to rel 1e-9 on both footings.
- **Audit of the accounting (printed, no word).** (i) Which mass function and region definition (stated from the
  code); (ii) the volume fraction of the regions, F_ta / Delta_ta, and F_ta at the grid minimum (overlap of
  turnaround regions); (iii) f's range over the primary cell, and the share of E from regions with f < 1 (clusters,
  whose charge U lowers).
- **Redshift (the consistent rule, primary for (3)).** FXG11 mixes a z 0.3 node with a z 0 mass function. FDP1 uses:
  - x_ta(M, z) = x_ta1 (M_b / M_b,1)^(-1/6) (1 + 0.3)/(1 + z): the comoving r_ta is fixed at Delta_ta 11.81, so the
    physical r_ta scales as a, while r_M = sqrt(G M_b / a0) is fixed (a0 constant: the dark energy is a constant here).
  - the Tinker08 mass function at z with sigma(M) D(z) (linear growth of flat LCDM at CFG556's Om, integrated here),
    M_min = bin 1's region at every z.
  - E(z), A(z), F_ta(z), D(z) at z = 0, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6; z_x = the root of E(z) = 0 (the epoch
    the regions start holding more than X). Bracket (beside): Delta_ta 5.55 (EdS turnaround) at every z, which raises
    x_ta by (11.81/5.55)^(1/3).
  - **Words:** **LATE** if z_x < 1089 (the excess is run up after recombination: G14's share at recombination is
    untouched; CMB lensing and ISW see it), **EARLY** otherwise. **FEASIBLE AT ALL z** if 0 <= D(z) < 1 wherever
    E(z) > 0 on the grid, else **INFEASIBLE AT z = ...**. Where E(z) < 0 the field is enriched (printed; Lyman-alpha).

## (2) Does action (A) allow the transfer? (Lean, `FDP1.lean`)

The record's 1+1 weak-field Lagrangian (DJN1, CTS1): L = -rho S - K rho^2/(2 m) + P d_x S - W(P) - Phi_x^2/(2K)
- rho_b Phi, S = theta_t + theta_x^2/2 + Phi, v = theta_x, N = rho + P_x; any stiffness m > 0 (constant or m(theta)).
Proved on record and taken as the hypotheses here: the lock rho = -(m/K) S; S_x = W'(P); the clock's (cold flow's)
acceleration obeys d_x a_c = -K (rho_b + rho) + (W''(P) - K) P_x; Phi_xx = K (rho_b + N), so the baryons' acceleration
g_b obeys d_x g_b = -K (rho_b + N); d_t N + d_x(N v) = 0, no outlet.

A region holding f X M_b of cold with its baryons unchanged (the record's accounting) has a raised cold-to-baryon
ratio, so the charge must cross the baryons' Lagrangian edge. Theorems to state and prove (standard axioms only, zero
sorry):
- `source_difference`: d_x (a_c - g_b) = K P_x + (W'' - K) P_x (ring identity from the two source equations).
- `relative_accel` (linear response W'(P) = K P, symmetric region, so the constant is 0): a_c - g_b = K P = S_x
  = -(K/m) rho_x, for any m > 0.
- `relative_outward`: rho_x <= 0 at the edge (cold density falling outward) => a_c - g_b >= 0 (cold pushed outward
  relative to the baryons).
- `flux_bound` (discrete time, any number of steps): comoving start (relative velocity 0), relative acceleration >= 0
  at every step, N >= 0 at the edge => the outflow is >= 0 and the charge inside the baryons' edge never exceeds its
  start: N_in(n) <= N_in(0). So the region's charge factor obeys f <= 1.
- `free_fall_zero` (S_x = 0, the free branch): a_c = g_b, no relative flux; `held_frozen`: a held zone's charge
  does not change.
- `beyond_linear_witness`: with W'' != K the extra term (W'' - K) P_x takes either sign (two explicit witnesses), so
  outside linear response the sign is NOT DECIDED.
- `need_gt_one`: U needs f = 2.32 / 1.88 / 1.74 / 1.61 (canonical; alt 2.55 / 2.06 / 1.91 / 1.77) > 1 in every bin
  (decide on per-mille integers).

**Word:** **TRANSFER FORBIDDEN** (in the class: 1+1 weak field, linear response, any m > 0, comoving start, N >= 0
and rho_x <= 0 at the edge) if every theorem compiles; beyond linear response **NOT DECIDED** (witness). If any
theorem cannot be proved as stated, the word is **NOT CERTIFIED** and the failing statement is printed.

## (3) Rows that see the depleted field, both footings

**The depleted field (one layout, no fitted number).** Each region with M_ta >= M_min gets U's extra cold dM =
(f - 1) X M_b = (f - 1)(5.41/6.41) M_ta inside r_ta and gives up the same mass from a uniform shell r_ta < r < R_d:
- R_d = r_ta (1 + |f - 1| Delta_ta / (rho_f |D|))^(1/3), rho_f = A / (1 - F_ta / Delta_ta) (the mean field density
  in units of the mean), D at the same z. So the shells of all regions together take D of the field's cold.
- Brackets: **tight** (D = 1: the smallest shell, the largest effect inside it) and **wide** (the same mass spread
  from r_ta to 2 R_d).
- Regions with f < 1 lose charge and their shell gains it (same formula).

**(3a) Galaxy-galaxy lensing at 1 Mpc and beyond (G11a).** FXG11 A2's harness (G11R1 W1 = ISO1, rule 6 CENTRAL, a1 with
the W10 recount, c_F 0.013, B21 data and covariance; raw K1000 D7 GRADE-S beside), exec'd read-only as A2 does; U's
patch plus the shell, applied to lenses and neighbours alike through `NS["M3_formB"]`. D, A, F_ta at z 0.3 from (1).
- Registered cell KRR W1; beside KRR W0, raw D7 W1 / W0; U + (a0) with A2's stored class minimiser u plus the shell.
- **Row word:** PASSES iff all five groups are inside 2 sigma and chi2 <= 73.68 (p >= 0.01). **The 1 Mpc pass must
  hold:** the G1M group word is printed on its own.
- K0: with no shell the registered chi2 must reproduce A2's U (128.90 / 96.25, to 1e-6 rel against `fxg11_a2.json`).

**(3b) CMB lensing, G-H5c and G-H5a.** CTS1 A1's harness (QX3 iter3 + CLASS background, PR4 `best_amp_chi2`, GL1's
`limber_n` with n = 4), exec'd read-only. The depletion enters as R_dep(k, z) = sqrt(P_U / P_rec) of a halo model
(below) multiplying the reference dust history: R = (REFDM / ref) R_dep. G-H5c: dchi2 <= `I2.DCHI2_LINE`; G-H5a:
|amplitude shift| <= 3 sigma_A, both against CTS1's n = 4 dust reference.
- **Halo model (FDP1's, disclosed):** CFG556's grid, Tinker08 / Tinker10 bias at sigma D(z), its concentration;
  the record's region = NFW truncated at r_ta (numerical U_of on CFG556's grid); P = one-halo + P_lin D^2 I^2 with
  CFG556's `spectra_ta` normalisation. U adds dU = dM [Si(k r_ta)/(k r_ta)] (the extra follows U's layout, cumulative
  growing as r, i.e. Mph(x) ~ x) minus dM [W(k R_d) - W(k r_ta)] / (R_d^3 - r_ta^3), W(y) = 3 (sin y - y cos y)/k^3;
  dU(0) = 0. I_U = I_rec + sum W_M b dU / rho / NORM_TA. The ratio of halo-model spectra is put on the harness's
  linear P (disclosed approximation); outside k 1e-3 - 10 h/Mpc the ratio is held at its edge value.

**(3c) Late power, G-H6.** T^2 = P_U / P_rec at k = 1 h/Mpc, z 0, must be >= 0.835, and the sigma8 loss (top hat 8
Mpc/h on the halo-model spectra) <= 1 %. The row is one-sided as written; the sigma8 rise is printed beside ("no upper
line on record").

**(3d) The late window 0.912-1.00 / 0.759-0.765 per Mpc.** CTS1 A1's E-host window ends (arm S, mu constant below
z 0.5, values read from `cts1_a1.json`), with the depletion multiplied in: R = (solve_S(kJ) / ref) R_dep for G-H5c /
G-H5a and T^2 = T^2_stiff x T^2_dep for G-H6. **WINDOW KEPT** if both ends pass all three, else **WINDOW CLOSED
(rows)**. K: without the depletion the ends reproduce `cts1_a1.json` (dchi2, amplitude shift) to 1e-9.

**(3e) Rows with no harness or data on disk: NOT EVALUABLE, named.** ISW (no harness; the depletion is compensated
inside R_d, a few Mpc, so it argues small at ISW scales: argued, not graded); fsigma8 / RSD (no RSD harness for a
nonlinear rearrangement); KiDS cosmic-shear S8 (no data vector on disk); void lensing / void profiles (none on disk);
Lyman-alpha forest at z 2-4 (none on disk; the sign of D(z) there is printed).

## Words, per footing

- **BUDGET PAYABLE** if (1) is FEASIBLE AT ALL z and every graded row in (3a)-(3c) passes (G11a registered cell,
  G1M, G-H5c, G-H5a, G-H6). **BUDGET UNPAYABLE (rows)** otherwise, the failing rows listed; a row that already fails
  under U without the depletion is tagged "(fails without the depletion too)". **NOT EVALUABLE** only if no row in
  (3a)-(3c) could be graded. The window word (3d) is given beside.
- **TRANSFER FORBIDDEN / ALLOWED / NOT CERTIFIED** from (2), one word for both footings (the dynamics carry no a0).

## Controls

- K0 budget (above); K0 G11a (above); K-HM: dU = 0 gives R_dep = 1 to 1e-12; compensation: |I_U(k = 1e-3) - I_rec| <=
  1e-3 at every z; K-lens: R_dep = 1 reproduces the dust reference (dchi2 0 to 1e-9); K-window (above).
- MUTATE: (i) the shell's sign flipped (field enriched by the same mass) must change the registered G11a chi2;
  (ii) the extra without the compensating shell must move I_U(1e-3) off I_rec by > 1e-3 (bites); (iii) Lean twin
  `FDP1_MUTATE.lean` with the lock's sign flipped (rho = +(m/K) S) must fail to compile.
- Machine: nice 15, one thread, peak RSS <= 6 GB, no network; Lean built with `lake env lean` from
  `fable_independent_2026/lean_2026` (the lakefile is not edited).
