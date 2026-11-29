# NEON01 criteria: does relativity open the joint? (frozen 2026-11-29, before any number of this lane)

A fresh attempt, written as the outside model "Neon" from the handoff folder alone, then checked against the record.
Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, run side by side, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing. Not blind.

## What I had seen when writing this

The briefing pages, JCL1, NOGO1 THEOREM.md, OUT1 RESULT.md, MDF1 RESULT.md, the per-cell rows of OUT1
(`out1_numbers.json`) and MDF1 (`mdf1_numbers.json`), and the first screen of the parallel TFD1 / TFD2 lanes (formation
dynamics; this lane does not repeat them). Hand estimates made before writing: in one cell the held field's tension is
about 3e-8 of the mean enclosed energy density; the largest post-Newtonian parameter is a few times 1e-6. No script of
this lane has run.

## Question

The no-go (NOGO1) is proved at Newtonian order (its H12), and the record names "a relativistic moving-front solution"
as the item it most often marks uncomputed (03_THE_OPEN_PUZZLE.md 3.9 item 1; JCL1 7.3, E22). Does relaxing
"Newtonian order" to "full GR for static spherical states, and weak field / slow motion at any post-Newtonian order
otherwise" open any of the no-go's routes?

## Parts and frozen lines

**Part A, exact (full GR, static, spherical).** In a static region the clock's acceleration A is the proper
acceleration of static observers, and slaving K|P| = a0 u/(1+u), u = |A|/a0, follows from E2 at gamma_L = 0 without any
weak-field step. For an anisotropic static spherical source,
A = G (m + 4 pi r^3 p_r / c^2) / (r^2 sqrt(1 - 2 G m / (r c^2))), with m the Misner-Sharp mass and p_r the total
radial pressure. So a held region can end smoothly (A -> 0, hence P -> 0, with no skin) only where
p_r = -m c^2 / (4 pi r^3). With nonnegative dust (H5) and pressureless baryons, the only tension in the action is the
held field's, sigma_rr = W (MDF1 M1(c)). Graded quantity: Rmax = max over cells and over radii 0.05 r_M <= r <= R_k of
W(r) / (m(r) c^2 / (4 pi r^3)).

- Rmax < 1e-3 on a footing: **SMOOTH EDGE EXCLUDED IN GR**.
- Rmax >= 1 anywhere: **SMOOTH EDGE POSSIBLE**.
- otherwise: **NO VERDICT**.

**Part B, perturbative (weak field, slow motion).** Relativistic corrections to every Newtonian ledger enter at
relative size C_PN x eps, eps = max(eps_v, eps_Phi, eps_V, eps_H, eps_W), with eps_v = (v_k/c)^2,
eps_Phi = (integral of g from 0.05 r_M to 10 R_ta) / c^2 (generous depth), eps_V = (V/c)^2,
eps_H = (H(z) R_ta / c)^2, eps_W = max W / (rho c^2) inside R_k. Assumption H-PN (stated, not proved): the field
equations of Eq. A have a regular post-Newtonian expansion with coefficients of order unity; C_PN = 10. Each route's
gap is the smallest relative change of its decisive number that would flip its word, read from the record (table
below; the script checks that each quoted string is in its file).

- min gap >= 100 C_PN eps_max on a footing: **NO ROUTE FLIPS AT WEAK FIELD**.
- min gap < C_PN eps_max for some route: **A ROUTE COULD FLIP** (name it).
- otherwise: **NO VERDICT**.

| route | decisive numbers (record) | gap | file |
|---|---|---|---|
| C2 supply | demand 84-232 / 92-255 against 59.49 / 59.50 | 84/59.49 - 1 ; 92/59.50 - 1 | closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md |
| C3 energy | KE_iso / E_W 0.83-0.89 / 0.83-0.88 (with tail), never 1 | 1 - 0.89 ; 1 - 0.88 | same |
| C1 skin | everything coupled supplies at most 0.12 | 1 - 0.12 | same |
| C4 cones | delay at least 3.5e8 / 3.9e8 s against 10 s | 3.5e8/10 - 1 | same |
| C5 key | tidal key +3.92 / +3.88 dex | 10^3.88 - 1 | same |
| H12 streams | streams supply 0.13-0.25 of the edge momentum | 1 - 0.25 | closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md |
| H4 reach | short by 0.16-0.18 dex at the most favourable corner | 10^0.16 - 1 | same |
| AEK1 | frame folds at 0.13-0.90 / 0.12-0.76 of the front's time | 1 - 0.90 ; 1 - 0.76 | same |
| H10 price | switch costs 5.653-128.6 / 10.62-241.5 times the infall energy | 5.653 - 1 ; 10.62 - 1 | same |
| H8 outlet | R_p <= 1.2e-6 / 1.4e-6 | 1 - 1.4e-6 | closure_2026_11_28/OUT1_outlet_in_the_action/RESULT.md |
| CPF1 charge | 1.727 M_b against C_law 7.4-23.6 | 7.4/1.727 - 1 | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md |
| PMX1 | f_osc <= 0.011 against 0.09-0.31 | 0.09/0.011 - 1 | closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md |

**Part C, the one relativistic channel that is not suppressed: a null thrust.** Rest energy is 1e5-1e6 times the
infall energy, and MDF1 shows a timelike rest-mass decrement cannot carry the edge's momentum. A decrement emitted as
a null beam can (its four-vector is null, not timelike). The edge tension is static (MDF1), so holding it needs a
perpetual thrust F_T, a null power F_T c, so a rest-mass burn of F_T / c per unit time. Graded quantity:
f_burn = (F_T t(z) / c) / Q_ph(R_k), the charge burnt over the age of the universe at z over the held charge inside R_k.

- max f_burn <= 0.01 on a footing: **NULL THRUST SMALL IN AMOUNT**.
- max f_burn >= 0.1: **NULL THRUST LARGE IN AMOUNT**.
- otherwise: **NULL THRUST MODERATE**.

This grades amount only. The construct itself needs a massless field coupled to the charge, a sink of N (H2) and an
emission confined to the skin; none is in Eq. A, and this lane does not build one.

**Lane word.** **RELATIVITY DOES NOT OPEN THE JOINT** if Part A is SMOOTH EDGE EXCLUDED IN GR and Part B is NO ROUTE
FLIPS AT WEAK FIELD, on both footings; **RELATIVITY OPENS** (with the part) if A is POSSIBLE or B COULD FLIP;
otherwise **NO VERDICT**. Part C is reported beside the word and does not enter it.

## Inputs

Cells: the 24 of MDF1 (`closure_2026_11_22/MDF1_mass_defect_payment/mdf1_numbers.json`: footing, z 0 / 0.3, k 2 / 3,
log M_b 9.4 / 10.45 / 11.5, x_k, x_ta). Baryons a Plummer sphere of scale 0.3 r_M (as MSE1 and OUT1). The law's field
g = [g_N + sqrt(g_N^2 + 4 g_N a0)] / 2; held charge Q_ph(r) = g r^2 / G - M_b(<r); K|P| = G Q_ph / r^2;
W = a0^2 w(s) / (4 pi G), s = K|P| / a0, w(s) = -s - ln(1 - s). Edge tension F_T = 4 pi R_k^2 W(R_k). Cosmology
H0 = 67.4 km/s/Mpc, Omega_m 0.31 (as OUT1). SI constants CODATA.

## Known answers

- KA1: recomputed v_f and R_k agree with MDF1's vf_kms and R_k_kpc to 1e-6.
- KA2: recomputed W(R_k) at z 0 agrees with OUT1's T_Pa (its tension) to 1e-6.
- KA3 (sympy): the static-observer acceleration above equals G M / (r^2 sqrt(1 - 2GM/(r c^2))) for the Schwarzschild
  exterior, tends to G m / r^2 as c -> infinity, and vanishes at p_r = -m c^2 / (4 pi r^3).

## Wrong twins (each must flip its part's word)

- MT1: W multiplied by 1e9. Part A must not read SMOOTH EDGE EXCLUDED IN GR.
- MT2: c divided by 2000. Part B must not read NO ROUTE FLIPS AT WEAK FIELD.

## Priors (before numbers)

Part A EXCLUDED 95 %; Part B NO ROUTE FLIPS 90 % (H-PN is the weak point); Part C SMALL 60 %.
