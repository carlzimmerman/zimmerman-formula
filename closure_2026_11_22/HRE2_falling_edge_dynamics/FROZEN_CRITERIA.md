# HRE2 FROZEN CRITERIA: the falling edge (2026-11-22, US evening; UTC 2026-11-23)

Scratch lane, untracked; no commit, no push, no download, no edit of an existing file. CPU only, nice -n 19, <= 4
processes, < 1 GB each, total wall < 1.5 h, deterministic (step caps and simulated-time caps only). Written after
INVENTORY.md and before any script or number of this lane. Cold dark energy is a gravitating field component, never a
particle. Footings canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, graded separately, never pooled.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. PMX1 is not touched.

Disclosure (not blind). I read the files in INVENTORY.md. Before freezing I worked out by hand: (i) the truncated held
energy functional and its edge force (section 2); (ii) the peel / snowplow speed of a pressureless held fluid pulled
by a surface force W per unit area, V_e^2 ~ x^2 w(s_X)/(2 Q'(x)) ~ 0.25 v_f^2 deep in the regime; (iii) t_unit =
r_M/v_f ~ 25 / 46 / 84 Myr (canonical, log M_b 9.4 / 10.45 / 11.5). No script had run.

## 1. Base

L_ACT2 in reading (O), Newtonian, spherical, single-stream held charge, mu_in -> 0 inside (held: N = div P, Gauss
K P = G Q_held(<r)/r^2), stiff unswitched exterior (mu_out = 8.89e6 per Mpc, skin 1/mu_out = 0.11 pc, P -> 0 in the
skin). Units G = a0 = M_b = 1 (K = 4 pi), r_M = sqrt(G M_b/a0), v_f = (G M_b a0)^(1/4), t_unit = r_M/v_f.
w(s) = -s - ln(1 - s); in these units 4 pi R^2 W(P_X) = R^2 w(s_X), s_X = Q_held(<R)/R^2.
Baryons: Plummer, b = 0.3 r_M (STP1's), so the inner law is regular; the law with these baryons is
Q_law(r) = r^2 (-y + sqrt(y^2 + 4y))/2, y = M_b(<r)/r^2; g_law = (M_b(<r) + Q_law(r))/r^2.
Cells: RRG1 rows z = 0, k = 2 and 3, log M_b 9.4 / 10.45 / 11.5, both footings (6 cells per footing). The footing
enters only through x_k (RRG1) and the time unit. t0 = age at z = 0 (H0 = 67.4, Omega_m = 0.31, flat, as HRE1).

## 2. The force law (derived; no free parameter)

Held energy (between switch events ACT2's energy is conserved): H = KE + gravity + E_W, with
E_W = Int over the region where P != 0 of W(P) dV. In the stiff exterior P = 0 beyond the 0.11 pc skin, so with held
shells r_1 < ... < r_n (charges dq_i, S_i = Q_c + sum_{j <= i} dq_j):

    E_W(lambda) = Int_{r_in}^{r_n} r^2 w(S(r)/r^2) dr + (1 - lambda) T(r_n, S_n),   T(R, S) = Int_R^oo r^2 w(S/r^2) dr

lambda = 1 is the truncated halo (main); lambda = 0 is GLR1/STP1's untruncated functional (P = S_n/r^2 continues
outside: the edge force off); lambda = 2 is MUTATE (edge force doubled). The skin's own energy (~ W delta, delta/R_k ~
1e-5) is neglected. Acceleration of held shell i = -(1/dq_i) dH/dr_i:

    a_i = r_i^2 [w(s_a) - w(s_b)]/dq_i - g_i  - lambda [i = outermost] r_n^2 w(s_a,n)/dq_n

s_b = S_{i-1}/r_i^2, s_a = S_i/r_i^2, g_i = (M_b(<r_i) + Q_c + all charge below + dq_i/2)/r_i^2. The extra term on the
outermost shell is exactly 4 pi R_e^2 W(P_X) = HRE1 E1(b)'s gate G at skin charge N = 0, acting inward on the charge at
the edge. Derivation check KA-D (sympy, hre2_derive.py): dT/dR = -R^2 w(S/R^2), and the gate (sqrt W + N/sqrt(2m))^2 at
N = 0 equals W; residuals 0.

MODELLING CHOICE (disclosed, the central one). In reading (O) as written, the gate's momentum is unreacted (MDF1): the
force -(h^2/2) grad(mu_K^2/K) sits on the explicit count map, not on charge. Reading (H) (computed here) lets the
held set's boundary carry the gate (the count is attached to elements, so the gate moves with the edge charge): the
dynamics is then Hamiltonian in H above, energy is conserved, and the edge charge takes the tension (MDF1's recoil
arm). Reading (U) (as written, unreacted) is graded by argument only (section 5). Gravity on the skin's dust part
(HRE1 F2) is NOT added: gravity couples to the total N, which in the skin is the ambient charge (dust part + Q_k,
polarization part - Q_k). The skin-charge correction N_s sqrt(2W/m) + N_s^2/(2m) is not modelled (HRE1 F4: <= 2.3e-5 W).
Shells interpenetrate after crossing (GLR1 / STP1 / SHK4 convention: push from all held charge enclosed); the first
crossing time is reported; beyond it the evolution is the record's shell convention, not derived from ACT2 (a crossing
is a caustic of the clock flow).

## 3. Set-ups

Numerics: N_sh held shells of equal charge between Q_c = Q_law(r_in), r_in = 0.5 (a fixed central held charge,
gravity and s include it) and Q_law(x_k); positions = the exact discrete equilibrium of the lambda = 0 force
(bisection, as STP1 KA-S). Kick-drift-kick leapfrog, dt = eta min_i min(sqrt(r_i/|a_i|), sqrt(r_i/g_i),
(r_i - sqrt(S_i))/|v_i| (inward movers)), eta = 0.02, dt <= 0.5. s clipped at 0.999999 (STP1); reflection at
r = 0.05 kept as a safety (counted). Step cap 4,000,000 per run. Main N_sh = 200; resolution N_sh = 400.

(A) ISOLATED: the law halo truncated at R_e = R_k = x_k at rest; no infall; run from t = 0 for T_A = t0.
(B) WITH INFALL: start at t_s = t0/2 with the law truncated at x_k(t_s) = x_k (1/2)^(8/9) (self-similar R_k ~ t^(8/9),
as MDF1's front speed); run to t0. Supply S_law (declared; the most generous supply on the record's terms, rule 5's
bookkeeping: exactly the charge that keeps the law up to R_k(t)): converted held charge arrives at rest at R_k(t)
(reading O: conversion at the k-th crossing, at the apocentre that defines R_k) at the rate dQ_law(x_k(t))/dt; it is
injected as one shell of the initial shell charge each time the cumulative supply passes the next multiple. The
unswitched streams are not modelled (their gravity would only add inward pull; their coupled force is <= 2.3e-5 W).
A weaker supply (the record delivers less) can only make holding harder; not run.

## 4. Readouts, lines, words (per cell; a footing's word is the word of >= 5 of its 6 cells, else MIXED)

Sampled 200 times per run: R_e (outermost held shell), R_50, R_90 (held-shell charge radii, Q_c excluded), max s,
Q_held(< R_k)/Q_law(R_k) (R_k(t) in B), f_osc = sum dq v^2 / sum dq g r, energy ledger. Layout D_g = median over held
shells with r <= R_e of |log10 g - log10 g_law(r)|, time-averaged over the last 20 % (A) / 30 % (B) of the run;
line 0.054 dex. Solvability edge: max s >= 0.999 on any held shell.

(A) words:
- STATIC: R_e >= 0.95 R_k at every sample and D_g <= 0.054.
- COLLAPSES (t_c): the solvability edge is reached, or the last-20 % mean R_90 < 0.5 R_90(0). t_c = the first time
  max s >= 0.999 or R_90 < 0.5 R_90(0); reported in Gyr and as t_c/t0.
- CONTRACTS TO A STABLE CORE (radius): not COLLAPSES; last-20 % mean R_90 < 0.95 R_90(0); (max - min)/mean of R_90
  over the last 20 % <= 0.2. Radius = that mean.
- OSCILLATES: none of the above.
- NOT EVALUABLE: KA-E fails in the cell, or the step cap is hit before t_c (before T_A if no collapse).
Layout (separate): ON THE LAW (D_g <= 0.054) / OFF THE LAW.

(B) words:
- STATIONARY WITH INFALL (R_90/R_k, layout): over the last 30 %: (max - min)/mean of R_90/R_k(t) <= 0.2, mean
  R_90/R_k >= 0.5, D_g <= 0.054, solvability edge not reached in the window.
- STEADY OFF THE LAW: the same with D_g > 0.054.
- COLLAPSES: solvability edge reached in the window, or mean R_90/R_k < 0.5 over it.
- NOT STATIONARY: otherwise.
- NOT EVALUABLE: as in A.
The steady edge radius (mean R_e/R_k and R_90/R_k over the window) is reported in every case.

Energy ledger (both): E(t) - E(0) - E_inj(t) (E_inj = sum of H jumps at injection); KA-E line 1e-3 of
(|KE| + |PE| + |E_W|) up to the first clip. Reported: Delta KE, Delta PE, Delta E_W at the end; the energy released by
the edge (decrease of PE + E_W); whether any channel of the action removes it (an outlet), stated.

## 5. Reading (U), by argument (no run)

In reading (O) as written the held charge feels no edge force, so its equations are those of lambda = 0 (KA-S: static).
The clock flow in the empty skin falls (HRE1 T-B) and its flow lines reach the held edge within the skin fall time
(0.6-1.3 Myr): a caustic of the clock flow at the edge, where ACT2 fixes nothing. Word for (U): NOT EVALUABLE BEYOND
THE SKIN FALL TIME (the charge is static up to then; momentum unreacted).

## 6. Known answers and MUTATE

- KA-D: sympy residuals 0 (section 2).
- KA-S = MT-off: lambda = 0, set-up A, N 200, full T_A: max |r/r0 - 1| <= 1e-3 (the halo stays static, GLR1's static
  law). MT-off BITES if KA-S passes and the main word is not STATIC.
- KA-E: energy drift <= 1e-3 up to the first clip, every main run.
- KA-R: N 400 vs N 200 (A and B main): same word in >= 5/6 cells per footing; median |t_c(400)/t_c(200) - 1| <= 0.25
  over cells where both collapse.
- MT-2x (lambda = 2, A, N 200): BITES if the median t_c(2x)/t_c(1x) <= 0.9 over cells where both collapse, or if the
  word changes from a non-collapse to COLLAPSES.
- MT-B0 (B with supply off): must give A's word in >= 5/6 cells per footing (infall off -> A); it BITES as a control if
  so, and the B main word is compared against it.

## 7. Hand estimates (before any script)

- (A) COLLAPSES in every cell, both footings: 70 %. t_c < 0.25 t0: 65 %. Solvability edge reached: 55 %. CONTRACTS TO A
  STABLE CORE: 20 %. OFF THE LAW: 90 %. Edge speed 0.3-0.7 v_f early on: 60 %.
- (B) not STATIONARY WITH INFALL (COLLAPSES or NOT STATIONARY or STEADY OFF THE LAW): 85 %.
- KA-S passes: 95 %. MT-2x bites with ratio near 0.7: 70 %. KA-R passes: 70 %. KA-E passes: 75 %.
- Energy: the released energy goes into held kinetic energy (ringing); the action has no outlet: 90 %.

## 8. What a collapse would and would not imply (stated before numbers)

- Would: rule 5's truncated held halo is not a long-lived state of the action under reading (H) (Newtonian, spherical,
  single-stream held charge, stiff exterior, no sink); keeping it needs an outlet the action does not contain or a
  supply that holds the edge, which (B) tests.
- Would not: it does not grade rule 5 as bookkeeping, does not change any graded row, does not speak to a phase-mixed
  multi-stream halo (PMX1), to non-spherical edges, to reading (U) beyond the skin fall time, or to any physics outside
  this action. It does not say the data favour LCDM or the framework.
