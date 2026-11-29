# FLH1 FROZEN CRITERIA: a field law whose phantom is not the charge, with a cold part that does not gather (2026-11-29 UTC)

Scratch theory lane, untracked. Written after INVENTORY.md and before any script or graded number. Not blind (the
record lanes in INVENTORY.md were read; a hand expectation is in INVENTORY.md section 4). Cold dark energy is a gravitating
field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.
kappa = 1/2 FITTED; not theory closed. CANDIDATE is never a result.

## 1. The construct (fixed here)

C_u: the v3s action (PAPER70 Eq. A) with the Legendre term moved off the clock onto an independent unit timelike vector u
(an aether, Lagrange multiplier lambda_u for u.u = -1, P orthogonal to u), with no new constant:

    L/sqrt(-g) = [R - 2 Lambda + 2 mu_K^2 (Q - 1)^2]/(4K) + P^m a_m[u] - W(K|P|) - gamma_L F(Pi_u) + lambda u^m P_m + lambda_u (u^m u_m + 1)
    a_m[u] = u^n nabla_n u_m,  Pi_u = nabla_m P^m - P^m a_m[u],  Q = sqrt(-g^{mn} d_m tau d_n tau)

The clock tau keeps only the dust term (the cold part, X = 5.41 per baryon, FITTED). Variant C_u+ adds Einstein-aether
kinetic terms c1..c3 for u (new constants); it is described, not computed.

## 2. Derivations required (sympy, Newtonian reduced 1D Lagrangians; `flh1_derive.py`)

- L1: for L(Q) = mu^2 (Q - 1)^2 / (2K): charge N = L_Q, rho, c_s^2 and k_J^2 = K rho / c_s^2 exact; claim k_J -> mu as Q -> 1.
- L2 (v3s, H1 kept): with the clock's velocity v = theta_x, P A = P (theta_xt + theta_x theta_xx + Phi_x) equals
  -P_x (theta_t + theta_x^2/2 + Phi) up to a total derivative; the theta equation is the continuity equation of
  N_tot = rho - P_x.
- L3 (C_u, H1 dropped): with an independent velocity field v for u, the theta equation carries rho only; the Phi
  equation's source still contains -P_x (the phantom gravitates).
- L4 (C_u): the Euler-Lagrange equation of v is linear and homogeneous in P (1D and 3D), so P = 0 at one time gives P = 0 at
  all times (unique solution of a linear transport equation).
- L5: a standing clock tau = (1 + c) t in a static weak field has N = mu^2 (c - Phi / c^2) / K (hydrostatic Gamma = 2 dust).

## 3. Mechanisms to grade (cells: RRG1 rows, log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3, k 2 / 3, both footings: 12 cells each)

- M0 dust-like (mu at or above W1): lower bounds on the cold mass inside R_k: (a) RRG1's reference supply s_k = C_R_k / demand;
  (b) this lane's test-field infall (no self-gravity) in the free a0-law field of M_b (bracket B2), mass of shells that
  turned around by the cell's z with r_ta <= R_k, ramp (1 Gyr) and at-once; (c) the same with Newton's field (B1, = SLR2a).
- M1 constant mu (pressure, Jeans length 1/mu): hydrostatic cold mass M_c(<R_k) = (mu^2 / G) int_0^{R_k} r^2 [Phi(R_ref) - Phi(r)] dr
  in the law's field; governing zero point R_ref = r_ta (x_ta r_M); brackets R_ref = R_k (most favourable) and 1 Mpc (CPF1).
  mu_cap(cell) = largest mu with M_c(<R_k) <= f_line x demand x M_b. Plus the background cold mass inside R_k at the cell's z
  (reported).
- M2 the law-on regime (the clock does not bind itself): classified from L2-L4 (present or absent in C_u); not separately
  computed beyond L2-L4.
- M3 mu switched by a key: classified against the closed-key list (SLR1 sec. 4, MBS1 R8); the switch factor needed is
  reported (forest line / mu_cap; W1 BBN line / mu_cap).
- M4 others in the record (repulsion by the phantom, wave scale, displacement): classified against X57; not recomputed.

## 4. Numeric lines

| row | line | source |
|---|---|---|
| SPARC shape | M_c(<R_k) / demand(R_k) <= 0.345 (canonical) / 0.215 (alt) | DEC1 [N19] (beside) |
| W1 | mu >= 198.25 per Mpc (z 3400) and >= 8.89e6 per Mpc (BBN) | SLR1 W1 |
| forest | c_s <= 13 km/s at z 2 (loosest pairing of R13's 6-13 km/s, z 2-3) at the mean cold density: mu_F = sqrt(4 pi G rho_c(z)) / c_s; also reported for 6 km/s and z 3 | census_A R13 (this lane's translation through L1) |
| lensing web | mu >= 10 per Mpc | census_A C56 |
| KiDS hosts | mu <= 0.063 per Mpc (record); this lane's own cap: hydrostatic cold inside 1 and 3 Mpc (log M_b 10.45, R_ref = 2 x R, z 0) <= 0.122 of the law's total mass (10^0.05 - 1) | census_A C56; PD1 P2 line 0.05 dex |
| clusters | the law alone is +0.4675 / +0.4345 dex short (X-COP); cold mass the class adds in a log M_b 14 system inside 1 Mpc at the window's mu reported; graded CARRIED (H2_aest_clusters CANNOT) unless the class adds >= +0.43 dex | SLR1 T1; H2 |
| cones | PASS CARRIED if the phantom sits in the metric sector (one metric for photons and gravitons) and P = 0 on FRW | DEC1 Wall 1 scope; THEOREM H9 |
| linear web (the law frame) | the law's phantom off on the linear web, F_web <= 0.00481 / 0.00435 | census_A R10 |

## 5. Words

Per mechanism (per footing): **PASSES THE ROWS GRADED** / **FAILS AT <rows>** / **ABSENT IN THE CLASS** / **ALREADY CLOSED (<lane>)**.

Constant-mu window: **WINDOW** if some mu satisfies every lower line (W1 BBN, W1 z 3400, forest, web) and every upper line
(mu_cap in all 12 cells, KiDS) on a footing; else **EMPTY**, with the gap in dex = log10(max lower / min upper).

Lane word (per footing; same word expected on both):
- **WINDOW (numbers)** if at least one mechanism passes every row graded, including W1 and the forest.
- **EMPTY** if no mechanism inside C_u passes, and the failure is stated row by row.
- **INSIDE CLOSED LANES** if every mechanism's failure is already a closed lane's result with no new number changing it
  (then said with file:line).
- **NOT EVALUABLE** if a known answer fails and cannot be traced.
EMPTY and INSIDE CLOSED LANES may both be stated; the governing word is EMPTY if this lane adds a new number or lemma that
closes a mechanism the record left open, else INSIDE CLOSED LANES.

Priors (hand, disclosed, not blind): EMPTY 70 %; INSIDE CLOSED LANES 20 %; WINDOW 3 %; NOT EVALUABLE 7 %.
Per item: L4 homogeneous in P 85 %; M0 fails SPARC shape in 12 / 12 cells on both footings 90 %; M1 constant-mu EMPTY on both
footings 95 %, gap >= 4 dex 80 %; M2 ABSENT IN THE CLASS 75 %.

## 6. Known answers (must pass, else NOT EVALUABLE)

- KA1: CPF1's mu* (R_ref 1 Mpc): canonical 9.4 k 2 = 21.5, 10.45 k 2 = 10.8; alt 9.4 k 2 = 21.6 per Mpc, within 1 %.
- KA2: COL1 Part 0 check (mu 3.71, 10.45 canonical, R_ref 1 Mpc): M_d / M_ph at 10 / 30 / 100 / 300 kpc = 0.00346 / 0.0184 /
  0.127 / 0.647, within 2 %.
- KA3: SLR2a Q_ta / M_b with Newton's field (B1): 1.1208 (1 Gyr ramp) / 1.5835 (at once), canonical, within 2e-3 relative.
- KA4: demand = (sqrt(1 + 4 x_k^2) - 1)/2 equals RRG1's demand in all 24 rows within 1e-4 relative.
- SI check: r_M = sqrt(G M_b / a0) for log M_b 10.45 canonical = 6.48 kpc (TDK1) recomputed from SI constants.

## 7. MUTATE twins (separate output files `flh1_numbers_MUTATE.out/.json`)

- MT1: the hydrostatic potential uses Newton's field instead of the law: KA1 must FAIL.
- MT2: the B1 test shells feel the law instead of Newton: KA3 must FAIL.
- MT3 (sympy): give u's velocity a gradient form v = theta_x (the clock's): L3 must FAIL (the theta current regains -P_x).

## 8. Compute

One process, nice 19, < 1 GB, minutes. Nothing downloaded; no existing file edited; nothing committed.
