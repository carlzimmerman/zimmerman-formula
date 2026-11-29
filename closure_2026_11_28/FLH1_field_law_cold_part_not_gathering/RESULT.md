# FLH1 RESULT: door H1, a field law whose phantom is not the charge, with a cold part that does not gather (2026-11-29 UTC)

Scratch theory lane, untracked. Nothing added, committed or pushed; nothing downloaded; no existing file edited. Criteria
`FROZEN_CRITERIA.md`, sha256 35dd760918c2220adff20155b8767ab0901c3fd6c6d866ec6de42094e8f70869, frozen 2026-11-29T03:18:17Z
after `INVENTORY.md` and before any script (`FROZEN_SHA256.txt`). Not blind (record lanes read first; disclosed). One POST HOC
amendment (A1, reported only) and one wording note (A2) in `AMENDMENTS.md`. Cold dark energy is a gravitating field
component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 FITTED;
not theory closed. Nothing here says the data favour the framework.

## 1. Words

| | canonical | alt |
|---|---|---|
| **Lane word** | **EMPTY** | **EMPTY** |
| the construct C_u (minimal, no new constant) | no law from a cosmological start (L4) | same |
| M0 cold part dust-like (meets W1) | **FAILS AT SPARC SHAPE** in 12 / 12 cells | **FAILS AT SPARC SHAPE** in 12 / 12 |
| M1 constant mu (Jeans length 1/mu) | **EMPTY**: FAILS AT W1 (+6.50 dex), at the forest (+0.78 dex) and at the web against KiDS (+2.20 dex) | **EMPTY**: +6.60 / +0.89 / +2.20 dex |
| M2 the law-on regime ("the clock does not bind itself") | **ABSENT IN THE CLASS** as a separate mechanism: it is M1 at galaxy-side mu | same |
| M3 mu switched by a key | **ALREADY CLOSED** (closed keys: time-only, own density, depth, environment) | same |
| M4 repulsion by the phantom, wave scale, displacement | **ALREADY CLOSED** (X57 M3, M4; M6 not in the action) | same |
| known answers | KA1-KA4 and the SI check PASS | PASS |
| MUTATE | MT1, MT2, MT3 BITE | BITE |

Priors frozen: EMPTY 70 %, INSIDE CLOSED LANES 20 %. The governing word is EMPTY rather than INSIDE CLOSED LANES because
this lane adds a lemma (L4) and numbers (M1 caps at the turnaround zero point, A1) that the record did not have. Most of
the class does lie inside closed lanes (section 5).

Said plainly:
- **Dropping H1 is easy to write down, and it removes the law's source.** Move the law's Legendre term P.a off the clock
  onto an independent frame u. Then the clock's current is pure dust and the phantom still gravitates (L2, L3). But the
  frame's own equation is linear and homogeneous in P (L4). On FRW, P = 0. So P stays exactly 0, the frame stays
  geodesic, and the law never turns on. In v3s the shared current is what feeds P; it is the same thing as H1. The khronon
  version of this is already on the record (X6 X-D6: zero khronon charge gives Xi = 0, GR + CDM).
- **Even with the law put in by hand, nothing in the action keeps the cold part out.** The only exclusion the action has
  is pressure. For the record's dust term the Jeans length is exactly 1/mu_K, whatever the density (L1). Keeping the
  gathered cold part under the SPARC-shape line needs mu <= 2.80-21.46 per Mpc (canonical) / 2.22-16.98 (alt). W1 needs
  >= 198 and >= 8.89e6, the forest >= 17.0, the lensing web >= 10, and KiDS hosts <= 0.063. No constant mu fits. A switched
  mu needs a closed key.
- **A free phantom pulls the cold part in harder than a counted-once one.** With mu at W1 the cold part is dust. A test
  field that is not self-gravitating, falling in the free law field of M_b alone, turns around 75-355 M_b (canonical) /
  87-409 M_b (alt) by the cell's epoch. That is more than the counted-once fair share of 59.5. It leaves 0.66-1.11 / 0.66-1.11
  of the law's demand inside R_k (A1, phase-mixed), against lines of 0.345 / 0.215.

## 2. The construct and the clock's current (question 1)

C_u, written covariantly (FROZEN_CRITERIA.md section 1):

    L/sqrt(-g) = [R - 2 Lambda + 2 mu_K^2 (Q - 1)^2]/(4K) + P^m a_m[u] - W(K|P|) - gamma_L F(Pi_u) + lambda u^m P_m + lambda_u (u^m u_m + 1)
    a_m[u] = u^n nabla_n u_m,   Pi_u = nabla_m P^m - P^m a_m[u]

- **The static law is unchanged.** In a static field with u along the Killing vector, a[u] is the lapse gradient, the same
  A that v3s's standing clock has. So E2 and the static E4 are v3s's equations, and the a0 law holds exactly. The u equation
  is solved with lambda = 0.
- **The clock's current** becomes nabla_m[(mu_K^2 (Q - 1)/K) n^m] = 0: pure K(Q) dust. **The phantom does not enter it**
  (L3). The Poisson source keeps the phantom: rho_b + rho + P_x in the 1D reduction (L3). So the phantom gravitates without
  being charge, and it has no supply limit.
- **Why v3s has H1** (L2). The clock's acceleration is a gradient, A = d_x(theta_t + theta_x^2/2 + Phi). So P.A equals
  -P_x (theta_t + ...) up to a total derivative. The phantom therefore enters exactly where the dust density does, and the
  clock's equation is the continuity equation of N_tot = rho + P_x. The MT3 twin (give u the clock's gradient velocity)
  brings this back and fails L3.
- **The cost (L4).** The frame's Euler-Lagrange equation is -(d_t + v d_x)[P (1 + gamma F'(Pi))] in 1D, for F = 0, q^6/6
  and q^2/2. In 3D (gamma = 0) it is -(d_t P_i + d_j(v_j P_i)) + P_j d_i v_j. Either way it is linear and homogeneous in P.
  - The FRW frame is geodesic, so P = 0 there, and P = 0 then persists.
  - With P = 0, E2 gives a[u] = W'(0) = 0, so the frame stays geodesic and no galaxy ever gets the law.
  - A primordial P would be carried along with u, not slaved to the local field. That makes it a conserved, advected second
    carrier (H11), not the law.
  - **So C_u as written is EMPTY at the law itself.**
- **The non-minimal variant C_u+** adds Einstein-aether kinetic terms c1..c3 (new constants). Those can source P. The frame
  would then have to be geodesic on the linear web (F_web <= 0.00481 / 0.00435, census_A R10) and standing in galaxies.
  That is the stand-or-fall joint again, now for u, and nothing in C_u+ selects it. **Not computed.** The cold part's
  problem below is the same in C_u+.

## 3. What could keep the cold part out (question 2), with numbers

Cells: RRG1's rows (log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3, k 2 / 3). "Ratio" means the cold mass inside R_k over
demand = C_law(R_k), the law's phantom inside R_k, 5.78-21.41 M_b (canonical) / 6.39-23.58 (alt). The SPARC-shape line is
0.345 / 0.215 (DEC1 [N19]). The law is put in by hand for M0 and M1, which is generous given L4.

| mechanism | quantity | canonical | alt | line | word |
|---|---|---|---|---|---|
| M0 dust-like, self-gravitating (RRG1 reference layout, record) | s_k | 0.780-1.704 | 0.708-1.539 | 0.345 / 0.215 | FAIL 12 / 12 |
| M0 test field in the free law, phase-mixed (A1, POST HOC) | ratio, ramp / at once | 0.674-0.865 / 0.878-1.112 | 0.662-0.850 / 0.863-1.107 | same | FAIL 12 / 12 |
| M0 same, snapshot at the cell's epoch (A1) | ratio, ramp / at once | 0.506-0.972 / 0.517-1.350 | 0.402-0.994 / 0.598-1.360 | same | FAIL 12 / 12 |
| M0 same, only shells with r_ta <= R_k (frozen B2) | ratio, ramp / at once | 0.056-0.167 / 0.082-0.260 | 0.052-0.157 / 0.076-0.246 | same | passes 12 / 12, 11 / 12: uninformative lower bound (A1) |
| M0 total turned around in the free law (test field) | M_b | 75.6-355.0 | 87.0-409.1 | fair share 59.5 | more than the share |
| M0 bracket: Newton's field of M_b (SLR2a's setup) | ratio, at once | 0.031-0.077 | 0.028-0.070 | | v3s's law-on bound; not the C_u field |
| M1 constant mu, hydrostatic (L5), zero point at r_ta | mu_cap per Mpc | 2.80-21.46 | 2.22-16.98 | | |
| M1 zero point at 1 Mpc (CPF1's convention) | mu_cap | 3.33-18.55 | 2.64-14.68 | | |
| M1 zero point at R_k (most favourable) | mu_cap | 7.75-62.54 | 6.16-49.58 | | |
| M1 mu that fills the whole demand (zero point r_ta) | mu* | 4.76-36.53 | 4.78-36.63 | | |
| background cold density inside R_k | ratio | 1.2e-4 to 6.8e-4 | 1.1e-4 to 6.1e-4 | | negligible |

Notes on the rows:
- **M1 is the only in-action keep-out.** The cold part's sound speed is c_s^2 = (Q - 1)/Q = K N/(mu^2 Q) (L1). A standing
  clock holds N = mu^2 (Phi_ref - Phi)/K (L5), a Gamma = 2 barotrope whose excess does not depend on the dust's history.
  The gathered mass scales as (mu r_M)^2.
- **M2.** v3s's "law-on, the clock does not bind itself" is the clock at galaxy-side mu, with a Jeans length of 887 kpc or
  more (CPF1 RESULT.md:92). In C_u that is M1 at small mu. It is not a separate mechanism.
- **M3.** Any mu that is large early and in the IGM but small in galaxy wells needs a key.
  - A time-only key is closed (SV5; census_A C17-C18; X22's late heating is killed by the cluster terciles, X23 / X30).
  - A density key is the cold part's own density (C15-C16, A.R33), and so are depth and environment.
  - The switch factor needed: BBN line / cell cap = 10^6.5 (canonical) / 10^6.6 (alt). At z 2 the forest line (17.0) over
    the high-mass cells' caps (2.2-2.8) is 6-8x, between galaxy wells and the IGM at overlapping epochs.

## 4. Grades (question 3)

| row | line | canonical | alt |
|---|---|---|---|
| W1 | mu >= 198.25 (z 3400), >= 8.89e6 per Mpc (BBN) | M0 meets it, M1 misses by +6.50 dex (BBN line over the smallest cell cap) | M0 meets it, M1 misses by +6.60 dex |
| forest (R13, c_s <= 13 km/s at z 2, mean cold density) | mu >= 17.0 per Mpc (26.2 at z 3; 36.9 / 56.8 at 6 km/s) | M0 passes (dust). M1: the forest line is above the cap in 9 / 12 cells (only the three log M_b 9.4 cells z0 k3, z0.3 k2, z0.3 k3 have caps 17.5-21.5); +0.78 dex against the smallest | M0 passes. M1: above the cap in 12 / 12 cells (caps 2.22-16.98); +0.89 dex against the smallest |
| lensing web vs KiDS hosts (C56) | mu >= 10 and mu <= 0.063 | +2.20 dex conflict. This lane's own KiDS cap (log M_b 10.45, zero point 2R, <= 0.122 of the law's mass) is 0.597 at 1 Mpc and 0.199 at 3 Mpc: same side, a factor 3-9 looser than C56 | same numbers |
| SPARC shape (DEC1 [N19]) | <= 0.345 / 0.215 of demand | M0 FAIL 12 / 12 (s_k; A1 too). M1 passes for mu <= cap by construction | M0 FAIL 12 / 12. M1 as canonical |
| clusters (law alone short +0.4675 / +0.4345 dex) | | log M_b 14 inside 1 Mpc: +0.001 dex at mu 0.063, +0.665 at 2.80, +1.675 at 10. Inside the KiDS line clusters stay short. Between, the shape is H2's ramp-then-oscillation (CANNOT, carried) | +0.001 / +0.516 / +1.676 |
| photon vs graviton cones (H9) | | PASS CARRIED: the phantom sits in the metric sector (L3: one metric), and P = 0 on FRW | same |
| law frame on the linear web (R10) | F_web <= 0.00481 / 0.00435 | C_u: trivially met, because P = 0 everywhere (L4), but then there is no law. C_u+: not computed (the u joint) | same |

**Constant-mu window (frozen rule):** the largest lower line is W1 BBN, 8.89e6. The smallest upper line is KiDS (C56),
0.063. **EMPTY on both footings, gap +8.15 dex.** Leave KiDS out and the gap is still +6.50 / +6.60 dex (BBN against the
cells), +0.97 dex (the z 3400 line, 198, against the largest cap, 21.5), and +0.78 / +0.89 dex (the forest against the
smallest cap).

## 5. Which closed lanes this lies inside, and what is new

Inside closed lanes:
- M0 is X22's "Gravity alone: NO WINDOW" (RB/X22_cosmic_dust_window/README.md:9-12). It is also X57 M1, which is stricter
  here because in C_u the cold part also feels the phantom (RB/X57_exclusion_mechanism/README.md, verdict table), and
  MBS1 D4 (closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:91).
- M1 is census_A C56's single length (closure_2026_11_20/SLR1_second_law_requirements/census_A.md:117). At cluster scale it
  is H2_aest_clusters's hydrostatic mu^2 Phi dust (RB/H2_aest_clusters/README.md:20-31). CPF1 (b2) has the same hydrostatic
  numbers with a 1 Mpc zero point (closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:92); KA1 reproduces them.
- M3 is the closed-key list (SLR1 REQUIREMENTS.md:54-62; MBS1 REQUIREMENTS.md:111-119).
- M4 is X57 M2-M4 and M6.
- The C_u law wall in khronon form is X6 X-D6 (RB/X6_dust_coupling/README.md:35, :69).
- AeST is not a clean instance of this door: in the record's reduction its phantom is the same conserved charge
  (RB/AN1_aest_nonlinear_dust/README.md, "Equations in one line").

New here:
1. L2: H1 is exactly the gradient structure of the clock's acceleration. With A a gradient, div P and the dust density are
   conjugate to the same theta (sympy).
2. L4: moving the law to a dust-free frame makes the frame equation homogeneous in P, so the law cannot switch on from FRW.
   This is the aether form of X-D6 (sympy, 1D with gamma_L and 3D).
3. L1: the record's K(Q) dust has Jeans wavenumber k_J^2 = mu^2 Q (Q + 1)/2, which is mu at Q = 1, for any density. C56's
   "one length" is an identity of the action, not a fit.
4. M1 caps on the 12 cells with the physical zero point (turnaround), on both footings.
5. A1 (POST HOC): the free phantom alone, with no self-gravity, puts 0.66-1.11 of the demand inside R_k and turns around
   75-409 M_b. That is more than the counted-once share, so H1's supply limit was also what kept the cold part's gathering
   moderate.

## 6. Checks

- KA1: CPF1's mu* 21.52 / 10.83 / 21.55 against 21.5 / 10.8 / 21.6.
- KA2: COL1's 0.003463 / 0.01843 / 0.1271 / 0.6471.
- KA3: SLR2a's Q_ta 1.1208 / 1.5835, exact to 4 decimals.
- KA4: the demand formula equals RRG1 in 24 rows (relative 0).
- SI check: r_M(10.45, canonical) = 6.4783 kpc from G, M_sun and kpc in SI (TDK1 6.48).
- MUTATE: MT1 (Newton in the hydrostatic potential) moves mu* to 156.7 / 57.9 / 164.5, so KA1 FAILS. MT2 (the law in
  SLR2a's bracket) gives Q_ta 123.5 / 142.0, so KA3 FAILS. MT3 (the frame given the clock's gradient velocity) makes L3
  FAIL. All three bite (`flh1_numbers_MUTATE.*`, `flh1_derive_MUTATE.*`).
- A1's first run had a round-off fault near the apocentre: the potential difference underflowed and gave absurd
  phase-mixed values. It was fixed with a linear guard near the apocentre and rerun. Only the fixed run's numbers are
  quoted and saved.

## 7. Limits

- Newtonian reduced Lagrangians for L2-L4. L4 is shown in 1D with gamma_L and in 3D without it; the relativistic u
  equation is not written out. In every term that touches the frame, homogeneity in P follows from P entering linearly or
  through F'(Pi) with F'(0) = 0.
- Point-mass baryons, spherical. The law is put in by hand for M0 and M1 although C_u does not produce it (L4).
- A1 drops the background terms after turnaround and uses radial orbits in a fixed potential. It is POST HOC and reported
  only.
- The forest line is R13's sound-speed form at the mean cold density, the loosest pairing. The lambda_hm form gives about
  30 per Mpc.
- M0's governing number is RRG1's N-body-calibrated reference layout. Treating it as a lower bound in C_u (A2) is argued,
  not computed. A1 is the independent support.
- C_u+ (aether kinetic terms) is not computed. Its joint for u is stated, not graded.
- Compute: about 95 s of CPU over all runs, one process at nice 19, peak 150 MB. Nothing downloaded.

## Files

INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, flh1_derive.py/.out/.json,
flh1_derive_MUTATE.out/.json, flh1_numbers.py/.out/.json, flh1_numbers_MUTATE.out/.json, flh1_posthoc_A1.py/.out/.json,
run_commands.txt.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
