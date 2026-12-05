# FMC5 result (POST HOC, information only): the polarization key is healthy, fails the web line at FMC1's p_b, and in the hysteresis model every galaxy ends in the cold phase (Part 4 NO VERDICT as frozen: its wall known answer failed for a physical reason)

**POST HOC, information only.** v_b reuses rule 6's v*(0), built to sort these same systems, and FMC1 / FMC2 were on the
record before this lane. Nothing here is a prediction.

**Record.**
- **Criteria:** 1a0ba968cd, committed alone first.
- **Departures:** D1-D3 in `DEPARTURES.md`, each committed alone before use.
- **Files:** `fmc5_p123.py` -> `fmc5_p123.out` / `.json` (Parts 1-3); `fmc5_p4.py` -> `fmc5_p4.out` / `.json` (Part 4).
  Per-run Part 4 rows and logs stay in `work/` (git-ignored).

kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2). Form B stays
adopted; rule 6 and P9 stay ADOPTED. Form C adopts nothing. The cold field is a field, never a particle.

## Overall word (POST HOC)

- **Frozen overall word, both footings: NO VERDICT.** Part 4's checks failed (KA-wall, T-sign on canonical, T-AKEY), so
  by the criteria Part 4 has no word, and the overall word needs Part 4.
- **Would-be overall word, both footings: EMPTY, first failing part = Part 4 (hysteresis).**
  - Part 2 passes everywhere.
  - Part 3 passes only at p_b <= a0/379 (S2) and for the log wall at linear order.
  - At every Part 4 grid point that was run, including those that pass Part 3, every galaxy that was run ends in the
    COLD PHASE (or MIXED, for canonical 1e10 at a0/1000). None ends in the LAW PHASE.
- **The finding that broke the known answer, and FMC1's picture of the step:**
  - A keep-out potential that rises in place, around cold field already there, exerts no force on that field.
  - The step U switches on wherever the clock's acceleration (|A| key) or the polarization (|P| key) passes its scale.
    Inside that region U sits on its plateau, so its gradient there is zero.
  - Only cold field crossing the region's edge feels the wall, and the edge is about 100 r_M out (0.4 Mpc at 1e10,
    tens of Mpc for a cluster).
  - FMC1's "cold field already inside when the step turns on is kicked by v_b" does not happen in the action.
  - Even FMC1's own |A| key at 10 v*(0) leaves galaxies and clusters full: KA-wall phi 18.3 / 14.6 (1e10), 4.8 / 5.9
    (cluster).

## Part 1 (POST HOC): FMC1's |A| key against the record's health line

**Derivation (sympy, `fmc5_p123.py`).**
- In the law-clock's unitary gauge (tau = t, lapse N = 1 + alpha), Q = 1/N and A = d ln N follow from the metric.
- Eliminating P from P.A - W(K|P|) gives p* = a0 A / (a0 + A) and J(A) = A^2 / (2K) - A^3 / (3 K a0) + ...
- The key -rho_s U(|A|) with S2 expands to -rho_s v_b^2 A^2 / (2 a_b^2). With S4 or Sth it has no A^2 term.
- The clock's quadratic Lagrangian is **(mu_K^2 / (2K)) alpha^2 + [(1 - R) / (2K)] |grad alpha|^2**, with
  **R = K rho_s v_b^2 / a_b^2 = 4 pi G rho_s v_b^2 / a_b^2.** Signs: the dust term is positive; the law's |A|^2 term is
  +1/(2K); the key's is -R/(2K).
- Decoupling limit (tau = t + pi): delta Q = pi-dot and A = -grad pi-dot. The inertia is
  I(k) = [mu_K^2 + (1 - R) k^2] / (2K). For R > 1 it is negative for k > k_0 = mu_K / sqrt(R - 1).

**Second route.** FMC2's kappa_U(0) = 150 Omega_c / (1 + X)^2 = 0.9714901605914. This lane's R(0) at a0/100 is
0.9714901605914 on both footings. FMC2's bracket mu_K^2 + (1 - kappa_U) k^2 / a^2 is this lane's coefficient. There is
no difference in coefficient or sign between this lane, FMC2 and AKD1's definition (AKD1 RESULT lines 8-11).

**Does I0 = 0 change AKD1's definition?** No: R is still the key's negative |A|^2 coefficient over the law's +1/(2K).
Three things differ:
- The term survives about FRW because sigma's density is nonzero, not because the clock's offset q0 is.
- The inertia's stiffness term is mu_K^2 / K with Q-bar = 1, not M_2(0) Q0^2.
- At R = 0 the law-clock sits on AEK1's pole (C = 2). For 0 < R < 1 the key moves it off the pole into
  K_0 = 2(1 - R)/R > 0 (0.059 today at a0/100). For R > 1, K_0 < 0 (-1.97 at z = 3).

**R and W at the cosmic mean.** The numbers are identical on both footings, since v_b / a_b scales with a0.

| a_b, shape | z 3400 | z 1100 | z 10 | z 3 | z 0 |
|---|---|---|---|---|---|
| a0/1000, S2: R | 3.8e12 CLOSED | 1.3e11 CLOSED | 1.3e5 CLOSED | 6.2e3 CLOSED | 97 CLOSED |
| a0/100, S2: R | 3.8e10 CLOSED | 1.3e9 CLOSED | 1.3e3 CLOSED | 62 CLOSED | 0.97 NOT CLOSED |
| a0/10, S2: R | 3.8e8 CLOSED | 1.3e7 CLOSED | 12.9 CLOSED | 0.62 NOT CLOSED | 0.0097 NOT CLOSED |
| a0/1000, S4: W | 2.5e12 CLOSED | 8.4e10 CLOSED | 8.4e4 CLOSED | 4.0e3 CLOSED | 63 CLOSED |
| a0/100, S4: W | 2.5e10 CLOSED | 8.5e8 CLOSED | 846 CLOSED | 41 CLOSED | 0.64 NOT CLOSED |
| a0/10, S4: W | 2.7e8 CLOSED | 9.1e6 CLOSED | 9.0 CLOSED | 0.44 NOT CLOSED | 0.0068 NOT CLOSED |
| a0/1000, Sth: W | 8.2e11 CLOSED | 2.8e10 CLOSED | 2.8e4 CLOSED | 1.3e3 CLOSED | 21 CLOSED |
| a0/100, Sth: W | 8.3e9 CLOSED | 2.8e8 CLOSED | 282 CLOSED | 13.5 CLOSED | 0.21 NOT CLOSED |
| a0/10, Sth: W | 9.4e7 CLOSED | 3.2e6 CLOSED | 3.2 CLOSED | 0.15 NOT CLOSED | 0.0024 NOT CLOSED |

- CLOSED = CLOSED BY THE RECORD'S LINE.
- S4 and Sth have R = 0 at quadratic order about FRW, so their R line reads NOT CLOSED at every z. The W line above is
  AEK1's mean-value weight.
- The shape-free bound K rho_s v_b^2 / (4 A_half^2) sits below every computed W (KA-Wbound PASS).
- R = 1 at z = 3.69 (a0/1000) and z = 0.0097 (a0/100). At a0/10, R stays below 1 at every z <= 0.
- **Ghost band** (a0/100, S2): at z = 1100, I(k) < 0 for k_phys > 2.8e-6 per Mpc, while the horizon is at 5.7 per Mpc.
  So every sub-horizon scale is ghost-signed, as in AKD1.

**Part 1 word.**
- Read with AEK1's own frozen redshifts (z 3400 or 1100), FMC1's |A| key is **CLOSED BY THE RECORD'S LINE for every
  a_b and every shape**: by R for S2, and by W for S4 and Sth.
- At z = 0 only a0/1000 is closed.

## Part 2 (POST HOC): the polarization key -rho_s U(K|P|). HEALTHY ON BOTH BACKGROUNDS, every shape and p_b, both footings

- **The P equation (sympy):** |A| = K[W'(p) + rho_s U'(p)] = a0 p / (a0 - p) + K rho_s U'(p).
  - With rho_s = 0 it is the law exactly, so there is no back-reaction where the cold field is absent.
- **mu_eff's floor at small acceleration (sympy):**
  - S2: A'(0) = 1 + R, and mu_eff -> **R / (1 + R)** (the expectation is right). The law is off where the cold field is
    dense: mu_eff(R_3) is 0.98 for M_b 1e8-1e11 inside a cold isothermal sphere at a0/100.
  - S4: A'(0) = 1, and mu_eff -> 0. There is no floor: the law's deep regime and its FRW pole are kept.
  - Log wall: A(0) = K rho_s v_b^2 / (2 a0) > 0. This is a dead zone: P = 0 and mu_eff = 1 below
    A_th = K rho_s v_b^2 / (2 a0). At the cosmic mean A_th is 4.9e-5 a0 today, 0.065 a0 at z 10 and 6.5e4 a0 at z 1100.
- **Convexity.** A(p) turns non-monotone above R_c: two ascending (healthy) branches joined by a descending one.
  - S2: R_c = 4.01 / 4.08 / 4.92 / 78 at p_b = a0/1000 / a0/100 / a0/10 / a0.
  - S4: R_c = 1.36 / 1.39 / 1.74 / 801.
  - Log wall: never (U'' > 0).
  - So the two-phase structure is built into the local P equation wherever the cold field is dense.
- **About FRW.**
  - The clock's |A|^2 coefficient after eliminating P is **1 / (2K A'(0)) = 1 / (2K (1 + R))** for S2. It is 7.7e-10
    of the law's at z 1100 (a0/100), so the law term is essentially removed.
  - AKD1's weight for this key is R / (1 + R) < 1 at every z. It is never > 1, so never closed by the record's line.
  - I(k) = [mu_K^2 + k^2 / (1 + R)] / (2K) > 0 on every scale.
  - AEK1's K_0 = 2/R > 0, finite: the key also removes the law's FRW pole.
  - S4 keeps the law's coefficient and pole (K_0 infinite, not negative). The log wall has coefficient 0 (dust inertia
    only; K_0 = 0, degenerate, not negative).
- **About static galaxies** (point M_b 1e8-1e12, standing clock):
  - Longitudinal 1/(K A'(p)) > 0 and transverse p/(K A) > 0 on the occupied branch everywhere, with and without a
    5.41 M_b isothermal cold sphere, for S2 and S4 at all four p_b and for the log wall.
  - With the cold sphere present, some static solutions need one jump in p between the two healthy branches (the
    two-phase boundary; listed, not counted as unhealthy, per the frozen rule): S2 and S4 at a0/100 for M_b 1e8-1e11,
    S2 at a0/1000 for 1e8-1e9, S4 at a0/1000 for 1e8. There are none at a0/10 or a0, nor for the log wall.
- **Force on the cold field.** Max (-dU/dr) / g with no cold field present, at a0/100 (canonical):
  - 99 at 39 kpc (1e8), 31 at 120 kpc (1e9), 9.9 at 0.39 Mpc (1e10), 3.1 at 1.2 Mpc (1e11), 0.99 at 3.8 Mpc (1e12).
  - With the cold sphere present it is 30 / 12 / 3.9 / 1.2 / 0.40.
  - The step sits where p = p_b, about 100 r_M, as for the |A| key (FMC1 addendum). Alt is 1.3-1.4 times larger.
- **Word, both footings:** **HEALTHY ON BOTH BACKGROUNDS** for S2 at p_b = a0/1000, a0/100, a0/10 and a0; for S4 at all
  four; and for the log wall.

## Part 3 (POST HOC): the web, worst case (clock standing everywhere)

- G_eff / G = 1 / mu_eff(0) = 1 + 1/R(z) is scale-free. So k = 0.03, 0.1 and 0.3 h/Mpc carry the same number.
- The line is AEK1's web line L_web = 0.03677 on p / g_N at z = 0.25 (AEK1 FROZEN_CRITERIA line 44; RESULT line 92).

| key, p_b | p / g_N at z 0.25 | word (both footings) | D(0)/D_ref | D(1100)/D_ref |
|---|---|---|---|---|
| S2, a0/1000 | 0.0053 | **WEB AT REFERENCE** | 1.0006 | 1 + 4e-13 |
| S2, a0/100 | 0.527 | **WEB CHANGED BY 14.3** | 1.060 | 1 + 4e-11 |
| S2, a0/10 | 52.7 | **WEB CHANGED BY 1.4e3** | 38.0 | 1 + 4e-9 |
| S2, a0 | 5.3e3 | **WEB CHANGED BY 1.4e5** | 1.5e26 (linear theory meaningless) | 1 + 4e-7 |
| S4, any | unbounded (the law's pole) | **WEB CHANGED** (unbounded) | - | - |
| log wall | 0 (dead zone) | **WEB AT REFERENCE** at linear order | 1 | 1 |

- G_eff / G today is 2.03 at a0/100. The line is met only for **p_b <= a0 / 379**.
- **Recombination** is at reference to 4e-7 or better for every S2 p_b (4e-11 at a0/100).
- **Beyond linear order (information).** At the web's actual accelerations, 0.01-0.03 a0 (FMC1 addendum):
  - The log wall is past its dead zone: p / g_N = 51 / 30.
  - S2 at a0/1000 is bistable: the low branch gives 0.0053 (reference) and the high branch 32.5. The web is at
    reference only if it stays on the low branch.
  - So "at reference" holds only for the linear worst case; the nonlinear web depends on the branch history, the same
    hysteresis as Part 4.

## Part 4 (POST HOC): hysteresis. NO VERDICT as frozen (KA-wall FAILS; twins T-sign and T-AKEY do not bite); would-be WRONG PHASES everywhere

**Model** (`fmc5_p4.py`, under D1-D5):
- 600 collisionless cold shells and 600 baryon shells, starting at z = 30 from the Hubble flow with a cored growing mode.
- The system's baryons are captured into a Hernquist galaxy.
- Lambda is included. The clock stands: A = the peculiar field.
- P is slaved to A through Part 2's equation, with branch memory on a 400-bin grid.
- -grad U acts as an exact energy step.
- The departures:
  - D1: cored initial profile;
  - D2: softening at a_h, 600 shells, grid cut;
  - D3: angular momentum only after turnaround, after the first launch threw the cluster's shells out;
  - D4 / D5: grid cuts for time.
- 60 graded runs, 1,982 s of process time.
- Ten runs hit the 3e5 step cap, with last snapshots at z 0.25-1.5. They are flagged in `fmc5_p4.json`. They are
  KA-U0 1e8 / 1e9, T-sign, and T-AKEY 1e8-1e10 on both footings. None is a grid run.

**Known answers and twins.**

| check | canonical | alt | word |
|---|---|---|---|
| KA-E (energy across a step) | above the step: 4.7e-8; below it: reflected, no entry | | PASS |
| KA-node | R_3 equal to FMC1's (0 difference) | | PASS |
| KA-U0 (no key; phi >= 0.5) | phi 38.8 / 25.2 / 17.3 / 10.5 / 7.0 / 4.8 / 5.1 (1e8 ... cluster) | 42.0 / 24.7 / 19.2 / 12.5 / 6.6 / 4.1 / 4.7 | PASS |
| KA-wall (\|A\| key at 10 v*; phi <= 0.05) | 1e10: 18.3; cluster: 4.8 | 14.6; 5.9 | **FAIL** |
| T-sign (attractive U; must exceed KA-U0) | 9.33e11 vs 9.38e11 Msun | 1.05e12 vs 1.04e12 | **DOES NOT BITE** (canonical) / bites by 1 % (alt) |
| T-AKEY (FMC1's sorting) | galaxies phi 38 / 26 / 17; group 5.0; cluster 4.9 | 1e10 19.6; group 4.1; cluster 4.8 | **DOES NOT REPRODUCE** (galaxies keep their cold field) |

- KA-U0's cold-to-baryon ratio is 5.41-5.55 inside R_3 and 100 kpc for galaxies, and 3.65-5.68 inside the radius
  enclosing M_sys, against the share 5.41.
- The cluster's 100 kpc ratio, 0.85 / 0.95, reflects its baryons' Hernquist core.
- **All three failures have one cause:** the step's plateau forms around the cold field, so no gradient reaches it.
  It is not a numerical fault: KA-E shows the step itself is handled to 5e-8.

**Fluid repeat** (1e10, v*, a0/100). Sticky shells give phi 5.9 / 6.2 (MIXED), against free shells 3.9 / 4.9 (COLD
PHASE). The cold mass depends on the shells-versus-fluid choice by a factor of about 1.3-1.5. The law stays off at R_3
in both.

**Sorting table (would-be; phase at z = 0, with the snapshot z after which it never changed).**

| (key, p_b, v_b) | footing | galaxies 1e8 / 1e9 / 1e10 / 1e11 / 1e12 | group | cluster | would-be word |
|---|---|---|---|---|---|
| S2, a0/100, v* | canonical | COLD / COLD / COLD / COLD / COLD (set z 10, 10, 10, 10, 3) | MIXED (law on, phi 1.25) | MIXED (law on, phi 1.82) | WRONG PHASES (galaxies, cluster) |
| S2, a0/100, v* | alt | COLD x 5 (set z 10 ... 3) | COLD (phi 1.52) | MIXED (phi 0.97) | WRONG PHASES (galaxies, cluster) |
| S2, a0/1000, v* | canonical | - / - / MIXED (nu 0.79, phi 3.9) / COLD / - | COLD | COLD | WRONG PHASES (galaxies) [1e10, 1e11 only] |
| S2, a0/1000, v* | alt | - / - / COLD / COLD / - | COLD | COLD | WRONG PHASES (galaxies) [1e10, 1e11 only] |
| log wall, v* | canonical | - / - / COLD / COLD / - | MIXED | MIXED | WRONG PHASES (galaxies, cluster) |
| log wall, v* | alt | - / - / COLD / MIXED / - | MIXED | MIXED | WRONG PHASES (galaxies, cluster) |

- **What the record measures** (FMC1 Part C's sources): galaxies none (f <= 0.33 / 0.19 in discs; nothing bound at
  100-300 kpc); groups partial (f 0.9-3.5, fragile); clusters most (f 4.2 / 3.8).
- **The model's ordering is the reverse:**
  - Galaxies keep their whole cold share and more (phi 2.4-7.1), with the law off at R_3 (nu = 0.00).
  - Groups and clusters, whose g_N at R_3 is larger, reach the law branch at R_3 in most runs (nu 0.59-1.01 where reached; the alt group at a0/100 does not).

**When the phase is set.** For galaxies at a0/100, by z = 10, the first snapshot, and never left:
- At z 30 the local R = K rho_s v_b^2 / p_b^2 is far above R_c ~ 4.
- So every bin starts on the low (law-off) branch.
- The cold field collapses with the baryons, keeping R high, so the low branch is never left.

**What the history would have to be for the law phase to be selected** (from Part 2's branch condition, not fitted).
- For S2 with R >> R_c, the law-on branch is reachable at a radius only if g_N > 0.325 R p_b. That is, only if the
  local cold density is below rho_max = g_N p_b / (0.325 x 4 pi G v_b^2).
- At R_3 today, with the system's own baryons, rho_max / (cosmic mean cold density) is:

| p_b | 1e8 | 1e9 | 1e10 | 1e11 | 1e12 | group | cluster |
|---|---|---|---|---|---|---|---|
| a0/1000 | 0.037 | 0.079 | 0.17 | 0.36 | 0.78 | 1.1 | 1.7 |
| a0/100 | 0.37 | 0.79 | 1.7 | 3.6 | 7.8 | 11 | 17 |

  These are canonical values; alt is about 0.82 x.
- So the galaxy's cold field must already be gone from R_3 when its baryons condense. It must be at or below about
  the cosmic mean at a0/100, and at a void's density at a0/1000, the only p_b that passes Part 3.
- From a Hubble-flow start with the cold field 84 % of the mass, the cold field leads the collapse and no key acting
  through a rising plateau can remove it.
- So the law phase needs a history in which something other than this barrier evacuates the cold field from a galaxy's
  region before z of about 10. One example would be a cold field that never clusters on galaxy scales, which Part 3's
  linear growth does not supply. Or the law-clock would have to stand before the cold field gathers, which FMC2 found
  it does not (geodesic at linear order).

## Checks and verification against the construction

- Parts 1-3: KA-metric, decoupling, KA1 (FMC2 to 1e-12), KA-Wbound and back-reaction all PASS (`fmc5_p123.out`).
- SI hand check of R(0):
  - 4 pi G rho_s-bar = 1.5 Omega_s H0^2 = 1.904e-36 s^-2;
  - x v*(0)^2 = 4.470e11 m^2/s^2, giving 8.51e-25;
  - / (a0/100)^2 = 8.762e-25, giving **0.971**, as printed.
- mu_eff's floor at a0/100 today: R / (1 + R) = 0.493, the printed low-branch value at g = 1e-4 a0.
- Against the construction:
  - Part 4's would-be failure was checked for a numerical origin. The step is energy-exact (KA-E), and the
    plateau-without-gradient reading is visible directly: U(R_3) / v_b^2 = 0.500 from z = 10 on, in every KA-wall run.
  - The failing KA-wall line encoded FMC1's kick picture. It is reported as a failure of that picture, not repaired.
- For the construction:
  - Part 2's health is exact (sympy) and holds on every background tried.
  - Part 3's a0/1000 web pass is real at linear order.

## Departures and compute

- D1 cored initial profile; D2 softening, 600 shells, grid cut; D3 angular momentum after turnaround (the first launch,
  9 runs, discarded); D4 / D5 grid cuts for time (with the rows seen before each disclosed).
- The commit message of the first Part 4 code commit says "R_3 at 1e10 equal to 0". It means a relative difference of 0
  from FMC1's radii().
- Compute: Parts 1-3 about 9 s per run. Part 4: 60 graded runs, 1,982 s of process time, at most 2 processes, nice 17.
  Development runs: about 6 min. Free disk stayed above 160 GB. work/ is 0.4 MB.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Form B stays adopted. Adopts nothing.
