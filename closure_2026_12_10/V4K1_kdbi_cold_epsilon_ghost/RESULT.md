# V4K1 RESULT: the v4-KDBI proposal's cold sector, UV-ghost claim and eps regulator

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay
FITTED. The cold component is cold dark energy, a gravitating field component. Footings never pooled. Criteria
`FROZEN_CRITERIA.md` (origin 7464514a74, committed alone with the input `V4K_inputs/V4_KDBI_PROPOSAL_2026-12-10.md`,
read as data). Departures D1-D3 in `DEPARTURES.md`.

## Words

| item | word (both footings) |
|---|---|
| 1. DBI1 covers P_DBI(q)? | **COVERED** (Lean: P_DBI is exactly DBI1's B2 form, eps and W(T) absent from the held depth; eps can only slow growth) |
| 1. cold sector (frozen letter) | **NOT DECIDED**: own parameters fail R7, but 210 forest-passing (R2) members hold every well |
| 2. UV ghost | **NO GHOST (the claim drops the constraint's meaning: the sign it reads is the Jeans sign, which pressureless dust has at every k)** |
| 3. eps regulator | **EPS EXCLUDED** (rows: G11a canonical BLAWPT G300 and G1M, alt R6cX G300 flip PASS -> FAIL) |
| 4. numbers in SI | REPRODUCED except rho_P = 2.16 rhobar_c0 (DIFFERS) and the -7.87 % a0 shift (canonical only; alt -23.8 %) |

Overall: **V4K1 COLD SECTOR NOT DECIDED** (frozen letter; the information reading below is EXCLUDED by R7 plus the SPARC
v 190 / 300 wells), **EPS EXCLUDED (rows)**.

## Item 1: P_DBI against DBI1

**Lean (`V4K1.lean`, imports the record's DBI1.lean unchanged).**
- `s_wOf`, `cs2_pdbi_eq`, `depth_pdbi_eq`: with w = x/sqrt(1-x^2) = rho_P/rho_*, we have s(w) = x. The proposal's
  c_s^2 = c^2 q_max x (1 - x^2) is DBI1's cs2B2, and its held static depth c^2 q_max (x_F - x_e) is depthB2.
- `pdbi_depth_bound`: DBI1's `depth_bound_B2` holds verbatim for P_DBI, for every (q_max, rho_*). eps and W(T) do not
  enter: in a held static zone the proposal's Euler equation gives grad Phi = grad Q, and rho_P(Q) comes from P_DBI
  alone. W(T) - 1 = O(delta^2) on FRW (`v4k1_sympy.out`).
- `eps_slows_growth`: (m - eps u)/(m + (1 - eps) u) <= m/(m + u). eps cannot relax any forest condition.
- Numerically over the grid, eps = 2e-3 vs 0 moves T(k_hm, z 2) by at most +7.8e-10. It loses or gains no R2 member.

**The door the proposal actually opens is its dispersion, not eps or W.** DBI1's cap (c_s <= 13 km/s at the z 2 mean)
is the record's translation of R2 for a plain barotropic fluid. The proposal's charge carries the AQUAL gradient term
(1 - eps)/K lap Q. With it, growth is not stopped above mu_eff but only throttled, as mu^2/k^2. So the forest condition
itself (R2, T(k_hm = 15.0 h/Mpc) >= 0.5 at z 2 and 3, from this lane's two-component integrator on the proposal's own
linear equations) passes far above 13 km/s:
- Own parameters: c_s(z 2 mean) = 318.9 km/s, 602 x the cap in c_s^2 (`v4k1.out`:6). R2 still PASSES with
  T = 0.722 / 0.809 at z 2 / 3. **R7 FAILS: T^2(z 0, 1 h/Mpc) = 0.478 against 0.835** (`v4k1.out`:7, 27), both footings,
  eps 2e-3 or 0.
- The own parameters hold every well: (868 km/s)^2 before n_F (`v4k1.out`:9).
- Scan (725 members per eps, both footings): 544 pass R2, and 210 of those hold all five wells. That is the frozen
  clause (b), so the frozen word is NOT DECIDED (`v4k1.out`:17, 45).
- Information (R7 was not in the frozen word rule): 716 members pass R2 and R7, and **none of them also holds every
  well**. The largest held depth among R2 + R7 members is **(377 km/s)^2**. That holds the KiDS log M_b 10.45 / 10.7 /
  10.9 wells and **crosses SPARC v 190 and v 300**. The same maximum survives the post hoc extension past the grid edge
  (D2). On the soft ridge the held depth is about c_s(today)^2/2, and R7 caps c_s(today) at about 533 km/s.
- Controls: K0 dust T = 1.000000. K1 static eigenrate exact to 1e-8. The numeric MUTATE (q_max x 1e-6) flips R7 to
  PASS (D1: R2 already passed). Peak RSS 74 MB.

So DBI1's theorem covers P_DBI, but its forest premise (the 13 km/s cap) does not transfer to this dispersion. The
binding row becomes R7, against the SPARC v >= 190 km/s wells, conditional on ASSUMPTION E as in DBI1.

## Item 2: the UV-ghost claim

**sympy (`v4k1_sympy.out`).** L2 is built from the proposal's own terms:
- Einstein-Hilbert gives -k^2 Phi^2/2K.
- The AQUAL term gives (1 - eps) k^2 (Phi - xi_t)^2/2K; s - F(s) = s + O(s^(3/2)), so this is exact at quadratic order.
- P_DBI'' gives mu^2 (Phi - xi_t)^2/2K, with mu^2 = K rho_0/c_s^2.
- P_DBI' gives -rho_0 k^2 xi^2/2.

Integrating out Phi **reproduces the claim's L2_eff and omega^2 exactly**. Read correctly, it says three things:
- Before Phi is eliminated, the only time-derivative coefficient is ((1 - eps) k^2 + mu^2)/K > 0 for every k and every
  eps < 1. With baryons added, the velocity Hessian is diag(that, rho_b), which is positive definite.
- Phi's net coefficient is a = mu^2 - eps k^2. At eps = 0, Einstein-Hilbert's -k^2 cancels against the AQUAL +k^2 on a
  zero-acceleration background (mu(0) = 0, AQUAL's zero-field degeneracy). The reduced coefficient's sign is that of
  eps k^2 - mu^2. It is negative for k < k_J at **every** eps, the proposal's eps = 2e-3 included.
- The same procedure on a plain self-gravitating fluid gives mu^2 k^2/(k^2 - mu^2), negative in the Jeans band. On
  pressureless dust it gives **-k^2 at every k**. By the claim's criterion, ordinary dust would be a ghost. The sign is
  the gravitational-instability sign.

At eps = 0 the mode grows with rate^2 = K rho_0 mu^2/(k^2 + mu^2) <= K rho_0. That is bounded, falls as k^-2 and has
no UV catastrophe. What eps = 0 lacks is Jeans stabilisation, not health.

**Lean:** `reduced_coeff`, `reduced_neg_eps`, `reduced_neg_eps0`, `kinetic_pos`, `fluid_reduced`,
`fluid_reduced_neg`, `dust_limit`, `rate_bounded`.

**Reconciliation.** The proposal's eps = 0 NR Lagrangian is its own construction, not the record's action (A). HLT1
linearised action (A) and found chi > 0 (no ghost) and Omega^2 = rho_tau (k^2/chi - K), and DRV1's S14a / S14b
(A1 / A2) health rows found F' > 0 and A = (8 + 12 eps_K)/eps_K > 0, where eps_K is the khronometric coupling, not
this regulator. The claim does not touch any of these, and they stand.

## Item 3: the eps regulator

**Lean.** `eps_lowers_g`: mu_eps lowers g below the law at every y. `eps_newton_cap`: x <= y (1 + x)/eps, so the
field reaches 500 x Newton only below g ~ eps a0, where it is still below the law.

**G11a on the record's grader** (read-only, `v4k1_g11a.out`; K0 reproduces EGA1 BLAWPT 113.7364312784 / 126.7925732869
and ISO1 R6cX 199.1117588282 / 195.8266541520 at rel 0). eps raises logA = log10 data/model in every group, by +0.003
(G100) to +0.048 (G3M).

| reading | footing | chi2 eps 0 -> 2e-3 | rule |
|---|---|---|---|
| (i) bare law + linear neighbours | canonical | 113.7 -> 104.6 | **G300 (+1.7 -> +2.0 sigma) and G1M (+1.7 -> +2.6 sigma) flip PASS -> FAIL** |
| (i) | alt | 126.8 -> 102.5 | no row (G3M improves by 1.0 sigma) |
| (ii) record W1 (R6cX), isolated-lens upper bound | canonical | 199.1 -> 223.7 | no row by the letter (G1M, G3M move away by 0.25-0.28 sigma) |
| (ii) | alt | 195.8 -> 222.1 | **G300 (+1.7 -> +2.1 sigma) flips PASS -> FAIL** |

- The flips are marginal: shifts of 0.15 to 0.9 sigma that cross the pass line. eps helps the bare law's G3M, where
  that model sits above the data, and hurts every group where the model is already low.
- The record's W1 model is low at every radius beyond 0.5 Mpc, and there eps adds +24.6 / +26.3 to chi2.

**Other rows.**
- No row on disk lies beyond 3 Mpc (B21 radii 0.035-2.60 Mpc; RAW11 ends at 3 Mpc). The isolated-lens ratio
  g_eps/g_law at 3 / 5 / 10 Mpc would be 0.61-0.76 / 0.46-0.64 / 0.27-0.44.
- Cluster outskirts: DOES NOT APPLY, because the proposal's clusters sit on the wall with AQUAL off. If AQUAL held
  there, the shift at 1.42-3 Mpc would be -0.001 to -0.004 dex.
- SPARC outermost points: -0.002 dex median, -0.005 worst (information).
- Cosmology: the FRW background has no eps (A = 0). On the growth rows, eps moves the own T(k_hm) by 4e-4 and T^2_R7 by 7e-4 and flips
  nothing.

## Item 4: numbers in SI (`v4k1_si.out`, separate script)

**REPRODUCED:**
- a0 = 8.62e-11 m/s^2 and kappa_GHY = 0.460659.
- BBN w = 1.0e-31 at z 1e9 (1.6e-33 at z 4e9).
- CMB c_s = 7.10e-6 km/s at z 1100 (7.30e-6 at z 1090).
- Ly-alpha k_J = 41.86 h/Mpc at z 4.
- SPARC headroom 9.005e-6, which is (900 km/s)^2 of depth.

**Context the claims omit:**
- Growth already halves at k = mu_eff = 1.87 h/Mpc at z 4, 22.4 x below k_J. At z 2, mu_eff = 0.34 and
  k_J = 7.7 h/Mpc.
- The -7.87 % a0 shift is the canonical footing's. Against alt it is -23.8 %.

**DIFFERS:** rho_P = 2.16 rhobar_c0 corresponds to a (317 km/s)^2 well. At the record's SPARC v 190 / 300 wells,
rho_P = 3.0-3.1 / 8.8-9.3 rhobar_c0, still far below the dynamical density.

## Build and checks

- `build_v4k1.sh`: 17 theorems, axioms [propext, Classical.choice, Quot.sound] only, 0 sorry, 0 errors or warnings
  (`v4k1_axioms.out`).
- Twins L2-reversed and G3-reversed fail to compile (`v4k1_lean_twin_*.out`).
- Imports DBI1 only (two targeted Mathlib modules). No lakefile edited. Peak RSS 1.7 GB (G11a harness).

## Limits

- Linear, sub-horizon Newtonian growth from z 1000 with pressureless baryons. R2 and R7 are the record's requirement
  lines, not forest or KiDS cosmic-shear data.
- The well rows rest on DBI1's ASSUMPTION E and OSP2's reading.
- The G11a reading (ii) applies an isolated-lens ratio, which is an upper bound on the shift.
- Item 1's frozen word is NOT DECIDED; the EXCLUDED reading via R7 is information only.
- No gate word, card count or record word changes.
