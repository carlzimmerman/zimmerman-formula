# FMC4 result: the law on a cuscuton clock. Frozen word NO VERDICT (the second route misses its line, D2); the would-be word is EMPTY at Q1: the cuscuton breaks "zero charge stays zero", but its stiffness is tied to the cosmic background, so the clock stands only at the fraction eps of the matter's pull, and the leaves fold

**POST HOC, information only.** kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt
1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED for form B. Form B stays adopted; form C adopts nothing; a candidate is
never a result. The cold field sigma is a field, never a particle.

**Record.** Lane FMC4 (no `FMC4_*` folder existed). Criteria `FROZEN_CRITERIA.md`, committed alone first. Inventory
`INVENTORY.md`. Departures D1, D2 (`DEPARTURES.md`), each committed alone before use. Files: `fmc4_derive.py` ->
`.out/.json` (sympy), `fmc4_numbers.py` -> `.out/.json`, `fmc4_fold2d.py` -> `.out/.json`, `fmc4_second_route_D2.py` ->
`.out/.json`. Development runs (`work/`, not in git) were made before the graded runs; the one fix they led to is D1.

## Frozen word and why

- **Frozen word, both footings: NO VERDICT.** The second route (criteria section 5, as amended by D1) compares the
  linear clock ODE with the analytic matter-era result A / g_N = eps to 1e-3. It reads 3.72e-3 (`fmc4_numbers.out`
  line 16). D2's registered diagnosis (the cuscuton's H terms) was wrong: with them off the miss is unchanged. Read by
  hand after the fact, the miss is the clock's own order-eps^2 back-reaction on growth: A / g_N = eps (1 + eps^2), which the
  ODE meets to 2.2e-4. That reading is post hoc and is stated, not graded.
- The would-be words below are read beside it. Changing the frozen word would need an owner-dated amendment.

## Words per question (C1, the cuscuton; both footings unless stated)

| question | would-be word | number |
|---|---|---|
| **Q1 N1, switch-on** | **NOT MET** (both footings). "Zero charge stays zero" is **BROKEN** | (a) D3, sympy: d_t[(chi/K) a k^2 (Phi - pi_t)] = a^3 M_c [k^2 pi / a^2 - 3 H Phi - 3 Psi_t - 3 H-dot pi]. The right side, M_c (theta - Theta(tau)), has no time derivative on the charge. (b) On linear scales A / g_N -> eps: 0.0631 at z = 0 for every k at eps_max = 0.0628; D_lin = A / A_stand = 3.2e-3 canonical / 2.9e-3 alt (log10 -2.50 / -2.54; line +-0.10). Even eps = 0.9 (G_cos = 10 G) gives D_lin 0.13 / 0.12. (c) In a galaxy (spherical, 5 bins, log M_b 9-11.5): the phantom delivered inside 10 r_M by the time the leaves fold is <= 0.004 of the law's demand (both footings); at z = 0, after the fold, 0.04-0.16 canonical / 0.05-0.12 alt. The line needs 0.79-1.26 |
| **Q2, the fold** | **FOLDS** (both footings) | At eps_max the leaves fold at 1.024 t_sc (spherical, every bin; z about 1.9) and at 1.001 t_sc (2-D axisymmetric, oblate seed, 764 rings; z 1.25). The clock's restoring force is too slow to stop the focusing: the leaves fall with the matter and cross where it crosses. eps = 0.5 (outside the window) still folds, at 1.11 t_sc |
| **Q3, modes and health** | **ADDS A MODE.** FRW: degenerate at the law's pole (STRONGLY COUPLED). Static galaxy (chi = 1/4): HEALTHY. Solar System (chi -> 0): HEALTHY | omega^2 = K M_c (1 - chi) / chi for k^2 >> M_c / M_p^2 (sympy, D4), with positive kinetic coefficient. At chi = 1 (FRW) the restoring term vanishes while the reduced kinetic coefficient 2 M_p^2 k^2 chi/(1 - chi) diverges: AEK1's c14 = 2 pole. The frequency is k-independent: zero group velocity |
| **Q4, background** | **NO WINDOW** | eps <= eps_max = 0.0628 (STF1's 0.067, PROVISIONAL); 0.111 on AEK1's 1/8, 0.057 on L171's 6 %. Q1 fails at every eps < 1 |
| **Q5, the law on the web** | **WEB NEEDS A SWITCH-OFF** by the frozen 1 % line, factor 0.958 on both footings, but for C1 that change is the G-shift's bookkeeping, not the law (\|A\|/a0 = 1.7e-4 / 1.4e-4 at k = 0.1, z = 0) | (ii) A clock that stands (the brief's expectation, law fully on): \|A\|/a0 = 0.053 / 0.048 at k = 0.1 today, g_N,rms / a0 from 7.4 / 6.2 at z = 1100 to 0.0048 / 0.0039 today; growth D / D_GR = **22.9 / 26.9** |
| **Q6, the Sun's motion** | **SWEPT** | A / A_static = 1 / [1 - chi (w k)^2 / ((1 - chi) K M_c)] (D5). At r_M of a 6e10 Msun galaxy, w = 370 km/s: -5.2e-7 / -4.3e-7; it stands only below 0.19 / 0.17 km/s. No order-w term; the leading correction is order (w k / omega_c)^2 with omega_c = 0.30 H0 (galaxy), not (w/c)^2 |
| **Twins** | T1 BITES, T2 BITES | T1: with K(Q), I0 = 0 the linear clock equation is exactly d_t(charge) = 0 (sympy residual 0), FMC2's L1 with (1 - kappa_U) -> chi, and A stays 0 (numbers: 0.0). T2: omega^2 -> -K M_c (1 - chi)/chi < 0 (UNSTABLE), eps < 0 |
| **Known answers** | KA-c1, KA-c2, KA-lin, KA-f PASS; ring field 5e-15 | KA-f: at eps = 0 the leaves fold at exactly the matter's crossing, 1.000 t_sc in the spherical run (every bin) and the 2-D run (line within 0.02). KA-lin: A = 0 at eps = 0. Second route: FAILS (above) |

**Overall word (C1): EMPTY**, first failing question **Q1** (then Q4: no window; Q2: folds). On both footings.

## Why the cuscuton cannot carry the law (the one fact behind every row)

1. **The cuscuton's stiffness is the cosmos's.** Its clock current is M_c n^m, and its inertia against the law
   sector is rho_c + p_c = M_c Q-bar. Its own equation on FRW ties that to the expansion:
   K (rho_c + p_c) = eps |H-dot|, with eps = 3 K M_c^2 / V'' (D1). The same eps sets G_cos / G = 1 / (1 - eps). So the
   restoring force is eps times the matter's own (rho + p), whatever M_c and V are.
2. **The law sector's inertia is the matter's.** The Legendre term is (chi / 2K) |A|^2, AEK1's c14 = 2 at A = 0. Against
   it the cuscuton's restoring frequency is omega_c^2 = K M_c (1 - chi) / chi, about 0.3 H0 in a galaxy. Every galaxy's
   dynamics is faster than that, so the clock follows the law sector's own (charge-conserving) dynamics there: it falls
   with the matter.
3. **So the term that makes the difference is real but small.** In FMC2's K(Q) clock the linear equation is
   d_t(a^3 rho_Q) = 0. The cuscuton adds a^3 M_c [k^2 pi / a^2 - ...] on the right. In a matter era that drives the clock
   to A = eps g_N: the clock stands to the fraction eps and falls to 1 - eps. The force on matter becomes g_N (1 + eps),
   a G renormalisation, not the law (whose standing value needs A = g, about sqrt(a0 / g_N) = 19 times g_N on the web).
4. **What the brief expected is what a stiff constraint clock would do** (row Q5 (ii)): A = grad Phi of all matter, the
   law on everywhere, and growth up by a factor 23-27. C1 does not get there; C2 does at linear order (below).
5. **INVENTORY R1 agrees.** L170 found the same tie for a cuscuton clock under another action: the clock "resisted
   only by μ_c² ~ H₀²/G". This lane re-derives it for form B's law sector and states it as K (rho_c + p_c) = eps |H-dot|.

## The static solutions exist but are not reached (D6, Q1)

At rest in the cosmic frame, a static C1 galaxy with the law fully on is a solution: the leaves flow out at
v = H r f, f = M_c / (M_c + rho_ph) = 2e-8 to 2e-5, and the law is corrected by |dA| / g <= 9e-13 (6e10 Msun, Hernquist,
10 r_M) on both footings. The correction is of order the cuscuton's eps times (H r)^2 / (g r). But from FRW the dynamics
delivers phantom only at eps times the matter's compression (Q1c), and a galaxy moving at any w above 0.2 km/s is swept
(Q6). FMC2's L2 (the geodesic state exact while single-valued) does not hold for C1: the geodesic congruence has
theta != Theta(tau), and the cuscuton term M_c (theta - Theta) is then non-zero.

## The family (information; not the lane's word)

| member | D4 (sympy) | record | reading |
|---|---|---|---|
| C2, CMC multiplier | one mode, omega^2 = k^2 (1 - chi) / (3 chi), kinetic coefficient positive; no background shift (lambda_c = 0 on FRW) | York / CMC MOND A9: "2+1 as literally frozen. A khronon scalar PROPAGATES" (FROZEN_DIRAC_VERDICT.md:6) | agrees with the record's 2+1. The mode speed goes to 0 at chi -> 1, the same degenerate wave as AEK1, whose frame folded at the centre at 8.6 r_M / s. Its N1 and fold are not computed here |
| C3, beta (div n - Theta)^2 | omega^2 = beta k^2 (1 - chi) / (chi (3 beta + 2)); -> C2 as beta -> infinity | AEK1's c123 for a curl-free tilt: sources the law from FRW, folds at the centre (RESULT.md:14-16, 29-36) | FOLDS (record). Its G-shift is the khronon lambda term's (L171: c2 <= 0.0426) |

## What is left unsolved with the keep-out at zero

- The cold field sigma has no reason to stay out of galaxies: it is P9 dust and clusters in every halo, as in JSS1's I4a
  (N2). Under C1 the law is absent anyway, so the galaxy is GR + baryons + a sigma halo at G (1 + eps).
- Under a clock that stands (C2-like), the law would be on everywhere, the web's growth up 23-27 fold: the keep-out must
  switch the law off where sigma is, not only push sigma out of galaxies.

## What version 1 of form C would be (at most 12 lines)

1. Fields: the metric; a law-clock whose leaves are fixed by an exact constraint (C2, a multiplier on
   nabla.n - Theta(tau)), not by a cuscuton, so its stiffness is not tied to eps H^2; form B's law sector on it; sigma as
   P9 dust; a keep-out coupling.
2. The constraint must make A -> grad Phi of all matter from FRW (N1 by construction) without a background shift.
3. It inherits a propagating khronon (2+1, York A9) whose speed sqrt((1 - chi) / (3 chi)) c vanishes at the law's pole:
   the degenerate-wave fold of AEK1 is the first thing to rule on.
4. The keep-out must do two jobs: keep sigma out of slow systems, and switch the law off on the web (factor 23-27).
5. Nothing in it is fitted beyond kappa and 5.41, plus the keep-out's numbers.

**The calculations that would decide it:**
1. C2's linear evolution about FRW through the pole (chi -> 1): does A reach grad Phi, and is the 2+1 mode's
   degenerate front regular (AEK1's held-core question, now with a constraint)?
2. C2's spherical collapse: do the CMC leaves stay single-valued past shell crossing while the khronon mode rides on
   them (the fold, question Q2 for C2)?
3. FMC5's keep-out on a clock that stands: does it bring the web's growth from 23-27 fold back to within 1 % while
   leaving the galaxies' law on?

## Departures, checks and compute

- D1: the second route on a pure matter background; the spherical leaves' enclosed-mass convention fixed before any
  graded run. D2: the second route still misses (3.72e-3); diagnostic run, frozen word unchanged.
- Derivations: KA-c1, KA-c2, A_x = d_x(Phi - pi_t), D3, D4, D5 (`fmc4_derive.out`, 51 s).
- Compute: one process at a time, `caffeinate -i nice -n 17`. Derivations 51 s; numbers 33.9 min (20 spherical runs
  of 31-278 s); 2-D 6.4 min; D2 diagnostic under a minute; development runs about 15 min. Memory free 28-42 % at the
  gates; disk free 163 GB; `work/` under 1 MB.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
