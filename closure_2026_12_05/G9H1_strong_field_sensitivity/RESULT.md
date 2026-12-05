# G9H1 RESULT: h1 STANDS AS ASSUMED (as frozen: KA1's |a| check failed its 1e-8 line in both graded runs, 7.8e-7 then 1.11e-8). What the lane did compute: in branch G (free-falling clock) form B is exactly GR, so sigma = 0 and alpha-hat1 = alpha-hat2 = 0 at every compactness; but that clock folds INSIDE every neutron star tested, so branch G needs a jump condition the action does not fix

> kappa = 1/2 and 5.41 are FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a
> gravitating field component, never a particle. **Information only: this lane changes no gate word and adopts
> nothing. G9 reads PASSES as before; its certificate stays CERTIFIED UNDER STATED HYPOTHESES with h1 still assumed.**

Criteria `FROZEN_CRITERIA.md` committed alone first (ff06e7db24). Departures C1, D1, D2 (`DEPARTURES.md`). Bounds are
G9P1's PROVISIONAL web reads; no new web read.

## Notation

G9P1's "beta = 0" means the C1 term beta theta^2 is off. RTS1's action has no theta^2 term at all, so G9P1's setting
is RTS1's action as written: law sector P.A - W, screen gamma_L F(Pi) (Pi^6 blend), dust stiffness mu_K, multiplier
lambda. Lambda = 0 here.

## 1. Known answers (before any graded number)

| check | result |
|---|---|
| **KA2** khronometric, weak field, first order in the couplings (`g9h1_ka2.out`, 6/6) | **PASS.** sigma = -(alp (alp + 11 lam) / (3 lam)) Omega/m. This equals (alpha1 - 2 alpha2/3) Omega/m term by term, with alpha1 = -4 alp and alpha2 = (alp/2)(alp/lam - 1). The quoted formula (Foster 2007; Yagi, Blas, Barausse, Yunes 2014) is GENERAL KNOWLEDGE, UNVERIFIED HERE. Graded scalings: linear in Omega/m, linear in the coupling scale, ratio of the alp/lam term to the constant 1/11 = quoted. Overall constant 1 (information). Twin TK: GR gives 0 exactly; planted alp = 0.01 gives sigma = 2.2e-3 at Omega/m = -0.06 |
| **KA1** GR / branch G: the boosted TOV star with the unit-rate khronon (`g9h1_star*.out`) | **FAIL as frozen, both runs.** Mass from g_tt = m(R) to 3e-16 (PASS). Run 1: max \|Q - 1\| 1.7e-7, max \|a\| r^2/M 7.8e-7. Run 2 (D2: tighter tolerance; \|a\| stencils within 1e-3 R of the surface skipped): \|Q - 1\| 7.1e-9 PASS; \|a\| 1.11e-8 against the 1e-8 line. It fails on Gamma 3, C 0.25 only; every other star is at or below 9.9e-9. The residual falls as the difference step falls (9e-6, 3e-6, 7e-7, 2.4e-9 on a test ray, D1), so it is truncation, not physics. The criteria say a failed KA1 makes the word STANDS AS ASSUMED, and D2 said the same before run 2. The word follows them |
| **KA3** convergence | PASS: TOV M, R change below 1.6e-14 / 6.6e-11 at 4x resolution; fold radius changes by 1.6e-6 from 100 R_A to 1000 R_A |
| Twin **TS** (sign error in the surface matching of nu) | bites: M(g_tt)/m(R) - 1 = 4.99; max \|Q - 1\| >= 5.2e-2 on every star and speed |
| Twin **TI** (planted beta theta^2) | bites: theta != 0 on the unit-rate khronon, and its Euler-Lagrange term is non-zero |

## 2. Branch G: the exact identity (`g9h1_identity.out`, sympy, 6/6)

Branch G is the nonlinear completion of G9P1's linear moving solution: P = 0, lambda = 0, clock rate Q = 1.
- W(0) = W'(0) = 0 and F(0) = F'(0) = 0 (blend and raw).
- Every first derivative of the extra Lagrangian vanishes at P = 0, A = 0, Q = 1, lambda = 0.
- RTS1's T^Q, T^W, T^P, E2 and E3 vanish there identically.
- Q = 1 gives a_m = 0 exactly on a static spherical metric with free nu(r), lambda(r).

**Consequence.** In branch G every solution is GR + matter with an inert khronon. That holds at every compactness and
every v, for one star or for a whole binary. So sigma = 0, alpha-hat1 = alpha-hat2 = 0, and the binary's metric is
GR's. No Foster-type formula is needed, and mu_K is exactly inert (Q = 1).

**The obstacle: the fold** (ray trace, run 2).
- Timelike geodesics with speed w at infinity, sent through the TOV star, are the characteristics of the unit-rate
  khronon.
- Near-central rays cross the axis INSIDE the star. The first axis crossing sits at r/R:

| star | 369 km/s | 0.01 c | 0.05 c |
|---|---|---|---|
| Gamma 2, C 0.10 | 0.272 | 0.277 | 0.300 |
| Gamma 2, C 0.15 | 0.213 | 0.216 | 0.229 |
| Gamma 2, C 0.20 | 0.153 | 0.155 | 0.163 |
| Gamma 3, C 0.10 | 0.346 | 0.353 | 0.386 |
| Gamma 3, C 0.15 | 0.286 | 0.290 | 0.311 |
| Gamma 3, C 0.20 | 0.230 | 0.233 | 0.246 |
| Gamma 3, C 0.25 | 0.174 | 0.176 | 0.185 |

Gamma 2, C 0.25 is unreachable: the stable-branch maximum is C = 0.209.

So a single-valued unit-rate khronon does not exist through any neutron star tested. The same holds for any finite
star: rays through the centre always cross. Branch G survives only if the khronon is carried as a Hamilton-Jacobi
solution with kinks across which P stays 0. That is a jump condition, and the action does not fix it (RTS1 limit 6).

## 3. Sector sizes at a neutron star (M = 1.4 Msun, run 2; ranges over C 0.10-0.25)

| sector | branch G | branch H (static clock, screened hedgehog) |
|---|---|---|
| law, P.A - W | exactly 0 | \|KP\| < a0 always (W's domain). Here the screened hedgehog acceleration is q = G M / L*^2 = 3.1e-16 m/s^2: 3.3e-6 a0 canonical, 2.8e-6 alt; q/g = 0.8-6.4e-28. The numerical solve gives 1.38 / 1.06 / 1.006 x G M/L*^2 at R / 10 R / 100 R (factor-2 test PASS). P-sector stress / matter ~ q R / c^2 = 2.9-7.2e-29 (both footings) |
| screen, gamma_L F(Pi) | exactly 0 | an unscreened P would sit at Pi/b = 1.5-4.6e21, deep in the quadratic regime. Screening scales as (R/L*)^2 = 1.2-7.2e-28 |
| a0 itself | does not enter | a0/g = 2.4-19e-23 canonical, 2.9-23e-23 alt; a0 R/c^2 = 0.9-2.2e-23 canonical, 1.0-2.6e-23 alt |
| mu_K (P9) | exactly 0 (Q = 1) | (mu_K R)^2 = 0.7-4.5e-19. But (mu_K a_b)^2 = 3.0e-9 at the binary separation 1.7e9 m, and the P9 dust is Jeans-unstable on Solar-System scales (RTS1 limit 4). Branch H at P9 therefore rests on rule 6, not on the action |

**Branch H's first-order-in-v solution was not computed.** The obstacle is E3: a khronon wind at O(v) advects the
hedgehog's static charge, and the record finds that this "sweeps the static hedgehog away" (AC15). With every
non-GR stress at or below 5e-19 of the matter's, its sensitivity is expected tiny, but that is a size, not a
computed alpha-hat.

## 4. alpha-hat1 and alpha-hat2 against the bounds (G9P1's PROVISIONAL reads)

- In branch G, alpha-hat1 = 0 lies inside (-3.5e-5, 3.3e-5), with 3.3e-5 to the nearer edge.
- In branch G, |alpha-hat2| = 0 lies below 1.6e-9, with a margin of 1.6e-9.
- Canonical and alt give the same numbers. Branch G contains neither a0 nor L*, so the result does not depend on the
  footing.
- No value outside a bound was found.
- These values hold only under the kink hypothesis of section 2. Because KA1 failed as frozen, they do not lift h1.

## 5. The word for h1

**STANDS AS ASSUMED** (per footing: canonical STANDS AS ASSUMED; alt STANDS AS ASSUMED).

Two obstacles, named exactly:
1. **As frozen.** KA1's numerical geodesic check missed its 1e-8 line in run 1 and in run 2 (1.11e-8, one star). This
   is the formal reason.
2. **Physically.** Branch G gives alpha-hat = 0 exactly, but only with a khronon that folds inside every neutron star
   tested. That requires a jump condition the action does not fix. Branch H (the record's standing-clock picture) was
   not solved to O(v). Had KA1 passed, the word would have been REMOVED IN A STATED SETTING (branch G plus the kink
   hypothesis), not REMOVED.

## 6. Lean (`G9H1.lean`, exit 0, no sorry; axioms propext, Classical.choice, Quot.sound; `lean_main.out`)

**Theorems.**
- `G9H1_KA2_identity`: the KA2 formula equality for every alp and every lam != 0.
- `G9H1_canonical` / `G9H1_alt`: alpha-hat1 = 0 lies inside the interval and alpha-hat2 = 0 below 1.6e-9, with the
  margins 3.3e-5 and 1.6e-9.
- `G9H1_shift_zero`.
- `G9H1_branchH_size`: a size comparison, not an alpha-hat.

**MUTATE.** `G9H1_MUTATE.lean` has 5 twins, giving 5 errors, one per declaration (`lean_mutate.out`).

**What the certificate still assumes:**
1. that branch G is the physical branch;
2. the kink hypothesis at the fold;
3. no background cold charge (Q -> 1 at infinity, as rule 6 and G9P1);
4. Lambda = 0;
5. the khronon frame is the CMB frame;
6. the bounds' PROVISIONAL provenance.

It also inherits h1 itself, because the frozen KA1 failed. It certifies arithmetic only.

## Compute

- sympy identity 29 s; KA2 5 s.
- Star runs: quick 91 s, run 1 223 s (87 MB RSS), run 2 330 s.
- Lean: 64 s and about 60 s.
- One or two processes, nice 17. Disk stayed at or above 165 GB free. No work/ folder.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `g9h1_identity.{py,out,json}`, `g9h1_ka2.{py,out,json}`, `g9h1_star.py`,
`g9h1_star.{out,json}` (run 1), `g9h1_star_run2.{out,json}`, `g9h1_star_quick.{out,json}` (development, not graded),
`G9H1.lean`, `G9H1_MUTATE.lean`, `lean_main.out`, `lean_mutate.out`.
