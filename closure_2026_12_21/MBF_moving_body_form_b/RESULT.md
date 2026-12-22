# MBF RESULT: does form B keep its law for a body moving at constant velocity through its clock field?

**Word (lead, against the frozen lines of `FROZEN_CRITERIA.md` section 4):**
- **mu_K = 0 and 0.1 per Mpc, an isolated body that carries its held charge, both footings: NO STEADY STATE.**
  - The clock at rest folds where it meets the carried halo. A fold is a caustic, where one clock would need two
    velocities at one point.
  - It folds because the halo charge's own wave speed there (4-14 km/s, MBF1) is far below every graded speed of 10 km/s
    or more.
  - The fold's front then runs inward. Before it reaches a graded radius, f >= 0.95 there in every lane.
  - Time at which the front reaches 100 kpc (the word's time, frozen section 4):
    - from a 300 kpc halo edge at 230 km/s: about 0.5-1 Gyr (both single-clock solvers);
    - from the edge where the held charge falls to the cosmic density (2.6 / 4.6 Mpc for 1e10 / 1e11, MBF3): later than
      10 Gyr below about 230 / 450 km/s. 1e10 at 600 km/s reaches the core at 5.5 Gyr.
  - What happens after the fold is not fixed by the frozen equations, and the readings split:
    - **interpenetrating streams:** the law is kept exactly;
    - **one single-valued clock:** the law is swept off behind the front.
  - The two single-clock solvers do not agree on where the front stops. That fails the frozen agreement lines, so **no
    threshold speed can be quoted**.
- **mu_K = 0.1 per Mpc** rests on fewer runs than mu_K = 0:
  - MBF1 analytic: at most 2.7 per cent change;
  - MBF2: every mu_K = 0.1 run (230 and 46 km/s) matches its mu_K = 0 twin within 0.01 in f;
  - MBF3 could not build the static held state on its 20 Mpc grid at mu_K = 0.1, so it has no mu_K = 0.1 runs.
- **mu_K = 1e9 per Mpc (P9, form B's adopted value): NOT EVALUABLE.** At P9 the action's static limit is not the law in
  galaxies, so there is no static law to move. Form B's own specification already says so
  (`closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md` line 206; SHO24), and all
  three lanes reproduce it. At P9, form B's galaxy law is rule 4 with the cold component placed by rule 6, and no
  equation moves that placement.
- **A body that never gathered its charge** (the unheld start) has no law at any speed, w = 0 included, in all three
  lanes. That is halo assembly, not motion.

Information only. This lane moves no gate word and adopts nothing. README, STANDING, the flagship and the website are
untouched. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are never
pooled. The clock's cold component is cold dark energy, not a particle. Nothing here says the data favour the framework.
Carl's decision of 2026-12-21: `CARLS_DECISION_2026-12-21_MOVING_BODY_SOLUTION.md` (committed alone first). The frozen
criteria were committed alone before any script (local 906f880952), and each agent's `CANDIDATES.md` alone before its
numbers.

## 1. What all three lanes agree on

| statement | MBF1 (analytic) | MBF2 (blind numerics) | MBF3 (numerics) |
|---|---|---|---|
| The dust's Euler equation is the gradient of Xi's definition. The system is a conserved charge, held by the elliptic hold equation and pushed by grad(Xi - phi) | derived (sympy 16/16) | derived independently | derived |
| C4: the weak-field system is exactly Galilean invariant once the clock's Bernoulli constant w^2/2 is boosted. Body, held charge and clock moving together form an exact steady solution | sympy + Lean `galilean_xi` | sympy | sympy; 10 Gyr run at 1000 km/s, f = 1.0000 |
| C1: w = 0 gives the static law | to 3.6e-16 | 0.10-0.31 per cent; 10 Gyr steady | 1.95e-3 worst; 10 Gyr steady |
| What breaks the boost: only the clock at rest far away (its ambient charge and its own flow), plus mu_K's Bernoulli charge mu_K^2 w^2/(8 pi G) and, outside this set-up, acceleration by a held host | yes | yes ("the whole effect is the at-rest clock") | yes |
| Unheld start: no law, moving or not (charge cannot be gathered from today's cosmic density within 10 Gyr) | f <= 0.016 | f <= 0.13 at 3 kpc, <= 0.03 beyond, at w = 0 | f <= 0.004 at 230 km/s; at w = 0, f(10 kpc) 0.014 by 3.4 Gyr, charge gathering as t^2 |
| The held charge, crossing a stream of cosmic charge as an independent stream, keeps the law | f >= 0.966 (bound) | (not run: one clock only) | f = 1.000 +- 0.004, 46-1000 km/s, steady |
| In one clock the stream folds where it meets the halo, and a front runs inward | stated (c_s 4-14 km/s at the halo edge) | yes, about 2w | yes, about w/2 |
| mu_K = 1e9 per Mpc: no static law at galaxy radii | NOT EVALUABLE | NOT EVALUABLE | NOT EVALUABLE |
| Footings | agree within 0.006 | agree within a few per cent | agree within 0.02 |

## 2. Where they disagree, and the term

**MBF1 against MBF2.**
- MBF1's bound f >= 0.966 counts the cosmic charge that streams through and piles into the halo. It does not count the
  single clock's Bernoulli step at the halo edge, so it holds for interpenetrating streams only.
- MBF1 states the step itself (C4: inside a carried halo Xi - phi sits w^2/2 below the ambient). It reads it as harmless
  at mu_K = 0, which is right inside a uniform region but not at the edge, where the step has to be carried.
- MBF2 and MBF3 show that one clock cannot carry the step, so it folds.
- **Term: whether the clock may be two-valued at the fold.**

**MBF2 against MBF3: both one clock, both past the fold.**
- Matched case: 1e11 Msun, canonical, 230 km/s, held charge at rest with the body inside 300 kpc.
  - MBF2's front reaches the held core (4.4 kpc) by 1 Gyr. f_avg at 10 / 30 / 100 kpc is then 0.25 / 0.06 / 0.02.
  - MBF3's front moves at about 0.45w (152 to 46 kpc in 1 Gyr) and stalls at 11 kpc by 1.5 Gyr. At 10 Gyr f_avg is
    0.96 / 0.37 / 0.16.
- Both lose the law at 30-100 kpc. At 10 kpc (0.25 against 0.96) and in the threshold speed, they are far outside the
  frozen agreement lines (f within 0.05, v_t within 10 per cent):
  - MBF2: v_t(10 Gyr) of about 33 / 65 km/s for 1e10 / 1e11, weakly radius-dependent, about 0.3 (G M a0)^(1/4).
  - MBF3: a steady stall radius, which gives an estimated v_t ~ sqrt(4GM/r).
- **Term located: the clock's Bernoulli function on the halo side of the front, chi_h = Xi - phi there.**
  - A one-clock front between the stream (d_t sigma = w^2/2) and a held region at rest (d_t sigma = -chi_h) moves at
    (chi_h + w^2/2)/w.
  - In MBF2's run the charge piles up at the front, to 59 times the static density. chi at the core rises from 7.5e8 to
    8.7e10 m^2/s^2, about 1.6 w^2. That gives about 2.1w, and MBF2 measures about 2w to the core.
  - In MBF3 chi_h stays near 0, giving the plain Burgers speed w/2. The front stalls at 11 kpc. MBF3 reads that as the capture
    radius 2GM/w^2 (16 kpc); it also lies where MBF1's held-charge wave speed reaches w (about 10-20 kpc). One run cannot
    tell the two apart.
  - The two schemes differ in the starts, in how the solver treats the fold (MBF2 Godunov on sigma; MBF3 upwinded
    velocity, shock speed independent of density), and in the held core's boundary (absorbing against rigid
    reflecting).
- Both runs are already past a crossing (MBF3 flags its first at 1.5 Gyr), and the frozen theory has no rule there. So
  this is a difference between two continuations the theory does not choose between. It is not resolved here, and it is
  not averaged.

## 3. The real theory against the simplified model, term by term

The simplified model is HSX2 / SHO30's reduced quadratic action, the source of "any lambda = 0 theory, form B included,
gets G_eff -> 0 for a moving source". MBF1's table (W = 1, 230 km/s, k = 1/10 kpc, canonical) is reproduced and
extended:

| step | what is switched | G_eff/G | share f | term responsible |
|---|---|---|---|---|
| 0 | form B, non-linear, held charge carried with the body, no ambient | 2 | 1 | Galilean invariance (C4) |
| 1 | linearise about a clock at rest that holds no charge (X15, beta = 0) | 1 | 0 | **charge transport div(rho v) with the carried velocity**: quadratic about an empty clock, so absent. The linear model describes a body that never gathered its charge, which has no law even at rest |
| 2 | add the cosmic charge at rest | 0.999997 | -3e-6 | background rho_bar: a pole on H4's dispersion at 0.65 / 0.69 m/s; negligible share |
| 3 | SHO30's lambda K^2 term, lambda = 1e-2 / 1e-4 | 2.0002 / 2.024 | 1.0002 / 1.024 | lambda gives the clock a wave speed; subsonic motion is carried |
| 3' | lambda -> 0+ | 0 | -1 | supersonic overshoot through the Cherenkov pole. **G_eff -> 0 is the lambda -> 0+ limit of the reduced model, not form B at lambda = 0, which gives G** (the limits do not commute) |
| 4 | (not in the reduced model) the cosmic clock at rest far away, non-linear and in time | - | 1 before the fold; after it 1 (two streams) or < 0.5 outside an inner radius (one clock) | **one clock's Bernoulli function: the w^2/2 step at the halo edge that the soft held charge cannot carry** |
| - | stiffness gamma_L | - | - | a function of the charge only; keeps C4; raises the wave speed by L* k |
| - | mu_K | - | <= 2.7 per cent at 0.1 per Mpc (1e10, 100 kpc, 1000 km/s) | Bernoulli charge mu_K^2 w^2/(8 pi G), fed through the law (lead re-derived MBF1's 0.966 by hand) |

**In one sentence:** the reduced model loses the pull at once for any speed, because it has no charge to carry. Form B
keeps the pull for a body that carries its charge until the clock at rest reaches it. It loses it afterwards only if
the clock must stay single-valued through the fold, and then only outside an inner radius the two solvers place
differently.

## 4. Rows (frozen section 5)

**Correction, 2026-12-22.** This paragraph first said "10 PASS / 4 FAILS / 3 NOT DECIDED on each footing". That was
out of date when written. On 2026-12-21 the card was 9 PASS / 4 FAILS / 4 NOT DECIDED on each footing
(`../MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-21b_G12_WHO_DECIDES.md` line 22): G12 had become NOT DECIDED
there, and G13a NOT DECIDED by Carl's decision 3119a0be6b. Carl's decision of 2026-12-22
(`../MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-22_G12_ALT_FAILS.md` lines 7-8) then made it:
- canonical: 9 / 4 / 4;
- alt: 9 / 5 / 3, with G12 FAILS on alt.

The rows table below is unchanged by this correction.

| row | does its pass use a static held solution of a system moving relative to its clock? | interpenetrating streams | one clock, after the front arrives |
|---|---|---|---|
| G1, G3 (Solar System) | yes, the Sun; but screened inside L* (the hedgehog is 5e-8 to 5e-4 of Newton) | pass | pass (Newton passes too) |
| G4, G5, G7, G8, G14 | no (structural; G14 is linear cosmology) | unchanged | unchanged. G8 note: one clock is what criterion B (one global time) asks for |
| G6 (outer globulars) | yes, and they are hosted (accelerated: not this set-up) | not graded | stripped globulars are Newtonian, which passes (O1). The fitted L* floor would then lose its datum; not computed |
| G9 | motion is its content | pass (no preferred-frame term from a carried halo) | pass (GR at PPN order) |
| G10 (SPARC part; card row G10c already FAILS) | yes: field galaxies, speed relative to their local clock unknown | shift <= 0.004 dex (MBF1) | the extra pull outside the inner radius goes once the front arrives (R_edge / (w/2 to 2w): 1-2 Gyr from 300 kpc, 4-10 Gyr or more from 2-5 Mpc). That would break the RAR pass for a galaxy that has moved faster than tens of km/s (MBF2) to a few hundred km/s (MBF3, inside the stall radius) relative to its clock for that long. Not computed per galaxy |
| G12 (Milky Way, inside R_3) | yes (rule 4's law) | unchanged | as G10. The Milky Way's speed relative to its local clock is not on record |
| G13a (NOT DECIDED) | yes (clusters at 300-600 km/s; members hosted) | cluster halo f >= 0.977 at 3 Mpc | not computed |
| G0b, G2, G11a, G15, G16 | G2 and G15 are wide binaries: hosted and accelerated | not graded | not graded |

**The speed that matters is the body's speed relative to the clock's charge around it.** The CMB-frame speeds on record
(Milky Way 370 km/s) are not that speed. Under rule 3 the cold charge falls with the large-scale flow, so for field
galaxies the relative speed could be much smaller. No lane or record computes it, so no row's number is moved here.

## 5. The smallest changes that would restore the law under one clock (information only, nothing adopted)

1. **A rule at the fold that lets the clock's charge streams pass through each other.** This restores f = 1 exactly
   (MBF3 (a)). It gives up one global time where the streams overlap, which is criterion B, G8's decision row (Carl's
   dated rule since 2026-09-26).
2. **A clock wave speed above w at the halo edge.** Both candidates on record fail on the record's own numbers:
   - beta: X15's window, c_A 160-770 km/s; X17 finds it makes small-scale growth too fast;
   - lambda K^2: lambda >= 9.2e-4 is needed at 600 km/s, against HSX1's growth bound of 5.4e-6.
3. **No change to the action, but an initial condition:** each halo's charge co-moving with the clock flow around it
   (w close to 0). That removes the problem for isolated bodies if the relative speeds are small. Not computed.

## 6. HSX's open door, graded with this solution (the parent brief's step 3)

The open door is form B's own clock-borne charge plus a steep high-pass stabiliser acting only below about 200 AU
(HSX2's S-b1). It cannot be graded as a survivor:
- **It needs a large mu_K.** It relies on form B's lapse mass to cap growth above about 200 AU: mu_K at P9, or at least
  HSX2's floor of 8.89e6 per Mpc. There the action's static limit has no law in galaxies.
  - At P9 the static solution stops being the law beyond about 40-70 kAU in galaxies (MBF1 47-68 kAU; MBF3 0.2 pc for
    1e11 Msun).
  - At the floor it fails beyond about 5-8 pc, on the same mu_K^(-2/3) scaling.
  - So this lane's moving-body solution, which needs mu_K <= 0.1 per Mpc to have a law at all, does not apply to it.
- **Its target row G2 is wide binaries in the Galaxy.** They are hosted and accelerated at 1.778e-10 m/s^2, outside the
  constant-velocity set-up. The estimates on hand point the wrong way for it:
  - MBF1, stiffness off: the Sun's charge follows it only inside r_t = sqrt(GM/g_ext) = 5.8 kAU, and the carried share
    is 0.68 at 10 kAU at 230 km/s;
  - MBF3, one clock: r_cap = 2GM/w^2 = 0.034 AU, so the law is gone at 1-100 kAU about 4 kyr after a front arrives.
- **HSX's items (b)-(d) are unchanged:** model A's static limit with the charge present, strong coupling of a
  sixth-order term, and growth with the term in physical k.
- Word for the open door: still **NOT EVALUABLE**. There is no survivor, so there is no 17-row table for one and no
  sealed Gaia DR5 prediction. For the count of fitted numbers it would carry: as HSX's S-b3, 7 (kappa, 5.41, model A's
  two lengths, the stabiliser's amplitude, length and power) against form B's 3.

## 7. Lead's checks

- MBF1:
  - both scripts rerun: exit 0, MUTATE exit 1, outputs byte-identical. The one exception is the mutant's printed
    residual, a sympy expression whose term order depends on the hash seed; its pass/fail lines are identical, and the
    committed file was restored;
  - `MBF1.lean` recompiled, exit 0: 8 theorems, axioms propext / Classical.choice / Quot.sound, no sorry;
    `MBF1_MUTATE.lean` exit 1;
  - the cell 1e10 Msun, 100 kpc, 600 km/s was recomputed by hand in SI: f = 0.973 at mu_K = 0 and 0.966 at 0.1 per Mpc
    (the stream, sweep and Bernoulli terms).
- MBF2:
  - `mbf2_analytic.py` rerun, byte-identical; its mutant breaks the Galilean identity (-w^2/2);
  - the held-sphere run 1e11 canonical 58 km/s rerun from scratch matches the stored history exactly at 9.0, 9.5 and
    10.0 Gyr (f = 1.003 / 0.917 / 0.667 at 10 / 30 / 100 kpc at 10 Gyr);
  - its blindness held: it read neither MBF1 nor MBF3 nor the earlier moving-body record.
- MBF3:
  - `mbf3_controls.py` rerun: 4/4 pass, exit 0, outputs byte-identical;
  - with `MBF3_MUTATE=1` it gives 1/4 and exit 1, as recorded;
  - the single-clock run cited in section 2 (1e11, canonical, 230 km/s, 300 kpc start) rerun from scratch to 3 Gyr.
    It matches the stored series exactly: front at 151.8 / 94.3 / 46.2 / 11.06 kpc at 0 / 0.5 / 1.0 / 1.5 Gyr, and
    maximum |delta f| = 0 at every graded point and direction. The rerun's file was moved out of the lane.
- RTS1 cross-check: form B's relativistic specification has the same static limit (line 206). Its stiffness is the
  blend F(Pi), also a function of the charge alone, so C4 holds for it as well.
- Process notes:
  - MBF2 and MBF3 ran up to about 29 single-threaded nice'd workers together (load 70-90 on 16 cores, with other
    sessions) until the lead capped them at 6 each;
  - several MBF3 runs passed the ~60 min guide, and six stalled ones were killed on the lead's word (MBF3 DEPARTURES
    17-19);
  - MBF3 was told MBF2's headline after MBF2 had finished, so that it could compare.

## 8. Commits (local ids; origin ids differ after the replay)

| what | local |
|---|---|
| Carl's decision (alone) | 08c52029d8 |
| FROZEN_CRITERIA (alone) | 906f880952 |
| lead DEPARTURES (alone, before any number) | c83c725c98 |
| MBF1 CANDIDATES / scripts + Lean / RESULT | d2f1c9d3a1 / c1ecc6d227 / d16784e34d |
| MBF2 CANDIDATES / RESULT | 442d2be63b / 694ee4ba5f |
| MBF3 CANDIDATES / RESULT | 99fc25dc74 / 1fe73cd7c9 |
