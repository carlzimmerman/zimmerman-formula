# FAILS AT step 1, the Sun and the planets, on both footings. Both relational theories that hold the law pull the Sun about 1e-10 m/s^2 too hard: the Earth-Mars distance is then wrong by 35 km (canonical) or 43 km (alt), against 1.5 m allowed. The one rescue fails too.

Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Criteria `CANDIDATES.md` (fa87e4a51f, alone, not blind).
The words cover the five theories written there, not relational physics as a whole. UNREVIEWED.

## In plain words

Push a swing in an empty universe: would it resist? Mach's idea says no, because resistance to a push comes from all the other matter. If so, a star
at the edge of a galaxy might move too fast simply because its resistance is weak there. We wrote this down for all bodies at once, in five ways.
The two plain versions give Newton back, with no special weak pull at which anything changes. Adding a rule that weakens resistance at small
accelerations gives the galaxy law, but it also acts on the Sun, which Jupiter tugs only gently, and we would see Mars tens of kilometres
out of place. Letting the whole Solar System share one resistance removes that, but then gravity here would change as the
Sun drifts inward through the Galaxy, about two thousand times faster than measured. A gentler rule passes the Solar System, but its natural scale is
2 to 7 times too large, and light then bends too little.

## Words (the same on both footings)

| theory | word | canonical | alt |
|---|---|---|---|
| T1 Lynden-Bell and Katz, Barbour and Bertotti | FAILS AT step 2: no a0 | Newton exactly | the same |
| T2 pair weight by relative acceleration (Lagrangian) | FAILS AT step 1 | T3's tail, and more: 1.4e-8 m/s^2 on the Earth at 370 km/s | 1.7e-8 |
| T3 pair weight by the horizon, w = x/(1+x) | FAILS AT step 1 | Saturn 1.3e4 times the line; Earth-Mars 35 km | 1.6e4 times; 43 km |
| T3R rescue: one shared inertia per region | FAILS AT step 1d | G drifts by 4.0e-10 per yr, 2.0e3 times the line (Lagrangian version 1.3e3) | 4.6e-10, 2.3e3 times (1.5e3) |
| T4 Schroedinger, Treder, Weber type | FAILS AT step 2: no a0 | Mercury passes with gamma = 3 chosen for it | the same |
| T5 other weight, w = 1 - exp(-x), nothing fitted | FAILS AT step 2: a0 too large | 2.2 times (particle horizon) to 7.0 (Hubble radius), or more | 1.8 to 5.8, or more |
| T5L, scale fitted, Lagrangian | FAILS AT step 3 | a0 scatters by 0.32 dex at 100 km/s, line 0.22 | the same |
| T5E, scale fitted, balance of pulls | FAILS AT step 5: light (ARA4 L1, about 21 sigma, read) | the same | the same |

## The questions asked

1. **The Sun.** The exact law leaves an extra pull a0 g/(a0+g), nearly a0, on every body however hard it is pulled (Lean `tail`). Spreading the
   inertia over many distances never lowers it (Lean `mix_worse`), so for this weight the fail covers every distribution of the distant matter. The Sun's part alone gives 35 km, the
   planets' own part 1 km. This is not a verdict on relational inertia as such: T5 passes, because its weight closes up exponentially. But T5 is
   not the frozen law; it differs from it by up to 0.087 dex in the pull.
2. **Does a0 come out near c H0 for free? The order of magnitude does, the number does not.** With nothing put in, a0 = c^2/<r>, and matter inside a radius R gives at least c^2/R
   (Lean `scale_floor`). The law needs <r> = 31.1 Gpc (canonical) or 25.7 (alt); the Hubble radius is 4.45 and the particle horizon 14.1. One fitted factor
   repairs it, and then nothing is explained.
3. **Drift.** With the Hubble radius a0 would grow as H(z), +0.25 dex at z = 1. The record's best-placed sample would see 0.8 sigma, so this is neither excluded nor
   supported. G15 is the wide-binary label and holds no drift test; the spec's pointer was wrong and G15 was not graded.
4. **Motion through the cosmos.** In a Lagrangian made of relative velocities, a galaxy's own motion V enters: weak-pull a0 is divided by 1 + V^2/(3 v^2). This
   gives v^2, not v^4, proportional to M_b when V is large. The record had the same obstacle for a cosmic frame (STANDING.md:816-840).
5. **Direction** (information). T4 makes inertia differ toward the Galactic centre by 3.6e-6, against a line of 1e-20. The horizon weights carry no direction.

## Inputs counted

T1 none. T4 one (gamma, set by Mercury). T2 one function and a0, both put in. T3 one function, one number if s is fitted; T3R adds a radius. T5 the
same as T3. In no case does the law come out: its shape is the chosen weight.

## Not done

T5E on SPARC; T4's other Solar System effects; a full orbit fit for T2 with its frame term; T3R with orbits of other stars; the cosmic background; relational theories
that are nonlocal in time, shape dynamics, or general relativity with Machian boundary conditions. The shared-inertia form of the Lagrangian (T3R) was derived by hand.

## Checks

`nwt19.py` exit 0, five controls pass; HBI1's 8.52 m is returned for its own tail. `nwt19_MUTATE.out` exit 1: with T5's weight in T3's solver the word becomes
SURVIVES step 1. `NWT19.lean` exit 0, 8 theorems, standard axioms; `NWT19_TWIN.lean` exit 1, 8 of 8 fail. `compile.sh` repeats both.
