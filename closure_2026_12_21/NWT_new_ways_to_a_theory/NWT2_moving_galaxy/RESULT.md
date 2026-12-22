# NWT2 RESULT: NOT EVALUABLE (canonical) / NOT EVALUABLE (alt)

**First line, about form B: at its adopted stiffness (mu_K = 1e9 per Mpc) the action does not hold the law even for a galaxy at
rest. Rule 6 does that work. So "does the action keep the law when the galaxy moves" has no answer yet.** This was already on
record (JDB1 Case A, "at P9 rule 6 holds it"); it is not a new failure, but it decides this lane.

## In plain words

Form B's extra pull comes from a halo of charge carried by its clock. The worry was that a moving galaxy leaves that halo behind,
as a wind blows smoke off a chimney. Two things came out.

1. **The wind is weak.** The clock around a field galaxy falls the same way the galaxy does, so it shares most of the galaxy's
   motion. What is left is a drift of about 24 to 64 km/s (median, light to heavy galaxies), not the 480 km/s one gets by
   measuring against the cosmic background.
2. **Motion is not what breaks it.** If something holds the halo up, a halo that already moves with its galaxy stays with it.
   But in the action as adopted nothing holds it up: a halo placed at rest falls in within 0.1 to 0.2 billion years, with no
   motion at all. Form B states the halo as a rule. The rule cannot be tested for moving galaxies by solving the action.

**The missing step, exactly:** a state of the action at mu_K = 1e9 per Mpc in which the clock's charge stands around a galaxy at
rest in the law's layout. A single-valued pressureless clock cannot do it (Lean `no_rest_without_hold`). It needs either the
clock's behaviour after its streams cross, which the action does not define, or a holding term the action does not have.

## Numbers

**1. Which speed counts** (linear theory with form B's own share; `nwt2_speeds.out`, committed before any boost). Median / 84th
percentile in km/s, the same on both footings:

| log M_b | local clock at 2 patch radii (**the one the action selects**) | at 1 / 3 patch radii, 84th | cosmic frame |
|---|---|---|---|
| 9.5 | 24 / 36 | 8 / 57 | 481 / 711 |
| 10.75 | 48 / 71 | 17 / 111 | 478 / 707 |
| 11.3 | 64 / 94 | 23 / 144 | 476 / 703 |

The action selects the local one because a falling clock obeys the galaxy's own equation (KFR1 F1, XFI1 S1 and S2, Lean `same_fall`). XFI1 had
the principle; the size of the leftover drift is new here. At the local 84th percentile the capture radius 2GM/w^2, counting
the galaxy's share of charge, is 138 / 617 / 1250 kpc, outside R_3 (36 / 94 / 143 kpc). In the cosmic frame it is 0.3 / 6 / 22 kpc.

**2. A galaxy at rest, adopted stiffness (known answer KA1): FAILS on both footings.** Extra pull left after 10 Gyr, as a share of
the law's, log M_b 10.75: 0.14 / 0.03 / 0.01 at 10 / 30 / 100 kpc (alt 0.15 / 0.04 / 0.01), and most of that is the part inside
3 kpc that the code pins to the galaxy. The holding force the action has left there is 1e-14 of the galaxy's pull.

**3. If the halo is held** (mu_K = 0, or rule 6 taken as given). Share of the law's extra pull at 10 / 30 / 100 kpc, canonical:

| start | log M_b 9.5 | 10.75 | 11.3 |
|---|---|---|---|
| halo moves with the galaxy, every speed to 711 km/s | 1.00 / 1.00 / 1.03 | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 0.99 to 1.02 |
| wind through the halo from the start, local 84th percentile | 0.94 / 0.87 / 1.00 | 1.00 / 0.96 / 0.85 | 0.99 / 0.98 / 0.96 |
| the same, cosmic-frame median | 0.20 / 0.06 / 0.08 | 0.14 / 0.03 / 0.01 | 0.32 / 0.17 / 0.16 |

- Halo moving with the galaxy: LAW KEPT in both speed readings, both footings. The captured part does move with the galaxy: its
  centre stays within 1.5 kpc. For log M_b 11.3 about 4 to 10 % of the elements leave the edge at every speed, zero included.
- Wind from the start: PARTLY at local speeds, LAW LOST at cosmic-frame speeds. The pull at 30 kpc falls below half above
  roughly 60 to 100, 110 to 150 and 300 to 450 km/s for the three masses, one to two times the galaxy's own rotation speed.
- The first row is close to built in: the law's halo is force-free, and the clock streaming in weighs 0.3 to 4 % of it. If streams
  stick instead of passing through, the push at R_3 is 1 to 2 % of the restoring pull at local speeds, but 0.3 to 6 times it
  at cosmic-frame speeds, so the outer edge would be stripped there.

**4. Building the halo while the surroundings drift past (adopted stiffness): no usable answer.** Three choices of the same numerical
cut differ by up to 6 times, so this model supports no word, and the frozen word "with rule 6 doing the holding" is **NOT EARNED**. With no
drift it brings only 8 to 52 % of the galaxy's share inside R_3.

## What comes from the action and what from the rules

| statement | source |
|---|---|
| a falling clock shares the local flow; the wind is the leftover drift | action |
| clock charge is conserved and moves with the clock | action |
| a held halo that starts with the galaxy stays with it | action at mu_K = 0 only |
| the halo stands in the law's layout at the adopted stiffness, at rest or moving | **rules 4 and 6** |
| the halo formed around, and moving with, the galaxy | rule 6; not derived here or on record |

## Galaxies inside groups, and infalling ones (separate classes; no new run)

- **Satellites** meet a host clock that stands by rule: median speeds 154 to 461 km/s for sigma_V 100 to 300 km/s. XF1 solved this
  at mu_K = 0: swept Newtonian. **The data disagree with that:** 45 SPARC group members follow the law like non-members, +0.003 +- 0.018 dex
  where the action-only reading predicts -0.14 / -0.16 (FCG1). Form B keeps them by an extra rule, not by its action.
- **Infalling galaxies** carry the field drift until they cross the host's R_3, then meet its standing clock at about 265 to 700 km/s.

## If the law were lost above some speed: what one would see, and whether it is tested

Outer rotation curves of fast movers would drop to the baryons' own: 0.42 to 0.45 dex low at 6 disc lengths at Milky Way mass (XFI1).
In the cosmic-frame reading that is nearly every galaxy, against SPARC's 0.056 dex scatter, so existing data already
rule that reading out with the wind start. The satellite version is tested by FCG1, as above. I found no lane that splits isolated galaxies by
their drift relative to nearby flow. No new fit was run.

## Correction to HSX

"The record has no solution for a body moving through form B's clock" is wrong as worded. AC15, XF1, XFI1 and X10 are such
solutions, XFI1 and X10 for isolated galaxies, all at mu_K = 0. What is missing is any such solution at the adopted stiffness, and
there the static one is missing too. For HSX's open door: a stabiliser acting below about 200 AU does not supply it.

## Estimates

The lead's capture radii are right. The lead's guess was LAW KEPT 0.35 / PARTLY 0.3; the word is neither. Mine: NOT EVALUABLE 0.85 (right);
local median 80 km/s (too high); building model keeps the halo (not testable).

## Checks

- KA2 (held halo at rest) within 2 %: PASS. KA3 (KFR1's flow): 3.7 % at 60 and 1.1 % at 200 capture radii: PASS (regraded, DEPARTURES D2).
- Finer grid, more elements, half step: held numbers move by at most 0.006, at-rest collapse unchanged in word.
- MUTATE (cosmic-frame speeds, wind start, a holding force put back): the lane word becomes LAW LOST on both footings, exit 1: it bites.
- Lean: `NWT2.lean` 7 theorems, exit 0, standard axioms, no sorry; twin exit 1, all 7 altered statements fail.

## Limits

- Not reviewed blind. MBF (parallel lane, same evening) solves a neighbouring problem; I did not read its work or numbers.
- Speeds are linear theory; near neighbours add a tail that is not counted, and 2 patch radii is a choice (1 and 3 printed).
- Axisymmetric, multipoles to l = 4. The law's constraint is in QUMOND form with the curl removed. Streams pass through each other.
- Everything inside 3 kpc is pinned to the galaxy. For log M_b 9.5 the 100 kpc point lies outside R_3, where only the enclosed charge counts.
- "Not a solution at rest" is shown for the law's layout started at rest, not for every conceivable state of the clock.

Files: `INVENTORY.md`, `CANDIDATES.md` (f2dfe2d6ff, alone), `nwt2_speeds.*` (16feef5558), `nwt2.py`, `nwt2_flow.py`, `nwt2_kern.c`, `nwt2.out/.json`,
`nwt2_MUTATE.out/.json`, `NWT2.lean`, `NWT2_MUTATE.lean`, `compile*.txt`, `DEPARTURES.md`. Run: `python3 -B nwt2.py` (17 CPU minutes, 3 processes).

Termination line: NWT; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Note added on the sources (2026-12-21, by the supervising session, not by the lane)

The first lines say the missing hold was "already on record (JDB1 Case A, 'at P9 rule 6 holds it')". Checked: the quoted words are FCG1's (its
clause table, resting on KFR1: whether a host's clock stands is "NOT DETERMINED BY THE ACTION"). JDB1's own statement is about stars: the action
has no static state beyond 324 AU of any star, and "only rule 6, a rule and not a solution of the action (G0)", removes the excess inside planetary
orbits. So the gap between the action and rule 6 is on record. The number for a galaxy (known answer KA1: a halo placed at rest falls in
within 0.1 to 0.2 Gyr, 0.03 / 0.04 of the extra pull left at 30 kpc after 10 Gyr) is this lane's own, and no second reader has checked it.
