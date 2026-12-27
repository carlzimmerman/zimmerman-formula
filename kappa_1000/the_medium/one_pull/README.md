# One pull in a galaxy, not two (25 December 2026)

**There is a way to stop the doubling, but it misses my own line, so it does not count as a pass. A clock with two phases gives a galaxy one extra pull instead of two: out to 100 kpc the whole pull is 97 to 100 per cent of the law's on ordinary matter, whatever cold dark energy was there, and growth on the web stays the usual one. At 300 kpc it falls short in two of three test galaxies, because dark energy's own push takes over there. It needs a new field with chosen numbers, and it leaves clusters too light.**

Lines fixed first: [LINE_FIRST.md](LINE_FIRST.md), then, after the first candidate had failed and before the program of the second, [LINE_SECOND.md](LINE_SECOND.md). Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## The idea

The clock counts the cold part's pull as part of its own lean. At rest, lean and cold pull *together* come to the law's extra pull on ordinary matter. Where there is much cold dark energy the clock leans less, or the other way. The cold part then feels no pull inside a resting galaxy and drifts out of it. On the stretching web nothing of this is switched on.

## First candidate, a switch that answers the stretching at once: NO WAY

All 24 runs (four patches, three settings, both footings) stop before 2 billion years: 23 where the switch bends the clock's energy the wrong way and short waves grow without limit, one where the solver finds no next step. Runs pushed past that point never reach today on any of three grids (`past.out`). With the counting off the double pull is there, 2.9 times the law's at 100 kpc (canonical; the alt run was too slow to finish).

## Second candidate, a clock with two phases: NO WAY by the letter, for one row

The switch is a field s of its own, carried by the clock: s = 0 on the web (no stiffness, no law, cold dark energy as usual), s = 1 where space has stopped stretching (stiff, cold pull counted). Voting setting lam = 10, mu^2 = 0.1 H0^2.

Whole pull over the law's on ordinary matter, averaged from z = 0.5 to today, canonical / alt:

| ordinary matter, cold share | program | 30 kpc | 100 kpc | 300 kpc |
|---|---|---|---|---|
| 1e11 Msun, 5.41 | one | 1.00 / 1.00 | 1.00 / 1.00 | 0.96 / 0.96 |
| | two | 1.00 / 1.00 | 0.99 / 0.99 | 0.95 / 0.95 |
| 1e10 Msun, 5.41 | one | 1.00 / 1.00 | 0.98 / 0.98 | **0.69 / 0.69** |
| | two | 1.00 / 1.00 | 0.98 / 0.98 | **0.64 / 0.69** |
| 1e11 Msun, 29 (the counted lump) | one | 0.99 / 0.99 | 0.97 / 0.97 | **0.87 / 0.87** |
| | two | 0.99 / 0.99 | 0.97 / 0.97 | **0.84 / 0.85** |

| | asked | found | |
|---|---|---|---|
| E1 known answers | without the counting at least twice the law's at 100 kpc | 2.7 / 2.6 (program two 3.3, canonical) | PASS |
| **E2 one pull** | within 10 per cent at 30, 100 and 300 kpc, three patches | met at 30 and 100; **missed at 300 kpc in two of three** | **FAIL** |
| E3 it forms | at most 10 per cent later; no crossing | 1e11: on time; 1e10: 8 per cent late; no crossing | PASS |
| E4 growth | the web stays in the free phase | two patches that never turn round keep s = 0 (canonical only); there growth is the usual one by construction, not by a test | PASS |
| E5 the phase holds | (4/c^2) A g_c below mu^2 | at most 0.002 of it; never falls back | PASS |
| E6 motion | within 10 per cent at 370 km/s | changes by about 1e-5 (one program, by the rule of ../growth) | PASS |
| sabotage b, always at rest | growth must fail | 4.8 / 5.4 times too much by z = 2 | bites |

By the lines, a missed E2 means **NO WAY**. That word stands.

**Why it misses at 300 kpc (found afterwards, no vote).** A clock at rest also feels dark energy's outward push L r, with L = Omega_L H0^2. I left that out of the line. With it, g_b - L r = A^2/(a0 + A) and the whole pull is A + L r. This gives the runs' values to 0.01 wherever the pull is inward (`push.out`). So inside the resting zone nothing doubles and nothing is lost; the law itself is cut by the push. The cut depends on no chosen number, only on mass: ordinary matter's pull equals the push at 240 kpc for 1e10 Msun, 517 for 1e11, 1,114 for 1e12.

## What it costs

**Note, 26 December.** With 140 clock shells the resting zone ends too close in, by up to a quarter at z = 0.2. It really ends where falling matter turns round ([edge.out](light/edge.out)). The lines at 30, 100 and 300 kpc do not hang on it.

- **An outward pull beyond that radius.** Where the push wins, the law makes it stronger too: -0.3 of the law's pull at 400 kpc round 1e10 Msun, up to -1.5 at 1 Mpc with the heavy lump. The resting zone reaches 480 kpc (1e10) to 1,000 kpc (1e11) today. WLS1 measured that the light round lone galaxies falls off beyond 300 kpc. **Held against it on 26 December: [it fails](light/README.md).** The predicted light drops below zero beyond about 440 kpc, the measured light does not. **A next clock, whose law works only where matter has settled, mends that:** [settled](settled/README.md), and it survives the [kick at its edge](settled/kick/README.md).
- **Small galaxies form late.** The innermost tenth turns round at 0.99 instead of 0.68 billion years for 1e9 Msun (both programs) and at 1.7 instead of 0.6 for 1e8 (program one). Cold dark energy in the small resting centre is let go and leaves, so there is less to pull the rest together.
- **Clusters stay too light by about two.** A cluster of 1e15 Msun in all gets the law on ordinary matter and nothing more. Known beforehand, not cured in this clock. (A later one, [with a kick at the zone's edge](settled/kick/clusters/README.md), leaves the law off in clusters and agrees with measured ones, fragile, but [the galaxies in them](settled/kick/zones/README.md) then lose the law, and measured ones do not.)
- **The new field must hardly spread.** If the resting phase eats outward at up to 30 km/s nothing changes. At 100 km/s matter round 1e10 Msun turns round in about half the time. At 300 km/s and more the runs with 1e11 Msun break down early. So one more small number, chosen by hand.
- **No reason** for such a field, for lam and mu^2, or for its slow spreading. lam from 1 to 100 and mu^2 from 0.01 to 1 give the same averages within 0.05, and a response time from 5 to 300 million years within 0.01 (`hand_checks.out`, which also shows that finer steps change nothing).

## Not tested

Who pays the energy when cold dark energy is let go; sheets and threads of the web, where stretching also stops; galaxies that meet; discs; planets; the oldest light; anything not round. One run with a very steep patch (tilt 0.6) broke down at 0.17 billion years and is not explained. No search outside this repository was made.

## Errors on the way

- **Centre.** Both C programs first let the cold mass inside the innermost shell grow with r instead of r^3. That made a false resting spot in patches that never turn round (E4 would have failed). Repaired, everything run again; no word changed.
- **Program two** first disagreed. It carried s from one fixed radius to the next with a smear of a cell, and the resting phase then filled the web (`second_leak.out`). A line switched off by a misplaced comment and markers dragged outward by the stretching side came after that. With all three repaired it agrees from 160 radii on; at 80 the heavy lump still ran away. The leak is how the limit on spreading was found.
- The repairs were made while looking at program one's answer, so program two is separate code but not a blind check.
- `one.py` was too slow and was cut short by my own time limit. `one.c` is the same run in C. `one.py` keeps the centre slip and gives no number here.

## Files

`run.py first|past|check` with `one.c` (first candidate); `run2.py vote|beside|steps|more|rest|spread` with `two.c` (second); `second.py finest one 0` to `6` (program two, joined in `second.out`); `motion.py` (E6, sabotage b); `push.py` (after the numbers). Each about a minute or less.
