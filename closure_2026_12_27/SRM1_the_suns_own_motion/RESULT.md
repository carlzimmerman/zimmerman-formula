# SRM1: the Sun's own motion leaves the covariant modified-inertia paper one way through, and it needs a preferred frame that moves with the Sun

2026-12-27. Rules: `FROZEN_CRITERIA.md`, committed before the calculation. Not blind. AI-assisted, not peer reviewed.
The paper: "A local, generally covariant field theory of modified inertia", version 9 (10.5281/zenodo.25697849).

## Result

The planets pull the Sun at only 1,370 to 3,170 a0 (canonical), far less than the Sun pulls them. So the paper's extra terms are
largest for the Sun, and they would show in the distance from Earth to Mars. That distance is known to about 1.5 m.

| Function | Sun at rest in the preferred frame | Sun at 230 km/s (frame at rest with the Galaxy) | Sun at 370 km/s (frame of the microwave background) |
|---|---|---|---|
| alpha = 2 inside the action | **NO MEMORY TIME PASSES**, FRAGILE: 22 to 108 m left (alt 32 to 157 m) | **NO MEMORY TIME PASSES** | **NO MEMORY TIME PASSES** |
| exponential as the law of rotation curves | **NO MEMORY TIME PASSES**: 1.1 to 5.0 km left (alt 1.6 to 7.3 km) | **NO MEMORY TIME PASSES** | **NO MEMORY TIME PASSES** |
| exponential inside the action | **PASSES at every memory time**: 0.12 mm or less (alt 2 mm or less) | **NO MEMORY TIME PASSES**: at least 24 m left, FRAGILE (alt about 700 m or more, not fragile) | **NO MEMORY TIME PASSES**: at least 63 m left (alt at least 1.8 km) |

The words are the same on both a0 values. Metres are what a Newtonian fit with 27 free numbers leaves over 20 years; for the one
that passes, what a fit with only 13 leaves. FAILS begins at 15 m, ten times the limit.

- **alpha = 2 and the exponential law fail in every frame.** No speed or direction of the Sun, up to 3,000 km/s, brings them under
  the limit. At 230 km/s it is not a small effect: on Jupiter's circle alone the extra term is 38 times Jupiter's pull for
  alpha = 2 and 1,770 times for the exponential law (canonical), at every memory time.
- **The exponential inside the action needs a frame that moves with the Sun.** The fastest the Sun may go through it, in the most
  favourable direction, is 1 to 38 km/s, depending on the memory time (canonical), or 0.3 to 7 km/s (alternative). Above
  5 to 178 km/s, or 1.4 to 32 km/s, every direction fails.
- **What that means for the paper.** Its Sec. 5.2 takes the preferred frame to be that of the microwave background. There all three
  functions fail. One frame at rest with the Galaxy fails too. What is left is a frame carried along by each body, and Sec. 5.2
  says that the equation for this is not solved.

- **Addendum, the same day:** that equation is now solved to leading order, and it does not help. No setting lets the Sun carry its frame while a
  lone star keeps the law (`../FCB1_the_frame_a_body_carries/RESULT.md`).

**Where it is fragile.** With 10 years of data instead of 20, FAILS becomes CANNOT TELL in two places: alpha = 2 with the Sun at rest
and a memory near 0.15 to 0.2 years (both a0 values), and the exponential inside the action at 230 km/s with a memory of about
10 years or more (canonical only). Nothing becomes a pass. Halving the step, using 35 years, or moving Jupiter and Saturn along
their orbits changes no word.

## Why the result can be trusted, and how far

- A second program, by another author (an AI agent) with another method, gives the same extra acceleration of the Sun: 36 cases,
  largest difference 0.54 per cent (`srm1_compare.out`). Its metres were rough, because it put the Sun's motion of 1980 to 2000
  together with Earth and Mars of 2000 to 2020.
- The force equals the numerical gradient of the action, to 1 part in 10,000 or better, with and without memory.
- The record's older Sun test comes back: 9.5 to 12.8 m here, 8.9 m there.
- In the first run four of these gradient checks failed. The cause was the test, not the force: it had summed over the start-up of
  the memory filter. The test was mended and its tolerance made 20 times tighter.
- `srm1_edge.py` was added after the main run, because the frozen variations had not touched the memory times closest to the line.
  It is what makes alpha = 2 FRAGILE.

**What it leaves out**

- **The Sun counts as one body**, as in the paper's Sec. 10. If instead every atom counted by its own acceleration, the Sun would
  pass, but then so would a star in a galaxy: its atoms are pulled far harder than a0, and the law of rotation curves would be
  gone.
- First order about Newton's path. Where the extra term is larger than about 1 per cent of the pull, Newton's path is not a solution at
  all; no other path was computed. The runaway orbits of the paper's notice 1 are put aside, in the action's favour.
- No real tracking data, and no 300 asteroids. The factor of ten between the limit and FAILS is there for that.
- Fixed ellipses for the planets. The Galaxy's own pull on the Sun, about 2 a0, is left out.
- Nothing here is about the exact action of the rapidity-gap paper at long memory times.

## Files

`srm1.py`, `.out` (checks, every memory time, variations); `srm1_edge.py`, `.out`; `srm1_compare.py`, `.out`; `second_reader/` (the
other program, as written, and its own output).

Information only; adopts nothing; no gate word moves; kappa = 1/2 is FITTED; footings never pooled.
