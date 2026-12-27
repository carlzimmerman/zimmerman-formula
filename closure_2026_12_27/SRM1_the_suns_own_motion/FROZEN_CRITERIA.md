# SRM1: does the Sun's own motion allow the covariant modified-inertia paper's action? Rules, fixed before the calculation

2026-12-27. The paper is "A local, generally covariant field theory of modified inertia", version 9
(10.5281/zenodo.25697849). Its notice 3 says that the Sun's own motion is not examined. This lane examines it.

**Not blind.** A second reader of version 9 made a rough estimate first (coplanar orbits, first order): with the Sun at rest in
the preferred frame about 100 m left in the Earth-Mars distance for alpha = 2, kilometres for the exponential law, millimetres
for the exponential inside the action; with the Sun at 230 km/s about 50 m or more for the last. The program here is written
without opening that reader's scripts, and is compared with them afterwards.

## What is computed

- **The equation.** The paper's local theory at low speed, for each body: L = (1/2) m v^2 mu(chi) - m Phi, with
  (d/dt + M)^2 chi = M^2 (2/3)|a|/a0, M = 2/lambda, a the total acceleration of the body, v its velocity in the preferred frame.
- **The Sun is one body**, as in the paper's Sec. 10. Its pull comes from the eight planets, on fixed Kepler ellipses in three
  dimensions.
- **The extra acceleration** da of the Sun is the part of its equation of motion that Newton's lacks, evaluated on Newton's path
  (first order). The runaway solutions of notice 1 are put aside, which is in the action's favour.
- **Its trace** in the Earth-Mars distance over 20 years (2000 to 2020), after a fit of Newtonian orbits.
- Functions: alpha = 2 inside the action; the exponential as the law of rotation curves; the exponential inside the action.
- Frames: the Sun at rest; the frame at rest with the Galaxy (Sun at 230 km/s towards l = 90, b = 0); the frame of the cosmic
  microwave background (Sun at 369.8 km/s towards l = 264, b = 48; the paper's Sec. 5.2).
- Memory times: 0, at least 30 values from 0.01 to 300 years, and the limit of a very long one.
- Both a0 values, never pooled: canonical 9.3619e-11, alternative 1.1279e-10 m/s^2.

## The limit

1.5 m (rms) in the Earth-Mars distance: the record's budget, used in `HBI1_horizon_bandwidth_inertia/AUDIT.md` and before it.

- **Generous fit:** 12 starting values, the Sun's mass, the masses of all planets that act, a constant offset, the Sun's
  flattening, an asteroid ring and three asteroids.
- **Lean fit:** 12 starting values and the Sun's mass.

## Words, for each function, frame, memory time and a0

- **FAILS**: more than 15 m (ten times the limit) is left after the GENEROUS fit; or da is more than 1 per cent of the pull on the
  Sun (rms), in which case Newton's path does not solve the equation at all and the metres have no meaning.
- **PASSES**: less than 1.5 m is left after the LEAN fit.
- **CANNOT TELL**: anything between.

**For a function and a frame:** NO MEMORY TIME PASSES if every value fails; otherwise the range that passes is printed.

**Also printed, without a word:** for each function and memory time, the largest speed of the Sun through the frame that
passes in the most favourable direction, and the speed above which every direction fails.

**FRAGILE** if a word changes when the step is halved, the span is 10 or 35 years, or Jupiter and Saturn are moved along
their orbits by 0.3 and 0.8 degrees (the size of what fixed ellipses leave out).

## Checks that must hold, or no word is given

1. mu = 1 gives no extra acceleration. On an exact circle with the Sun at rest, a tail in 1/g^2 gives none either.
2. da equals the numerical gradient of the action, at several memory times and for a moving Sun.
3. A fit of a pure change of starting values or of masses leaves nothing.
4. The record's older test (an extra pull a0^2/2g on the Sun) comes back within a factor 2 of its 8.9 m.

## What this cannot say

It does not solve the preferred frame around the Sun: a frame carried along by the Sun counts as "the Sun at rest". It does not
use real tracking data. It says nothing about the exact action of the rapidity-gap paper at long memory times.

Information only; adopts nothing; no gate word moves; kappa = 1/2 is FITTED; footings never pooled.
