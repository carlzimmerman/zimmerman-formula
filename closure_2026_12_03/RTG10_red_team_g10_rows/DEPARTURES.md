# RTG10 departures (dated)

## D1, 2026-12-03, set by the lane's agent in each script header before the first run

- **The gap.** The frozen criteria did not say how to carry a per-object error.
- **The convention.** Each carrier is shifted on every object at once, by the same multiple of that object's own
  stated error, one carrier at a time. For G10b the word is NOT DECIDED if either carrier crosses on its own.
- **Why it is recorded.** It is the reading the words rest on. The session re-ran all three scripts and the outputs
  were identical.

## D2, 2026-12-03, the session's reading of G10b (added after the result, information)

- **What the word needs.** G10b's NOT DECIDED (RED TEAM) needs a sample-wide error of one sign: every SPARC
  inclination (or distance) off by the same fraction of its own stated error in the same direction.
- **What independent errors do.** The lane's information run (`rtg10_g10b_random.out`) draws the same stated errors
  independently for each galaxy. That pushes the tilt up (median +0.265 for inclination, +0.230 for distance), and only
  13-17 % of draws fall inside the line.
- **The word.** G10b's red-team word is reported as NOT DECIDED (RED TEAM), FRAGILE: it holds only if the stated
  per-galaxy errors behave as one shared systematic.
- G10d's carrier, the IMF across the record's Kroupa-to-Salpeter range, is a sample-wide systematic by nature. Its
  word carries no such caveat.
