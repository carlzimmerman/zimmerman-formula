# SGT1 amendment A1: the known answer KA1

Written 2026-12-22, after the stream program was run on published TEST streams only. No stream has been made from the real dwarf's position, no star of the real stream has been looked at, and form B's field has not been run.

**What happened.** KA1 as frozen (Gibbons et al. 2014, section 4.2: 54.6, 90.5 kpc, 85.8 deg) FAILS: with random speeds of 10 km/s mine gives 58.0, 109.2 kpc, 94.9 deg (off by +3.4, +18.7, +9.1). The paper's description of that run does not hang together:
it says 2.5 orbital periods take about 3 Gyr, but in the field it prints the period is 1.50 Gyr, so 2.5 periods take 3.74 Gyr. The same program, unchanged, does match the paper's two other published streams:
section 4.3 (three-part galaxy; 57.2, 100.3, 110.6): mine 58.5, 101.5, 113.8 at 0.05 Gyr after the near point; figure 6 (NFW 7.5e11, c 20, 18 to 70 kpc, 3.5 periods; 53.6, 92.6, 119.5): mine 54.9, 91.6, 122.1.

**The change.** The known answer must be one whose set-up is certain. KA1 becomes KA1b: my own simulation of a dwarf that holds itself together by its own gravity (6000 stars, direct sum over all pairs, softening 0.1 kpc, Plummer sphere of 6.4e8 Msun and 0.85 kpc, step 1.5 Myr),
started at the far point and run for 2.5 periods on the orbit 17 to 75 kpc, in (a) the frozen TF field, (b) the paper's three-part galaxy, (c) a flat curve of 180 km/s; and (d) case (a) again with 2e9 Msun and 1.3 kpc.
The recipe is started from where the simulated dwarf ends, with the dwarf's mass still bound to it at half time, its size, and random speeds of 10 km/s; both streams are measured by the frozen steps.
**Passed** if in (a), (b) and (c) recipe and simulation agree within the frozen lines: 3 kpc (leading), 5 kpc (trailing), 5 deg. The accuracy of the recipe is the largest difference over (a) to (d), at least 1.5 kpc, 3 kpc, 3 deg.
If KA1b fails, the recipe gets one free number to repair it (a factor on the release distance r_t, the same for every field), chosen on (a), (b), (c) alone and then tested on (d) and on a second set of random numbers; if that fails too: NO VERDICT.
Case (a) also shows whether the paper's 90.5 kpc is what a simulation gives. Nothing else in FROZEN_CRITERIA.md changes.
