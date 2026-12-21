# SHO3 departures

1. **Blindness was not kept in the strict sense.** The lane was meant to be target-blind. Its starting context already
   carried the fitted kappa and a measured range for it (an automatically loaded index of earlier results and recent
   commit titles), and the lane instructions gave kappa = sqrt(8 pi / Delta). What was kept: no repo file opened and no
   search run before CANDIDATES.md was committed (c48b51ac32). The statement is at the top of that file. The commit
   title, fixed in advance, says "blind list ... frozen before the target was read"; that is true of the criteria file
   only, not of the target value.
2. The infinite-Delta candidates get the word MISS with kappa -> 0. Section 4 of the criteria has no separate word.
3. The first run of sho3.py failed the C3 check. The integral was cut at x = 60, where the C3 tail, exp(-2 sqrt x),
   still holds 4e-4. The range was extended to x = 4000. The closed form was not changed.
4. The Solar System step uses a0 = 1.2e-10 m/s^2 and rounded planetary accelerations, for scale only.
