# RAW2 departures from FROZEN_CRITERIA.md

## D1 (before any data read; found while writing the pair search)

Criteria 2.5 froze the candidate parallax test as |w1 - w2| < 3 sigma_dw. A bound pair's stars differ in distance by
its line-of-sight separation z, so |w1 - w2| = w^2 |z| / 1000 (w in mas, z in pc) before noise. At 50 pc and
s_proj = 30 kAU with |z| ~ s, that is 0.058 mas against sigma_dw ~ 0.03 mas: the frozen test would drop pairs seen
largely along the line of sight, which have large r/s and so a different v~ distribution, and the model would not
know. That is a hidden selection.

**Change:** the test becomes |w1 - w2| < 3 sigma_dw + w^2 (3 s_proj,pc) / 1000 (line-of-sight depth up to three times
the projected separation), and it is **mirrored in the mocks**: each mock's true line-of-sight separation z = (r/s)_z
s_proj gives Delta w_true = w^2 z / 1000, noise N(0, sigma_dw) is added, and mocks failing the same test are dropped.
The cluster rule's depth term is unchanged. Nothing else changes. Committed before any script reads R0.

## D2 (before any data read; implementation of 2.6)

A star moved 0.5 deg can still lie within 50 kAU of its own real companion when d < about 33 pc (the search radius
is 0.56 deg at 25 pc), and that companion shares its motion, so it would be counted as a chance alignment. Shifted
searches therefore skip any partner that lies within the 50 kAU search radius of the star's UNshifted position.
Nothing else changes. Committed before any script reads R0.
