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

## D3 (after the first build's pair COUNTS, before any fetch or fit): R2 was the wrong file

Criteria section 1 named `G5_superset_ids.npz` as "ids present in ESA's DR4 NSS tables". It is not: it is the list of
45,944 candidate-component ids that the release-day session SENT to the NSS tables (`G5_fetch_nss_parallel.out`:
"45,944 ids"). Used as a screen it removed about 90 % of the 2-30 kAU pairs (1,187 left against 10,716 without it).
Only pair counts per configuration had been printed (`work/build.log`); no velocity, gamma or fit was looked at.

**Change:** R2 becomes ESA's own flag `gaiadr4.all_source_flags.non_single_star` (> 0 = flagged), fetched anonymously
from ESA's TAP for every star in any exact candidate edge (real and shifted skies), saved under `raw/esa_tap_nss/`.
It is ESA's summary flag, not the registered table placement of decision 2026-12-02 (16 counted tables); that
difference is disclosed, and flip F9 (no NSS screen) brackets it. R1 (correlations) is fetched for the same star list.
The build is re-run with the fetched flag. `G5_superset_ids.npz` is no longer read.

## D4 (before any fit): R1 scope

R1's correlations are fetched for the 36,505 stars of the real pairs of every configuration only (`work/r1_ids.npy`),
not for shifted-sky stars: chance pairs enter as counts and need no noise model. A first attempt over all 105,560 edge
stars was stopped after 11 of 106 queries (about one minute each on `gaia_source`); its files stay unused under
`raw/esa_tap_cov/`. The NSS flag (D3) was fetched for all 105,560 edge stars: 46,753 carry non_single_star > 0
(ESA's flag is far broader than the registered table placement); after isolation it removes 10 % of the 2-30 kAU pairs
(9,625 kept against 10,716 with flip F9).
