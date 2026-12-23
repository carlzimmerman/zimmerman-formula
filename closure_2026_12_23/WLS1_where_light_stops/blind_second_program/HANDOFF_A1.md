# WLS1, second task for the blind program: put the random points through the lenses' own rule

Your frozen reading stands as it is. Your worry about light below zero has a likely cause that neither program's files showed. The rule for "alone" had two parts:

1. no galaxy of **measured** redshift with more than twice the lens's stars (log star mass larger by over 0.3) within 0.5 Mpc across and 1,500 km/s;
2. no target of **unknown** redshift brighter than the lens (app_mag) within 300 kpc across at the lens's redshift.

Part 2 may pick clear lines of sight. Plain random points are not put through it.

**Do not open** `../AMENDMENT_A1.md`, `../wls1_places*`, `../wls1_a1*`, `../wls1_all*`, `../wls1_part1.py`, `../RESULT.md`, `../DEPARTURES.md`, any `../*.out`, or the git log.

Files, in `_external_data/wls1_blind/`: `desi_unknown_redshift.npz` (ra, dec, app_mag), `desi_measured.npz` (ra, dec, z, logmstar), `desi_all_targets.npz` (ra, dec: where DESI looked; ask for some targets within 0.25 degrees of a place).

Do, with your own programs:
1. **Empty places.** For each lone lens, places near it on usable shear sky and in DESI's sky, with no regard to galaxies there, that pass (a) nothing, (b) part 1, (c) part 2, (d) both, each with the lens's own redshift, star mass and brightness. Their light over the law's, near and far and by ring, new and old.
2. **Repaired reading.** The same analysis as your frozen one with random points that pass part 2 in place of plain ones; `around` still taken off with b (it already holds what part 1 does). Also points that pass both parts with nothing taken off for `around`. Near, far, Q, L, Hh, the word, the rows, the end of the extra mass, both footings; new, and new and old together.
3. **No rule at all.** All four groups together, plain random points: nothing taken off for `around`, and with b as measured.

Add a section "After the reading: random points through the rule" to `RESULT_BLIND.md`; change nothing above it. Same working rules as before.
