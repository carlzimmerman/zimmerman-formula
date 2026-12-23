# WLS1: page for the blind second program

Measure the light round lone galaxies out to 1 Mpc and give the words of `../FROZEN_CRITERIA.md` (sections 2 to 4 are the rules). Write your own programs in this folder, big files in `_external_data/wls1_blind/`.

**Do not open** `../wls1_*.py`, `../wls1_*.out`, `../DEPARTURES.md`, `../RESULT.md`, anything in `_external_data/wls1/` or `_external_data/lsp1/`, or the result page and first program of LSP1; do not read the git log. **You may use** `../../LSP1_light_against_spin/blind_second_program/`: its page `HANDOFF.md` (shear files, signs, calibration, how the law's light follows from a disc's speed) and its programs. They were written by another blind agent, not by the author of the first program here. Check what you take over. If you see a result of this lane by accident, say so.

## Files
- `_external_data/wls1_blind/lenses.npz`: 312,313 lenses: ra, dec, z, logmstar (DESI's scale), cls 0 to 5, group (0 new and alone, gives the word; 1 old and alone; 2 new, not alone; 3 old, not alone), app_mag, flagged_satellite, strictly_alone (WFI7's rule), on_decade, on_kids, around [lens, ring]: light bent by the halos round the lens (Msun/pc^2, b = 1), ring_edges_kpc (20 to 1,000).
- Discs and shapes: as in LSP1's blind page (`_external_data/lsp1_blind/discs.npz`, KiDS, DECADE's 880 files, redshift distributions).

## Do
1. Law's light of a lens from the discs of like star mass, extra mass ended at 1,000 kpc; also ended at 50 to 700 kpc. **Outside its end the galaxy is a point: its whole mass over pi R^2.**
2. Ordinary halo by the same spin: NFW with log10 c200 = 0.905 - 0.101 log10(M200 h / 1e12), h 0.7, plus the disc's own stars and gas, gives the disc its speed at its radius (radio: r of LSP1's page, stars and gas as spheres with 1.12 M\* + 1.28 M_gas; optical: r_fibre_kpc, two thin discs). End it as simulated halos end: density times (t^2 / (t^2 + r^2))^2, t = 2.6 x 1.3 r200. Its far over near should come out near 0.55.
3. Shear sums in the ten rings, source at least 0.2 above the lens in redshift for KiDS; random points of your own near each lens, taken off per class and group; DECADE's sources at the lens put right your own way.
4. b: from lenses of one class, group and ring that differ only in `around`, rings 65 kpc to 1 Mpc, new and alone.
5. Near (45 to 300 kpc), far (300 to 1,000), Q, L and Hh with 0.05 on top, both footings (a0 9.3603e-11 and 1.1312e-10 m/s^2). Word, rows, the end of the law's extra mass with the height free, and the other three groups.
6. **First** known answers: planted light in the outer rings, cross shear, random points. Then read once. Do not change a method after the reading; if you must, give both numbers.

Write `RESULT_BLIND.md`: words, numbers, checks, choices, worries. Plain short sentences, under 700 words. No home paths, no personal names. No git commands that change anything, no download. At most 4 processes, `nice -n 5`, OPENBLAS_NUM_THREADS=1, python -B, steps of about a minute.
