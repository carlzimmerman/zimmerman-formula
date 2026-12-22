# KTG1 addendum A, frozen: h277 against its true pull

2026-12-22. Committed alone, while the snapshot was still downloading and before it was opened. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt never pooled.
A test of methods. It is no evidence for or against form B, and the halo in this galaxy is not taken as real.

## Why
RESULT.md measured h277 against its own average over all directions. An error that is the same all round is invisible that way, and that is the kind that could imitate the Milky Way's even step. Download approved by Carl: `h277.g14.00512.tar.gz`, 2.33 GB, B2SHARE record c9f232d8ac804785aad35004177a704e, md5 6534187917a528b18e8e8f7f352798a9.

## Known before
Everything in RESULT.md. In particular the whole ring gives, for rings 12-16 minus 8-10, -9.3 km/s with young and -3.7 with old stars. At least one of them is therefore wrong by some km/s; which one, and which way, is not known. The paper gives h277's star mass 4.24e10, virial mass 7.95e11 Msun and top speed 235 km/s.

## The true pull
All particles (dark, gas, stars) summed directly, each with its own softening. Centre: densest point of the stars by a shrinking sphere. Disc axis: spin of the stars younger than 1 Gyr within 10 kpc.
In the plane at R = 7 to 18 kpc and at |z| = 1.1 kpc over R = 8.2 kpc, 72 directions, round average: V_true^2 = R <pull inward>, K_true = <pull to the plane>/(2 pi G).

## Tests (same code, same stars, same line values as in FROZEN_CRITERIA.md; only the truth changes)
- **A1** test 1's four numbers with h277's s now against the truth: the same three words.
- **A2 the even fake.** For the young stars of h277: 36 directions, step over 60 degrees above 8.2 and over 120 degrees above 8.0 km/s, and slices as even as our Cepheids (chance above 1 in 20), as in `ktg1_after.py`. AN EVEN FAKE EXISTS if at least one direction has all three; else NO EVEN FAKE IN h277. Old stars beside it, no word.
  Also printed: the all-round error of the step (whole ring minus truth), young and old.
- **A3** test 2 with h277's s_K against the truth: the same words.
- No word: how much of each false step is a real local difference of the pull (the true step in that direction, after lining the two frames up by the star map), and the same steps from the snapshot's own star particles, which the network never touched.

## Checks, each able to fail
- KB0 md5. KB1 the summing code on a drawn Miyamoto-Nagai disc with a Plummer ball: V and K_z within 1 per cent of the formula. KB2 star mass within 10 per cent and top speed within 5 per cent of the paper's.
- KB3 half of the particles with doubled mass: V within 1 km/s at every ring, K within 3 per cent. KB4 the frames agree: star counts of old stars in rings 7 to 17 in the mock and in the snapshot fall by the same slope to 10 per cent.
- If KB0 to KB3 do not all pass, no word is given. A1 to A3 are printed beside the old words, which stay on file.
