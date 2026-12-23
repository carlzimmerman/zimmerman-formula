**BEAT: canonical FAILS AT F3, alt FAILS AT F3.** The push must cross a halo before it changes sign, and then two halos fall together long before they get out of step: the beat is too slow by about c/v, and every lone pair keeps the full push.

2026-12-22. Rules: `../FROZEN_CRITERIA.md`, `../BRIEF.md`; plan on `../board/BEAT.md`. **Not blind:** the window and the early medium were estimated by hand before the plan was written. One author, no second program. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle.

## The action (weak field, slow motion)

    L = -|grad phi|^2/(8 pi G) - (rho_b + rho) phi - rho (chi_t + |grad chi|^2/2)
        + sqrt(2) rho cos(omega T) Xi + W(|grad Xi|) - (1/(8 pi G)) Xi_t^2/c^2,     T = t + chi/c^2

T is the cold clock. Varying each field, with W' for form B's response:
- phi: Lap phi = 4 pi G (rho_b + rho). Stars and light feel phi alone.
- Xi: a wave equation at speed c with source sqrt(2) rho cos(omega T).
- rho: chi_t + |grad chi|^2/2 + phi - sqrt(2) cos(omega T) Xi = 0, so dv/dt = -grad phi + sqrt(2) cos(omega T) grad Xi.
- chi: the amount of charge changes by about omega Xi/c^2 per unit time and averages to nothing.

**By hand:** the swing itself, omega, the shape of W, a0.
**What keeps one halo in step:** a held halo has one chi_t everywhere, so one rate. Its depth is that number.

## 1. The window for omega is shut (`beat_window.py`; control exit 1)

k = omega/c. The law within 5 per cent out to 100 kpc needs k small; one turn of difference in a fall needs k large.

| | canonical | alt |
|---|---|---|
| largest k, halo ends at 100 kpc, M_b 1e10 / 6e10 / 2e11 | 1.83 / 2.77 / 3.58 per Mpc | 1.75 / 2.66 / 3.44 |
| the same, halo ends at 300 kpc | 0.36 / 0.55 / 0.74 | 0.34 / 0.53 / 0.71 |
| turns in 10 Gyr at the largest k above: median of 4,380 simulated pairs / the most | 0.005 / 0.036 | 0.005 / 0.035 |
| k that gives the median pair one turn | 720 per Mpc | 720 |

- So omega is too slow **about 200 times** for the median pair, 28 times for the best one. This takes the heaviest galaxy, the deepest point of each halo and 10 Gyr, all kind choices.
- **Why, without numbers:** the turns are (k d)(v/c)/(2 pi), since depth is v^2 and the fall takes d/v. Calm asks k d of about 1 or less. No halo mass helps.
- At k = 720 per Mpc the wave is 9 kpc long. The push inside a smooth halo is then about 2 per cent of what holds it, and F2 fails instead.

## 2. The swinging cube

- With form B's own response the mean push at weak pull is the law with **a0/1.20**. It is 1.34 times too strong at g = a0, and above 2.41 a0 the peak has no solution.
- Another response, with all terms positive, gives the law back exactly at every pull (checked at three). So the average is no obstacle, but W is then made for the purpose.

## 3. Lone pairs (`beat_pairs.py`: WGH1's draws, rows and score; weakest row, 5 = ruled out)

| push between the halos | canonical | alt |
|---|---|---|
| none (ordinary halos) | 1.3 | 1.3 |
| all of it, slow swing (WGH1's row mu_K 0: 6.22 / 6.57) | 6.22 | 6.57 |
| **swinging, k = 3 / 3.58** | **6.7 / 6.0** | **6.9 / 6.4** |
| half / a quarter of it | 3.4 / 2.2 | 3.3 / 2.3 |
| *no vote:* k = 5 / 6 / 7 / 9 / 20 | 2.5 / 1.5 / 1.4 / 1.2 / 1.8 | 2.5 / 1.5 / 1.4 / 0.8 / 1.8 |
| *no vote:* a phase at random for each halo, kept for good | 1.3 | 1.2 |

At the k that all three galaxies allow (1.8) the score lies between the first two pushed rows. Ordinary halos pass, so the gate counts.

**Twins.** At an allowed omega every pair behaves as twins do. If a rate were large enough to turn the median pair three times, 18 per cent of the pairs would still turn less than once, 90 per cent of those within 0.29 dex in halo mass. They would fall slowly and the rest would not. That was the route's own forecast; it never comes into play. No locking: for equal halos the neighbour shifts both rates alike.

## 4. A loophole seen on the way, not a beat

k = 5 was run after k = 9 had been seen. A push that travels as a wave turns round by itself at k d = 2.8. From k = 5 up, pairs are ALLOWED with no difference in rate at all. The law then holds only for halos that end near 50 kpc (limit there 5.1 / 7.4 / 9.2 canonical, 4.9 / 7.1 / 8.9 alt). At 100 kpc a galaxy of 1e10 Msun misses the law by more than 20 per cent. F2 asks for 100 kpc, so the word stays. If ROOM lowered the reach to 50 kpc, F3 would turn on canonical and nearly so on alt, and F5 would be the first clear failure. CLF5 found halos that short too light for the light of lone galaxies. The two halos were treated as points in the wave's factor.

## F1 to F7

- **F1: not met as written; a repair is known.** A field without direction makes like charges attract. To push, its energy must be negative: the Xi_t^2 term above has the wrong sign. A field like the electric one pushes with healthy energy, but it needs conserved charge, and cos(omega T) is not. With a mass above omega/c it can take such charge, on paper and for weak pulls only. It then dies off with distance and has no wave to turn round, so section 4 is lost. Its pairs would be WGH1's own rows, 5.2 / 5.4 at 2 per Mpc.
- **F2: met** for k up to 1.8 with a W made for the purpose.
- **F3: FAILS,** 6.0 to 6.7 canonical, 6.4 to 6.9 alt, against 3. I give this as the word because it holds even if F1 is repaired.
- *Not graded, after the first failure; estimates only:*
- **F4:** two clusters differ by 0.03 rad in 1 Gyr. In step, so nothing is gained.
- **F5: would fail outright.** One phase everywhere: the mean push cancels the charge's own gravity on every scale shorter than the swing's wave. Growth t^(2/3) becomes none, from 0.1 to 5 per Mpc and redshift 3000 to 3. A stiff early clock put in by hand would lift it, as in form B.
- **F6:** loose charge is in step too and pushes (OPR10), so nothing is gained.
- **F7:** nothing new ties charge to ordinary mass.

**Energy.** A massless push from 1e12 Msun at k = 3.58 radiates the halo's holding energy in 2.4 Myr. The energy is taken from the charge's rest energy, which lasts 5,000 Gyr, so by this estimate it does no harm. The field's own mass is about 1e-6 of the halo's.

## Other rows

- **Push at once, on the slices of the same clock:** the phase is then the same everywhere on a slice. No beat, by definition.
- **Push at once, in one fixed frame:** the halo's motion winds its phase. With 0.7 rad over 100 kpc at 600 km/s the pairs read 2.9 / 3.0. By hand that much winding already breaks the law in fast galaxies, and one in five large ones is faster. At a third of it: 5.3 / 5.6, ruled out. It also acts faster than light (F1).

## Smallest change that would lift F3

The halo's rate must follow its depth about 200 times more strongly than a clock does, or each halo must keep a phase of its own from birth (1.3 / 1.2). The first is a number by hand with no known source. The second is LABEL's direction, not a beat, and LABEL finds that it does not stay. Neither touches F5.

## Not shown, and the weakest step

- **Weakest step:** the largest k comes from the time mean put into form B's static equation, not from the full swinging nonlinear field. It would have to be wrong by about 28 times to give even the best pair one turn. It needs to be wrong by far less, from 1.8 to 5, for section 4 to matter.
- F1's repair at strong pull, two overlapping halos, and stability were not worked out.
- `beat_pairs.py` has no control that exits 1. Its check is that the full push gives WGH1's published 6.22 and 6.57.
- Nearest rows: LOCK (clocks that lock, for kappa), OPR10, HEQ2, SYN25, WGH1. None has this window.

Files: `beat_window.py`, `beat_twins.py`, `beat_pairs.py`, `beat_after.py` (section 4, no vote), their `.out`, `run.sh`.

## After review (added by the lead)

`../BREAKER/BEAT.md`: UPHELD WITH CORRECTIONS. The word stays on both footings, by more than this page says. What changes:
- This page sets the swinging field to zero at the halo's edge. Joined to the halo's own outgoing wave, the largest frequency halves: 0.9 to 1.9 per Mpc for the law out to 100 kpc. The pairs then read 7.0 to 7.9 / 7.2 to 8.0 errors.
- The loophole of a push that turns round as a wave closes: from 5 per Mpc up the law does not hold even to 50 kpc (largest there 2.5 to 4.9).
- The missing control that must fail is made (`../BREAKER/beat_pairs_control.py`, exit 1).

Termination line: CKP1 BEAT; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
