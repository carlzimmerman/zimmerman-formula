# LGF1 result: the Local Group cannot tell whether galaxies fall slowly with their halos

2026-12-22. Criteria: `FROZEN_CRITERIA.md`, committed alone before any script (eef0418bd6). Departures: `DEPARTURES.md`. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

## In plain words

CLF4 found that form B's equation keeps discs straight if each galaxy falls together with its halo, at a price: with a soft clock it falls too slowly. This lane put that price to the Milky Way and Andromeda, and to the small galaxies at the edge of the Local Group.

- **The slowdown is large.** With the heaviest halos allowed and a clock that went soft at redshift 0.5, Andromeda would come toward us at 23 km/s (mu_K 0.95 per Mpc) instead of 110. At mu_K 0 no orbit with a single closest approach fits at all; the blind reader found one with two, for nearly the same masses, and there the pair is moving apart at 5 km/s. Measured: 109 km/s.
- **The test is blunt.** One pair of galaxies weighs itself only to a factor of about 1.3 to 1.5, even in simulations where the true mass is known. So a large slowdown costs only 2 to 3 standard errors.
- **A clock that was always soft** (mu_K 0) is 5.0 standard errors off in the kindest row, 5.8 in the main one. The line set beforehand was 5; the value is 4.98. **By the rules that is strained, not ruled out.** The 4.98 is not a firm number either way (see the blind reader's attack below). Structure growth has closed that history anyway (CTS1).

This decides nothing for or against form B.

| | Canonical | Alt |
|---|---|---|
| Clock always soft | **CANNOT TELL** (4.98 at mu_K 0, line 5) | **CANNOT TELL** (4.98) |
| Clock soft since redshift 0.5 | **CANNOT TELL** (2.3 at mu_K 0) | **CANNOT TELL** (2.3) |
| CTS1's window (0.95 / 0.76 per Mpc, since redshift 0.5) | ALLOWED (1.7) | ALLOWED (1.8) |
| Control: no slowdown | ALLOWED (1.6 in the main row) | ALLOWED (1.6) |

## The force

Light sees the pull G M_1 M_2/d^2. The outside clock pushes the two held charges apart with G Q_1 Q_2 h/d^2, h = (1 + mu_K d) exp(-mu_K d). Action equals reaction. **With a soft clock (h = 1) and equal halo shares the pair pulls itself together with less than twice the pull of its ordinary matter, however heavy the halos are** (Lean). A heavier halo cannot make up for the slowdown.

## The numbers

Standard errors of both measurements together, best halo mass allowed. Main row, then the kindest row, which counts. Footings agree to 0.04.

| mu_K per Mpc | Always soft: main / counts | Word | Soft since redshift 0.5: main / counts | Word |
|---|---|---|---|---|
| 0 | 5.80 / 4.98 | STRAINED | 2.72 / 2.30 | ALLOWED |
| 0.5 | 4.48 / 4.11 | STRAINED | 2.36 / 1.97 | ALLOWED |
| 0.76 | 3.35 / 2.95 | ALLOWED | 2.21 / 1.82 | ALLOWED |
| 0.95 | 2.59 / 2.16 | ALLOWED | 2.13 / 1.74 | ALLOWED |
| 2 | 1.61 / 1.21 | ALLOWED | 1.87 / 1.49 | ALLOWED |
| 3.5 | 1.59 / 1.21 | ALLOWED | 1.73 / 1.36 | ALLOWED |
| no slowdown | 1.62 / 1.27 | ALLOWED | same | |

- **From about 1.5 per Mpc on, the slowdown costs less than 0.4 of a standard error.** The two galaxies are 0.77 Mpc apart; the stiffer the clock, the less of it reaches across.
- **No slow fall fits better than none** by more than 0.07. The old disagreement between the pair (which asks for much mass) and the group's edge (which asks for little) stays as it is. Standard cosmology has it too (CFG548).

## A side result for the adopted form B

It does not depend on the slowdown. **Rule 6's halos alone are too light for this pair.** They give 1.78e12 (canonical) and 1.95e12 Msun (alt). With the measured sideways speed the pair would today still be moving apart, at 19 and 14 km/s. The best fit needs 1.4 / 1.3 times that charge, so part of it must lie outside R_3, as rule 6 says it does. This was known in another form (CFG522). It is not a fail: 1.6 standard errors with that charge added.

## What the blind reader attacked

**The heaviest halos could not be held.** In a soft clock each galaxy's halo pushes the other's off its stars. By the reader's estimate, good to a factor of order one, stars can hold about 12 and 17 times their own mass at this distance. The heaviest pair needs 30 and 32. Rule 6's own halos (8 to 11 times) can be held. The rest would lie between the galaxies, where it pulls the stars but no longer slows the fall as much.

After the fact, no word uses it (`lgf1_posthoc.py`): each galaxy keeps rule 6's halo, all further charge lies in a smooth ball between them, mu_K 0.

| Clock | Canonical: main / kindest row | Alt |
|---|---|---|
| Always soft | 4.93 / **4.18** (was 5.80 / 4.98) | 5.08 / **4.31** (was 5.83 / 4.98) |
| Soft since redshift 0.5 | 2.22 / 1.80 (was 2.72 / 2.30) | 2.28 / 1.85 (was 2.72 / 2.29) |

The reader also found an effect the other way: two halos of finite size push each other 2.3 per cent harder than two points in the heaviest case, which slows the pair further. It was not carried through to a graded number. **So 4.98 must not be quoted as "almost ruled out".** The word for the late clock does not hang on it. The word for the always-soft clock would become FLOOR 0 if the finite-size effect alone were counted on halos that heavy; it stays CANNOT TELL if those halos cannot be held.

## What is not shown

- One group; round shells; masses settled at all times; the pair treated as two points.
- All charge counted as held and moving with its galaxy. The blind reader attacked exactly this; section above.
- The companions of lone galaxies (CLF4) stay the sharper test: 8.6 to 8.8 standard errors on their main sample against mu_K 0, 4.2 to 4.4 on the weakest (corrected after MSS1; first 7.5 to 7.7 and 2.5 to 2.7).
- **What would decide:** many pairs instead of one, or a firm sideways speed for Andromeda. No Gaia DR4 value was found on 2026-12-22.

## Checks

- Both timing masses and the still distance of CFG548 come back (4.731e12, 5.815e12 Msun, 1440 kpc). Kepler to every printed digit. Both bodies integrated singly give the same orbit, momentum kept to 1e-16. A stiff clock equals no push.
- Blind reader, from the equations alone: the same force law, and 12 of 12 set points agree (speed today, lambda, still distance; `lgf1_posthoc.out`, `blind/`). This lane's numbers were written to file before the report was read.
- **The sabotage test is blind by the letter:** the real word is already CANNOT TELL. The number does move: with the push turned round, 4.98 becomes 1.31 (canonical) and 1.45 (alt).
- Lean, `LGF1.lean`: 8 theorems, exit 0, standard axioms only; all 8 false versions fail.

Expected before: always soft FLOOR 0.6 (did not come out), CANNOT TELL 0.4 (came out); late CANNOT TELL 0.75 (came out); CTS1's window not ruled out 0.8 (came out).

Papers: Hartl & Strigari 2022 (arXiv:2107.11490), Salomon et al. 2021 (arXiv:2012.09204).

LGF1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
