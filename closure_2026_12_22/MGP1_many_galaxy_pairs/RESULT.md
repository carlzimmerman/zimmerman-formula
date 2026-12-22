# MGP1 result: lone pairs of galaxies show no slow fall; a soft clock is strained, not ruled out, and the strain leans on the widest pairs

2026-12-22. Criteria: `FROZEN_CRITERIA.md` (57eb8ea79b), committed alone before any script; programs, forecasts and power (a098613b39) before any real speed was read. Departures: `DEPARTURES.md`. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

## In plain words

CLF4 found a way for form B's equation to keep discs straight: each galaxy falls together with its halo. The price is a slow fall when the clock is soft. LGF1 put that price to the Milky Way and Andromeda, and one pair was too blunt. This lane uses 1,405 lone pairs of equal-size galaxies in DESI, 50 to 500 kpc apart, beside a simulated universe run through the same selection.

- **Real pairs move at 195, 190, 184 and 154 km/s** (near to far, +-15 to 9). The simulated ones, where matter moves as light says, at 223, 207, 188 and 204.
- **A soft clock should have slowed them to about 0.57 to 0.8 of that.** They are at 0.87, 0.92, 0.98 and 0.76 (+-0.06 to 0.09).
- **The slow fall is strained by 3.1 to 4.6 standard errors** for every stiffness up to 2 per Mpc, on both footings (3.2 to 4.3 with the time put right, see below). It would need all halos to be about 60 per cent heavier than light says. The line for "ruled out" is 5.
- **No slow fall fits, though not perfectly: 2.5 errors.** The widest pairs are slower than the simulated ones by about 4 errors, for a reason not found.
- **The strain leans on those widest pairs.** Without them no slow fall fits well (1.1) and a soft clock is 2 to 3 errors off: disfavoured, not strained.

| | Canonical | Alt |
|---|---|---|
| **Lane word** (line 5, weakest row) | **CANNOT TELL** | **CANNOT TELL** |
| Strained (3 or more) | mu_K 0 to 2 [FRAGILE] | mu_K 0 to 2 [FRAGILE] |
| CTS1's window (0.95 / 0.76 per Mpc) | **STRAINED** [FRAGILE] (3.9; main 4.7) | **STRAINED** [FRAGILE] (4.1; main 5.0) |
| Control: no slow fall | ALLOWED (2.5) | ALLOWED (2.5) |

## The numbers

| Ring, kpc | Pairs | DESI, km/s | Simulated | D = ratio | Forecast p, mu_K 0 | 0.95 | 3.5 |
|---|---|---|---|---|---|---|---|
| 50 to 100 | 207 | 195 +- 15 | 223 +- 12 | 0.87 +- 0.09 | 0.58 | 0.58 | 0.72 |
| 100 to 200 | 352 | 190 +- 9 | 207 +- 7 | 0.92 +- 0.06 | 0.57 | 0.61 | 0.77 |
| 200 to 350 | 446 | 184 +- 9 | 188 +- 8 | 0.98 +- 0.07 | 0.71 | 0.72 | 0.81 |
| 350 to 500 | 400 | 154 +- 9 | 204 +- 8 | 0.76 +- 0.07 | 0.82 | 0.79 | 0.89 |

Speeds are along the line of sight, at 10^11.3 Msun of stars per pair. Forecasts: canonical; alt within 0.03.

Standard errors against each stiffness, main row / the row that counts:

| mu_K per Mpc | Canonical | Word | Alt | Word |
|---|---|---|---|---|
| 0 | 5.6 / 4.6 | STRAINED | 5.6 / 4.6 | STRAINED |
| 0.5 | 5.1 / 4.2 | STRAINED | 5.3 / 4.3 | STRAINED |
| 0.76 | 4.8 / 4.0 | STRAINED | 5.0 / 4.1 | STRAINED |
| 0.95 | 4.7 / 3.9 | STRAINED | 4.9 / 4.0 | STRAINED |
| 2 | 3.9 / 3.1 | STRAINED | 4.1 / 3.3 | STRAINED |
| 3.5 | 3.6 / 2.7 | ALLOWED | 3.6 / 2.7 | ALLOWED |
| 6.3 | 3.1 / 2.4 | ALLOWED | 3.2 / 2.4 | ALLOWED |
| 10 | 2.9 / 2.3 | ALLOWED | 2.9 / 2.3 | ALLOWED |
| no slow fall | 2.5 / 1.9 | ALLOWED | 2.5 / 1.9 | ALLOWED |

- **Read against the control, not against zero.** No slow fall already scores 2.5, so about that much of every number is not the push's doing.
- **The weakest row** is the strictest loneness (third galaxy allowed only below 0.6 dex); it has a third fewer pairs.
- **Kindest version, no vote:** halos that weigh no more than the stars (m = 1), which measured rotation curves forbid: 3.4 at mu_K 0, 3.1 at 0.95.
- **Clock soft only since redshift 0.25** (no vote): 5.1 at mu_K 0, 4.7 at 0.95.

## What it means

- **For CLF4's way out:** companions of lone galaxies (CLF4) and these pairs both speak against a soft clock; the Local Group (LGF1) cannot tell. None is ruled out on its weakest row. The tests were not combined.
- **CTS1's window** (a clock that goes soft late, about 1 per Mpc) is strained by pairs too, but not firmly.
- **For form B as adopted:** nothing changes. Its rules carry no slow fall.
- **It is no evidence for form B.** The line that fits is ordinary gravity with ordinary halos, taken from a standard simulation.

## The time put right

The criteria say the clock went soft 4.2 Gyr before the median pair. That was a slip: from redshift 0.5 to 0.098 it is 3.8 Gyr. The blind reader found it. Same rows again with 3.8 (`mgp1_time.py`), main row / the row that counts. **No word changes.**

| mu_K per Mpc | Canonical | Alt | Without the widest ring, canonical | Alt |
|---|---|---|---|---|
| 0 | 5.0 / 4.1 | 5.3 / 4.3 | 2.9 / 2.6 | 3.1 / 2.8 |
| CTS1's window | 4.6 / 3.8 | 4.7 / 3.9 | 2.8 / 2.5 | 2.9 / 2.5 |
| 2 | 4.0 / 3.2 | 4.1 / 3.2 | 2.2 / 1.8 | 2.3 / 1.9 |
| 3.5 | 3.4 / 2.6 | 3.6 / 2.8 | 1.3 / 1.1 | 1.4 / 1.1 |
| no slow fall | 2.5 / 1.9 | 2.5 / 1.9 | 1.1 / 0.7 | 1.1 / 0.7 |

## How much leans on the widest pairs

Leaving a ring out is after the fact; no word uses it. Neither picture fits the ring at 350 to 500 kpc, and the late clock slows the nearest pairs most, not the widest, so the misfit is charged to the push without the push explaining it.
- The speed limit of the selection does not make it (155 km/s with 600, 154 with 1000), nor do chance pairs in the simulation (its true pairs give 202).
- **Part of it may be the simulation.** The blind reader gave galaxies their star mass by the peak mass of their halo instead: the widest ratio rises from 0.77 to 0.88, no slow fall then scores 1.4, mu_K 0 still 5.8 and 0.95 still 5.4 on their main row. Read that way the case against a soft clock stands without the misfit. It was not repeated here.

## The blind second program

Written from the criteria alone, on the raw catalogues. It had seen one commit title with the range of the forecast, no real speed.
- **The speeds agree:** 195, 190, 183, 153 km/s in DESI, within 2 km/s; the ratio to the simulation 0.95, 0.95, 0.96, 0.77, within one error in every ring.
- **The forecast agrees** within 0.05 in the three inner rings; in the widest it is 0.02 to 0.08 higher, just past the 0.07 allowed. It cuts halos at their edge, this program does not.
- **The words do not all agree.** It scores a soft clock higher: 6.0 on the main row and 5.3 on its weakest row at mu_K 0, which reads **RULED OUT**; 5.0 at 0.95, on the line; 3.5 at 3.5 per Mpc, STRAINED. It did not run the row with a late start on the stars, and it used 4.2 Gyr (3.8 gives 5.5 on the main row). **The milder word, this program's, is kept.**
- **Its other attacks:** 5 is inside the test's own scatter (with no push at all, made-up samples pass 5 in 57 of 100). Friction and merging move mu_K 0 between 5.2 and 6.8 and rescue nothing. If pairs strip each other's halos down to the weight of the stars, it falls to 4.0.
- It did not reproduce the 1,593 pairs quoted in the criteria. That quick count used |dv| < 1500 and left out the rule on unmeasured targets; the program finds 1,405, the blind one 1,410.

## What is not shown

- Light's halos are the simulation's, not measured around these pairs. Their weight is free to 25 per cent. **Weighing these pairs by lensing would decide more than more pairs would.**
- Pairs in the replay neither merge nor feel friction, in both runs alike; halos keep their shape; no third body.
- The simulation is one box at redshift 0.19; the pairs lie near 0.10.
- Always-soft clocks are only scaled, not evolved (no vote; 4.8 / 5.0 at mu_K 0).

## Checks

- Kepler orbits to 1e-7 and 4e-6; forward and back returns the start; a stiff clock does nothing; planted widths back within 1 per cent, errors cover 0.64.
- Power, before the real speeds: in a world without push the soft clock scores 5.1 on the main row; a world with it never passes as no push (0 of 100).
- Every pair pulled apart by 6000 km/s: 101 and 158 chance pairs left of 1,405, spread flat.
- MUTATE, push turned round: 3.3 instead of 5.6 at mu_K 0.
- Lean, `MGP1.lean`: 6 theorems (limits of the slow pull, closed form of the score), exit 0, standard axioms only; all 6 false versions fail.
- The grading run twice gives identical numbers.

Expected before: no push ALLOWED 0.8 (came out); mu_K 0 STRAINED 0.35 (came out, RULED OUT 0.45 did not); CTS1's window STRAINED 0.4 (came out).

MGP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
