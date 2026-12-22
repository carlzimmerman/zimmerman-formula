# HFL5 RESULT: NO OFFICIAL WORD, two of my own checks failed (a third for one side run). The numbers say CANNOT TELL: form B gives 0.22 / 0.20 where Euclid measures 0.146 +- 0.015, and its range (0.12 to 0.33 / 0.11 to 0.29) holds Euclid's number; so does ordinary dark matter's

2026-12-22. Information only: adopts nothing, moves no gate word, edits no gate file. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled.
Criteria alone first (2f52b12dde), programs (1a1785a717), changes in `DEPARTURES.md` (items 7 to 9 in 8db3ae20e1; which were decided before a ratio of shapes was seen is said there).

## 1. In plain words

Euclid measured how stretched the matter around red galaxies is. The question: if the halo of cold dark energy is computed inside our own theory, does the theory reach that number?

- **It cannot be told.** Form B comes out too stretched in the middle of its range, 0.22 / 0.20 against 0.146, which is 5.1 / 3.6 of Euclid's errors. But the range of the forecast is wide and holds the measured number. Ordinary dark matter's middle value is 2.4 errors too high as well.
  The largest single cause of the width is a borrowed input: how stretched, and how turned against its galaxy, an ordinary halo is (0.12 to 0.285, middle 0.195). It alone moves form B from 0.15 to 0.31. On the low side the mass of the stars and gas matters as much.
- **It says nothing for or against the law.** Ordinary dark matter, run through the same program, gives 0.18 [0.11, 0.27], and 0.15 with the independent repeat's halos (section 6). The reason is simple: the adopted theory puts an ordinary halo outside its edge R_3, and most of Euclid's points (60 of the 70 fitted) lie outside that edge.
- **The halo keeps its stretch in form B on canonical, 0.98 +- 0.06 of the ordinary one; on alt it is about 15 per cent less stretched, 0.85 +- 0.05,** too little for the frozen word ROUNDER. **But it does not keep its direction:** only about 0.4 of the stretch still points where it does without a galaxy.
  The forecast assumes the turning angle of an ordinary halo, so this is a weakness of the forecast that its range does not contain.
- A halo that feels the law everywhere got rounder, 0.75 +- 0.05 / 0.72 +- 0.04, in runs that leave out the law's part of the pull back on the galaxy. That number moves by -0.12 with twice the points, and the independent repeat, which keeps the pull back, does not show it.
- **HFL1 to HFL4 had judged the wrong case.** They let the law run on without its edge. Their words hold for laws without the edge, not for form B. All four pages carry the correction.
- **One reading of the theory fails on its own.** If the law reads ordinary matter only but also pulls on the cold component, the cold component pulls back on the galaxy with the law's strength and throws it off centre, in one halo at about 1000 km/s. NWT9 had proved that this reading has no consistent action; section 5.

## 2. Why there is no official word

The frozen page says: all checks must pass, or no word.

| check | result | |
|---|---|---|
| K1 pull; K2 even sphere, small lump, tide; K3 settled halos keep still for 5 Gyr; K4 law's speeds; K5 no stretch from round halos | `hfl5_checks.out`, `hfl5_shape.out` | pass |
| **K6** ordinary halos as stretched as the simulated average (shortest over longest axis 0.45 to 0.70) | 0.433 +- 0.018 | **missed** |
| **K7** half the time step, half the softening, twice the points: R changes by less than 0.05 | 7 of 9 pass; twice the points moves form B by +0.07 and U by -0.12 (N by +0.049) | **missed** |
| K8 galaxy within 5 kpc of the cold centre | N, B: all halos, at most 2.0 kpc. U as frozen: 0 of 6 | **missed for U** |
| both planted faults | law's sign reversed: K4 fails. Noise not taken out: K5 fails | as they must |

Do the misses matter? After the fact (`hfl5_after.py`): with R moved by what twice the points gave, or with R of only the 8 rounder halos (mean axis ratio 0.49, inside the line) or only the 8 flatter ones, **form B's headline word is the same in every case, on both footings**. Of the 48 words printed that way five change, none of them a headline word.
The program first printed 1 of 6 for U: in halo 4, where the galaxy is thrown out, it found no cold matter near the galaxy and gave back a distance of exactly zero. The reviewer found it; no other kind of run has such a zero.
My halos are too stretched: 0.433 +- 0.018, against 0.55 to 0.6 for simulated ones today (Allgood et al.). The criteria did not name the redshift: 0.393 at z 0.7 misses the line too, 0.453 at z 0.3 just meets it. Why was not found; the program that measures it returns a known body correctly.

## 3. The numbers

Stretch around all red galaxies, measured 0.146 +- 0.015. "Would be" = the word the frozen rules would give if the checks had passed.

| what | canonical | alt | would be |
|---|---|---|---|
| **form B, the law's own field inside the edge (headline)** | **0.220 [0.122, 0.326]** | **0.198 [0.112, 0.289]** | WITHIN THE BRACKETS, both |
| form B, round inside | 0.191 [0.094, 0.297] | 0.165 [0.081, 0.257] | within / ON THE NUMBER |
| rule 6 word for word (ordinary halo, inside replaced) | 0.197 [0.136, 0.271] | 0.190 [0.133, 0.258] | within, both |
| ordinary dark matter with the galaxy | 0.181 [0.110, 0.267] | the same | within |
| ordinary halo, no galaxy (borrowed) | 0.195 [0.120, 0.285] | the same | within |
| law without an edge that pulls on the cold part (U), for information | 0.112 [0.093, 0.141]; round 0.073 | 0.105 [0.089, 0.129]; round 0.062 | within; round SHORT |
| the written theory (W: law without an edge, cold part falls the ordinary way), for information | 0.105 [0.082, 0.134]; round 0.066 [0.043, 0.094] | 0.100 [0.080, 0.125]; round 0.057 [0.038, 0.080] | within; round SHORT |

By mass, form B: 0.234, 0.218, 0.219 / 0.205, 0.194, 0.200, measured 0.202 +- 0.039, 0.110 +- 0.022, 0.163 +- 0.022. The middle column is the one that pulls Euclid's number down; the forecasts here are nearly flat with mass.
Row W: another lane (TTG1) finds that theory ruled out by rotation curves, lenses and shear, for a reason that has nothing to do with shapes.

Stretch of the cold halo over an ordinary one with no galaxy, 16 halos each:

| run | R | by mass column |
|---|---|---|
| ordinary gravity with the galaxy | 0.93 +- 0.09 | 1.02, 0.95, 0.87 |
| form B | 0.98 +- 0.06 / 0.85 +- 0.05 | 1.18, 1.03, 0.87 / 1.03, 0.89, 0.75 |
| rule 6 word for word | 0.81 +- 0.04 / 0.75 +- 0.03 | 0.93, 0.84, 0.74 / 0.86, 0.79, 0.69 |
| U | 0.75 +- 0.05 / 0.72 +- 0.04 | 0.80, 0.75, 0.72 / 0.75, 0.72, 0.70 |

How much of the ordinary halo's stretch, direction included, is left (1 = same size and direction): form B 0.41 / 0.38, ordinary gravity with the galaxy 0.63, rule 6 word for word 0.74 / 0.69, U 0.10 / 0.08.

Largest brackets on form B besides the borrowed number (run on canonical, six halos, and used for both footings, as frozen): stars and gas 1.7 times heavier in the same halo, R times 0.62; the edge moved to 0.75 or 1.33 of its radius, times 1.25 or 0.84.

## 4. What I had said beforehand

- Form B at 0.12 to 0.18: too low, it is 0.17 to 0.22. The cold halo outside the edge comes out more stretched than an ordinary halo with its inside cut out (R 0.98 / 0.85 against 0.81 / 0.75), and the law's own stretched field inside the edge adds about 0.04.
- A rounder halo where it feels the law everywhere, R 0.6 to 0.9: right in my runs (0.75 / 0.72), which leave out the law's part of the pull back; not seen in the repeat, which keeps it.
- That form B would land near the number because it is an ordinary halo there: only within the wide range. That this is no evidence for the law: right.

## 5. Lean

`HFL5.lean`, nine statements, no gaps, standard axioms only (`compile.txt`): the estimator returns the stretch of a halo stretched by the same small amount everywhere; a stretched part that ends at the edge leaves only a term falling as 1/r^4 outside; a round inside only dilutes; a halo may be rescaled; the pull used solves the law's equation;
the cold part's pull back on the galaxy over Newton's is 1 + a0/g, and for a light enough galaxy the acceleration it gets exceeds any bound; two forces from an energy that does not change when everything is shifted cancel, so a one-sided pull has no such energy. The last two repeat NWT9's `cold_feels_newton` for two bodies; nothing new is claimed.
Seven altered statements are proved false (`HFL5_twins.lean`, `compile_twins.txt`), and Lean refuses their proofs (`compile_MUTATE.txt`).
Lean certifies these steps. It does not certify the simulations, the borrowed 0.195, or Euclid's number.

## 6. Independent repeat

A second program, written from the frozen page alone by an agent that did not see my program or any of my numbers, with its own force code (direct sums), starting fields and halos (13 kept of 19, by its author's report):

| | mine, 16 halos | repeat, 13 halos |
|---|---|---|
| stretch of an ordinary halo, before the borrowed number is put in | 0.270 | 0.272 +- 0.020 |
| R, form B | 0.98 +- 0.06 / 0.85 +- 0.05 | 0.95 +- 0.07 / 0.88 +- 0.06 |
| R, rule 6 word for word | 0.81 +- 0.04 / 0.75 +- 0.03 | 0.82 +- 0.05 / 0.76 +- 0.04 |
| R, ordinary gravity with the galaxy | 0.93 +- 0.09 | 0.76 +- 0.04 |
| R, law without an edge | 0.75 +- 0.05 / 0.72 +- 0.04, law's part of the pull back left out | 1.5 +- 0.4 / 1.0 +- 0.1, pull back kept |
| galaxy off the cold centre at most, form B | 2.0 kpc | 1.4 kpc |
| same, law without an edge, pull back kept | 5 to 34 kpc in five of six halos on canonical; in the sixth it is thrown out | middle 9 to 64 kpc, up to 175 kpc |

- **The ratio R of form B agrees**, on both footings; so does the direction kept (0.46 / 0.44), and the galaxy being thrown off centre when the cold part pulls back. The forecast itself, its range and its word were not repeated, and both programs take Euclid's radii and weights from the same file of HFL1.
- **Ordinary gravity with the galaxy does not agree well**: 0.93 against 0.76, 1.8 errors apart. With the repeat's value ordinary dark matter gives 0.147 in place of 0.181, right on Euclid's number. The cause was not found. So no ranking of form B against ordinary dark matter can be taken from this page.
- The row "law without an edge" is not the same run in the two programs and cannot be compared. The repeat's author calls these values not settled.
- Scaling my form B numbers by the repeat's R gives 0.21 / 0.20 (mine 0.220 / 0.198): the same word.
- The repeat's author looked at the results at 2 and at 8 halos before stopping at 13, and notes that form B's rule about who pulls whom inside the edge does not balance push and pull. That belongs to the rule, not to either program.
- Its programs and tables are in `repeat/`.

## 7. What would help

Not more halos. First the borrowed number. It needs the stretch and the turning angle of the halos of red galaxies in one large simulation, picked and measured the way Euclid does, to about 10 per cent. That alone would not decide it: with the borrowed number exact the range is still 0.14 to 0.27 / 0.13 to 0.24 and still holds Euclid's number. The mass of stars and gas and the place of the edge must be pinned down too.
A fair reading is that halo shapes at these radii are a weak test of form B, because the adopted rule makes the outside ordinary.
