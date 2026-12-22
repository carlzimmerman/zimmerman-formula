# Reviewer A, part 2 (G8 health, G0b)

2026-12-22. Part 1 (`BLIND_A.md`, 13:46, hash in `BLIND_A.sha256`) was written before any output was opened. Own code: `a_*.py`. Footings never pooled. Information only.

## 1. Words

| | canonical | alt |
|---|---|---|
| G8 by the letter of the frozen page | **FAILS** | **FAILS** |
| G8 by the gate's own text | **FAILS** (a reading, see below) | **FAILS** (same) |
| **G8, the one word for the card** | **FAILS** | **FAILS** |
| G0b | meets its line | meets its line |

One sentence for the card: *healthy today and in every smooth field, but in a massive, compact, clumpy galaxy at early times (z above about 5) the static equation has two answers, with an unstable third between them, and nothing in the action says which one holds.*

**How sure.** That two answers exist for such matter: firm. That such galaxies exist: likely but not shown (section 2). That two answers count as a failure of G8: this is the rule I wrote blind ("a zero or negative mode of the reduced operator for a field that can exist"), and it is a reading. There is **no** ghost, no extra mode, no second lapse and no growth at short waves anywhere I looked. If Carl reads H2 as "short waves only", the text is met and the word would be PASS with this limit printed beside it.

## 2. The finding: two static fields

The frozen line H2b, second half, asks lambda + 2k^2/V > 0 (V = T_eta_eta / 2). V grows as E^n, so 2k^2/V is about 1e8 to 1e9 today but of order 1 at z 5 to 10. There the law's own negative part (the miss the lane reports in H2b, first half) is no longer covered.

Round galaxies, field solved in full at each redshift, key live, all ordinary matter positive. "Share" = part of it in clumps of 1e6 Msun, 3 pc.

| galaxy, half-mass radius | share | n | two fields at z | lowest eigenvalue of the third |
|---|---|---|---|---|
| 1e11 Msun, 2.7 kpc, canonical | 0.6 | 10 | 5.70 | -0.20 |
| 1e11, 1.9 kpc, alt | 0.6 | 10 | 6.15 | -0.27 |
| 1e11, 1.3 kpc, canonical / alt | 0.3 | 10 | 6.80 / 6.75 | not computed |
| 1e11, 3.7 kpc, canonical | 1.0 | 8 | 7.8 | -0.42 |
| 3e11, 3.7 kpc, canonical | 0.3 | 8 | 8.8 | -0.11 |
| 1e11, 1.3 kpc, canonical / alt | 0.3 | 8 | 10.7 / 10.55 | not computed |

- **Both outer fields are true minima** (steps left 1e-11 or less); the third solves the equation to 1e-11 or better. Same on 2 or 3 grids.
- **The window is narrow (often under 0.1 in z, at most 0.45) but cannot be avoided:** V only falls with time, so a galaxy like this must cross it, and there its field has to jump. The lowest redshift I found is 5.15 (3e11 Msun, share 1, n 10, both footings).
- **The jump is modest:** the law's extra pull at one scale radius is 0.77 against 1.01 a0 (canonical), 0.87 against 1.16 (alt). That is 1 to 2 per cent of the whole pull.
- **One answer only:** compact 1e11 Msun galaxies with no clumps or a share of 0.1 or 0.2 (canonical, n 10); galaxies of 3e9 and 1e10 Msun with a share of 0.3 or 1 (canonical, n 8 and 10); 3e10 Msun with a share of 0.3; everything I tried below z 5.
- Clouds of 10 pc instead of 3 do it too (1e11 Msun, 1.1 kpc, share 0.3, n 10, z 7.25).
- **Can such a galaxy exist?** Mass, size and epoch are known for rare starbursts at n = 10's redshifts (from memory). The share in clumps that small is not measured. For n = 8 the redshifts are so high that 1e11 Msun is doubtful.

**Is it an artefact of averaging over clumps?** Checked with explicit random clumps in 3-D boxes: lambda -5.8 and -6.0 where my formula gives -4.7 and -5.2 (X 0.22, 0.26; 0.3 Msun/pc^3). At the pulls inside these galaxies (1 to 5 a0) the energy step that causes the two answers agrees to 2 per cent.

**With no averaging at all** (layered field, full filter, 40 sheets of 30 pc at 3 a0, mean pull 0.30, draw 1): two fields from V 4.6e-5 to at least 1e-3 per pc^2 (n 10: z 5.8 to 7.3; n 8: z 8.8 to 11.7), the third at -0.50. Same with double grid, shorter waves, less smoothing. This is an existence proof, not a real object: such sheets need a mean density above 3 Msun/pc^3. A denser field (100 sheets of 12 pc on a 6 kpc wave) has one answer, so clumpiness alone is not enough.

**The coordinator's objection** (my first attack held the field at its late-time shape) is right. On the solved field two of the three draws have one answer and stay positive (lowest +0.26 and +0.07), so `a_zcrit.out` counts for nothing by itself. The third draw has the second answer above; it shows only when V is followed downward.

## 3. Errors found

1. **`ttg1_static.py`, `TMIN`: the full operator is tested with today's V only, the most favourable moment. Changes G8.** "Positive everywhere, by more than 1e8" (RESULT section 3, DEPARTURES D3 and D11, a comment in `TTG1.lean`) is true today only. The Lean statement itself is a condition and stays right.
2. `ttg1_static_scan.out` (the new one, 13:56): its own resolution check fails. In mixtures the lowest eigenvalue moves from -2.9 to -21 between grids, so values such as -241 are signs, not numbers. The growth ratios are converged. No word.
3. `ttg1_rest.py`, universe: radiation is left out although z runs to 1100. With it the form stays positive. No word.
4. Card text of G0b, "the cold amounts come out of the equations": true from about 0.25 Mpc outward (section 5). No word.

**Mine.** `BLIND_A.md` has a wrong term in R at horizon size (I dropped the uniform eta driven by cold matter). Corrected in `a_frw2.py`; it then equals the lane's form exactly, and the sign is unchanged. `a_galaxy_run.out` is from an early solver that stalled at high z; it is superseded.

## 4. The four misses the lane reports

| line | ill health? |
|---|---|
| H2b, first half (law's energy alone) | Not by itself: today one answer whatever its sign. But it is the root of section 2. |
| H2c, packed sheets, 1.18 (my own draws up to 1.23) | No, a stricter line. Finite, same on every grid, gone for waves below 2 kpc. Such sheets need more than 2 Msun/pc^3 on average. |
| H2b', clouds, 7.3 / 5.9 per cent | No, a stricter line; waves grow more slowly. |
| H2e, share 5.6 / 7.0 | No. The sign helps, and share x size^2 is below 1e-13. |

## 5. G0b

- **Derived, not assumed:** yes. I got the same static equations by hand.
- **Lattice check:** real. The full constraints are solved, the difference falls with box size, and the sabotage fails. The filter code is shared by both sides.
- **No number per object:** yes. `ttg1_box.py` has none.
- **"Counted halos times the ratio":** fair, with a limit. Which halo a galaxy sits in comes from counting halos and observed galaxies, not from this action. Inside 0.25 Mpc the ratio is not resolved, and rotation curves are read far inside that, with a standard profile. Four amounts are run and only a shared word is kept, so no word leans on it.
- In the galaxies of section 2 the static limit is derived but not unique. Final sign-off is Carl's.

## 6. Recomputed

| | mine | lane |
|---|---|---|
| V today, canonical, n 8 (T, per Mpc^2) | 0.01174 | 0.01174 |
| packed sheets, growth ratio, draws 1, 2, 3 | 1.173, 1.107, 0.985 | 1.175, 1.113, 0.985 |
| 30 pc sheets | 1.042, 1.000, 0.999 | 1.044, 1.001, 0.999 |
| clouds, dwarf 1e9, X 0.3 and 0.12 | 0.786, 1.077 | 0.788, 1.077 |
| universe, smallest R, with radiation | positive, z 0 to 1e5 | positive, without |

## 7. Not checked

- A clumpy galaxy solved in 3-D with explicit clumps; discs; clumps of mixed mass. My galaxies are round, with one kind of clump.
- What matter does while the field jumps.
- The lane's boxes were read, not run. Just before writing this I saw the top of the other reviewer's page: a point there about waves longer than the box could shift the ratio of Z2. It puts in no number per object.
- A pull of exactly zero, where linear theory does not exist for this law.
- H3: one global time, as for form B; the light-cone line FAILS beside it.
