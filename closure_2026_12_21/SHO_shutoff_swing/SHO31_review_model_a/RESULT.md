CONFIRMED-WITH-LIMITS. SHO25's numbers for model A are right, and G2, now run for real, lands in the band on both footings. But the Sun was graded in one Galactic field (1.778e-10 m/s^2) and the binaries next to it in another (1.90e-10). In the Sun's measured field (2.32e-10) G2 fails on both footings, and no near length on the scan repairs it. The passes are fitted, not predicted.

Information only. No gate word moves, nothing is adopted. kappa = 1/2 and the lengths are FITTED. Footings are never pooled (canonical / alt). No kappa trial (0 to add).

## 1. The four gates, recomputed

| gate and line | SHO25 | this lane | reading |
|---|---|---|---|
| G1, Q2 at 1.778e-10, line 5.2e-27 s^-2 | 1.69e-27 / 1.78e-27 | 1.690e-27 / 1.775e-27 | meets the line |
| G1 at 2.32e-10 | not given | 1.36e-27 / 1.44e-27 | meets the line |
| G2, 4 populations, field 1.90 | 1.163 / 1.219 (carried) | 1.1631 / 1.2194 (run) | in the band |
| G2, 16 populations, field 1.90 | 1.167 / 1.197 (carried) | 1.1672 / 1.1975 (run) | in the band |
| G2, 84 populations, four new seeds included | none | 1.1711 +- 0.0022 / 1.2009 +- 0.0023 | in the band |
| G2 bins chi2, line 14.067 | 12.40 / 13.28 | 12.41 / 13.29 | meets the line |
| G3, Saturn, part of its line, at 1.778 | 0.902 / 0.988 | 0.902 / 0.988 | meets the line |
| G3, Saturn at 2.32 | not given | 0.681 / 0.747 | meets the line |
| G6, Pal 4 central: Delta, p | +1.42, 0.092 / +1.59, 0.082 | the same | consistent |
| G6, Pal 4 corner: Delta, p | -0.36, 0.851 / -0.41, 0.861 | the same | consistent; 0 of 14 cells reject |
| G10a, SPARC scatter, line 0.0660 dex | at most 0.0567 / 0.0563 | at most 0.0567 / 0.0563 | meets the line |

Band for G2: 1.1614 to 1.1814 / 1.1917 to 1.2267. Earth is at most 0.083 and Mars at most 0.774 of their lines.

**How independent this is.** The solver (`own.py`) was written from the Lagrangian before `sho25.py` was opened (18:17 on 2026-12-21). It uses direct integrals of the phantom field and no multipoles. It meets the closed forms in the strong-field limit and does not change when the grid is doubled. For Pal 4 the field is this lane's and the likelihood is P4R1's. For G2 the boost is this lane's and the estimator is the committed one, unedited; it reproduces the record's values. For SPARC only the change of each point was computed; the record's scatter (0.05626 / 0.05583) is carried, as in SHO25.

## 2. One field for the Sun and the binaries

The gate names 1.778e-10 for G1. G2's text names no field; the record's estimator uses 1.90e-10. The Sun and the binaries, a few hundred parsecs away at most, feel nearly the same field. With one field for everything, at SHO25's lengths:

| field (1e-10 m/s^2) | G2, 4 / 16 / all 84 populations, canonical | alt | Saturn |
|---|---|---|---|
| 1.778 | 1.1737 / 1.1794 / **1.1826 (just above)** | **1.2331 (above)** / 1.2102 / 1.2141 | 0.902 / 0.988 |
| 1.90 | 1.1631 / 1.1672 / 1.1711 | 1.2194 / 1.1975 / 1.2009 | 0.841 / 0.921 |
| 2.32 | **1.1344 / 1.1352 / 1.1393 (below)** | **1.1856 / 1.1606 / 1.1640 (below)** | 0.681 / 0.747 |

- At 1.90 every line is met on both footings. So a consistent pass exists.
- At 1.778 alt misses the band on the record's four populations. SHO25 says that 7.234 and 7.365 kAU pass "at the gate's field"; that holds only because its G2 values were taken at 1.90. At 1.778 for both, alt needs 7.53 to 7.87 kAU.
- At 2.32 +- 0.16, the measured pull on the Sun (Gaia EDR3), G2 fails on both footings.

If a field is read as the Newtonian one instead of the actual one, G1 and Saturn only get easier (table in `sho31.out`). G2 was not run on that reading.

## 3. The allowed region

Saturn sets the shortest length; the G2 band sets the longest and sometimes the shortest too. Q2 never binds. Lengths in kAU, one field for Sun and binaries, record's two settings (4 and 16 populations) both required:

| field | canonical | alt |
|---|---|---|
| 1.70 | 7.20 to 7.95 | none |
| 1.78 | 6.86 to 7.57 | 7.53 to 7.87 |
| 1.85 | 6.65 to 7.27 | 7.17 to 7.65 |
| 1.90 | 6.59 to 7.06 | 7.04 to 7.44 |
| 2.00 | 6.47 to 6.67 | 6.92 to 7.04 |
| 2.10 and above | none | none |

- **Width:** 0.47 / 0.40 kAU at 1.90, about 6 per cent of the length. With the mean of 52 populations it is 0.81 / 0.61 kAU.
- **Field:** SHO25's lengths work for 1.76 to 1.92 / 1.84 to 1.95. Any length works only up to 2.08 / 2.04 (mean of 52: 2.18 / 2.11). The Sun's measured field lies 1.5 / 1.7 of its standard errors above that (mean of 52: 0.9 / 1.3).
- **a0, length kept:** it may move from -1.0 to +8.5 per cent on canonical and from -3.0 to +1.1 per cent on alt (Saturn at the gate's field, G2 at 1.90). The uncertainty of a0 is about 16 per cent (SHO15). So the pass does not survive one sigma either way on either footing.
- **a0 moved one sigma and the length fitted again (field 1.90, mean of 52):** canonical has 7.68 to 8.24 kAU for a0 up (corrected from 8.17, DEPARTURES.md item 6) and nothing for a0 down. Alt has nothing in 6 to 8.5 kAU either way. This holds the G2 band fixed. The band was itself computed for the footing's own a0, so a different a0 might deserve a different band; the gate text does not provide one.
- **The draw of populations matters.** One population scatters by 0.020, as much as the whole canonical band. A fresh draw of four populations at SHO25's length and field lands in the band 67 / 81 per cent of the time; sixteen do so 95 / 96 per cent.

It is not a single point, but it is a narrow strip, narrower than what is known about the field and about a0.

The edges come from smooth fits to 20 G2 runs per footing (12 more have a0 moved). The fits miss single runs by up to 0.003 in gamma, so edges are good to about 0.1 kAU.

## 4. Prediction or fit

Numbers and shapes chosen, beyond a0:

| chosen | how |
|---|---|
| near length, one per footing (2) | from the G2 band, the bins and Saturn; alt was moved after Saturn failed |
| far length 30 pc (1) | from Pal 4 |
| switch scale X_c 0.12 (1) | placed between Pal 4 and the Sun; a wide range works |
| smoothing 1 kpc (1) | chosen; a wide range works |
| filter shape (Gaussian) and switch shape | chosen; the simplest local filter has no passing length (SFA1) |

That is four numbers per footing and two shapes, for four gates.

- **G2 and G6 are passed by fitting.** Each has its own length.
- **G10a tests nothing here.** The law passes it without a filter, and 30 pc changes the points by 0.0005 dex.
- **G1 is the nearest thing to a prediction.** Once the length is set by the binaries, Q2 falls at a third of its line without having been tuned to it. That one length also passes Saturn is a real success, but Saturn was used to choose it.

## 5. What was not used

1. **Pal 3, Crater, Pyxis** (4 bins; far clusters like Pal 4, same weak field, same size). chi2: law without filter 3.2 / 4.2, model A 8.9 / 8.4, Newton 20.7. Model A is acceptable (p about 0.06 to 0.08) but worse than the law it switches off. Pal 3 is measured at 1.70 +- 0.34 km/s; model A gives 0.97, the law 1.96. So Pal 4 asks for the switch and its nearest likenesses do not. Mass-to-light 1.6 for all, no binaries modelled; unseen binaries would raise the measured values and so help model A.
2. **NGC 2419** (3 bins): the outermost bin is missed by everything (1.64 measured; law 4.73, model A 4.55, Newton 2.29) in this isotropic round model. It cannot decide here.
3. **The smallest Milky Way dwarfs** (11 with half-light radius under 60 pc). Model A must weaken the law there, and the data ask for more pull, not less. The law already falls short by 0.92 / 0.90 dex (median, mass-to-light 2); model A falls short by 1.09 / 1.07, and chi2 rises by 108 / 116. The law's failure is on record (RB2); model A deepens it. Tides, binaries and membership are not modelled.
4. **Binaries by separation bin** were used through chi2, so they are no free test. Model A predicts a steep rise (0.003 at the closest bin to 0.158 / 0.187 at the widest); the measured values are nearly flat (0.031 to 0.104). It passes at p 0.09 / 0.07.
5. **Still open to test:** a Solar System quadrupole of 1.4e-27 to 1.8e-27 s^-2 and a pull on Saturn of 0.7 to 1.0 of today's line. Planet data better by a factor of four on Q2, or by a factor of two on Saturn, would find it or exclude these lengths.

None of these breaks one of the four gates. Items 1 and 3 count against the 30 pc switch.

## 6. Mutations

- Filter on the source side only: Saturn 2.55 / 2.80 of its line and alt Q2 5.42e-27 (above the line) at 1.778e-10; canonical G2 on four populations 1.2050, outside the band. Caught.
- Environment switch removed: Pal 4 rejects the law again on both footings. Caught.

Both scripts exit non-zero under MUTATE.

## 7. Errors found in SHO25

- No arithmetic error.
- The two fields are not disclosed in its table, and its sentence on which lengths pass "at the gate's field" is wrong for alt once G2 uses that field too (section 2).
- It calls G2 "in the band, near an edge". With more populations the mean moves inward on canonical (1.1711). The edge was partly the luck of the record's four.

## 8. Limits

- Static law only. Its health is SHO25 section 3 and SHO30, not reviewed here.
- The pair convention (one body of the total mass) is the record's; a true two-body filter was not computed.
- Saturn's line is applied to the round part of the pull, as on record. With the quadrupole added at its worst angle Saturn would read 1.02 / 1.11 of that line at 1.778e-10. The gate does not ask for this.
- No Lean: every statement here is a numerical integral or a Monte Carlo result; there is no short exact statement worth certifying.

Files: `PLAN.md`, `own.py`, `sho31.py` (+ `.out`, `_MUTATE.out`), `sho31_g2.py` (+ two `.out`, one `_MUTATE.out`, `g2_*.json`), `sho31_extra.py` (+ `.out`), `sho31_tables.json`, `DEPARTURES.md`.
