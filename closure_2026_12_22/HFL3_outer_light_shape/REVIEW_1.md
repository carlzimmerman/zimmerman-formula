# REVIEW 1 of HFL3 (RESULT.md, DEPARTURES.md)

**SOUND WITH FIXES.** All 32 table cells match `hfl3_predict.json` and the frozen rule gives the same word for all 56 rows. The trouble is in the text: a hopeful reading of the cold-halo numbers, a missing half of a frozen meaning, and too little said about how loose "on the number" is.
Not checked: commit hashes and what was committed when (no git used). Capital placeholders ignored.

## To fix, most serious first

1. **"give red galaxies a halo stretch of 0.285 of the starlight's (Table 3 ...; its abstract says about 0.20). Give the missing mass that stretch, 0.20 to 0.285"** and **"comes close at the upper value"**. These are not the ends of a range. In the paper (sections 4.3.8 and 5) they are one result:
   0.285 is the raw value for simulated galaxies that are too round (ellipticity scatter 0.20 against 0.29 observed), and 0.195 is the same value divided by 1.46 so that it can be compared with real red galaxies. The page leans on the one the authors correct. Also, 0.285 is for log M* 9.5 to 11, not 10 to 11.5.
   By mass (10-10.5, 10.5-11, 11-11.5) Table 3 has 0.31, 0.37, 0.40 at z 0.2 to 0.4 and 0.23, 0.30, 0.36 at z 0.4 to 0.6; over 1.46 (my division) 0.21, 0.26, 0.28 and 0.16, 0.20, 0.25.
   Better: "0.285 for the simulated galaxies, 0.195 once their too round shapes are matched to real red galaxies, which is the fairer one here. With it the present field comes to 0.112 / 0.106, 2.3 and 2.7 errors short, and sharp balls to 0.194 / 0.196, 3.2 and 3.3 too much. With the raw value ..."
2. **"So the present field with cold dark energy around it comes close"**. What was added is a simulated ordinary cold halo, not cold dark energy in this theory, as the page says itself three lines later. Better: "So the present field with such a halo around it". And finish the next sentence: with 1.7 times the stars it is again 2.4 to 3.3 / 3.4 to 3.9 errors short.
3. **"Its field equation does not make these halo shapes out of the visible matter."** The frozen meaning goes on: "something stretched and unseen has to be there, **or the field equation is another one**." The page gives only the first way out, in the headline block and here. Add the second.
4. **"The window law with sharp balls comes out on the number: 0.140 / 0.154."** The rule for ON looks at the middle only. The input range is 0.090 to 0.217 / 0.098 to 0.237, from 3.8 errors under the data to 4.9 over (alt 3.2 to 6.3). Put the range in the headline and add "at the middle of the inputs; the range is wide enough that this is weak support".
5. **"So the present field's shortfall survives this"** (factors 0.7, 0.7, 0.9). `hfl3_turn.out` has no ranges. I ran `hfl3_predict.run` with them: top edge 0.099 / 0.107, gap +3.2 / +2.6 with the same relative range of the factors (+3.4 / +2.8 with none). So canonical stays SHORT with little room and **alt drops to SHORT (FRAGILE)**.
   Better: "The shortfall at the middle survives; the word stays SHORT on canonical (3.2) and becomes FRAGILE on alt (2.6)."
6. **"With sharp balls the missing mass would have to be round, -0.02 +- 0.05 ... That fits together"**. Left out, from the same file: by column 0.38 +- 0.15, -0.06 +- 0.09, -0.07 +- 0.07 (alt 0.44, -0.14, -0.12), and with 1.7 times the stars -0.25 +- 0.10 on canonical, across the galaxy. The page quotes 1.7 for the present field only.
   Better: drop "That fits together"; write "round on average with the stars as listed; the light column asks for 0.38 +- 0.15, and with 1.7 times the stars it would have to lie across the galaxy on canonical".
7. **"in unfinished numbers pulls too hard toward the disc at the Sun (`BLW1_discs`)"** is said of the window law only. The same file has the present field at 72 to 92 / 75 to 97 Msun/pc^2 (sharp balls 85 to 115 / 91 to 122) against 66.4 +- 2.2. Add: "so does the present field, less badly".
8. **"Here the guess is replaced by a measurement: 45,508 galaxies"** and the title. By `shape/NOTE.md` the factors are a measurement plus judgements: the outer value itself ("taken by judgement"), a turning correction of 7 to 10 per cent, 60 +- 25 per cent for how outer and inner shape go together (0.34, 0.38, 0.60 at one end, 0.49, 0.55, 0.84 at the other),
   a middle column interpolated across an unusable curve, and an inner average partly read through a web summary. Better: "replaced by factors set from a measurement and several judgements".
9. **"An independent repeat agrees."** It used the same `F.json`. The factors, on which every word hangs, were set once and never repeated. Say so in the headline and under "Independent repeat". It also reran HFL1's old blind program; "its own program" should say that.
10. **"The likeliest way for the factors to be wrong is upwards."** NOTE.md says the range may be too narrow on the high side for the two lower columns; it does not rank likelihoods. The unit change (4 to 12 per cent) and the blind agent's point on 3D against sky radius go down. Better: "The largest single error named in the note goes upwards."

## Smaller

- **"Round hot gas cannot be all of it."** Add "with the stars as listed and these factors"; +- 0.04 is the measurement error alone. "Cold dark energy lying along the galaxy could" is not computed anywhere: add that.
- Headline: name the round reading too (0.008, 9.4 errors short). It is the reading adopted for the Sun's rows, and it does worst.
- "With every input pushed up at once the present field reaches 0.158 / 0.171": say that this is above the measured 0.146, and that the number is the blind program's, as are 1.36 / 1.22, 69 / 45 / 14 and the 3 to 10 per cent.
- "Their halos are the most stretched ones measured (0.202)": by one error over the heavy column (0.163 +- 0.022). "The measurement does not [rise]" is fair, but HFL2 found that one constant fits the three columns (chi^2 5.3 for two degrees).
- `DEPARTURES.md`: times of the files agree with what it says. No fault found.

## What an outside reader would trip over

- The number f is never defined. It is the law's shape signal over the **measured** round signal, not the stretch of the law's own halo. Without that, "0.140, on the number" next to "the law makes 0.6 to 0.7 of the round signal" looks like a contradiction. One sentence at the table.
- "Errors" are the measurement's only (0.015); the input ranges are separate. S-poisson at +4.8 errors is called "within": say beside the table that this word can stand at a large gap at the middle.
- "The theory's present field", "FLAT-A", "form B", "P", "T(5.55)" appear without a line of explanation.

## Checked and right

Gaps, edges, the rest-of-the-mass numbers, the cold-halo table as arithmetic, the turned and unit-changed factors, the blind numbers and words, the check values, the mutation.
