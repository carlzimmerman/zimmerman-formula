# WMS1 frozen criteria: do the groups "Newtonian-bound" and "a0 line only" stand with better star masses?

2026-12-22. Committed alone, before any colour, red magnitude or catalogue mass of these stars was fetched. Information only: publishes
nothing, adopts nothing, moves no gate word. kappa = 1/2 is FITTED.

## Why

Both published lists put a companion in a group by comparing its speed on the sky with an escape speed, which needs the masses of the
stars. The notes say "masses from the absolute G magnitude". The code (`mass_of_MG`, Banik et al. 2024, eq. 6) was made for normal
(main-sequence) stars between absolute magnitudes 0.6 and 11.1 and holds its end values outside: every fainter star gets 0.232 suns, a white
dwarf is taken for a faint normal star, and a red giant for a hot normal star of up to 2.68 suns. A reader of our Skydex page on "Bandit"
(HD 108973) pointed to the last case on 19 December 2026.

**Known before this file.** The masses on record, the absolute G magnitudes, and that three of the 262 companions have absolute magnitudes
of 0.47 to 0.57 and the top mass 2.68. **Not known:** colours, red magnitudes, Gaia's own masses, and how many groups change.

## Samples

(1) the 262 list, (2) the 98 list, each split into new and listed before (`win2_status.csv`); (3) the ten stars of TEN1; (4) for
information, the 78 clean stars of WBC18, which are not published. Never pooled.

## Better masses

Distance, separation, speed and the two limits exactly as published; only the masses change. Gaia DR4: G, BP, RP and log g from
`gaia_source`, FLAME masses from `ap_xp`. A star's colour is *clean* if no other star of its system is within 3.5 arcsec (width of the BP and
RP windows).

1. **White dwarf**: clean colour and M_G > 3.25 (BP - RP) + 9.625: 0.67 suns (mean of Hwang et al. 2024); low value 0.50.
2. **Evolved star**: M_G < 4.0 and clean BP - RP > 0.90, or M_G < 4.0 and log g < 3.9: FLAME mass if there is one, else 1.31 (mean of
   giants, Hwang et al. 2024); low value 0.90, about the lightest star that has had time to leave the main sequence.
3. **Everything else**: M_RP of 4.0 to 14.5: the relation of Giovinazzi & Blake 2022 (AJ 164, 164), their table, straight lines in
   log mass between its points; brighter than 4.0: FLAME mass, else the old relation. If the colour is not clean, M_RP is M_G minus the
   median G - RP of the clean normal stars of these lists at the same M_G (bins of 0.5 mag). Low value: 10 % less.

## Words

- **HOLDS**: same group with the better masses and with the low values.
- **HOLDS NARROWLY**: same group with the better masses, another with the low values.
- **CHANGES**: another group with the better masses (the new one is named: Newtonian-bound, a0 line only, or faster than both).

The same count is given with speed and separation against the centre of mass of the host pair (262 list, TEN1, WBC18).

## Checks

- With the old masses this code must give back every published escape speed (to 0.001 km/s) and group.
- The better masses are compared with FLAME for clean normal stars where both exist; a median difference above 10 % is reported as a
  limit of the result.
- A twin run with all masses halved must report changes; a run with all masses doubled must leave no Newtonian star outside its group.

A guess, for the record: about 5 of the 119 new Newtonian stars of the 262 list change group, one or two of the 9 a0-line stars leave
both groups, and one to three of the 37 in the 98 list change. "Bandit" stays bound.

## What follows

The published groups stay as defined in the notes; this lane says how far they depend on that definition. A sentence for the next versions
of the two notes and for the Skydex pages may follow; anything that is published or sent needs Carl's yes. A star that is faster than its
Newtonian limit is no evidence for the a0 law: only two of three velocity components are known, and hidden companions add mass and speed.
