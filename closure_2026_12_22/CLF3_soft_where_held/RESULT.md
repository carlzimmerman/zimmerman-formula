# CLF3 result: a clock that is soft where it is held and stiff where it falls is healthy on paper and holds up most rotation curves; its disc test does not decide

2026-12-22. Criteria: `FROZEN_CRITERIA.md`, committed alone (7f990e4ca9); `ADDENDUM_A1.md`, committed alone (c5673bd303). Departures: `DEPARTURES.md`. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

## In plain words

CLF2 found that no single stiffness of form B's clock does both jobs. This lane tried one action term whose stiffness switches itself off where the clock is held.
- **It can be written without ghosts** at leading order, for any theta between 0 and 1.
- **It ends its halos by itself**, for 1e10 Msun at 33 to 53 kpc with 6.3 to 10 per Mpc (rule 6: 52.7).
- **It holds up rotation curves only if the outside stiffness stays at 10 per Mpc or below**, and by the strictest count nowhere.
- **The disc test does not decide.** It holds each galaxy in place. CLF4 (`../CLF4_moving_galaxy/RESULT.md`) shows that a galaxy falling with its halo stays nearly flat. So the last part of this lane was stopped, not finished.

| | Canonical | Alt |
|---|---|---|
| Word, from the strictest count of rotation curves (D3) | CLOSED | CLOSED |
| Word as frozen (last measured point only) | STRAINED | STRAINED |
| Word of addendum A1 | NOT REACHED | NOT REACHED |
| Does the disc part of these words hold for free galaxies? | no (CLF4) | no (CLF4) |

## Numbers

**Health.** 0 < H_uu < 1 and 0 < H_u/u < 1 at all 1,848 points for theta 0.5, 0.8 and 0.95. Theta 1.3 fails, as it must.

**Rotation curves**, 153 SPARC galaxies; share that fails (line: 5 per cent), theta 0.8:

| mu per Mpc | (a) last point beyond the halo, canonical / alt | (b) any point the law cannot hold | (c) pull more than 0.1 dex low at 3 points |
|---|---|---|---|
| 6.3 | 0.7 / 0.7 PASS | 12.4 / 13.7 FAIL | 0.0 / 0.0 PASS |
| 10 | 5.2 / 5.9 FAIL | 22.9 / 25.5 FAIL | 0.7 / 0.7 PASS |
| 16 | 12.4 / 13.1 FAIL | 36.6 / 41.2 FAIL | 11.8 / 11.8 FAIL |

**Discs, galaxies held in place.** Theta 0.8 at 6.3: RULED OUT on both footings. Theta 0.5 at 6.3: STRAINED (4.9 / 4.6 errors against a line of 5). From 16 per Mpc on mostly NO POWER.

**With CLF4's test instead** (companions of lone galaxies must fall as light says, main sample): an outside stiffness of 6.3 per Mpc leaves 2.0 errors if only the space between galaxies counts and 3.7 if the host's halo counts too; 10 leaves 1.4 and 3.0. (Corrected after MSS1; first published 1.3 and 2.9, 0.8 and 2.2. Canonical.) So 6.3 is strained on the main sample if the host's halo counts, and allowed otherwise; the weakest sample, which decides in CLF4, allows the whole range 6.3 to 10 either way. It stays open today, with two new numbers in the action.

## What the blind reader found (`blind/`)

It confirms the term's health and its halos, and names what hurts most:
1. **The early universe.** At 10 per Mpc clustering at early times would be cut hard; the stiffness must have been in the hundreds or more then, and nothing in the term makes it fall.
2. **The law ends where the halo ends.** Beyond it the pull is Newton's, with fixed mass.
3. **Depth adds up.** Beside a big neighbour or inside a group, a small galaxy's halo shrinks (1e10 Msun in a group at 300 km/s: 3.6 kpc).
4. **Nothing sets how much charge a halo holds.** Smaller halos solve the equations too.

It also found that a push from outside gets stronger near a halo, not weaker (D5), and that a galaxy falling with its halo feels no bend. That last remark led to CLF4.

## Checks

- Halos by two methods. Lean, `CLF3.lean`: 14 theorems, standard axioms only; all 14 false versions fail.
- All 36 mock files passed before their fits were opened.
- **Not run** (D6): the rows with the stronger push, the power check, the discs' sabotage and calibration.

CLF3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
