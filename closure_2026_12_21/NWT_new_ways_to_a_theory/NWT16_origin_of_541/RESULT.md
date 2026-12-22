**NEEDS ONE INPUT / NEEDS ONE INPUT (canonical / alt), uniform universe only.** The input: 5.07 GeV of charge handed to the clock per baryon, which
is 5.41 / 5.412 baryon rest energies. This is 5.41 in another form. **It is not derived.** And **as written the candidate does not survive hot
matter today** (below). REVIEWED: `../NWT16R_blind_review/REVIEW.md` (d128a5199d), CONFIRMED WITH CORRECTIONS; all nine are folded in here.

# NWT16 RESULT: what could set the amount 5.41?

Criteria `CANDIDATES.md` (5ec2b7b0d5, committed alone first). Script `nwt16.py` exit 0; with the friction removed exit 1 and the word becomes
NO SELECTION on both footings. `NWT16.lean` exit 0, no unproved step; the twin fails on all three statements. Information only: adopts nothing,
moves no gate word (G0b stays as it is). kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Numbers marked [R] are the reviewer's
(`../NWT16R_blind_review/review_check.out`), not this lane's script.

## In plain words

There is 5.41 times as much cold dark energy as ordinary matter, and form B takes that number as a starting value. I asked what it would take for
nature to set it by itself. The start must not matter, and something must then write in the right amount. The recipe found gives the field a fixed
amount for every atom of ordinary matter, so the ratio comes out the same everywhere. But the size of that gift, 5.41 atoms' worth of energy per
atom, still has to be put in by hand. The same recipe would work just as well for any ratio from 0 to about 57, so it says nothing about why the
number is 5.41.

The recipe also has a serious fault. I used the temperature of the universe as the switch: the gift is made when the universe cools past a certain
point. But some places today are hotter than that point, such as exploding stars, and there the switch would flip back, with energies far larger than
gravity's. So temperature cannot be the switch. The recipe works for a smooth universe on paper, not yet for one with stars in it.

## What any mechanism needs

| statement | status |
|---|---|
| T1. A source that does not read the amount never forgets the start. Friction forgets it as exp(-D) | Lean |
| T2. The amount left does not depend on the switch-off date exactly when it is tied to something that is itself conserved: baryons or entropy. A tie to radiation or the expansion rate (power -1) or to dark energy (power +3) needs a date as well | Lean, sympy |
| T3. An equal share with radiation at switch-off means switch-off at equality, too late for the CMB. At z 1e5 the share must be 0.029 or less, at 1e9 it must be 3e-6. So a radiation tie needs a small number from somewhere | Lean, script |
| T4. Friction that only dissipates drives the clock to a negative amount. It wipes the start, but alone never leaves positive dust | Lean |
| T5. If the clock's coupling to the baryon current changes by Delta eps while the shift symmetry is exact, the clock gains \|Delta eps\| per baryon, whatever the shape or date of the change. Every ratio can be reached this way, so none is selected | Lean; the conservation law and the forgotten start are hypotheses there |
| T6. Friction is not the only way to lose the start. A start is stiff energy early on. If the clock merely does not outweigh the radiation from 30 MeV down, a start is at most 0.8 % of the amount; from 131.7 GeV down, 6e-7 of it | [R], mu_K 8.887e6 |

**Which ties agree with one ratio everywhere (cold versus photon and baryon ripples below 9e-6)?** The baryon and entropy ties do so by
themselves. (Photon number is conserved only after electrons and positrons have annihilated.) The radiation and dark-energy ties do so only if the
switch follows the plasma's temperature to 9e-6 and 3e-6. A switch run by the clock's own time fails unless the clock is that well set, as
R541B found.

## The candidate (K1)

The clock's baryon-current coupling changes by Delta eps after the sphalerons stop (131.7 GeV). R541D had this coupling, constant and always on,
and made 4.3e6 times too many antibaryons; letting it change only after baryon number is conserved avoids that. As graded, friction on the clock
comes first and ends before the change.

**Read with the table:**
- **It covers the uniform universe only.** The allowed dates are temperatures of about 0.5 to 38 keV. The Sun's centre is at about 1.4 keV,
  burning white dwarfs at about 500 keV, supernova cores at about 30 MeV (textbook values). Where matter is hotter than the change, the coupling goes
  back to its early value and the energy steps by 5.07 GeV per baryon, against about 0.15 GeV of neutron-star binding [R]. With the date and width
  used here, the Sun's centre is off by 20 MeV per baryon, against about 0.004 MeV of gravity [R].
- **During the friction the clock's charge is negative and its squared sound speed is negative.** Ripples inside the horizon grow then, however
  strong the friction is. CMB scales are far outside the horizon at that time.
- **Friction is not needed** for the variant whose coupling comes on late and stays on (T6). That version has one new function, one tuned
  number, a date and width in windows, and one premise: radiation leads the clock from 30 MeV down. It keeps the vacuum problem listed below. The
  variant that is switched off again does need friction, since on plus off gives zero.

| test (mu_K 8.887e6 per Mpc), uniform universe | canonical | alt | line |
|---|---|---|---|
| start forgotten, starts from -1000 to +1000 times the baryons (not a physical range, see below) | 2e-14 | 2e-14 | 1 % |
| separate ripple left from an order-one start ripple, outside the horizon | 1.7e-14 | 1.7e-14 | 9e-6 |
| clock energy at nucleosynthesis (1 MeV) | 1.9e-21 of radiation | same | 0.067 |
| energy taken from the plasma by the change (upper limit; no heat if the change is reversible) | 3.3e-4 | 3.3e-4 | 1 % |
| 99 % in place by | z 6.3e6 | z 6.3e6 | z 1e5 |
| pressure at z 3400 | w = 5e-12 | same | 0.01 |
| tuned numbers | Delta eps only | Delta eps only | |

- **The start of 1000 times the baryons is unphysical.** At 131.7 GeV it carries 9e16 times the radiation's energy. The background used is then
  wrong, and the heat would bring the sphalerons back [R]. The row shows the algebra of forgetting, no more. T6 gives the physical range.
- **Dates.** Change between z 3.2e6 [R] and 1.6e8, so that it is done by z 2e6 at width 0.2 (the script's 2.0e6 is the centre). Friction off above
  z 7.3e7 for a 1 % remainder. At that edge its date and mu_K count as tuned (0.03 and 0.02 against 0.01); above z 1.05e8 they do not [R].
- **Stiffness.** The smallest mu_K with a window is 1.8e5 per Mpc [R], not the script's 1.2e5. It rests only on the plasma-energy line (P4), which is
  from memory and does not apply to a reversible change. Without that line, mu_K 2.512e4 has a window, z 1.6e5 to 1.2e6 [R]. Either way, **the
  record's galaxy limit is mu_K <= 79 per Mpc** (KD1, quoted in `fable52_push/MK2_exponential_dust_term/RESULT.md:105`), so the candidate passes only
  at a stiffness that limit rules out. That gap is form B's old one, not made here.
- **The line "in place by z 1e5" is too weak.** New dust copies the baryons' ripples inside the horizon, so structure is weakened on scales with k
  above 0.22 per Mpc for a change at z 1e5, and above 4.3 at 2e6. Published late-formation limits are near z of a few 1e6 (from memory, PROVISIONAL).

## Forms without a fitted ratio: 11 per footing, 0 hits

Printed before the comparison: one baryon rest energy, R = 1; radiation tie switched off by the stiffness, 17.9 / 202 / 3.8e3 for the three mu_K on
record; dark-energy tie, 1.4e-14 / 2.0e-14; dark-energy scale per photon, 0.0039 / 0.0043; stiffness or a0 as a mass per photon, below 1e-22;
friction alone, negative. The nearest is 3.3 times too high.

Only 10 of the 11 could hit, since friction alone is negative. Six of the 10 use mu_K, which has no settled value on record, so they are not truly
free of a new number: the radiation tie would give 5.41 at mu_K = 18 per Mpc [R].

**Chance of at least one hit:** counting R541D's 79 native energies for the coupling, which also had none within 1.2 %, it is **2.5 to 37 %**,
depending on the range assumed [R]. For this lane's list alone it is 0.3 to 6 %.

## Weak points of this word

- **Hot matter today flips a temperature switch back** (above). Afterwards the coupling is a harmless total derivative only where matter stays colder
  than the change.
- **The size cannot be fixed inside this action** while the coupling is an external function. Any ratio from 0 to about 57 passes with the same
  action and dates (upper end set by P4) [R]. Making the coupling a field moves the input into its potential; a periodic clock moves it into the
  period.
- The friction and the changing coupling are new functions of temperature, put in by hand. By the amendment's own question (no free number
  added), the answer is no.
- Matter touches the clock, which breaks the rule that matter sees only the metric.
- If the coupling stays on today, as the friction-free variant needs, the vacuum is only metastable against baryon-number violation (R541D's GD4). The
  variant released to zero avoids this, but it must switch on after 131.7 GeV and needs the friction.
- Not done: ripples inside the horizon, including their growth during the friction; a covariant form of the friction and its effect on the clock's
  frame; small-scale structure after a late change; a CMB run; any deeper origin of the coupling.
- The bounds P2 to P4 are indicative or from memory (PROVISIONAL).

## Open item (from the review)

Can the switch be the expansion of the clock's own slices instead of the temperature, with no friction? It depends on how evenly form B's slices
expand near a moving compact body, which has not been solved. If the slices rest in the CMB frame, the reviewer's rough estimate is that a neutron
star would fire this switch too and a white dwarf would be safe only for an early change.

What would turn this into an answer: a reason for 5.41 baryon rest energies per baryon. Nothing in form B supplies one.
