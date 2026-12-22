**NEEDS ONE INPUT / NEEDS ONE INPUT (canonical / alt).** The input: 5.07 GeV of charge handed to the clock per baryon, which is 5.41 / 5.412
baryon rest energies. This is 5.41 in another form. **It is not derived.** UNREVIEWED.

# NWT16 RESULT: what could set the amount 5.41?

Criteria `CANDIDATES.md` (5ec2b7b0d5, committed alone first). Script `nwt16.py` exit 0; with the drag removed exit 1 and the word becomes
NO SELECTION on both footings. `NWT16.lean` exit 0, no unproved step; the twin fails on all three statements. Information only: adopts nothing,
moves no gate word (G0b stays as it is). kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

## In plain words

There is 5.41 times as much cold dark energy as ordinary matter, and form B takes that number as a starting value. I asked what it would take for
nature to set it by itself. Two things are needed: something that wipes out whatever the universe started with, and something that then writes in
the right amount. The first is easy, since a kind of friction in the first instant does it. The second is the hard part. The only recipe found that
passes the simple checks gives the field a fixed amount for every atom of ordinary matter, so the ratio is automatically the same everywhere. But
the size of that gift, 5.41 atoms' worth of energy per atom, still has to be put in by hand. So we now know how the amount could be set, and why it
would be the same everywhere, but not why it is 5.41.

## What any mechanism needs

| statement | status |
|---|---|
| T1. A source that does not read the amount never forgets the start. A drag forgets it as exp(-D). About 10 e-folds of drag bring a start of 1000 times the baryons below 1 % | Lean |
| T2. The amount left does not depend on the switch-off date exactly when it is tied to something that is itself conserved: baryons or photons. A tie to radiation or the expansion rate (power -1) or to dark energy (power +3) needs a date as well | Lean, sympy |
| T3. An equal share with radiation at switch-off means switch-off at equality, too late for the CMB. At z 1e5 the share must be 0.029 or less, at 1e9 it must be 3e-6. So a radiation tie needs a small number from somewhere | Lean, script |
| T4. Friction that only dissipates drives the clock to a negative amount. It wipes the start, but alone never leaves positive dust | Lean |
| T5. If the clock's coupling to the baryon current changes by Delta eps while the shift symmetry is exact, the clock is left with \|Delta eps\| per baryon, whatever the shape or date of the change. Every ratio can be reached this way, so none is selected | Lean |

**Which ties agree with one ratio everywhere (cold versus photon and baryon ripples below 9e-6)?** The baryon and photon-number ties do so by
themselves. The radiation and dark-energy ties do so only if the switch follows the plasma's temperature to 9e-6 and 3e-6. A switch run by the
clock's own time fails unless the clock is that well set, as R541B found.

## The candidate that passes (K1)

Friction on the clock after the sphalerons stop (131.7 GeV); it ends. Later the baryon-current coupling changes by Delta eps. R541D had this
coupling, constant and always on, and made 4.3e6 times too many antibaryons. Letting it change only after baryon number is conserved avoids that.

| test (mu_K 8.887e6 per Mpc) | canonical | alt | line |
|---|---|---|---|
| start forgotten, starts from -1000 to +1000 times the baryons | 2e-14 | 2e-14 | 1 % |
| separate ripple left from an order-one start ripple | 1.7e-14 | 1.7e-14 | 9e-6 |
| clock energy at nucleosynthesis (1 MeV) | 1.9e-21 of radiation | same | 0.067 |
| energy taken from the plasma by the change | 3.3e-4 | 3.3e-4 | 1 % |
| 99 % in place by | z 6.3e6 | z 6.3e6 | z 1e5 |
| pressure at z 3400 | w = 5e-12 | same | 0.01 |
| tuned numbers | Delta eps only | Delta eps only | |

Room for the dates: friction off above z 7.3e7, change between z 2.0e6 and 1.6e8. It works only for a stiffness mu_K of 1.2e5 per Mpc or more.

## Forms without a new number: 11 per footing, 0 hits

Printed before the comparison: one baryon rest energy, R = 1; radiation tie switched off by the stiffness, 17.9 / 202 / 3.8e3 for the three mu_K on
record; dark-energy tie, 1.4e-14 / 2.0e-14; dark-energy scale per photon, 0.0039 / 0.0043; stiffness or a0 as a mass per photon, below 1e-22;
friction alone, negative. The nearest is 3.3 times too high. The chance of at least one hit from 11 tries is 0.3 % to 6 %, depending on the range
assumed. R541D's 79 native energies for the coupling also had none within 1.2 %.

## Weak points of this word

- The friction and the changing coupling are two new functions of temperature, put in by hand. Only one number is tuned, but the model gains
  ingredients. By the amendment's own question (no free number added), the answer is no.
- Matter touches the clock early on, which breaks the rule that matter sees only the metric. It ends, or becomes a total derivative, afterwards.
- If the coupling stays on today, the vacuum is only metastable against baryon-number violation (R541D's GD4). The variant that is released to zero
  avoids this, but it must switch on after 131.7 GeV and be present during the friction.
- Not done: ripples inside the horizon during the change (scales below about 1.5 Mpc for a change at z 2e6), a covariant form of the friction and
  its effect on the clock's frame, the heat made when the start is large, a CMB run, and any particle-level origin of the coupling.
- The bounds P2 to P4 are indicative or from memory (PROVISIONAL).

What would turn this into an answer: a reason for 5.41 baryon rest energies per baryon. Nothing in form B supplies one.
