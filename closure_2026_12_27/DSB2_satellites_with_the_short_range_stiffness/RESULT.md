# DSB2 result: FAILS AGAIN WITH THE STIFFNESS IN, both footings, not fragile. The ultra-faint satellites of the Milky Way move too fast for form B as its action is run, also with every systematic error of DSB1 counted

27 December 2026. Rules `FROZEN_CRITERIA.md` (5a3b1e3f80, alone, before the program) and `AMENDMENT_K3.md` (6d70c0efde, alone,
before any graded number). **Not blind**: RB2's and SYN17's numbers with measurement errors only were known. Information only;
adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt never pooled. Cold dark energy,
never a particle.

## What was wrong

DSB1 (10 November) is the blind program that graded the satellites with a full budget of systematic errors. It read NO POWER on
every class, and since then the record says that the satellites' fails do not stand. Its page lists, among the things not
checked: "No screening (L* = 0)". But the action of form B carries a short-range stiffness, L* = 25 pc, that takes the law's
extra pull away inside bodies of that size. The Solar System and the wide pairs of stars need it, and gate G6 passes on it at the
outer star clusters, which are as small as the ultra-faint satellites. So DSB1 graded a law that the theory does not have.

## The numbers

Measured minus forecast at the half-light radius, log10 of the pull, median [95 per cent], DSB1's own program, rows, budget and
seeds. Only the law's pull was replaced, by the action's static equation for a round body.

| class | no stiffness (DSB1) | **L* = 25 pc, graded** | word |
|---|---|---|---|
| **Milky Way ultra-faints (31 + 9 limits)**, canonical | +0.572 [-0.043, +1.173] | **+1.178 [+0.389, +2.050]** | **B FAILS HIGH** |
| alt | +0.542 [-0.087, +1.127] | **+1.177 [+0.379, +2.024]** | **B FAILS HIGH** |
| Milky Way classical (8) | +0.167 / +0.134 | +0.184 [-0.257, +0.635] / +0.153 [-0.295, +0.616] | NO POWER |
| bright Andromeda satellites (25 + 1) | +0.171 / +0.134 | +0.190 [-0.236, +0.641] / +0.160 [-0.259, +0.592] | NO POWER |
| Coma diffuse galaxies (9) | +0.258 / +0.227 | +0.258 [-0.670, +0.726] / +0.228 [-0.664, +0.691] | NO POWER |

**Every other way of reading the ultra-faints gives the same word**, on both footings:

| | canonical | alt |
|---|---|---|
| L* = 13.1 / 13.7 pc, the least that the outer star clusters allow for any of three star-mass priors (SYN17) | +0.877 [+0.159, +1.610] | +0.884 [+0.159, +1.609] |
| floor, 21.68 / 22.85 pc | +1.102 [+0.329, +1.945] | +1.127 [+0.342, +1.960] |
| 28.41 / 29.24 pc, the least without an outside pull | +1.255 [+0.444, +2.145] | +1.268 [+0.445, +2.145] |
| the nine upper limits at their edge | +1.286 [+0.492, +2.186] | +1.279 [+0.506, +2.214] |
| the nine upper limits left out | +1.189 [+0.394, +2.071] | +1.177 [+0.415, +2.015] |
| galaxies perhaps out of balance left out | +1.188 [+0.374, +2.007] | +1.172 [+0.398, +2.012] |
| weak tide | +1.164 [+0.396, +1.976] | +1.154 [+0.381, +1.976] |
| strong tide | +1.393 [+0.500, +2.419] | +1.373 [+0.466, +2.428] |

**How small would L* have to be?** (information) The fail comes back between 4 and 6 pc: at 4 pc the lower edge is -0.006 / -0.042,
at 6 pc +0.025 / +0.001. The least that SYN17 found for the outer star clusters is 13.1 / 13.7 pc. No L* on record serves both.

## In plain words

The ultra-faint satellites hold very few stars and are tens of parsecs across. Their stars move as if pulled about fifteen times
harder than form B says; the errors allow anything from two and a half times to a hundred. Without the stiffness the
miss was a factor of 3.7 and the errors reached down to none. The stiffness was put into the action to keep the Solar System and
the star clusters quiet. It also quiets satellites of the same size, and those are not quiet.

**So the sentence "the satellites' fails do not stand" is wrong for form B as its action is run.** For the brighter dwarfs, in the
Milky Way, Andromeda and Coma, it holds: there the test has no power.

## Checks

- **K1:** with L* = 0 DSB1's eight medians and intervals come back exactly (difference 0).
- **K2:** the solver written here against the record's own solver of the same equation, which shares no code with it: 4e-6 dex.
- **K3** (second half amended): table against direct solutions 2e-4 dex; against the closed law 2e-3; against the record's solver
  for four very light bodies 3e-4.
- **K4:** budget off, RB2's stored medians with the stiffness come back within 0.007 dex, SYN17's at 90 pc within 0.004.
- **Sabotage bites:** L* ten times too large puts the ultra-faints at +2.04 / +2.05 and fails two more classes; ten times too small
  gives DSB1's numbers back within 0.03.
- My guess before the run: ultra-faints FAIL 0.9, the others keep NO POWER 0.9. Both came out.

## Owned up to

- **The first run stopped** at K3 (`dsb2_FIRST_RUN_STOPPED_AT_K3.out`). My test was wrong, not the table; `AMENDMENT_K3.md` says how
  that was found. No graded number had been computed.
- The sentence that the satellites' fails "do not stand" was about to go into version 1.24 of the flagship paper, written by me the
  day before. An independent reader of the draft found the gap.
- The equation is for a round body at rest with no outside pull in the law, which is what form B's rules say. The widths of two of
  DSB1's error terms (orbit shapes, Coma membership) were kept as DSB1 computed them, without the stiffness.
- Rule 6 speaks of "the law's own halo" and does not spell out that the law carries the stiffness inside a satellite. If someone
  reads it without, DSB1's NO POWER stands; but then G6 has to be read without it too, and the star clusters fail.
- One program for the budget. No blind twin.

## What it means for the record

- The scorecard's row 35 (Milky Way ultra-faints, bright Andromeda dwarfs) read NO POWER by Carl's decision of 14 November, taken on
  DSB1 as it was. **Since 27 December it reads FAILS, by Carl's decision** (`CARLS_DECISION_2026-12-27_ROW_35_FAILS.md`). The word is that
  of the ultra-faints; the bright Andromeda dwarfs keep NO POWER.
- The scorecard's row 37 (Coma's diffuse galaxies, the Milky Way's classical dwarfs) read PASSES, although DSB1 has no power there, and
  neither has this lane. **Since 27 December it reads NO POWER, by Carl's decision** (`CARLS_DECISION_2026-12-27_ROW_37_NO_POWER.md`).
- The satellites are not on the gate card. No gate word moves.
- The three failures that closed the action on record as a complete theory (satellites among them) are another form of the theory;
  nothing here touches them.

Files: `dsb2.py`, `dsb2.out`, `dsb2.json`, `dsb2_MUTATE.out`, `dsb2_MUTATE.json`, `dsb2_FIRST_RUN_STOPPED_AT_K3.out`.

Termination line: DSB2; information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
