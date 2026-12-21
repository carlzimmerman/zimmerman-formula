# CONFIRMED-WITH-LIMITS (SHO13), CONFIRMED-WITH-LIMITS (SHO19)

SHO13's sign theorems are right and their premises match my own derivation. Its opening sentence is too wide. SHO19's theorems and its 0.756 / 0.626 are right.
**Its claim that a mechanism "must do all" ten conditions is refuted as worded: four are not necessary and two only in part.**
kappa = 1/2 stays FITTED. Information only.

## Part 1. SHO13

**Premises, compared one by one.** Mine are in `DERIVATION.md`, written first.

| premise | SHO13 | mine |
|---|---|---|
| dJ/dx = -2p, J(0) > 0 is positive dark energy | same | same, sign included |
| energy density of a uniform field | V + 2W | j + 2xp, the same thing; also checked by varying a lapse on a grid |
| pressures, trace | same | same |
| zero energy density, rising pull | V <= 0 | V = -2 Int x p' <= 0 |

**Where I differ**

1. **"Zero or negative" holds only after a subtraction.** Without removing the level pull, zero trace, zero mean pressure and zero Lagrangian all give V = plus infinity. They fail because the
   value is not finite, not because of the sign. SHO13's theorem names say "finite part"; its first sentence covers this only loosely.
2. **Gravitational field energy can reverse the sign.** At equal field, V + 2W is right. For a whole bound system compared with Newton at equal source, the excess is j + p^2, and its zero gives
   V = +2 Int p dy, plus infinity for a rising pull (Lean `equal_source_nonneg`). SHO13's "equal source" theorem is about this quantity with the level removed, where the sign is negative again.
3. **A natural zero is missing.** SHO13 treats a finite missing area, and the logarithm of the adopted law. Between them lie rising laws whose pull nears its level as x^-q with q < 1. Removing the level
   and the pure power, the same recipe, leaves **V = (q+1)^2 / (2q(1-q)), positive and finite, with no free scale**. For q = 1/2, V = 9/2 (Lean `rising_law_positive_part`).
   It fixes nothing: q is free. kappa = 0.45, 0.50, 0.63 need q = 0.984, 0.980, 0.968. The adopted law, q = 1, sits exactly on the pole.
   So "a healthy law cannot give a positive V" is false in general; "no kappa is selected" stands.
4. **Other positive values** need a p^2 term beyond the first: V <= (n-1) L^2 (Lean `admixture_bound`). n = 2 is SHO13's M1. kappa <= 0.63 then needs a level of at least 8 a0.
5. **The uniform field drops the largest term.** Around one solar mass the density 2 div p is of order 1e12 to 1e14 in the units of V. "Zero energy density at strong field" is therefore not a
   condition a real field can meet with any constant. SHO13 says the size was not computed; this is it. The density can also be negative in places in non-spherical fields, where its premise rho >= 0 fails.

Rebuilt: SHO13.lean and SHO19.lean exit 0 with the standard three axioms; both scripts reproduce their stored output.

## Part 2a. The ten conditions

| # | condition | necessary? | reason or counterexample |
|---|---|---|---|
| 1 | link between vacuum constant and a0 | NECESSARY | for the premises taken together. Not in one single condition: each can be tied to a third quantity (K617: both to one flux) |
| 2 | no free ratio | NECESSARY | pure logic. The theorem needs a rescaling by every factor; a family with a bounded range proves less. That each of the 136 "free ratio" rows has such a family was not shown |
| 3 | size, V = 50 to 114 | NECESSARY | by definition of the window, on canonical. Read on alt it is 34 to 78, which contains M3a's 44 |
| 4 | powers of pi cancel | NOT NECESSARY | needed only for exactly 1/2, and only if everything else is rational. No datum asks for exactly 1/2 |
| 5 | no hbar left | NOT NECESSARY | hbar as a power is fatal, inside a logarithm it is not: ln(Planck acceleration / a0) = 142 is of the right order |
| 6 | health | NECESSARY | health itself, yes. "The pull never falls" is proved for clocks and single carriers only; UNCLEAR beyond them |
| 7 | universal | NECESSARY for galaxy mass and surroundings | NOT for epoch: a condition set once in cosmic history gives one constant for all galaxies |
| 8 | an equation, not a bound | NOT NECESSARY | two bounds that close to less than the window, or a bound that the dynamics saturates, also fix it. A one-sided bound alone does not |
| 9 | one reading, not a menu | NOT NECESSARY | a rule for accepting a claim, not a property of nature. The 62 menu rows are undecided, not refuted |
| 10 | second prediction; equal fall | half | a second prediction is a rule of evidence, NOT NECESSARY. Equal fall of Sun and planets is NECESSARY, from data |

**The two central theorems** are correct and elementary. `zero_mode` says the clock's equation does not see the constant. SHO19's text says "no static equation"; that is too strong, since the static metric
equation does see it (the push Lambda c^2 r/3).

**M3a** recomputed on its own code path: s = 6.633, kappa 0.756 / 0.625 (0.6256 before rounding). The kernel is an input, as SHO19 says.

## Part 2b. The register sample

Seed 20261221, 40 rows, listed in `sho26.out`.

- **Wrong reason: 3 of 40 (7.5 percent;** 95 percent range about 2 to 20). K110: called a wrong value, but 0.557 is inside; it fell on a chosen radius. K200: called "no root"; the report finds a boundary, for
  another quantity called kappa. K458: called a wrong value; 1/2 was put in.
- **Doubtful: 5 more**, 20 percent in all (K192, K240, K699, K768, K789).
- Of the 10 rows read against the original report, 3 are wrong and 1 doubtful. The keyword rules read verdicts, and verdicts are shorter than reports.
- **A systematic fault:** all 209 rows of class "audit" are filed as "not an attempt". 37 of them state a closure, an obstruction or no selection. The count of 545 attempts is too low.

## Part 2c. The four "untried" regions, other words

| region | rows the search missed | effect |
|---|---|---|
| A, no added constant | "self-accelerating": K603, K605, K625 | the general idea was tried. Using the law's own function unchanged is new |
| B, exchange symmetry | none that acts on the vacuum constant (searched dual, inverse, reciprocal, mirror, swap, modular) | claim stands |
| C, observers | none | claim stands |
| D, linear lapse | nearest is K606 (constraint theory, no scale) | claim stands |

## Part 3

`REOPEN_LIST.md`: seven rows or groups to redo, three with a wrong reason that stay closed, and two closures redone here that stand.

## Limits

- Lean certifies conclusions from premises, not the premises: 6 statements, standard axioms; 4 wrong twins, each fails.
- I opened about 25 original reports, many of them only in part, not 848. Errors in rows far from the window were not looked for.
- "95 percent range" is SHO15's, not independently checked here, and SHO15 calls its error the low end.
- Counterexamples to conditions 5, 7 and 8 show that a door is not closed by logic. No working mechanism is offered.

## Files

`DERIVATION.md`, `sho26.py`, `sho26.out` (20 of 20, exit 0), `sho26_MUTATE.out` (sign flipped, exit 1), `SHO26.lean`, `SHO26_MUTATE.lean`, `compile.txt` (exit 0), `compile_MUTATE.txt` (exit 1),
`REOPEN_LIST.md`, `DEPARTURES.md`, helpers `sample.py`, `near.py`.
