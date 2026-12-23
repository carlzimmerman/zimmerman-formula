# OPR10 result: loose cold dark energy pushes too. The friendly reading of the lone pairs is not form B's equation

2026-12-22, night. Criteria: `FROZEN_CRITERIA.md`, committed alone (cd92563c9e). **Not blind:** every number of KWH1, OPR8 and WGH1 was known, and the answer was expected (0.85). One program, one author; no second program yet. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle.

| | canonical | alt |
|---|---|---|
| **Word** | **LOOSE CHARGE PUSHES TOO** | **LOOSE CHARGE PUSHES TOO** |

## In plain words

Lone pairs of galaxies are the last objection to KWH1's whole halo. That objection would vanish (1.9 / 2.2 errors with light) if only the cold dark energy that rests in each galaxy's own halo pushed, while the rest lay loose, fell freely and pushed nothing.

**Form B's equation has no such loose cold dark energy.** The clock's field at every moment is fixed by where the cold dark energy is. The equation never asks whether it is held or falls. Cold dark energy that feels no push has one and the same density everywhere in its region (Lean). Such an even sea bends no light round a galaxy, so it cannot be the weight that lensing found in the pairs. Whatever is lumped enough to be weighed is lumped enough to push.

So what stays is KWH1's own word: ONLY STRAINED, 3.4 / 4.1 errors.

## 1. The equation

Xi = phi + chi_t + |grad chi|^2/2; the cold charge moves as dv/dt = -grad phi + grad Xi, so grad Xi is the push. Varying the action by phi gives rho_tau as minus the derivative of the clock's energy by Xi:

4 pi G rho_tau = div[F(Xi, grad Xi)] - V(Xi, grad Xi), up to one sign for all of it.

Plain clock: F = grad Xi/(1 + |grad Xi|/a0), V = mu^2 Xi. CLF3's term has other F and V of the same two arguments. No time derivative and no mark "held" stands in it. CLF1's blind report had the plain form and wrote that the charge falls freely only on scales longer than 1/mu; this lane adds the statement for every F and V, and the numbers for real halos.

## 2. Lean (`OPR10.lean`, `compile.txt`: exit 0; propext, Classical.choice, Quot.sound)

- `no_push_one_density`: grad Xi = 0 on a connected open region gives the same density at any two points there, for every F and every V.
- `uneven_charge_is_pushed`: where two densities differ, there is a push somewhere in the region.
- `no_stiffness_no_free_charge`: with no restoring part (mu = 0) there is no charge at all where nothing pushes.
- `shell_at_least_point`: in the linear regime a shell inside d pushes at least at the point rate (1 + mu d) exp(-mu d).
- `twin_free_charge_any_density_false`: the altered statement, that unpushed charge may have any density, is disproved.

"Divergence" stands in the proofs as any map that reads only the derivative of F at the point. That the equation follows from the action is read by hand here, not proved in Lean.

## 3. Numbers (`opr10_push.py`, `opr10_push.out`)

The cold dark energy of the simulated halos (ordinary profile, out to 6 virial radii, weights 5e11 to 5e12 Msun), put into the clock's equation with everything outside d included. p = push over the pull of the charge inside d. Example, 1e12 Msun at 5 per Mpc, canonical / alt:

| d, kpc | 50 | 100 | 200 | 350 | 500 |
|---|---|---|---|---|---|
| point rate (1 + mu d) exp(-mu d) | 0.97 | 0.91 | 0.74 | 0.48 | 0.29 |
| plain clock | 1.16 / 1.12 | 0.97 / 0.95 | 0.75 / 0.75 | 0.50 / 0.50 | 0.33 / 0.33 |
| CLF3's term, theta 0.5 | 1.27 / 1.23 | 1.16 / 1.13 | 0.94 / 0.93 | 0.64 / 0.63 | 0.41 / 0.40 |
| KWH1's frozen count | 1.00 | 1.00 | 0.89 | 0.61 / 0.60 | 0.37 |

- **Against the line of 0.8 of the point rate,** at 3.5 and 5 per Mpc and every weight and distance: least 1.007 / 1.004 (plain clock), 1.15 / 1.14 (term). At 2 and 6.3 the same holds.
- **The loose part alone** (charge beyond KWH1's best share, plain clock) also pushes, at 0.85 to 1.2 times the point rate, wherever it is more than 5 per cent of the halo inside d. It is weakest just outside the place where it begins, because the loose charge further out pushes back inward.
- **KWH1's frozen count is not too hard on this clock.** For the same halos the term's own equation pushes as hard or harder. Its softer row, (1 + mu d) exp(-mu d), on which canonical turns to OPEN AGAIN (2.65), is milder than the term's own equation everywhere here. The pairs were not counted again with these pushes, so KWH1's mark FRAGILE stays.

Checks: point charge to 9e-5; mu near 0 to 1e-7; two methods for the plain clock (Newton on a grid, and from outside inward) to 2e-4; half as many steps to 5e-4.

## What follows

- KWH1's test 2, first line (1.9 / 2.2), and OPR8's weak point 1 ("if only the held charge pushes, everything is allowed") are readings that form B's equation does not give.
- KWH1's other two lines stay: 3.4 / 4.1 if the weighed mass is cold charge, 4.9 / 5.5 if it is not there.
- No word of KWH1 or OPR8 moves.

## What it does not cover

- **Many streams at one place.** One clock has one velocity at each place. After streams cross, the equation says nothing. Loose cold dark energy that does not push would have to be of that kind, which is an ordinary cold halo and not this equation.
- **Response.** How a galaxy's own halo takes up the push (KWH1's and MGP1's share held / (1 + held)) was not touched.
- Halos are round and alone here; the pair's two fields do not simply add where they overlap (OPR8).
- A stiffness that changes with place by some new rule; the clock's own time in mu(tau), which adds terms of order v^2/c^2.

## Departures

1. The first run solved the term by the same grid method as the plain clock. It did not converge in any cell, and a check with a blank in it was printed as PASS. The check now fails on blanks. The term is solved from outside inward instead, and that method is tested on the plain clock against the first. No plain number changed.
2. "Half the step" in the criteria was done as twice the step against the main one.

Termination line: OPR10; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
