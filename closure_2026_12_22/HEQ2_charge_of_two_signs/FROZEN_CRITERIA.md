# HEQ2 criteria: can a conserved charge with signs give every halo its own push? Committed alone, before any proof is run

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No number of a footing enters: a0 is any positive number, so the words hold on canonical and on alt, each by itself. Cold dark energy, never a particle.
**Not blind:** the argument was done by hand first and I expect SHUT.

## Why

SYN25 has an equation that keeps the law: form B's own push, acting only inside one halo. Two of its parts are put in by hand. One is that each halo has a push of its own while loose cold dark energy has none. OPR10 shows that form B's one clock cannot do that. The nearest honest repair is a push field that sees a **signed** charge: matter at large is a mix of both signs, so it pushes nothing, and each halo is of one sign. This lane asks if that can work. A search of the record found no lane on it (nearest: WV1's neutral halo, MBS1's route B).

## The equation

Kinds i = 1..N of cold dark energy, density rho_i, charge n_i of size one, plus or minus, or a direction in an inner space. Each amount is conserved.

    div[ grad Xi / (1 + |grad Xi|/a0) ] = 4 pi G sum n_i rho_i
    dv_i/dt = - grad Phi + n_i . grad Xi,      Lap Phi = 4 pi G (rho_ordinary + sum rho_i)

The **share** f of a region is the size of the mean charge per mass: 1 for one sign, 0 for an even mix.

## Statements to be proved in Lean (`HEQ2.lean`)

- **T1 `one_kind`.** Two kinds at rest at one place with a pull that is not zero have the same charge (signs).
- **T2 `law_needs_full_share`.** For a round halo of share f > 0 at rest, the law g^2 = g_b (a0 + g) at every pull holds if and only if f = 1.
- **T3 `share_growth`.** In the matter age an unevenness t^p of a medium with share f grows with p^2 + p/3 = (2/3)(1 - f^2); at f = 1 no p is above zero.
- **T4 `charge_mode_swings`.** In a mix that starts even, the difference between the two signs, D'' + 2 H D' + w D = 0 with w falling as density, keeps D^2 + D'^2/w from growing, for any expansion H >= 0.
- **T5 `all_alike`.** A halo made of N pieces of charge size one has share 1 only if all N charges are the same (any inner space).
- **T6 `smaller_first`.** If a contact attraction between like charges is added (rate^2 = c^2 k^2 - W^2), then where a region can separate, every smaller one separates faster.
- A file of altered statements must be refused; at least two of them proved false.

## Words

- **SHUT**: all six accepted as stated, only Lean's three axioms, and a second reader agrees that together they say: such a charge cannot make halos that sit on the law out of matter that first falls together as the sky needs.
- **NOT SHOWN**: anything less. The page then says which step is missing.

The joining argument, fixed now: a region gathers on time only if its share is small (T3); it sits on the law only if its share is 1 (T1, T2, T5); the share of a region is conserved, and separation of the signs dies out instead of growing (T4) or happens first in the smallest pieces (T6), whose signs then differ from piece to piece (T5).

## What SHUT would not cover

A push whose strength depends on the state of the matter (OPR7, KWH1, SYN25's own rule). Charge that is not conserved. Patches of one sign laid down at the start with exactly the size of each later halo: that is a number per halo, which is what G0b asks to avoid. Strong stirring that throws out one sign only.
