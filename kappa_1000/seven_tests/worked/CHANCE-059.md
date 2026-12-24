# CHANCE-059, A better vacuum takes over patch by patch: DEAD

The race between patches never comes to rest at any a0. If a resting place is put in by hand, kappa depends on the number of competing patches, which is free; the one number that expanding space suggests, a single patch, gives 2.5 to 5.0.

**The idea.** Patches of space copy themselves faster if they hold more vacuum energy. Chance hides very small advantages. So the energy of the push should climb until its advantage is lost in the noise, and stay there.

**The chain.**
1. A patch copies at the rate 3H, and H goes with the square root of the energy density.
2. An extra energy a0^2/(4 pi G) changes that rate by the share s = (1/2) a0^2/(4 pi G rho_DE c^2) = kappa^2/(8 pi).
3. Chance hides s when s x N is about one, for N patches: s = B/N.
4. So **kappa = sqrt(8 pi B/N)**.

The rule in step 3 is sound where it applies. It was checked by formula, by solving the equations and by random runs ([program](CHANCE-059.py), [output](CHANCE-059.out), A). "About one" is not a number, though: B is 1, 0.64, 0.5 or 0.25 by the way it is defined.

| N | 1 | 2 | 10 | 50 | 100 | 1000 |
|---|---|---|---|---|---|---|
| kappa, B = 1 | 5.01 | 3.54 | 1.59 | 0.71 | 0.50 | 0.16 |
| kappa, B = 0.25 | 2.51 | 1.77 | 0.79 | 0.35 | 0.25 | 0.08 |

kappa = 1/2 needs 100 patches for B = 1 and 25 for B = 0.25. Any N from 36 to 299 (B = 1) falls between 0.29 and 0.83. The large number of the first quick test is simply N, put in by hand.

**Where it breaks.**
- **No resting place.** Chance hides a small *step*, not a small *total*. Each further step up is worth as much as the last, so a climb that has begun goes on for ever, or a0 sinks to nothing if changes for the worse are common enough. On a ladder of a0 values the verdict is the same on every rung (C). If a step's worth shrinks as the total grows, there can be a resting place, but it depends on the size of a step and on how often changes go up or down: two more free numbers (D).
- **Nothing competes.** In space filled with dark energy patches lose contact, and none dies to make room for another. In such pure growth chance freezes early, and the faster kind always wins in the end: a kind that copies 1 per cent faster goes from 1 per cent to 99.6 per cent in 1000 copy times (E). There is no fixed N, and no threshold.
- **Empty space does not feel a0.** In this theory only calm charge makes the push. In an empty patch its energy is zero for every a0 (F). So a0 gives no advantage at all, and step 2 has nothing to stand on.
- **The constant wins instead.** The row says itself that the copy rate feels all vacuum energy. Then the race favours the largest plain constant and does not care about a0. The constant is not forbidden; it is what would be selected.

**Second reading.** If s is the worth of one change and not of the whole push energy, which is what the rule from genetics says, the balance fixes the smallest change that selection can see. It gives no value for a0.

**What carries the row:** a fixed number of patches that push each other out, in a space where patches cannot even meet.
