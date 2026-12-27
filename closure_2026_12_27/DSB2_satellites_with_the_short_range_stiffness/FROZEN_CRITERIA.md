# DSB2 frozen criteria: the satellites under DSB1's full error budget, with the action's short-range stiffness in the law

27 December 2026. Committed alone, before the program of this lane exists. Information only; adopts nothing; no gate word
moves; kappa = 1/2, 5.41 and L* FITTED; footings (canonical a0 9.3603e-11, alt 1.1312e-10) never pooled. Cold dark energy
is a gravitating field component, never a particle.

## Why

DSB1 (10 November 2026, blind) graded the satellites of the Milky Way and of Andromeda against form B with a full budget of
systematic errors and read NO POWER on every class. Its page says at the end: "No screening (L* = 0)". The action of form B
does carry a short-range stiffness (L* = 25 pc as run; floor 21.7 / 22.9 pc), and the Solar System and the wide pairs of
stars are passed only because of it. It weakens the law's extra pull inside systems of that size, and the ultra-faint
satellites are of that size. So DSB1 graded a law that the theory does not have. No page has run the budget with the
stiffness in.

## What I knew when writing this (not blind)

- DSB1's intervals. Ultra-faints +0.572 [-0.043, +1.173] / +0.542 [-0.087, +1.127] dex, bright Andromeda satellites
  +0.171 [-0.245, +0.609] / +0.134 [-0.271, +0.547], Milky Way classical +0.167 [-0.264, +0.596] / +0.134 [-0.305, +0.570],
  Coma +0.258 [-0.670, +0.726] / +0.227 [-0.664, +0.691].
- RB2 and SYN17, with the stiffness in but measurement errors only: ultra-faints +1.08 / +1.09 at the floor, +1.13 / +1.12 at
  24 pc, FAILS HIGH; the other classes move by 0.02 dex or less.
- My guess before any number of this lane: the ultra-faints read B FAILS HIGH on both footings (0.9); every other class
  keeps NO POWER (0.9).

## What is run

DSB1's own program (`closure_2026_11_10/DSB1_dwarf_systematics_blind/dsb1.py`, amended reading), read as text and not
changed on disk: same rows, same upper-limit rule (drawn uniform below the limit), same eighteen error terms with the same
sizes, same seeds, 4,000 draws, same statistic, same edge of the halo (its primary reading), same label rule and same power
line (0.30 dex at 0.8). One thing changes: the pull of the law at the half-light radius, and in the rule for the halo's
edge, comes from the action's static equation for a round Plummer body,

    (L^2/2) (p'' + 2 p'/r - 2 p/r^2) = p^2/(1 - p) - g_N,   L = L*/R_h,   g = g_N + p,

which gives back the law for L* = 0. Each draw uses its own size and distance in L. The widths that DSB1 computed on its own
prediction (anisotropy T13, Coma membership T11) are kept as they are, so that the budget is the same.

**Graded:** L* = 25 pc, the value the action is run with. **Reported beside it:** the floor 21.68 / 22.85 pc; 13.1 / 13.7 pc,
the least that SYN17 found over its three star-mass priors; 28.41 / 29.24 pc, the least without an outside pull; and, for the
ultra-faints at 25 pc, the upper-limit rows fixed at their limits or dropped, the flagged rows dropped, and the weak and
strong tides.

## Known answers (all must pass, else no word)

- **K1.** L* = 0 through the same code path as DSB1: its eight stored medians and intervals come back to 1e-9.
- **K2.** The solver of this lane (Newton steps on a tridiagonal grid) against the record's own solver of the same equation
  (D10's `iso_1d`, in RB2's folder), at 24 random points of size and mass: g at the half-light radius within 0.002 dex.
- **K3.** The table used in the draws against direct solutions at 200 random points: within 0.003 dex; and at L = 0.01 against
  the closed law within 0.003 dex.
- **K4.** Budget off, RB2's own convention, at its floor: its "screened" medians come back within 0.03 dex for ultra-faints,
  Milky Way classical, bright Andromeda satellites, and at 90 pc SYN17's +1.892 / +1.895 for the ultra-faints within 0.05.

## Sabotage (a separate run; must bite)

- **S1.** L* ten times too large: the ultra-faint median must rise by more than 0.4 dex, and at least one more class must fail.
- **S2.** L* ten times too small: the ultra-faint median must come back to within 0.03 dex of DSB1's.

## Words

Per class and footing DSB1's own: B FAILS HIGH / B FAILS LOW / NO POWER / B CONSISTENT. The word of the lane is that of the
ultra-faints: **FAILS AGAIN WITH THE STIFFNESS IN** if they read B FAILS HIGH at 25 pc on both footings; **STILL NO POWER** if
their interval holds zero on both; **SPLIT** otherwise. **FRAGILE** is added if any of the reported rows for the ultra-faints
turns the word on that footing.

## What follows for the papers, fixed now

If FAILS AGAIN, no page may say any longer that the satellites' failures "do not stand": the ultra-faints fail the theory as
its action is run, the other classes have no power, and the words say so. If STILL NO POWER, the sentence may stay, with this
lane named. Whatever comes out, the satellites are not on the gate card and no gate word moves.

Termination line: DSB2 frozen; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
