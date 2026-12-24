# CRIT-035, Limit cycle, vacuum and push one Efimov step apart: DEAD
The inverse-square attraction the row starts from is not there: on its own halo a ripple of the calm charge is pushed back, so nothing repeats in steps.

**The chain, written out**
1. A wave in an attraction -L/r^2 changes character at L = 1/4 (for zero angular momentum): above it the solutions are r^(-1/2) cos(s0 ln r), s0 = sqrt(L - 1/4), and all repeats when lengths grow by exp(pi/s0). Textbook, from memory.
2. In the deep law g = v^2/r, so the calm charge has density rho_c = v^2/(4 pi G r^2). An inverse-square profile does exist. The *density* has it; the row needs it in the *net pull on a ripple*.
3. The row says that this strength exceeds 1/4. **This is where it breaks.**

**Why step 3 is false.** Three looks:
- *Ripple at rest.* The deep law's equation div(|g| g) = source, with a small extra r^s Y_l, gives 2 s^2 = l(l+1). s is always real: 1, 1.732, 2.449 for l = 1, 2, 3. Repeating steps need complex s.
- *Moving shell.* Move a shell of calm charge outwards by a little. Its own charge inside is unchanged, and the net force changes by dF/dr = (2 a0/r) [E - E(1 + E)] = -2 g^2/(a0 r). It is pushed back at every pull. The program finds the same by differences. Each shell swings at its own rate, with no ladder of steps.
- *A small lump on itself.* Along the flux gravity gives 1 and the push (1 + E)^2, so the net strength is 4 pi G rho_c r^2 [1 - (1 + E)^2]/sigma^2 < 0. The critical value is +1/4.

**Other tests**
- *Is a constant forbidden?* Only if the stepwise repeat is exact for the vacuum energy too. The row assumes that. In a flow, the vacuum energy has a free starting value, and only one choice of it repeats.
- *Quickest kill.* No pattern at other steps is known on the theory's page; clusters break the calm and leave ordinary cold matter there. The row fails before this.

**Repair, once.** Switch the push off and let the halo be warm (sigma^2 = v^2/2) under gravity alone. Then L = 4 pi G rho r^2/sigma^2 = 2, which is above 1/4, and s0 = sqrt(7)/2. This is the known wavy approach to the isothermal sphere (from memory). The step in radius is exp(2 pi/sqrt 7) = 10.749, checked by integration. But this is a halo without the push, so a0 is no longer in it. The step could be tied to a0 only by saying so:

| reading of "one step apart" | s | kappa canonical / alt |
|---|---|---|
| energy density goes as 1/r | 10.75 | 1.081 / 0.894 |
| as 1/r^2 | 115.5 | **0.330 / 0.273** |
| as 1/r^3 | 1,242 | 0.101 / 0.083 |
| as 1/r^4 | 13,350 | 0.031 / 0.025 |

0.330 is inside the window by choice: the power 2, exactly one step, no push, and s defined with 4 pi and not 8 pi. Four readings give four numbers. The repair does not hold with nothing chosen.

**The large number.** The step factor is pure and exact, but belongs to a different halo. In the theory's own halo it was never there.

**What carries the row.** The assumption that calm charge attracts itself by more than the critical amount, when in fact it repels itself.

Numbers: CRIT-035.py, CRIT-035.out.
