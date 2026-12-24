# CRIT-055, third-order transition of a matrix model: DEAD
Laid on the model, the law breaks at g = a0, where galaxies are measured, and the model's empty side has no energy; moving the break away needs an offset put in by hand, and that offset then sets kappa.

Units: energy a0^2/(4 pi G), flux D = 4 pi G P/a0, pull E = g/a0. Program: `CRIT-055.py`.

**The model.** Z = integral over unitary N x N matrices of exp((N/lambda) Tr(U + U^+)), F = ln Z/N^2 for large N, t = 2/lambda:

    t > 1 (gap open, weak side)     F = t - (1/2) ln t - 3/4
    t < 1 (gap closed, strong side) F = t^2/4

F, F' and F'' join at t = 1; F''' jumps by -1. The formula was checked with exact determinants and with 200 eigenvalues put at rest.

**The law.** W(D) = -ln(1 - D) - D. Its partner is W*(E) = E D - W = E - ln(1 + E). Both have one form:

    s - ln s - 1,   with s = 1 - D for the energy, s = 1 + E for the partner
    2F(weak) = s - ln s - 1 + (ln 2 - 1/2),   s = 2t

The weight of the logarithm fixes the size of F, and that fixes s = 2t. Nothing is left to choose, and the break is at **s = 2**.

**Where the break falls.**
- Partner, the natural reading (ln Z is a function of the applied pull, and D = dW*/dE is the answer to it): s = 1 + E = 2, so **g = a0**. The law holds only for stronger pulls. Below it the closed side says D = (1 + E)/4.
- The energy itself, the row's own reading: s = 1 - D is never above 1, so the law would lie wholly on the closed side, where W is not the law's at all.

**May the law change there? No.** Below g = a0 the model gives g_N = (3g - a0)/4, which is negative for g < a0/3. At g = 0.1 a0 the law asks for g_N = 0.009 a0 and the model for -0.175 a0. Discs show such weak pulls round ordinary matter, and the push may let go only below 0.08 a0.

**Energy at zero push.** On the closed side D = s/4 and W = 2D^2 - D, so W(0) = 0: empty space on the strong side has no energy. If instead the law keeps its own zero, the closed side stands at ln 2 - 1/2 = 0.193 (kappa 8.07). So even the plain model gives two answers, neither of them useful.

**Repair, and what it costs.** The potential 2cos(theta) may carry a constant 2b; the common lattice form has b = -1. It adds 2bt to 2F. Then s = 2(1 + b)t and the break moves to g = (1 + 2b) a0. The law is safe down to 0.08 a0 if b <= -0.46. With the model's own zero (F = 0 at t = 0):

    W(0) = 2b^2                      for -1/2 <= b <= 0
    W(0) = 1/2 - ln(2 + 2b)          for -1 < b <= -1/2

| b | break at g/a0 | W(0) | kappa |
|---|---|---|---|
| 0 | 1.00 | 0 | none |
| -0.46 | 0.08 | 0.423 | 5.45 |
| -0.5 | 0 | 0.5 | 5.01 |
| -0.9 | not reached | 2.11 | 2.44 |
| toward -1 | not reached | grows without end | toward 0 |

So kappa follows b. The fitted value would need b within e^-50 of -1. For b < -1/2 the break lies at a pull below zero, so nothing ever reaches it and it fixes nothing.

**Other things chosen by hand.** (1) The volume of one matrix cell, which turns F into an energy density. (2) The zero of F: it comes from giving the group a total weight of 1, and any other weight adds a constant to the vacuum energy. That constant is not forbidden. (3) Nothing in the theory is a matrix.

**Not settled.** I did not prove that no other matrix potential has exactly this weak side. Any such model would still have to put its break below 0.08 a0, and its offset would be one more choice.

**What carries the row:** that the constant in the matrix potential is known beforehand, which nothing provides.
