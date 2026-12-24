# DGT1 FROZEN CRITERIA: does the shape of real discs, put through the theory's full equation, make gas-rich discs turn slower?

2026-12-24. TEST lane of GPN1. Committed alone before any made-up galaxy was put through the solver. A calculation, not a new measurement: no speed of any galaxy is read.

## Question
GSH1's line widths and SWI2 used the law ring by ring (the simple form, g = gN/2 + sqrt(gN^2/4 + a0 gN), gN of a thin disc). The theory on record says, for a body of any shape, div[ mu(g/a0) g ] = -4 pi G rho_ordinary, mu(x) = x/(1+x) - 0.003. Hydrogen discs are wider than star discs. Does the difference of the two go with gas share x, and how strongly?

## Already known before writing
- **GSH1 has done part of this** (RESULT_A2.md, `gsh1_edge_after_field.out`): the quasi-linear form, thin layer, in 164 measured discs, gives log(V full / V simple) a slope on x of +0.001 at the last ring, -0.018 inside, +0.019 edge minus inside. That is the wrong sign. So I expect the last word below.
- Not done before: the line-width discs (ring at 1.10 hydrogen radii, GSH1's fixed layout factors 1.12 and 1.28); the width itself; the theory's own equation with its 0.003 in all discs; true thickness and flaring; the far field where companions are.
- Read before writing, no speeds: star disc length of GSH1's 164 fresh discs, log Rd = 0.424 + 0.310 (log M - 10.3) + 0.135 x (`dgt1_sizes.out`; SPARC +0.165 on x).
- Method tests passed (`dgt1_test.out`): round bodies to 0.0001 dex; Kuzmin discs, where the full equation has an exact answer, to 0.002 dex; planted slope -0.0176 comes back -0.0178, absent slope +0.0001.

## Discs
Ordinary mass 10^9.7, 10^10.3, 10^10.9; x = -0.4, 0, +0.4; gas/stars from GSH1's usual value plus x. Stars: exponential, length as above, half thickness Rd/8. Hydrogen: radius from log D = 0.506 log M_HI - 3.293, one solar mass per square parsec there, fall 0.2 radii outside, flat plateau inside, right total mass; half thickness 0.2 kpc; times 1.33. Last ring = 1.10 hydrogen radii. Inside = mean from Rd to half the last ring.

## The numbers
**S_edge** = slope on x of log(V full / V simple) at the last ring, own level per mass, mean of three masses. **S_diff** = the same for edge minus inside. Needed: S_edge = -0.062 +- 0.019 (line widths); S_diff = -0.072 +- 0.021 (fresh) and -0.050 +- 0.014 (SPARC). Companions, 30 to 300 kpc: needed about -0.059 +- 0.017; far outside, geometry should give 0 and cannot help.
Error of each: half the range over the rows below. Shares explained: S divided by the needed value.
Rivals beside it: halos by star mass meet all of these; the simple law gives 0 by construction.

## Words, per footing
- **GEOMETRY CARRIES THE DISCS' TREND:** S_edge at or below -0.024 and S_diff at or below -0.030 (both within 2 errors of the need).
- **CARRIES A PART:** not that, but one of them at least a quarter of the need (S_edge at or below -0.0155, or S_diff at or below -0.018) and the other not above +0.005.
- **TOO SMALL OR THE WRONG SIGN:** anything else.
- **CANNOT TELL:** a method test fails, or full and quasi-linear differ in S_edge or S_diff by more than 0.006.

**FRAGILE** if any row changes the word: r1 thin layers; r2 twice as thick; r3 flaring hydrogen, 0.15 kpc exp(r / 0.6 R_HI); r4 hydrogen fall 0.3; r5 fall 0.15; r6 a hole in the hydrogen; r7 star sizes that do not lean on x; r8, r9 star sizes 0.1 dex up, down; r10, r11 last ring at 0.7 and 1.4 of the usual.

Printed beside it, no vote: at 2.2 disc lengths; the line width W50 itself (tilt 60, 8 km/s of random motion); against GSH1's fixed layout; 30, 60, 100, 300 kpc.
Remark only: the outside pull of neighbours, which form B and the theory on record do not have (GSH1 has shown it is not the way out).

DGT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
