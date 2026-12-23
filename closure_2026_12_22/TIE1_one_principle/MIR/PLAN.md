# TIE1-MIR plan: mirror energy

Written before the program. **Not blind.** The literature, the register rows and most of the numbers below were read or worked out by hand first.

Principle (P0): nature is symmetric under turning energy into minus energy; that forbids any vacuum energy; gravity alone breaks the symmetry a little, and this one small leftover shows up twice, as the dark energy and as the pull a0.

## Premises
- M1. One metric, visible matter with +L, mirror matter with -L, the same metric for both (Kaplan and Sundrum 2005). Matter's vacuum energy cancels. Gravity breaks the symmetry; its waves are cut at a wave number mu.
- M2. Two metrics, one matter each (Milgrom 2009), with the swap g <-> g-hat either even (I -> I, alpha = beta = 1) or odd (I -> -I, alpha = -beta).
- M3. Units as in the brief: V = Lambda c^4/a0^2, kappa^2 = 8 pi/V. G is Newton's in both classes.

## What is new here
SHO21 A6 has only the exact symmetry in one metric. K026 to K030, K059, K249 and K493 have the BIMOND vacuum term and its freedom. QLR1 (K852) has loop counting without a cut-off.
New: the leftover with its factors, loop counting with a cut-off, what the odd swap forbids and allows, and whether health sees M(0).

## Choices named in advance
- Regulators for the zero-point sum: sharp, Gaussian exp(-k^2/mu^2), exponential exp(-k/mu), all in momentum; and the family exp(-(k/mu)^p) for the claim about freedom.
- Pull made from the same waves: a0 = sqrt(8 pi G) times the mean square wave amplitude (the only first-order object of the right size; no field equation gives it, a posit).
- Second reading: a0 is the pull whose field energy a0^2/(8 pi G) equals the leftover.
- Two-metric conditions on M(0): both vacua flat; both de Sitter; no ghosts; no constant in strong fields, M(infinity) = 0; the two ends opposite, M(0) = -M(infinity).
- Kernels: form B, and the exponential (RAR) one as in K026.

## Hand guess
Cut-off and hbar cancel only at the classical order. NO SELECTION on both footings, 0.9. Known by hand before the program: 1.391 (K026), 5.01, and that the exponential regulator lands on 0.461 by accident.

## Program
`mir.py`, PASS/FAIL, exit 0; `MIR_MUTATE=1` must fail and exit 1.
