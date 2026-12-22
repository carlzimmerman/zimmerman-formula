# PKW4 CANDIDATES (committed alone, before any script of this lane)

Spec: `../FROZEN_CRITERIA.md`, row PKW4. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings
canonical / alt, never pooled. Not blind: section 2 of the frozen file, the quick looks and all of BLW5 were read. No number of this lane exists yet;
section 5 is pen and paper.

## 1. Form used

p = -s Lap(rho_s)/3, so c = p/rho_s. Extra energy = -2 pi G Int ds Int d3x W, W(rho, p) = rho^2 e(u) (p/rho)^m for p > 0, else 0. Both rho_s and p are linear in
the matter, so the second variation is the sum over windows of the 2 x 2 form W_rr dr^2 + 2 W_rp dr dp + W_pp dp^2. **S** = that sum over Newton's (form 2 dr^2).
Members: m = 3 (decides), m = 4 (beside), m = 0 (plain soft window, control). Uncut, and cut at sqrt(s) >= 24 pc.

**e(u)** is solved again, not taken from peak.py: the point-mass condition is a convolution in ln u, so a Mellin transform gives e(u) and its derivatives.

**Test on paper, to be proved in Lean:** with F(u) = u^(2-m) e(u), W is convex in (rho, p) jointly if and only if [1/F(u)]^(1/(m-1)) is concave. If so S >= 0 on **every**
background. Also c <= 1 for any matter of positive density (rho_s is a mixture of Gaussians).

## 2. Rows and lines

| row | asks | line |
|---|---|---|
| Q0 | e(u): law around a point mass by a direct sum; against peak.py | 1e-3 |
| Q1 | 1 + S > 0 at every wavelength: even medium, sheet (in-plane and vertical ripples), thread, core and surroundings of a lone lump, discs with SPARC-like numbers | needed by W3, W4 |
| Q2 | S >= 0 in the same places, and by the convexity test at every u from 1e-8 to 1e6 | needed by W1 |
| Q3 | energy bounded below at fixed mass, whatever the shape; still round gas ball stable | exact bound; second variation positive |
| Q4 | break-up of a disc: random speed needed to hold it, over the plain algebraic law's, for faint, solar and bright discs | ratio at most 1.25 (own line, set here) |
| Q5 | pull between two near bodies against their surroundings: short-wave S, and the uncut and cut pair | falls to zero with distance; under 1e-6 of Newton at 100 AU with the cut |
| Q6 | actions W1, W3, and W4 (post hoc in BLW5): BLW5's rows R1 to R9 with this law | BLW5's lines |

**Word**, for m = 3, per footing: best of W1 and W3 (W4 printed, does not decide). HEALTHY if every row holds with no premise beyond the law; HEALTHY AT A PRICE if it holds with named premises; else
FAILS AT the first row missed. Q2 missed bars W1 only. Q4 missed is FAILS AT Q4 (disc break-up).

MUTATE: the weight's power in the energy put to m = 1 with e solved for m = 3 (Q0 must break). MUTATE2: exponent of u in e steepened by 1 beyond u = 1 (convexity must break). Each must change the word, exit 1.
A second route for S: the energy itself summed on a grid for a rippled sheet, second difference, within 2 per cent of the formula.
Lean: the convexity criterion's algebra, c <= 1, S >= 0 from it, and that a steeper e breaks it; a twin that must fail.

## 3. Attacks planned

(a) in the actions the windows read Lap phi, the **contrast**, which can pass through zero while p > 0: then c has no bound and W blows up; (b) the even medium has S = 0 exactly, so W1's
clock wave has no ordinary small wave there; (c) threads breaking into beads, since the weight is 1 on a lump and 8/27 on a thread; (d) dense bodies, where e falls nearly as 1/u and convexity is marginal.

## 4. Simplicity

Said plainly in RESULT.md: what is put in by hand.

## 5. Hand estimates (disclosed)

- With e as u^(-a'), F = u^-(m-2+a'), convex iff a' <= 1. Deep a' = 1/2: safe. Dense a' -> 1: exactly marginal, the correction decides.
- m = 2 would keep a short-wave response growing as sqrt(k); m = 3 should fall as k^(-3/2).
- Discs: W_pp makes ripples pull harder than the smooth sheet; Q4 is the danger. Ratio 1.0 to 1.5.
- Expected: HEALTHY AT A PRICE 0.5; FAILS AT Q4 0.3; other 0.2.

Termination line: PKW4; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
