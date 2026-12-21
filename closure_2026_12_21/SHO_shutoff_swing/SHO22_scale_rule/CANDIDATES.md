# SHO22 round 1: candidates, written before sho22.py was run

Units a0 = 1. x total pull, y = x - p Newtonian pull, p = x/(1+x). U(x) = Int_0^x p = x - ln(1+x). W(x) = V + x^2 - 2U.
W(P) = -P - ln(1-P). kappa = sqrt(8 pi / V); the window 0.47 to 0.71 needs V = 50 to 114.

**Not blind.** The target is known. Several sums below have closed forms that were seen by hand while the list was being written, and all
looked like numbers of order 1, so a MISS is expected. The list is of what is natural to drop, not of what comes near the target.

The step. One application of the law sends x to p(x). Repeated: x_n = x/(1+nx). Largest start: x = infinity, then x_n = 1/n (n = 1, 2, ...).
Scale step: 2x -> p(x), that is x -> x/(2+x). From infinity: 1/(2^n - 1).

## A. The constant

| id | what is dropped at each step | V |
|---|---|---|
| A1 | nothing (homogeneous rule W(2x) = a W(x) + b W(p(x)) + g, g(0) = 0) | expected free or zero; to be proved |
| A2 | the pull's energy at each repeat, 2U(x_n), start at infinity | Sum_{n>=1} 2U(1/n) |
| A3 | the field energy at each repeat, x_n^2 | Sum_{n>=1} 1/n^2 |
| A4 | the medium's energy at each repeat, 2W(P_n), first finite term n = 2 | Sum_{n>=2} 2W(1/n) |
| A5 | the energy lost between repeats, x_n^2 - x_(n+1)^2 | telescopes |
| A6 | scale step, energy weight 4 per step, the part of the pull's energy that is not carried over: g(y) = 2U(y) - 4*2U(y/(2+y)) | Sum over y_n = 1/(2^n - 1), n >= 1, weight 4^n |
| A7 | nothing dropped, constant fixed by "no constant term at strong field" in x^2 - 2x + 2 ln x + V | to be read off |

## B. The medium

| id | system | premises | independent of the answer? |
|---|---|---|---|
| B1 | n equal layers in series, each obeying p | layer law = p | no: puts the law in |
| B2 | many thin layers, each of ANY law q(x) = x - x^2 + O(x^3) | many layers; first loss quadratic; what comes out is the extra pull | yes, if the theorem holds: the shape would be an output |
| B3 | hierarchy of cells, scale step 2x -> p(x) | the step | no, unless the cells have a law of their own (then B2) |
| B4 | counter with dead time, outputs in a chain | rate out = x/(1+x) for one counter | test: does a chain of real counters obey p(p(x))? |
| B5 | walk or queue: one server that turns arrivals away; diffusion through a slab | carried load x/(1+x); resistances add | expected restatement of SHO14 C2, C7d |
| B6 | freely moving matter: its expansion rate obeys dx/dt = -x^2 by geometry | pull = c times an expansion rate; one fixed time T, a0 = c/T | the quadratic loss is independent; the identification is not |
| B7 | pairs that meet and merge, dN/dt = -N^2 | pull = density of units; fixed time | the quadratic loss is independent |
| B8 | a coupling that runs logarithmically, dg/dl = -g^2 | pull = coupling; fixed range of scales | the quadratic loss is independent |

Kappa trials in B, fixed here: B6 with T = 1/H (H of the dark energy alone, H^2 = V/3 in these units), giving V = 3. This repeats SHO19 M5 (a0 = cH).
Loss tied to V: see round 2.
Further predictions to state for each medium: how a0 depends on depth or time; the speed-mass slope if the loss has another power.
