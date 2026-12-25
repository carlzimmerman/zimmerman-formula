# RSG1 amendment A1: known answer (c) cannot hold, and what stands in its place

2026-12-25. Committed alone, before any run on 16 or 24 cells with a smooth start, before any whole-galaxy run, and before the second worker has answered. Seen so far: three smooth starts on 8 cells (two with lam as it is, one control) and one set of rough starts on 16. The [page](FROZEN_CRITERIA.md) stays as it is.

**What was wrong.** Known answer (c) asks that the time to the end be the same on 16 and 24 cells within 5 per cent. I had thought of a smooth ripple as something a fine enough grid follows. By hand: a ripple of size e makes overtones, the m-th of size about e^m, and the m-th grows m^2 times as fast. After a time t it stands at (e exp(m t))^m. That is large as soon as t passes ln(1/e)/m, so **the finer the ripples that are allowed, the sooner the end, without a limit.** The equations are of the kind of a heat equation run backwards. Agreement between two grids would have been a sign of a fault.

**What is done instead.**

- **(c) is run as written and will be reported as missed,** with the times on 8, 16 and 24 cells. Expected now: they fall, roughly as 1/n.
- **(c'), new: the end must not hang on how space is cut.** At 0.3 a0, 0 and 45 degrees, the same start is run in three ways with the same shortest ripple: cells with N^2 as a product (the page's way), cells with N^2 as a mean of squares, and pure waves (Fourier, derivatives exact, waves above the shortest left out). All three must end by (i) or (ii), none may settle.
- **(a) small ripples:** the first growth is read from a start of 1e-12 and not of 1e-2, where overtones already take part.
- Section 5: times are compared with the second worker's at the same shortest ripple, if there is one.

**The word** is given by the page's section 6 with (c') in the place of (c), and the result page says so in its first lines. Claim B needs no grid: it holds for smooth ripples as well, and it alone forbids ringing and standing still. What the grid adds is the end in a finite time.

Termination line: RSG1 A1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
