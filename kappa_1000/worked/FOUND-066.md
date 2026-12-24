# FOUND-066, averaging law with the open tide: DEAD
The tide condition does not contain a0, averaging over clumps turns the law into a plain linear one, and a constant in the energy passes through every step untouched.

Units: energy a0^2/(4 pi G), flux D = 4 pi G P/a0, pull E = g/a0. Program: `FOUND-066.py`.

**1. The tide.** Take a round cell of radius R with a clump of calm charge m (scaled so that its flux is m/r^2) in the middle and a uniform tide T:

    D(r) = m/r^2 + T r/3

GRAV-056 asks for zero push at the edge. E(D) = 0 only at D = 0, so

    T = -3m/R^3 = -(4 pi G/a0) x (mean density of calm charge)

W is not in it. In true units a0 drops out as well: the tide equals the mean cold density, whatever the law. That density falls as space expands, while the vacuum's does not. (Checked with three different laws.)

- *The theory has done this already.* Its push has div P = rho_c - <rho_c>, so an even background never enters the push, and no tide is left open there.
- *Second reading, zero mean stress of the push.* The trace 3W - 2ED is negative for every D > 0. Only the smooth medium meets it.
- *Third reading, a tide left over inside a lattice of cells.* Then the flux grows as T x from cell to cell, the mean energy grows with the size of the box, and at D = 1 no state of rest exists. There is no averaged law to speak of.

**2. The averaging step.** With no leftover tide the cell problem is well posed: div D(E0 + grad y) = clump - mean, with y periodic. The averaged energy is W_next(<D>) = <W>.

*No clumps:* W_next = W for any W and any constant. The smooth medium is not one fixed point but a whole family.

*One dimension, exact.* W_next(D) = mean of W(D + p), where p is the flux of the clumps, even on [-d/2, d/2]. Let each new level have clumps of the same relative strength, del = d/(largest flux), and rescale the largest flux to 1. The factor is B = 1 - del/2. Shapes that start with D^n come back times B^n:
- the constant comes back unchanged (n = 0);
- D^2 shrinks by B^2 each step;
- |D|^3, the term that makes the galaxy law, dies faster still.

So the law runs to a **linear** medium, W = C + A D^2. Seen in units of the shrinking a0^2, a constant added at the start grows without end (0.3 becomes 2,200 times the D^2 term after 40 steps). The row hoped that it would flow back.

The D^2 shape does carry a fixed companion, D^2 - del/(3(4 - del)). It is negative, it follows the clump strength del, and C is free on top of it. So it gives no number.

*Two dimensions, solved by program* (64 x 64, checked at 96 x 96; energy found two ways). 1 - D/E is the share of the pull owed to ordinary matter. In the galaxy law it must vanish as E does.

| clump strength | E = 0.003 | 0.03 | 0.3 |
|---|---|---|---|
| 0 (smooth) | 0.003 | 0.029 | 0.231 |
| 0.3 | 0.106 | 0.110 | 0.251 |
| 1.0 | 0.346 | 0.346 | 0.408 |
| 1.5 | 0.505 | 0.505 | 0.542 |

For weak pulls it stops at a constant: the averaged medium is linear there and flat rotation curves are gone. The energy at zero mean flux is that of the clumps (0.004, 0.055, 0.163) and simply follows their strength.

**3. Fixed points, and are they unique?** Found: the smooth medium, with any W and any constant, and linear media with a free constant. In one dimension this is exact for a fixed relative clump strength; in two dimensions one step was computed and shows the same loss of the law. Three dimensions were not run. But one part holds in any dimension and for any clumps: adding a constant to W does not move the state of least energy, so W + C always averages to W_next + C. That alone means averaging cannot pick the vacuum energy.

**The row's own kill has struck:** the only fixed point that keeps the law is the smooth medium, and the tide keeps the arbitrary cold density.

**What carries the row:** the hope that averaging acts on an additive constant. It does not.
