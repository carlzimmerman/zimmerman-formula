# SYN14 blind repeat: second program

Written from the physics only; the first program, its outputs and SYN12's code were not opened. Information only; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Reach n = 8, halo slope 0.5, rigid halo.

Order: `common.py` (constants, lone-mass screen), `test_pull.py` (two-body check), `forecast.py` (dA, 48 depth draws per disc), `stiff.py` (disc stiffness), `pushshape.py` (evenness of the push), `bend.py` (dA to w1), `main_fit.py` (mocks, then the real fit), `signs.py`. The `.out` files hold the printed results.
The environment variable SYN14R_OUT names a folder for intermediate files (dA per draw; not kept here).

- **dA**: shell method about each galaxy (288 directions turned at random per shell, steps of 0.1 in ln r, out to 8 Mpc).
- **Screen**: the lone-mass equation has a solution that ends at a finite radius, 3.44 L, with L = (sqrt(G M/a0)/c)^(1/3), about 1.55 Mpc at 1e11 Msun; k(r/L) hardly depends on mass. Each mass uses L of the local summed mass (weight 1/(1+(d/1.5 Mpc)^4)). h = 0.674 and Om = 0.315 in c, as in the parent (NWT26); H0 = 70 for distances and depths.
- **Sign of the screen**: with eta falling to 0 far away and lap(eta) = div(W g), g pointing inward, "+ c eta" would strengthen g. The screening sign (grad eta = W grad phi, as in NWT26) was used.
- **Sign of w1**: the halo holds the outer rings more weakly, so they move farther along the push; w1 has the sign of dA along +v.
- **Stiffness**: Newton plus the law linearised about the disc's own field, on an (R, z) mesh; symmetric, and a shift of the whole disc costs nothing (0.2 per cent). Neighbours' effect on the stiffness left out.
- **Push**: taken as even over the disc. The mesh says it is slightly stronger in the middle, not weaker.
- **Midline fit**: least squares with weight = light (residuals times its square root). Weight = square root of light gives w1 9 per cent larger; light squared, 17 per cent smaller.

Checks: two-body force within 2 per cent of the exact value. Mocks return A = 0 and A = 1 within 0.03; at A = 0 the stated error is up to 1.3 times the scatter of the mocks (too large, not too small).

Results are in `real_canonical.out` and `real_alt.out`; per-disc values in `repeat_canonical.npz` and `repeat_alt.npz`. Not tried: a live halo, slope 1, n = 10, no reach limit, close neighbours out.
