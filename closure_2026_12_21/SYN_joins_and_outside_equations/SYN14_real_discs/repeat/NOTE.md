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

## Second job: the live halo

Programs: `live.py` (round l = 1 response), `live2d.py` (same response with the real flat disc), `live_fit.py` (forecasts, mocks, fits; `fit.py` now has analytic gradients). SYN14R_N=10 selects the n = 10 reach, SYN14R_TRIM=1 leaves out the top 1 per cent of forecasts.

- **Equation**, disc at the origin, frame falling with a_sys along z: U = dPhi_halo + a_sys z = r w(r) cos(theta); lap U = 4 pi G (rho0'/Phi0') U; w regular at the centre, w = a_sys + B/r^3 outside. Phi0' = G [M_halo + M_disc](<r)/r^2. The density follows the given profile times 1/(1 + exp((r - R200)/(0.1 R200))).
- **Bend**: the halo pulls the ring at R by -(w(R) - a_sys), so the rings solve (K + nu^2) z = dA - w(R). Moving the halo's centre adds a constant to z, which the midline fit does not see; the balance of the total force therefore needs no extra step.
- **Check 1**, mean halo pull / (dA - a_sys): 0.9999 when averaged over the round disc the equation assumes. Averaged over flat rings the round equation gives 1.13 (slope 0.5) and 1.23 (slope 1): the round shortcut does not close there. With the flat disc kept (`live2d.py`) flat rings close to within 1.4 per cent for 98 per cent of the discs; a few cases failed and are left out.
- **Check 2**: a halo that only shifts returns the rigid bend (ratio 1.00000).
- **Second treatment** (flat_05, flat_1): flat disc, and the halo also answers to the rings' own displacements. The halo's shell-averaged density is held at the given profile; without that the relation rho(Phi) lets the halo drift to another state. Its bends are about 1.17 times those of the round route.
- The round route with the halo answering to the rings (`second route` in live.py) is not used: it mixes round and flat pulls and overshoots.
- **Correction to the first job**: with the better minimiser the rigid slope 0.5 mocks at A = 0 give scatter / stated error 1.09 (all), 1.16 (groups), 0.97 (lone). The earlier 0.77 came from the old minimiser stopping early. The rigid A is unchanged.
- **Weight of few discs**: in the live cases a handful of discs with very large forecasts make the likelihood error too small at A = 0. The flip error covers it. With the top 1 per cent out both errors agree with the mocks.
- Left out: discs whose |dA - a_sys| exceeds the largest pull G M(<r)/r^2 of the halo at rest, and those whose balance misses by more than 1 per cent (round) or 3 per cent (flat).
