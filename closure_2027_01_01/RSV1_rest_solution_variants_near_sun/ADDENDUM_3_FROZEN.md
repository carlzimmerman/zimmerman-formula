# RSV1 addendum 3 (frozen, committed alone before its program is run): does a sharper interpolating function (by hand) help once the rotation speed at the Sun is held?

2027-01-01. Written after the frozen pass (SHAPE ROBUST on both footings, commit 2833f23ab7) was seen. There the sharper
functions mu = x/(1+x^n)^(1/n), n >= 2, were the only ones to reach the measured Phi400, but at the baryons' own masses,
which under the record's function already give v_c(R0) = 215.7 / 220.9 km/s only, and under a sharper function give less.
The writer's estimate (declared): at a fixed rotation speed the law's boost near the plane follows the baryons, so Phi400
is close to (Phi400 of the baryons) / (radial Newtonian pull) times the measured radial pull, whatever mu is; a sharper mu
then helps little once v_c(R0) is held. This addendum tests that. Every case here is class H (POSTULATED): another
function W in the action. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings
never pooled. Cold dark energy, never a particle.

## The search (frozen)

ODF1's solver, AQUAL, f = 1, 4000 kpc; mu_n(x) = x/(1+x^n)^(1/n) - 0.003 min(1, (x/0.08)^2), n in {1 (the record), 2, 5};
McMillan's row with its layers or the page's B2 layers; both stellar discs times s in {0.85, 1.0, 1.15, 1.3}. For each n and
layer set, Phi400 and v_c(R0) are interpolated linearly in s to v_c(R0) = 229 km/s (Eilers et al. 2019), when 229 lies inside
the scanned range, and the baryon surface density within 1.1 kpc at that s is printed.

## Words (per footing; information, class H)

- **BY HAND IT WORKS** if some n and layer set give, at v_c(R0) = 229, Phi400 <= 313.8 and surface density within 40.3 to
  53.9 Msun/pc^2. Its cost is named: the law of galaxies on record changes (the function in the action is not the record's).
- **BY HAND ONLY W-B** with 335.3 in place of 313.8.
- **NOT EVEN BY HAND** otherwise.

Known answer: n = 1, McMillan layers, s = 1 gives 460.0 / 482.9 within 0.2 %. Sabotage S-C1: the interpolation done in
Phi400 against s with v_c swapped for Phi400 must give a different number (printed).

Program `rsv1_addendum3.py`, outputs `rsv1_addendum3.out`, `rsv1_addendum3.json`.
