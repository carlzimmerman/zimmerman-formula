# NWT11 RESULT: FAILS AT step 3 (canonical); FAILS AT step 3 (alt). UNREVIEWED

Berwald-Finsler geometry does not give the galaxy law. Wherever there is a pull and steady circular orbits, a round, stationary Berwald
geometry is an ordinary metric, so its "own light cone" is an ordinary metric's light cone. Its field equation then gives Newton's pull
outside matter, with no a0. Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## In plain words

In Finsler geometry the length of a short step may depend on the direction and speed of the step, not only on where it is taken. The hope was
that this extra freedom could make slow stars feel a stronger pull at the edge of a galaxy and bend light by the same amount. In the Berwald
kind, all freely falling things share one set of rules for "going straight". We asked which such geometries let a star circle a round
galaxy at a steady speed. The answer is only the ordinary ones, those of Einstein's theory. The exceptions either are strongly curved where
space is known to be nearly flat, or make every orbit speed up or slow down at least twice as fast as the star goes round. With the extra
freedom gone, the equations give ordinary gravity from the visible matter alone: too weak a pull, and too little bending of light.

## The equations that carry it

L is the squared length, constant under parallel transport. Notation as in `CANDIDATES.md`; Xi(z) = L/t'^2, z = v/t'^2,
v = c r'^2 + 2 b t' r' - w^2, b = k8/k10, c = k9/k10. Stationarity requires, for every r'/t':

    Xi' [c (k6 - k8) + b k2] = 0
    k2 Xi + Xi' [c k4 + b (k6 + k1 - 2 k8) - k2 z] = 0

- k2 not 0: Xi = K (z - z0), so L is quadratic: a metric.
- k2 = 0, exception E1: k9 = 0, and the sphere-plane curvature is a14 = 1, where a weak field has about 1e-6.
- k2 = 0, exception E2: k6 = k8 and k4 k9 = -k8 (k1 - k8). Then (1 - a14) Omega^2 <= d^2/4, with d = d ln Omega/dt. With a14 near 0 the
  orbital rate changes at a rate of at least 2 Omega: a factor of e^(4 pi), about 3e5, in one turn.

So the positive-definite obstacle (Szabo's theorem) fails in general for Lorentzian signature, as arXiv:2212.08603 says, but what survives has
no steady orbits. This uses no field equation and no assumption on the source, and it does not assume time-reversal symmetry.

## Steps

| step | outcome |
|---|---|
| 0 record check | not done before; FPP2 lists it as not covered |
| 1 field equation | action-based Finsler equation (arXiv:1812.11161) |
| 2 obstacle | proved as above; own light cone = a metric's light cone |
| 3 the law | **FAILS.** 3 r_ij - g_ij r = 0 gives r_ij = 0, hence A = 1 - 2m/r. The law needs div g > 0 in empty space. It can only be put in by hand, as a source or a free function |
| 4 light (information) | light and orbits see the same mass, but it is the baryons' mass |
| 5 | not run |

Pull of the geometry over the law's pull. M_lens/M_dyn, with M_dyn the law's mass, has the same values:

| M (Msun), r (kpc) | 10 | 30 | 100 | 300 |
|---|---|---|---|---|
| 1e10 canonical | 0.319 | 0.121 | 0.038 | 0.013 |
| 1e11 canonical | 0.685 | 0.332 | 0.115 | 0.040 |
| 1e10 alt | 0.295 | 0.110 | 0.035 | 0.012 |
| 1e11 alt | 0.653 | 0.308 | 0.105 | 0.036 |

## The published velocity-function version

The record says the published Berwald-Finsler MOND puts the law in through a function of velocity (PROVISIONAL, not reopened here). By step 2,
an exactly Berwald, round, stationary geometry with steady orbits has no room for a velocity dependence. If that paper relies on an
approximation, this lane does not test it.

## Checks

- `nwt11.py`: exit 0, all checks pass. Controls: the Schwarzschild connection returns its metric; an explicit member of E2 is found and is
  not quadratic; flat space without a pull allows a non-quadratic L.
- MUTATE law (a0 divided by 1e8): word becomes PASSES LENSING on both footings, exit 1. MUTATE algebra (sign flip): word becomes FAILS AT
  step 2, exit 1.
- `NWT11.lean`: exit 0, 8 theorems, standard axioms. `NWT11_MUTATE.lean`: exit 1, 8 of 8 altered statements fail.
- Rescue tried once, inside the class: dropping time-reversal symmetry gives E1 and E2 and nothing else. Free numbers: 0.

## What this does not cover

- Geometries that are not round or not stationary. A disc galaxy is not round; the result is for the round case only.
- Finsler geometries that are not Berwald (Landsberg and general types), where free fall is not given by one connection.
- E1 is excluded by observation (weak curvature), not by a theorem.
- No blind review yet. The field equation was read in its source; its derivation was not repeated.

NWT; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
