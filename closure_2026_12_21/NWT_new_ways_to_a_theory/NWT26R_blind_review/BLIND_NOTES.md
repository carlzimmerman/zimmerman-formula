# NWT26R blind notes (written before opening NWT26's RESULT, DEPARTURES, script or outputs)

Read: FROZEN_CRITERIA_NWT26.md, NWT26's CANDIDATES.md, SHO30's result and its script. The assignment itself had already told me the lane's word and that it
hangs on 1.4 per cent; so the direction of interest was known, the numbers below were not. Code: `blind_check.py`, output `blind_check.out`.
Information only. kappa = 1/2, 5.41 and L* FITTED. Nothing in (a) depends on a0, so both footings share it.

## (a) Growth from -lambda K^2 alone

**Derivation.** With no law and no charge on the clock, the clock's own equation is that K is the same everywhere on its slices. In that slicing lambda
drops out of every perturbation equation (8 pi G = 1): (k^2/a^2 + 1.5 (rho + P)) phi = -(drho + 3 dP)/2, delta' = -(1+w)(3 H phi + k^2 pi/a^2).
It enters only through 3 H^2 (1 + 1.5 lambda) = rho. This agrees by hand with SHO30's reduced action at alpha = 0.

**Convention.** Clumping uses G; the background uses G/(1 + 1.5 lambda). Held fixed: the curvature outside the horizon and the present physical densities.
Then two variations: H0 fixed as well (Lambda adjusts), and the photon wave amplitude at decoupling fixed (stand-in for the CMB amplitude).
Photons, neutrinos (as a fluid), baryons tied to photons until 1/1090, cold matter. Radiation perturbations dropped after that.

Extra growth in per cent, z = 2 / today:

| lambda | k | fixed curvature | H0 fixed too | fixed CMB wave amplitude |
|---|---|---|---|---|
| 9.2e-4 | 0.05 | **0.64 / 0.71** | 0.63 / 0.68 | 0.62 / 0.69 |
| 9.2e-4 | 0.2 | **0.56 / 0.63** | 0.56 / 0.60 | 0.53 / 0.60 |
| 1.3e-3 | 0.05 | 0.90 / 1.00 | 0.90 / 0.96 | 0.88 / 0.98 |
| 1.3e-3 | 0.2 | 0.79 / 0.90 | 0.79 / 0.85 | 0.75 / 0.85 |

Horizon entry matters little once radiation is in: sub-horizon equations alone, started at a = 1e-5 or 1e-4, give 0.70 / 0.64 today. From a = 1e-3 only: 0.51.

**Why SHO30's number is larger.** Its run has (i) no radiation, so growth is counted from the wave's entry in a matter-only universe, and (ii) a floor
W = 2e-3 on the law that stays on in the run called "law off" and pulls on all matter at all times. Repeating it at lambda 9.2e-4, k = 0.05:
1.65 / 1.79 with the floor, 0.86 / 0.90 with a floor ten times smaller, 0.77 / 0.81 with one a hundred times smaller. So the floor is the larger cause.
The quoted 1.4 is SHO30's 2 per cent at 1.3e-3 scaled in proportion; a direct run gives 1.65 because the floor's part does not scale with lambda.

## (b) Kinetic form with -xi K0^2 (K/K0)^n eta^2

With e = xi E^(n-2), minus the second variation is e [ n(n-1)/2 eta^2 dK^2 + 2 n K eta dK deta + K^2 deta^2 ]. The static equation adds a gradient
term s q^2 deta^2, s = 2/W. Eliminating deta: lambda_eff(q) = lambda + n(n-1)/2 e eta^2 - n^2 e^2 K^2 eta^2/(e K^2 + s q^2).

- Positive at every wavelength if and only if **lambda > n(n+1)/2 xi E^(n-2) eta^2** (n = 2: 3 xi eta^2).
- Short waves: always positive, and more so than without the term. The loss is only at waves longer than about the law's reach. So it is not a
  short-wave ghost; whether such a wave fits inside a well has to be computed.
- Uniform background: the same with the background eta.
- Inside a well of depth eta the clock's K is pulled down by about dK/K = -(n/2) xi E^(n-2) eta^2/lambda, which is -1/(n+1) at the line itself. At n = 10
  that is 9 per cent, and (K/K0)^n is then 0.39 of its cosmic value: NWT9's "K = 3H to 1.4 per cent" cannot be carried over to high n unchecked.

Not done blind: any pass table, any well with a real profile.
